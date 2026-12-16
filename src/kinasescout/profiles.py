"""Training-only profile comparisons for complete, continuous inhibition panels."""

from dataclasses import dataclass

import numpy as np

try:
    from scipy.linalg import cho_factor, cho_solve
    from scipy.optimize import minimize
    from scipy.special import expit, logit, ndtri
except ImportError as exc:
    raise ImportError("Install kinasescout[bayes] to use profile policies and replays.") from exc


class UnsupportedProfile(ValueError):
    """The comparison cannot be estimated from the available reference data."""


def twin(x, observed):
    """Smooth hit counts by profile similarity with one prevalence pseudo-observation."""
    distance = np.zeros(len(x))
    for j, value in observed.items():
        levels, index, counts = np.unique(x[:, j], return_inverse=True, return_counts=True)
        edges = np.r_[0, counts.cumsum()] / len(x)
        density = np.exp(-0.5 * ndtri(edges) ** 2) / np.sqrt(2 * np.pi)
        scores = -np.diff(density) / np.diff(edges)
        distance += (scores[index.ravel()] - np.interp(value, levels, scores)) ** 2
    weights = np.exp(-0.5 * distance)
    mass = float(weights.sum())
    hits = x >= 0.90
    return (weights @ hits + hits.mean(axis=0)) / (mass + 1), mass


def baseline_scores(x, similarity, observed, values):
    """Vectorized square_blend for inner folds, with the production neighbor tie rule."""
    hits = (x >= 0.90).astype(float)
    p = hits.mean(axis=0)
    nearest = np.argsort(-similarity, axis=1, kind="stable")[:, :5]
    w = np.take_along_axis(similarity, nearest, axis=1)
    total = w.sum(axis=1, keepdims=True)
    squared = x**2
    q = np.einsum("ij,ijk->ik", w, squared[nearest]) / np.where(total > 0, total, 1)
    q[total.ravel() == 0] = squared.mean(axis=0)
    positive = (values >= 0.90).astype(float)
    rows = hits[:, observed].T
    conditional = (rows @ hits + p) / (rows.sum(axis=1, keepdims=True) + 1)
    count = positive.sum(axis=1, keepdims=True)
    cohit = np.where(count > 0, positive @ conditional / count.clip(min=1), p)
    return (q + cohit) / 2


def _latent(x):
    return logit(np.clip(x, 0.005, 0.995))


def conditional(cov, observed, candidates):
    """Compute Gaussian regression coefficients and conditional standard deviations."""
    cross = cov[np.ix_(observed, candidates)]
    w = cho_solve(cho_factor(cov[np.ix_(observed, observed)]), cross).T
    var = cov.diagonal()[candidates] - np.einsum("ij,ji->i", w, cross)
    return w, np.sqrt(np.maximum(var, 1e-10))


@dataclass(frozen=True)
class Gaussian:
    intercept: np.ndarray
    alpha: np.ndarray
    regression: np.ndarray

    def shifts(self, similarity, values):
        residual = _latent(values) - (self.intercept + similarity @ self.alpha)
        return residual @ self.regression.T


def group_residuals(latent, kernel, groups):
    """Fit ridge with an unpenalized intercept and exact group-deleted residuals."""
    eye = np.eye(len(latent))
    inverse = cho_solve(cho_factor(kernel + 3 * eye), eye)
    v = inverse.sum(axis=1)
    intercept = (v @ latent) / v.sum()
    precision = inverse - np.outer(v, v) / v.sum()
    alpha = precision @ latent
    residual = np.empty_like(alpha)
    for group in np.unique(groups):
        idx = np.flatnonzero(groups == group)
        residual[idx] = np.linalg.solve(precision[np.ix_(idx, idx)], alpha[idx])
    return intercept, alpha, residual


def _gaussian(x, kernel, groups, observed, candidates):
    intercept, alpha, residual = group_residuals(_latent(x), kernel, groups)
    cov = np.cov(residual, rowvar=False)
    cov = 0.7 * cov + 0.3 * np.diag(np.maximum(cov.diagonal(), 1e-8))
    weights, sd = conditional(cov, observed, candidates)
    return Gaussian(intercept[observed], alpha[:, observed], weights / sd[:, None])


def _folds(groups):
    """Deterministically balance four folds without consulting assay outcomes."""
    _, idx, size = np.unique(groups, return_inverse=True, return_counts=True)
    if len(size) < 4:
        raise UnsupportedProfile("insufficient_groups")
    assignment = np.empty(len(size), int)
    load = np.zeros(4, int)
    for group in np.argsort(-size, kind="stable"):
        fold = load.argmin()
        assignment[group] = fold
        load[fold] += size[group]
    return assignment[idx.ravel()]


def probit(scores):
    """Map bounded scores to a finite feature scale without claiming calibration."""
    return ndtri(np.clip(scores, 1e-8, 1 - 1e-8))


def crossfit(x, kernel, groups, observed, candidates):
    """Both features for each pseudo-query exclude its entire inner fold."""
    features = np.empty((len(x), len(candidates), 2))
    folds = _folds(groups)
    for fold in range(4):
        test = folds == fold
        train = ~test
        model = _gaussian(
            x[train], kernel[np.ix_(train, train)], groups[train], observed, candidates
        )
        sim = kernel[np.ix_(test, train)]
        values = x[np.ix_(test, observed)]
        base = baseline_scores(x[train], sim, observed, values)
        features[test, :, 0] = probit(base[:, candidates])
        features[test, :, 1] = model.shifts(sim, values)
    return features


def logistic(features, labels):
    """Minimize summed log loss with nonnegative slopes and a unit L2 penalty."""
    if np.unique(labels).size < 2:
        raise UnsupportedProfile("single_class")
    design = np.column_stack((np.ones(len(labels)), features))

    def objective(beta):
        z = design @ beta
        loss = np.sum(np.logaddexp(0, z) - labels * z)
        gradient = design.T @ (expit(z) - labels)
        gradient[1:] += beta[1:]
        return loss + 0.5 * (beta[1:] @ beta[1:]), gradient

    result = minimize(
        objective,
        np.zeros(design.shape[1]),
        jac=True,
        method="L-BFGS-B",
        bounds=[(None, None)] + [(0, None)] * features.shape[1],
        options={"ftol": 1e-11, "maxiter": 250},
    )
    if not result.success or not np.isfinite(result.x).all():
        raise UnsupportedProfile("fit_failed")
    return result.x


@dataclass(frozen=True)
class Anchor:
    model: Gaussian
    slopes: np.ndarray

    def contributions(self, similarity, values):
        """Signed contributions on the ranking scale, one column per disclosure."""
        residual = _latent(values) - (self.model.intercept + similarity @ self.model.alpha)
        return self.slopes[1] * self.model.regression * residual


def fit_anchor(x, kernel, groups, observed, candidates):
    """Learn the two ranking slopes on the training panel alone."""
    features = crossfit(x, kernel, groups, observed, candidates)
    y = x[:, candidates] >= 0.90
    slopes = logistic(features.reshape(-1, 2), y.ravel())[1:]
    return Anchor(_gaussian(x, kernel, groups, observed, candidates), slopes)


def prepare(x, kernel, groups, observed, candidates):
    """Fit once per reference fold. Return a reason when the stack is unavailable."""
    if not observed:
        return "no_observations"
    try:
        return fit_anchor(x, kernel, groups, sorted(observed), candidates)
    except UnsupportedProfile as exc:
        return str(exc)
    except np.linalg.LinAlgError:
        return "solver_failure"


@dataclass(frozen=True)
class Comparison:
    scores: np.ndarray
    reason: str | None = None
    profile: np.ndarray | None = None
    mass: float | None = None
    contributions: np.ndarray | None = None
    slopes: np.ndarray | None = None


def compare(policy, ranked, x, similarity, observed, candidates, anchor=None):
    """Compare on a frozen candidate mask. Preserve baseline scores on fallback."""
    base = ranked.scores["square_blend"]
    if not observed:
        return Comparison(base, "no_observations")
    if not np.any(np.ptp(x[:, list(observed)], axis=0)):
        return Comparison(base, "constant_disclosures")
    if policy == "twin":
        profile, mass = twin(x, observed)
        if mass < 1e-10:
            return Comparison(base, "negligible_profile_support")
        return Comparison((ranked.scores["square"] + profile) / 2, profile=profile, mass=mass)
    if policy != "anchor_stack" or anchor is None:
        raise ValueError("Provide a fitted stack or an explicit fallback reason.")
    if isinstance(anchor, str):
        return Comparison(base, anchor)
    values = [observed[j] for j in sorted(observed)]
    changes = anchor.contributions(similarity, values)
    shift = changes.sum(axis=1)
    if anchor.slopes[0] <= 0:
        return Comparison(base, "inactive_baseline")
    if np.ptp(shift) < 1e-12:
        return Comparison(base, "inactive_evidence")
    scores = anchor.slopes[0] * probit(base)
    scores[candidates] += shift
    if not np.isfinite(scores).all():
        return Comparison(base, "nonfinite_scores")
    return Comparison(scores, contributions=changes, slopes=anchor.slopes)
