"""Paired cluster uncertainty and approximate normal random-effects synthesis."""

import numpy as np

try:
    from scipy.optimize import brentq
    from scipy.special import ndtr, roots_legendre, softmax
except ImportError as exc:
    raise ImportError("Install kinasescout[bayes] to run Bayesian comparisons.") from exc

DRAWS = 20_000
SEED = 20261216
HARM = 0.02


def paired(baseline, alternative, groups):
    """Give each cluster one random weight and retain compound weighting within it."""
    a, b, g = map(np.asarray, (baseline, alternative, groups))
    if (
        a.ndim != 1
        or a.shape != b.shape
        or a.shape != g.shape
        or not np.isin(a, [0, 1]).all()
        or not np.isin(b, [0, 1]).all()
    ):
        raise ValueError("Expected matched binary outcomes and a group per row.")
    delta = b.astype(float) - a.astype(float)
    keys, idx, counts = np.unique(g, return_inverse=True, return_counts=True)
    totals = np.bincount(idx.ravel(), weights=delta)
    result = dict(
        n=len(g),
        groups=len(keys),
        wins=int(sum(delta > 0)),
        losses=int(sum(delta < 0)),
        ties=int(sum(delta == 0)),
        difference=float(delta.mean()) if len(g) else None,
        support="degenerate",
        posterior_mean=None,
        sd=None,
        interval95=None,
        p_better=None,
        p_harm=None,
        eligible_for_review=False,
    )
    if len(keys) < 2 or np.ptp(totals / counts) == 0:
        return result
    rng = np.random.default_rng(SEED)
    draws = np.empty(DRAWS)
    for start in range(0, DRAWS, 500):
        w = rng.dirichlet(np.ones(len(keys)), 500)
        draws[start : start + 500] = (w @ totals) / (w @ counts)
    better = float(np.mean(draws > 0))
    harm = float(np.mean(draws < -HARM))
    two_sided = bool(totals.min() < 0 < totals.max())
    result.update(
        support="two_sided" if two_sided else "one_sided",
        posterior_mean=float(draws.mean()),
        sd=float(draws.std(ddof=1)),
        interval95=np.quantile(draws, [0.025, 0.975]).tolist(),
        p_better=better,
        p_harm=harm,
        eligible_for_review=two_sided and better >= 0.95 and harm <= 0.10,
    )
    return result


def synthesis(effects, standard_errors, *, tau_scale=0.10):
    """Integrate the common mean analytically and heterogeneity by quadrature.

    Supply separate, exchangeable panel estimates for one policy and estimand.
    The predictive distribution is for a new latent effect, without sampling noise.
    """
    y, s = np.asarray(effects, float), np.asarray(standard_errors, float)
    if (
        y.ndim != 1
        or y.shape != s.shape
        or y.size < 2
        or not (np.abs(y) <= 1).all()
        or not np.isfinite(s).all()
        or not (s > 0).all()
        or not 0 < tau_scale <= 1
    ):
        raise ValueError("Supply at least two panel contrasts in [-1, 1] and finite positive SEs.")
    nodes, weights = roots_legendre(256)
    upper = max(2, 10 * tau_scale)
    resolution = min(tau_scale, float(s.min()))
    if resolution < 1e-12:
        raise ValueError("Panel SEs and prior scale must be at least 1e-12.")
    # Subdivide near zero for narrow priors or precise panels. Each interval
    # contributes its own Jacobian when the mapped Legendre rules are joined.
    edges = [upper]
    while edges[-1] > 500 * resolution:
        edges.append(edges[-1] / 10)
    edges.append(0.0)
    widths = -np.diff(edges)[:, None]
    tau = (np.array(edges[1:])[:, None] + 0.5 * (nodes + 1) * widths).ravel()
    weights = (weights * (widths / upper)).ravel()
    variance = tau[:, None] ** 2 + s**2
    precision = 1 / variance
    post_var = 1 / (1 / 0.15**2 + precision.sum(axis=1))
    mean = post_var * (precision @ y)
    residual = ((y - mean[:, None]) ** 2 * precision).sum(axis=1)
    log_density = -0.5 * (
        (tau / tau_scale) ** 2
        + np.log(variance).sum(axis=1)
        - np.log(post_var)
        + residual
        + (mean / 0.15) ** 2
    )
    mass = softmax(log_density + np.log(weights))
    sd = np.sqrt(post_var)
    predictive_sd = np.sqrt(post_var + tau**2)

    def interval(scale):
        def quantile(q):
            return brentq(lambda z: mass @ ndtr((z - mean) / scale) - q, -100, 100)

        return [quantile(0.025), quantile(0.975)]

    better = float(mass @ ndtr(mean / sd))
    harm = float(mass @ ndtr((-HARM - mean) / predictive_sd))
    return dict(
        panels=len(y),
        tau_prior_scale=tau_scale,
        mean=float(mass @ mean),
        mean_interval95=interval(sd),
        p_mean_positive=better,
        mean_tau=float(mass @ tau),
        prediction_interval95=interval(predictive_sd),
        p_new_positive=float(mass @ ndtr(mean / predictive_sd)),
        p_new_harm=harm,
        eligible_for_review=better >= 0.95 and harm <= 0.10,
    )
