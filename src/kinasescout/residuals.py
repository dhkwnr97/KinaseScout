"""Float64 leave-group-out chemical errors and conditional updates."""

import numpy as np


def crossfit(z, similarity, groups):
    """Input rows must be in ID order. No within-group fallback, even at zero support."""
    same = groups[:, None] == groups
    if same.all():
        raise ValueError("No independent inner group")
    s = np.where(same, -1.0, similarity)
    order = np.argsort(-s, axis=1, kind="stable")[:, :5]
    w = np.maximum(0, np.take_along_axis(s, order, axis=1))
    total = w.sum(1)
    pred = np.einsum("ij,ijk->ik", w, z[order]) / np.where(total, total, 1)[:, None]
    for i in np.flatnonzero(total == 0):
        pred[i] = z[~same[i]].mean(0)
    return pred


def residuals(z, similarity, groups):
    errors = z - crossfit(z, similarity, groups)
    mean = errors.mean(0)
    centered = errors - mean
    return mean, centered.T @ centered / (len(z) - 1)


def shrink(cov, gram, rho=0.5):
    d = np.sqrt(np.maximum(np.diag(cov), 1e-6))
    return (1 - rho) * cov + rho * d[:, None] * gram * d


def solve(h, rhs):
    chol = np.linalg.cholesky((h + h.T) * 0.5)
    v = np.linalg.solve(chol.T, np.linalg.solve(chol, rhs))
    if not np.isfinite(v).all():
        raise np.linalg.LinAlgError("Nonfinite solution")
    return v


def adjust(b, m, cov, observed, eta=0.5, lam=1.0, mapped=None):
    mapped = np.arange(len(b)) if mapped is None else np.asarray(mapped, int)
    o = np.intersect1d(mapped, list(observed)).astype(int)
    if not len(o) or eta == 0:
        return b.copy()
    h = cov[np.ix_(o, o)]
    values = np.asarray([observed[j] for j in o], float)
    if not ((values >= 0) & (values <= 1)).all():
        raise ValueError("Invalid disclosed fraction")
    v = solve(h + np.diag(lam * h.diagonal() + 1e-8), values**2 - b[o] - m[o])
    result = np.array(b, float)
    pred = b[mapped] + eta * cov[np.ix_(mapped, o)] @ v
    if not np.isfinite(pred).all():
        raise np.linalg.LinAlgError("Nonfinite update")
    result[mapped] = np.clip(pred, 0, 1)
    return result


def krr(z, s, query):
    center = z.mean(0)
    return center + query @ solve(s + 0.1 * np.eye(len(s)), z - center)
