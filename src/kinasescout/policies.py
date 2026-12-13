"""Deterministic batch policies for complete binary reference panels."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Ranking:
    scores: dict[str, np.ndarray]
    orders: dict[str, list[int]]
    neighbors: int


def components(similarity: np.ndarray, threshold: float) -> np.ndarray:
    """Label each connected component with its first row index."""
    labels = np.full(len(similarity), -1, dtype=int)
    for root in range(len(labels)):
        if labels[root] >= 0:
            continue
        stack = [root]
        labels[root] = root
        while stack:
            edges = similarity[stack.pop()] >= threshold - 1e-11
            new = np.flatnonzero(edges & (labels < 0))
            labels[new] = root
            stack.extend(new)
    return labels


def rank(
    hits: np.ndarray,
    similarity: np.ndarray,
    observed: dict[int, bool],
    candidates: list[int],
    assays: list[str],
    budget: int,
    *,
    activity: np.ndarray | None = None,
    pilot: bool = False,
) -> Ranking:
    """Score only from training labels and explicitly disclosed query values.

    Training rows are in compound ID order except during historical replay.
    Coverage scores are marginal gains at the step of selection.
    """
    if hits.dtype != np.bool_ or not len(hits) or hits.shape != (len(similarity), len(assays)):
        raise ValueError("A complete, nonempty binary training matrix is required.")
    if not np.isfinite(similarity).all() or (similarity < 0).any() or (similarity > 1).any():
        raise ValueError("Invalid Tanimoto similarity.")
    if set(observed).intersection(candidates) or len(set(candidates)) != len(candidates):
        raise ValueError("Candidates must be unique and unmeasured.")
    p = hits.mean(axis=0)
    nearest = np.argsort(-similarity, kind="stable")[:5]
    nearest = nearest[similarity[nearest] > 0]
    neighbor = np.average(hits[nearest], axis=0, weights=similarity[nearest]) if len(nearest) else p
    conditional = []
    for j in sorted(observed):
        if observed[j]:
            related = hits[hits[:, j]]
            conditional.append((related.sum(axis=0) + p) / (len(related) + 1))
    cohit = np.mean(conditional, axis=0) if conditional else p
    blend = (neighbor + cohit) / 2
    scores = {"prevalence": p, "neighbor": neighbor, "cohit": cohit, "blend": blend}
    if activity is not None:
        if (
            activity.shape != hits.shape
            or not np.isfinite(activity).all()
            or (activity < 0).any()
            or (activity > 1).any()
            or not np.array_equal(activity >= 0.90, hits)
        ):
            raise ValueError("Expected aligned inhibition fractions and 90% hit labels.")
        squared = activity**2
        square = (
            np.average(squared[nearest], axis=0, weights=similarity[nearest])
            if len(nearest)
            else squared.mean(axis=0)
        )
        scores["square"] = square
        scores["square_blend"] = (square + cohit) / 2
    allowed = np.zeros(len(p), bool)
    allowed[candidates] = True
    tie = np.arange(len(p)) if pilot else np.asarray(assays)
    orders = {}
    for name, score in scores.items():
        indices = np.lexsort((tie, -p, -score)) if pilot else np.lexsort((tie, -score))
        orders[name] = indices[allowed[indices]][:budget].tolist()

    weights = similarity.astype(float, copy=True)
    if observed:
        mismatch = hits[:, list(observed)] != np.array(list(observed.values()))
        weights *= np.exp(-2 * mismatch.mean(axis=1))
    if not weights.sum():
        orders["coverage"] = orders["prevalence"].copy()
        scores["coverage"] = p
    else:
        weights /= weights.sum()
        chosen = []
        gain = np.zeros(len(p))
        for _ in range(min(budget, len(candidates))):
            marginal = np.einsum("i,ij->j", weights, hits)
            indices = np.lexsort((tie, -blend, -marginal))
            j = int(indices[allowed[indices]][0])
            gain[j] = marginal[j]
            chosen.append(j)
            allowed[j] = False
            weights[hits[:, j]] = 0
        orders["coverage"] = chosen
        scores["coverage"] = gain
    return Ranking(scores, orders, len(nearest))
