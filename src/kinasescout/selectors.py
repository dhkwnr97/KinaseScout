"""Matched scenario weights and tie rules for fixed batches."""

import numpy as np


def top(score, assays, candidates, k):
    c = np.asarray(candidates, int)
    return c[np.lexsort((np.asarray(assays)[c], -score[c]))[:k]].tolist()


def select(y, similarity, observed, rank, assays, candidates, k):
    if len(set(candidates)) != len(candidates) or set(candidates) & observed.keys() or k < 0:
        raise ValueError("Invalid mask")
    w = np.array(similarity, float)
    if not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("Invalid scenario weights")
    if observed:
        w *= np.exp(-2 * (y[:, list(observed)] != list(observed.values())).mean(axis=1))
    if not w.sum():
        fallback = (top(rank, assays, candidates, k), rank)
        return fallback, fallback
    w /= w.sum()
    c = np.asarray(candidates, int)

    def sorted_ids(gain, ids):
        return ids[np.lexsort((np.asarray(assays)[ids], -rank[ids], -gain[ids]))]

    initial = w @ y
    marginal = sorted_ids(initial, c)[:k].tolist()
    greedy = []
    gains = np.zeros_like(rank, dtype=float)
    for _ in range(min(len(c), k)):
        delta = w @ y
        j = int(sorted_ids(delta, c)[0])
        gains[j] = delta[j]
        greedy.append(j)
        w[y[:, j]] = 0
        c = c[c != j]
    return (marginal, initial), (greedy, gains)
