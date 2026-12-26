"""Independent numerical and masking checks for the offline D1 pilot."""

import numpy as np
import pytest
from study import assign, brier, design, groups, predict_fold, resample


def test_groups_union_and_folds():
    sim = np.eye(7)
    sim[1, 2] = sim[2, 1] = 0.60
    g = groups(sim, ["a", "a", "b", "c", "d", "e", "f"], list("abccdef"))
    assert len(set(g[:4])) == 1
    assert len(set(g)) == 4
    folds = assign(g, 5)
    assert len(set(folds)) == 4
    assert len(set(folds[:4])) == 1
    with pytest.raises(ValueError):
        assign([1, 1], 5)


def test_set_and_paired_metrics():
    assert brier([0.2, 0.8], [0, 1]) == pytest.approx(0.04)
    assert design([0.2, 0.4, 0.1, 0.3, 0.8], 0.6, 0.9) == design(
        [0.8, 0.1, 0.4, 0.3, 0.2], 0.6, 0.9
    )
    # Two clusters with opposite differences, not 101 independent rows.
    lo, hi = resample(np.array([1.0] * 100 + [-1.0]), np.array([0] * 100 + [1]))
    assert (lo, hi) == (-1.0, 1.0)


def test_hidden_answers_cannot_change_predictions():
    rng = np.random.default_rng(12)
    x = rng.uniform(size=(45, 9))
    s = np.full((45, 45), 0.2)
    np.fill_diagonal(s, 1)
    g = np.repeat(np.arange(15), 3)
    folds = assign(g, 5)
    assays = list("ABCDEFGHI")

    def run():
        return predict_fold(x, s, g, folds, 0, assays, list(map(str, range(45))))

    first = run()
    assert len(first) == 9
    mask = folds == 0
    j = np.argmax((x[~mask] >= 0.90).mean(axis=0))
    x[np.ix_(mask, np.arange(9) != j)] = 1 - x[np.ix_(mask, np.arange(9) != j)]
    assert first == run()
    assert all(assays[j] not in r["selected_assays"] for r in first)
