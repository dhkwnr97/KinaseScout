"""Study-only invariants. Run with pytest in the study environment."""

import numpy as np
import pytest
from bayes import features, fit
from metrics import interval

from kinasescout.policies import rank


def test_hidden_outcomes_do_not_enter_scores():
    rng = np.random.default_rng(100)
    a = rng.random((25, 16))
    s = rng.random((25, 25))
    g = np.arange(25)
    t, q = g[:-2], g[-2:]
    ids = g.astype(str)
    names = np.arange(a.shape[1]).astype(str)
    x, j, y, u = features(a, s, g, ids, names, t, q)
    a[np.ix_(q, u)] = 1 - y.reshape(2, -1)
    x2, j2, y2, _ = features(a, s, g, ids, names, t, q)
    np.testing.assert_array_equal(x, x2)
    np.testing.assert_array_equal(j, j2)
    assert np.all(y != y2)
    t = t[np.argsort(ids[t])]
    for i, k in enumerate(q):
        obs = {m: a[k, m] >= 0.9 for m in set(range(len(names))) - set(u)}
        r = rank(a[t] >= 0.9, s[k, t], obs, list(u), list(names), 5, activity=a[t])
        np.testing.assert_allclose(r.scores["square_blend"][u], x[:, 0].reshape(2, -1)[i])
    with pytest.raises(AssertionError):
        features(a, s, g, ids, names, t, t[:1])


def test_rare_targets_and_constant_features():
    x = np.ones((30, 9))
    targets = np.arange(30) % 3
    train = (x, targets, targets == 0)
    for model in [1, 2, 4, 5, 6, 7, 10]:
        p = fit(train, train, np.array([0, 1, 1]), model)
        assert np.all((p > 0) & (p < 1))
    np.testing.assert_array_equal(interval(np.zeros(30), targets), np.zeros(5))
