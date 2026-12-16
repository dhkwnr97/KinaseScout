"""Analytic controls and information boundaries for profile-aware ranking."""

import numpy as np
import pytest

from kinasescout import policies

pytest.importorskip("scipy")


def example():
    rng = np.random.default_rng(82)
    groups = np.repeat(np.arange(12), 4)
    x = rng.random((len(groups), 8))
    x[:, 1] = x[:, 0]
    x[:, 2] = 1 - x[:, 0]
    x[:, 3] = 0.5
    kernel = np.eye(len(groups)) * 0.8 + 0.2
    return x, kernel, groups


def test_conditional_gaussian_matches_hand_schur_complement():
    from kinasescout.profiles import conditional

    weights, sd = conditional(np.array([[4.0, -2.0], [-2.0, 5.0]]), [0], [1])
    assert weights[0, 0] == pytest.approx(-0.5)
    assert sd[0] == pytest.approx(2.0)


def test_twin_handles_tied_blocks_and_continuous_negative_evidence():
    from kinasescout.profiles import twin

    x = np.array([[0, 1], [0, 1], [0.8, 0], [0.8, 0]], float)
    profile, mass = twin(x, {0: 0})
    # Each half of a standard normal has conditional mean +/- sqrt(2/pi).
    expected_mass = 2 + 2 * np.exp(-4 / np.pi)
    assert mass == pytest.approx(expected_mass)
    assert profile[1] == pytest.approx(2.5 / (1 + expected_mass))
    assert twin(x, {0: 0.8})[0][1] < 0.5
    assert twin(x, {0: 0})[0][1] > 0.5


def test_crossfit_does_not_learn_from_held_out_group_labels():
    from kinasescout.profiles import crossfit

    x, kernel, groups = example()
    first = crossfit(x, kernel, groups, [0], [1, 2, 3])
    x[groups == 0, 1:] = 0
    second = crossfit(x, kernel, groups, [0], [1, 2, 3])
    np.testing.assert_allclose(first[groups == 0], second[groups == 0], atol=1e-12)
    assert first.shape == (48, 3, 2)
    assert np.isfinite(first).all()


def test_crossfit_baseline_matches_rank_with_positive_observations_and_ties():
    from kinasescout.profiles import baseline_scores

    x, kernel, _ = example()
    obs = [0, 1, 2]
    query = np.array([[0.95, 0.3, 0.94], [0, 0.45, 0.6]])
    sims = kernel[:2].copy()
    sims[1] = 0
    actual = baseline_scores(x, sims, obs, query)
    for i in range(2):
        rank = policies.rank(
            x >= 0.9,
            sims[i],
            dict(zip(obs, query[i] >= 0.9, strict=True)),
            [3, 4],
            list("abcdefgh"),
            2,
            activity=x,
        )
        np.testing.assert_allclose(actual[i], rank.scores["square_blend"], atol=1e-14)


def test_anchor_learns_signed_changes_and_ignores_constant_columns():
    from kinasescout.profiles import fit_anchor

    x, kernel, groups = example()
    fit = fit_anchor(x, kernel, groups, [0], [1, 2, 3, 4])
    assert fit.slopes[0] >= 0 and fit.slopes[1] > 0
    changes = fit.contributions(kernel[0], [0.98])
    assert changes.shape == (4, 1)
    assert changes[0, 0] > 0 > changes[1, 0]
    assert changes[2, 0] == pytest.approx(0.0, abs=1e-9)


def test_stack_constraints_are_fitted_jointly():
    from kinasescout.profiles import logistic

    x = np.array([[1, -1], [2, -2], [-1, 1], [-2, 2]], float)
    coef = logistic(x, np.array([1, 1, 0, 0]))
    assert coef[0] == pytest.approx(0, abs=1e-6)
    assert coef[1] > 0
    assert coef[2] == pytest.approx(0)
    with pytest.raises(ValueError, match="single_class"):
        logistic(x, np.ones(4))


def test_inactive_evidence_keeps_the_real_positive_cohit_baseline():
    from dataclasses import replace

    from kinasescout.profiles import compare, fit_anchor

    x, kernel, groups = example()
    u = [1, 2, 3, 4]
    rank = policies.rank(x >= 0.9, kernel[0], {0: True}, u, list("abcdefgh"), 3, activity=x)
    assert not np.allclose(rank.scores["prevalence"], rank.scores["cohit"])
    model = replace(fit_anchor(x, kernel, groups, [0], u), slopes=np.array([1.0, 0.0]))
    result = compare("anchor_stack", rank, x, kernel[0], {0: 0.99}, u, model)
    assert result.reason == "inactive_evidence"
    np.testing.assert_array_equal(result.scores, rank.scores["square_blend"])


def test_group_residuals_match_literal_refits():
    from kinasescout.profiles import group_residuals

    x, kernel, groups = example()
    # Nonuniform similarities make a fixed full-data intercept detectable.
    kernel += 0.05 * x @ x.T
    _, _, residuals = group_residuals(x, kernel, groups)
    for g in np.unique(groups):
        keep = groups != g
        k = kernel[np.ix_(keep, keep)]
        gram = np.block(
            [
                [k + 3 * np.eye(len(k)), np.ones((len(k), 1))],
                [np.ones((1, len(k))), np.zeros((1, 1))],
            ]
        )
        coeff = np.linalg.solve(gram, np.vstack([x[keep], np.zeros(x.shape[1])]))
        pred = kernel[np.ix_(~keep, keep)] @ coeff[:-1] + coeff[-1]
        np.testing.assert_allclose(residuals[~keep], x[~keep] - pred, atol=1e-12)
