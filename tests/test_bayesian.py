"""Known distributions, paired denominators, and a held-out replay."""

import numpy as np
import pytest

from kinasescout import reference
from kinasescout.benchmark import fixed_panel

pytest.importorskip("scipy")


def test_bootstrap_is_a_paired_ratio_with_unequal_group_sizes():
    from kinasescout.research.bayesian import paired

    result = paired([0, 1, 1, 1], [1, 0, 0, 0], ["A", "B", "B", "B"])
    assert result["difference"] == -0.5
    assert result["wins"] == 1 and result["losses"] == 3
    # w_A ~ Uniform(0,1). The ratio is positive precisely when w_A > 3/4.
    assert result["p_better"] == pytest.approx(0.25, abs=0.012)
    assert result["groups"] == 2
    assert result == paired([0, 1, 1, 1], [1, 0, 0, 0], ["A", "B", "B", "B"])


def test_degenerate_data_do_not_earn_a_probability_of_safety():
    from kinasescout.research.bayesian import paired

    for groups in [[0, 0], [0, 1]]:
        result = paired([0, 1], [0, 1], groups)
        assert result["p_harm"] is None and result["eligible_for_review"] is False
    for a, b, g in [([1], [2], [1]), ([1], [], [1]), ([np.nan], [0], [1])]:
        with pytest.raises(ValueError):
            paired(a, b, g)


def test_one_sided_support_is_flagged_before_review():
    from kinasescout.research.bayesian import paired

    # A single rescue cannot establish that future losses are impossible.
    result = paired([0] * 50, [1] + [0] * 49, range(50))
    assert result["p_better"] == 1.0
    assert result["support"] == "one_sided"
    assert not result["eligible_for_review"]


def test_symmetric_hierarchy_predicts_wider_than_the_mean_and_rejects_zero_sd():
    from kinasescout.research.bayesian import synthesis

    result = synthesis([0.1, -0.1], [0.02, 0.02])
    assert result["p_mean_positive"] == pytest.approx(0.5)
    assert result["mean"] == pytest.approx(0)
    assert result["mean_interval95"][1] < result["prediction_interval95"][1]
    assert 0.3 < result["p_new_harm"] < 0.5
    assert not result["eligible_for_review"]
    assert synthesis([0.2] * 8, [0.02] * 8)["eligible_for_review"]
    for y, sd in [([1], [0.2]), ([1, 0], [0.1, 0]), ([1, 2], [0.1, 0.1])]:
        with pytest.raises(ValueError):
            synthesis(y, sd)


def test_hierarchy_agrees_with_independent_integration_over_both_axes():
    from scipy.integrate import dblquad
    from scipy.stats import norm

    from kinasescout.research.bayesian import synthesis

    y = [0.04, -0.03, 0.01]
    sd = [0.02, 0.03, 0.08]
    result = synthesis(y, sd)

    def density(mu, tau):
        variance = np.square(sd) + tau**2
        logp = -0.5 * (
            (mu / 0.15) ** 2
            + (tau / 0.1) ** 2
            + np.sum((np.array(y) - mu) ** 2 / variance + np.log(variance))
        )
        return np.exp(logp)

    total = dblquad(density, 0, 1, -1, 1)[0]
    harm = dblquad(
        lambda m, t: density(m, t) * norm.cdf((-0.02 - m) / t), 0, 1, -1, 1, epsabs=1e-6
    )[0]
    assert result["p_new_harm"] == pytest.approx(harm / total, abs=2e-6)


def test_narrow_heterogeneity_prior_is_resolved_close_to_zero():
    from kinasescout.research.bayesian import synthesis

    # With identical contrasts the likelihood downweights larger heterogeneity.
    narrow = synthesis([0.0] * 10, [1e-6] * 10, tau_scale=1e-6)
    assert 0 < narrow["mean_tau"] < 1e-6 * np.sqrt(2 / np.pi)
    assert narrow["prediction_interval95"][1] < 3e-6


def test_replay_matches_fixed_and_preserves_both_denominators():
    from kinasescout.research.profile_replay import replay

    rng = np.random.default_rng(66)
    x = rng.uniform(size=(36, 16))
    x[:6] = 0
    s = 0.8 * np.eye(36) + 0.2
    s[0, 1] = s[1, 0] = 0.8
    panel = reference.Panel(
        "synthetic",
        list(map(str, range(36))),
        list("abcdefghijklmnoP"),
        x >= 0.9,
        s,
        {},
        activity=x,
    )
    expected = fixed_panel(panel)
    actual = replay(panel)
    assert actual["compounds"] == 36
    assert actual["eligible"] == expected["eligible"] < 36
    assert actual["success"]["square_blend"] == expected["success"]["square_blend"]
    assert actual["groups"] == 35
    for policy in ("anchor_stack", "twin"):
        comp = actual["comparisons"][policy]
        assert comp["all"]["n"] == 36
        assert comp["eligible"]["n"] == expected["eligible"]
        assert comp["all"]["wins"] == comp["eligible"]["wins"]
        assert comp["all"]["losses"] == comp["eligible"]["losses"]
    assert actual["calibration"]["n"] == 36
    assert replay(panel, series=["a"] * 3 + list(map(str, range(33))))["groups"] == 34


def test_local_panel_rejects_misaligned_inputs_and_missing_values(tmp_path):
    from kinasescout.research.panels import load_panel

    x = np.eye(12)
    np.save(tmp_path / "study_X.npy", x)
    np.save(tmp_path / "study_S.npy", x * 0.8 + 0.2)
    (tmp_path / "study_rows.csv").write_text(
        "row,group\n" + "".join(f"0{i},g{i}\n" for i in range(12))
    )
    columns = tmp_path / "study_cols.csv"
    columns.write_text("col\n" + "\n".join("abcdefghijkl"))
    panel, groups = load_panel(tmp_path, "study")
    assert panel.compounds[0] == "00" and len(groups) == 12
    assert len(panel.hashes) == 4
    low_precision = x.astype(np.float32)
    low_precision[0, 0] = 0.9
    low_precision[1, 1] = np.nextafter(np.float32(0.9), np.float32(0))
    np.save(tmp_path / "study_X.npy", low_precision)
    panel, _ = load_panel(tmp_path, "study")
    assert panel.activity[0, 0] == 0.90 and panel.hits[0, 0]
    assert not panel.hits[1, 1]
    np.testing.assert_array_equal(panel.hits, panel.activity >= 0.90)
    np.save(tmp_path / "study_X.npy", np.full_like(x, np.nan))
    with pytest.raises(ValueError):
        load_panel(tmp_path, "study")
    np.save(tmp_path / "study_X.npy", x)
    columns.write_text("col\na\nb\n")
    with pytest.raises(ValueError):
        load_panel(tmp_path, "study")


def test_bayesian_scenario_is_explicit():
    from kinasescout.cli import parser

    args = parser().parse_args(["benchmark", "--reference", "demo", "--scenario", "bayes"])
    assert args.scenario == "bayes"
