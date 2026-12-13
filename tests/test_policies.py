from pathlib import Path

import numpy as np
import pytest

from kinasescout import benchmark, policies, reference


def test_components_keep_transitive_neighbors_together():
    matrix = np.array([[1, 0.6, 0.3, 0], [0.6, 1, 0.7, 0], [0.3, 0.7, 1, 0], [0, 0, 0, 1]])
    assert policies.components(matrix, 0.6).tolist() == [0, 0, 0, 3]


def test_weighted_neighbor_and_smoothed_conditional_have_different_support():
    hits = np.array([[1, 1, 0], [0, 0, 1], [1, 0, 1]], bool)
    ranked = policies.rank(hits, np.array([0.4, 0.1, 0]), {0: True}, [1, 2], ["X", "A", "B"], 1)
    assert ranked.scores["neighbor"][1] == pytest.approx(0.8)
    assert ranked.scores["cohit"][1] == pytest.approx(4 / 9)
    assert ranked.scores["blend"][1] == pytest.approx((0.8 + 4 / 9) / 2)
    assert ranked.orders["blend"] == [1]
    assert ranked.neighbors == 2


def test_no_neighbors_fall_back_to_prevalence_and_ties_use_ids():
    hits = np.array([[1, 0, 1], [0, 1, 0]], bool)
    ranked = policies.rank(hits, np.zeros(2), {}, [0, 1, 2], ["B", "C", "A"], 5)
    for order in ranked.orders.values():
        assert order == [2, 0, 1]
    assert ranked.neighbors == 0
    assert ranked.scores["blend"].tolist() == [0.5, 0.5, 0.5]


def test_coverage_rewards_unique_hits_and_uses_negatives():
    hits = np.array([[1, 1, 0, 1], [0, 0, 1, 0]], bool)
    result = policies.rank(
        hits, np.array([0.4, 0.3]), {3: False}, [0, 1, 2], ["A", "B", "C", "D"], 2
    )
    assert result.orders["coverage"] == [2, 0]
    assert result.orders["blend"] == [0, 1]
    assert result.scores["coverage"][2] == pytest.approx(0.3 / (0.3 + 0.4 * np.exp(-2)))


def test_unknown_labels_are_never_treated_as_negative():
    with pytest.raises(ValueError):
        policies.rank(np.array([[1, np.nan]]), np.array([0.3]), {}, [0, 1], ["A", "B"], 1)


@pytest.mark.parametrize(
    ("u", "h", "k", "expected"),
    [(191, 1, 5, 5 / 191), (4, 2, 2, 5 / 6), (3, 0, 3, 0), (3, 2, 3, 1)],
)
def test_exact_random_hit(u, h, k, expected):
    assert benchmark.random_hit(u, h, k) == pytest.approx(expected)


def test_distance_reorders_both_axes_and_rejects_bad_ids():
    assert reference.similarities(",b,c,a\na,.2,.8,0\nc,.3,0,.8\nb,0,.3,.2", ["a", "b", "c"])[
        0
    ].tolist() == pytest.approx([1, 0.8, 0.2])
    for bad in [
        ",a,a\na,0,0\nb,0,0",
        ",a,b\na,0,0\na,0,0",
        ",a,b\na,0,.5\nb,.6,0",
        ",a,b\na,1,0\nb,0,1",
        ",a,b\na,0,-.5\nb,-.5,0",
    ]:
        with pytest.raises(ValueError):
            reference.similarities(bad, ["a", "b"])


RAW = Path("data/raw/informers-1.0.2/data")


@pytest.mark.skipif(not RAW.exists(), reason="Local PKIS1 files are optional.")
def test_both_original_pilot_splits():
    panel = reference.load(RAW)
    summary = benchmark.pilot(panel)
    assert summary["counts"] == [222, 67, 77]
    for split, groups, scores, ci, wins in zip(
        summary["splits"],
        [(126, 43), (67, 25)],
        [[38.95, 66.41, 64.74, 72.33], [37.91, 45.10, 44.76, 46.06]],
        [[-2.49, 16.06], [-6.46, 9.67]],
        [[11, 9, 57], [16, 18, 43]],
        strict=True,
    ):
        assert (split["groups"], split["test_groups"]) == groups
        assert [
            round(100 * split["hit_at_5"][m], 2)
            for m in ("prevalence", "neighbor", "cohit", "blend")
        ] == scores
        assert [round(100 * x, 2) for x in split["interval"]] == ci
        assert split["better_worse_tied"] == wins
        assert split["max_cross_similarity"] < split["threshold"]


def test_fixed_panel_simulation_keeps_negative_queries_and_masks_five_assays():
    panel = reference.toy()
    # The Q row has no positive beyond the five most prevalent training assays.
    result = benchmark.fixed_panel(panel)
    assert result["compounds"] == 6
    assert result["eligible"] < 6
    assert result["candidate_count"] == 5
    assert result["yield"]["blend"] == pytest.approx(result["eligible"] / 6)
    assert result["hit_at_5"]["blend"] == 1.0
    assert result["blend_minus_neighbor"] == 0
    panel.hits[:] = False
    empty = benchmark.fixed_panel(panel)
    assert empty["eligible"] == 0
    assert empty["hit_at_5"]["blend"] is None and empty["interval"] is None
    assert empty["yield"]["blend"] == 0


def test_fixed_benchmark_exposes_discordant_cases():
    result = benchmark.fixed_panel(reference.toy())
    assert result["better_worse_tied"] == [0, 0, result["eligible"]]


@pytest.mark.skipif(not RAW.exists(), reason="Local PKIS1 files are optional.")
@pytest.mark.parametrize(
    "options,eligible,old,new",
    [
        ({}, 131, 70, 90),
        ({"rebuild": True}, 133, 70, 90),
        ({"threshold": 0.5}, 133, 48, 65),
        ({"union": True}, 133, 71, 91),
    ],
)
def test_release_splits(options, eligible, old, new):
    if "union" in options or "rebuild" in options:
        pytest.importorskip("rdkit")
    result = benchmark.fixed_panel(reference.load(RAW), **options)
    assert result["eligible"] == eligible
    assert result["success"]["blend"] == old
    assert result["success"]["square_blend"] == new
    assert result["hit_at_5"]["square_blend"] == pytest.approx(new / eligible)
    if not options:
        pair = result["square_blend_vs_blend"]
        assert [pair[k] for k in ("wins", "losses", "ties")] == [26, 6, 334]
        assert pair["yield_ci95"] == pytest.approx([0.01975, 0.09063], abs=0.00001)


def test_square_uses_fraction_before_averaging():
    a = np.array([[0.1, 0.8], [0.9, 0.4]])
    args = (a >= 0.9, np.array([0.6, 0.2]), {0: False}, [1], ["A", "B"], 1)
    result = policies.rank(*args, activity=a)
    assert result.scores["square"][1] == pytest.approx(0.52)
    assert result.scores["square_blend"][1] == pytest.approx(0.26)
    with pytest.raises(ValueError):
        policies.rank(*args, activity=a[::-1])
