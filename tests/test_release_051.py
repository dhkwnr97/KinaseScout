"""Public regression checks. D1 uses only the pinned reference and frozen fold assignments."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from kinasescout import policies, reference, service

RAW = Path("data/raw/informers-1.0.2/data")
# Original PKIS1 column order, '-' excludes a record. See docs/v0.5.1/RELEASE.md.
FOLDS = (
    "422211444000014444444111000331--1111-11111--4444400-110120424-24412422402"
    "02-02-02231133344-122--3300-0041-111111111-400-3003433333333333-111000000"
    "003333000-411141-3000-33400-0333222222224-444441-11-0011102442320-4-112-2"
    "-11111111000-100-333-1004442202-424201142200-232110221-44110024220223-233"
    "-3-33324443-323222220-44-4420242220343333--4343423322344224422330-3333330"
    "0"
)


@pytest.mark.skipif(not RAW.exists(), reason="Run kinasescout fetch for the public D1 replay")
def test_frozen_d1():
    panel = reference.load(RAW)
    labels = dict(zip(panel.compounds, FOLDS, strict=True))
    assert FOLDS.count("-") == 43 and set(FOLDS) == set("01234-")
    rows = sorted((k, i) for i, k in enumerate(panel.compounds) if labels[k] != "-")
    ids, idx = zip(*rows, strict=True)
    folds = np.array([labels[k] for k in ids])
    x = panel.activity[list(idx)]
    sim = panel.similarity[np.ix_(idx, idx)]
    names = np.asarray(panel.assays)
    anchors, first, visible, eligible, cost = Counter(), Counter(), 0, 0, 0
    digest = sha256()
    for i, k in enumerate(ids):
        train = folds != folds[i]
        ref = x[train]
        hits = ref >= 0.9
        j = np.lexsort((names, -hits.mean(axis=0)))[0]
        positive = x[i, j] >= 0.9
        anchors[names[j]] += 1
        visible += int(positive)
        candidates = [a for a in range(len(names)) if a != j]
        result = policies.rank(
            hits, sim[i, train], {j: positive}, candidates, panel.assays, 5, activity=ref
        )
        order = sorted(candidates, key=lambda a: (-result.scores["square_blend"][a], names[a]))
        assert result.orders["square_blend"] == order[:5]
        digest.update((",".join([k, names[j], *names[order]]) + "\n").encode())
        found = np.flatnonzero(x[i, order] >= 0.9)
        eligible += int(bool(found.size))
        if found.size and found[0] < 5:
            first[int(found[0]) + 1] += 1
            cost += int(found[0]) + 1
        else:
            cost += 5
    assert digest.hexdigest() == "f5d4a254a1077ea0a845b550ba043bd3659d4d136782bf5d5325bfe2004735f4"
    assert anchors == {"KIT": 258, "PLK1": 65}
    assert (len(ids), visible, eligible, sum(first.values()), cost) == (323, 14, 122, 52, 1459)
    assert first == {1: 22, 2: 16, 3: 9, 4: 2, 5: 3}


@pytest.mark.parametrize("target", ["A3", "alias", "a9"])
def test_relabelled_primary_cannot_escape_exclusion(tmp_path, target):
    p = reference.toy()
    root = tmp_path / "case"
    service.initialize(root, p)
    path = root / "panel.csv"
    # A forged second A9 must not allow the real A9 to enter the candidate list.
    path.write_text(path.read_text().replace("A9,A9,", f"A9,{target},").replace("A4,A4,", "A4,A9,"))
    with pytest.raises(ValueError, match="target_id"):
        service.inspect(root, p)


@pytest.mark.parametrize(
    "a,b,primary,alias",
    [
        ("LYNA", "LYNB", "LYNA", "P07948"),
        ("PKC.beta1", "PKC.beta2", "PRKCB", "P05771"),
    ],
)
def test_primary_covers_both_splice_assays(tmp_path, a, b, primary, alias):
    p = reference.toy()
    p = replace(p, version="pkis1-p0", assays=[a, b, *p.assays[2:]])
    root = tmp_path / "case"
    service.initialize(root, p, reference_id="Q")
    path = root / "compounds.csv"
    path.write_text(path.read_text().replace("Q,,,", f"Q,,{primary},source"))
    path = root / "panel.csv"
    path.write_text(path.read_text().replace(f"{b},{b},", f"{b},{alias},"))
    result = service.run(root, p, tmp_path / "runs")
    assert result["excluded"] == {a: "primary_target", b: "primary_target"}
    assert not {a, b}.intersection(result["candidates"])


@pytest.mark.parametrize("pct,positive", [(89.9999, False), (90, True), (90.0001, True)])
def test_cutoff_and_unvalidated_budget(tmp_path, pct, positive):
    p = reference.toy()
    root = tmp_path / "case"
    service.initialize(root, p)
    path = root / "observations.csv"
    path.write_text(path.read_text().replace(",95,", f",{pct},"))
    path = root / "config.json"
    path.write_text(path.read_text().replace('"budget": 5', '"budget": 192'))
    result = service.run(root, p, tmp_path / "runs")
    assert ("no_observed_positive" not in result["warnings"]) == positive
    assert "outside_hit_at_5_budget" in result["warnings"]
    assert result["probability"] is None and result["selected_count"] == 6


@pytest.mark.parametrize("count", range(5))
def test_short_panel_does_not_pad_or_recommend_masked_rows(tmp_path, count):
    p = reference.toy()
    root = tmp_path / "case"
    service.initialize(root, p)
    path = root / "panel.csv"
    path.write_text(path.read_text().replace("true", "false", 8 - count))
    result = service.run(root, p, tmp_path / "runs")
    assert len(result["candidates"]) == count
    for picks in result["selected"].values():
        assert len(picks) == count and set(picks) == set(result["candidates"])


@pytest.mark.parametrize("positive", [False, True])
def test_square_blend_independent_formula(positive):
    # All rows inform prevalence, but only the first five contribute to the chemical term.
    x = np.array([[1, 1, 1], [1, 0.5, 0.5], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 1, 1], [0, 0, 0]])
    w = np.array([0.5, 0.4, 0.3, 0.2, 0.2, 0.2, 0])
    r = policies.rank(x >= 0.9, w, {0: positive}, [1, 2], ["X", "Z", "A"], 5, activity=x)
    chemical = (0.5 + 0.4 * 0.25) / 1.6
    cohit = (1 + 2 / 7) / 3 if positive else 2 / 7
    assert r.neighbors == 5 and r.orders["square_blend"] == [2, 1]
    assert r.scores["square_blend"][1] == pytest.approx((chemical + cohit) / 2, abs=1e-12)


def test_no_support_abstains(tmp_path):
    p = reference.toy()
    p.similarity[:] = np.eye(len(p.compounds))
    p.hits[:] = False
    root = tmp_path / "case"
    service.initialize(root, p)
    result = service.run(root, p, tmp_path / "runs")
    assert result["status"] == "insufficient_support"
    assert not any(result["selected"].values())


def test_reference_permutation_and_hidden_query_do_not_change_ranking(tmp_path):
    p = reference.toy()
    p = replace(p, activity=p.hits.astype(float))
    root = tmp_path / "case"
    service.initialize(root, p)
    before = service.run(root, p, tmp_path / "runs")
    # Invert held-out truth without changing the disclosed observations.
    p.hits[0] = ~p.hits[0]
    p.activity[0] = p.hits[0]
    reverse = replace(
        p,
        compounds=p.compounds[::-1],
        hits=p.hits[::-1],
        activity=p.activity[::-1],
        similarity=p.similarity[::-1, ::-1],
    )
    after = service.run(root, reverse, tmp_path / "runs")
    assert before["selected"]["square_blend"]
    assert before["files"]["ranking.csv"] == after["files"]["ranking.csv"]
    assert before["assay_plan"] == after["assay_plan"]
