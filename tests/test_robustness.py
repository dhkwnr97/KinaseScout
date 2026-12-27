"""Invariants of the retrospective 0.5.3 benchmark."""

import json
from pathlib import Path

import numpy as np
import pytest

from kinasescout import reference

RAW = Path("data/raw/informers-1.0.2/data")


def test_mismatched_panel_and_corrupted_groups(tmp_path, monkeypatch):
    from kinasescout.research import robustness as rb

    with pytest.raises(ValueError, match="pinned"):
        rb.study_data(reference.toy())
    (tmp_path / "pkis1_groups.csv").write_text("index\n1\n")
    monkeypatch.setattr(rb, "files", lambda _: tmp_path)
    with pytest.raises(ValueError, match="checksum"):
        rb.group_table()


def test_paired_component_totals_and_cost():
    from kinasescout.research.robustness import compare, summarize

    truth = np.array([[1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 1]], bool)
    a = np.array([[0, 1, 2, 3, 4]] * 3)
    b = np.array([[1, 2, 3, 4, 5]] * 3)
    s = summarize(truth, b)
    assert (s["hits"], s["sequential"], s["batch"], s["pairs"]) == ([0, 0, 2], 15, 15, 2)
    r = compare(truth, a, b, np.array([1, 1, 2]))
    assert (r["wins"], r["losses"], r["retained_pairs"], r["lost_pairs"]) == (1, 1, 0, 2)
    assert r["net"] == 0 and r["loss_rate"] == 0.5 and r["delta_ci95"] == [0.0, 0.0]
    assert compare(~np.ones_like(truth), a, b, np.array([0, 1, 1]))["loss_rate"] is None
    assert summarize(~np.ones_like(truth), a)["conditional"] is None
    for bad in (a[:, [0, 0, 1, 2, 3]], a - 1, a + 2):
        with pytest.raises(ValueError):
            summarize(truth, bad)


def test_component_bootstrap_is_paired_and_size_weighted():
    from kinasescout.research.robustness import paired

    group = np.array([0, 0, 0, 1])
    delta = np.array([1, 1, 1, -1])
    r = paired(delta, group)
    assert r["mean"] == 0.5 and r["macro"] == 0 and r["ci95"] == [-1.0, 1.0]
    assert paired(delta[::-1], group[::-1]) == r
    assert paired(np.array([1]), np.array([0]))["ci95"] is None


@pytest.mark.skipif(not RAW.exists(), reason="Fetch PKIS1 to run the robustness benchmark")
def test_robustness_cli(monkeypatch, capsys):
    from kinasescout.cli import main

    monkeypatch.setattr(
        "sys.argv",
        ["kinasescout", "benchmark", "--scenario", "robustness", "--reference", str(RAW)],
    )
    assert main() == 0
    report = json.loads(capsys.readouterr().out)
    d1 = report["regimes"]["D1"]
    assert (d1["n"], d1["eligible"], d1["hits"], d1["sequential"]) == (323, 122, [22, 47, 52], 1459)
    assert report["service"]["same_component"]["n"] == 308
    assert report["regimes"]["D1+"]["n"] == report["regimes"]["D5_positive_subset"]["n"]
    for cut, n in (("050", 31), ("070", 44)):
        result = report["thresholds"][cut]
        assert result["dynamic"]["hits"][-1] == n and result["changed_disclosures"] == 65
        assert result["training_net"] + result["disclosure_net"] == n - 52
    assert report["probability"] is None and not report["independent"]


def test_folds_never_break_components():
    from kinasescout.research.robustness import assign

    groups = np.array([1, 1, 2, 3, 4, 2, 5, 6])
    split = assign(groups, 5)
    assert len(set(split)) == 5 and split[0] == split[1] and split[2] == split[5]
    with pytest.raises(ValueError):
        assign(np.ones(9), 5)


@pytest.mark.skipif(not RAW.exists(), reason="Fetch the public PKIS1 inputs")
def test_morgan_and_positive_only_mask():
    pytest.importorskip("rdkit")
    from kinasescout.research.robustness import replay, study_data, summary

    d = study_data(reference.load(RAW), morgan=True)
    assert summary(replay(d, d.mg, d.fold))["hits"] == [21, 44, 50]
    selected = replay(d, d.mg, d.fold, "D1+")
    assert len(selected.rows) == 44
    for i, j, picks in zip(selected.rows, selected.j, selected.q, strict=True):
        rates = (d.x[d.fold != d.fold[i]] >= 0.9).mean(0)
        screen = np.lexsort((d.a, -rates))[:5]
        assert j == next(k for k in screen if d.x[i, k] >= 0.9)
        assert not set(screen).intersection(picks)


def test_group_alignment_and_list_labels():
    from kinasescout.research.robustness import compare, paired

    with pytest.raises(ValueError):
        paired(np.array([1, 0]), np.array([5]))
    t = np.zeros((3, 6), bool)
    t[2, 5] = True
    a = np.tile([0, 1, 2, 3, 4], (3, 1))
    b = a.copy()
    b[2, 4] = 5
    r = compare(t, a, b, [1, 1, 2])
    assert r["groups"][1]["wins"] == 1 and r["groups"][0]["n"] == 2
