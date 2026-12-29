"""Verify panel isolation, annotation-only evidence and safe output."""

import json

import pytest

from kinasescout import panel_report as pr
from kinasescout.multipanel import Panel

pytest.importorskip("rdkit")


def lab(name="test"):
    return Panel(
        dict(
            panel_id=name,
            version="1",
            source="local",
            protocol_id="lab",
            rights="private",
            comparator=">",
            cutoff=90,
            endpoint="enzyme",
            readout="inhibition",
            unit="percent",
            normalization="identity",
            higher_is_stronger=True,
            concentration_uM=1,
        ),
        {"a": "CCN", "b": "CCC"},
        ["<tag>", "=x"],
        [[99, 5], [96, 10]],
    )


def test_comparison(tmp_path):
    a, b = lab("one"), lab("two")
    result = pr.compare([a, b], "CCO", 2)
    assert result["shared_labels"] == ["<tag>", "=x"]
    assert result["panels"][0]["ranking"] == a.score("CCO", 2)["ranking"]
    pr.write_report(result, tmp_path / "output")
    assert "<tag>" not in (tmp_path / "output/report.html").read_text()
    assert "'=x" in (tmp_path / "output/ranking.csv").read_text()
    assert json.loads((tmp_path / "output/report.json").read_bytes()) == result
    with pytest.raises(ValueError):
        pr.compare([a, a], "CCO", 1)


def test_evidence(tmp_path):
    p = lab()
    result = pr.compare([p], "CCO", 1)
    evidence = {result["query"]: [{"source": "test", "text": "<unsafe>"}]}
    annotated = pr.compare([p], "CCO", 1, evidence)
    assert annotated["panels"] == result["panels"]
    assert annotated["evidence"] == evidence[result["query"]]
    assert not pr.compare([p], "CCN", 1, evidence)["evidence"]


def test_missing():
    kept, excluded = pr.complete_columns(["A", "B"], [[1, None], [2, 5]])
    assert kept == [0] and excluded == {"B": 1}
    with pytest.raises(ValueError):
        pr.complete_columns(["A"], [[101]])
