import csv
import shutil
from pathlib import Path

import pytest

from kinasescout import reference
from kinasescout import service as api
from kinasescout.evaluate import evaluate


@pytest.fixture
def case(tmp_path):
    folder = tmp_path / "case"
    api.initialize(folder, reference.toy())
    return folder


def replace(file, before, after):
    text = file.read_text()
    assert before in text
    file.write_text(text.replace(before, after))


def test_recommendations_exclude_primary_known_and_disabled_and_freeze(case, tmp_path):
    result = api.run(case, reference.toy(), tmp_path / "runs")
    assert result["status"] == "ok"
    assert result["observed_performance"] is None
    assert result["candidates"] == ["A3", "A4", "A5", "A6", "A7", "A8"]
    assert result["training_count"] == 5
    plan = result["assay_plan"]
    assert plan["ordered_assays"] == result["selected"]["blend"]
    assert plan["maximum_tests"] == 5
    assert plan["stop_at_inhibition_pct"] == 90
    assert plan["batch_probability"] is None
    assert 1 <= plan["effective_neighbors"] <= 5
    assert list(plan["training_hits"]) == plan["ordered_assays"]
    assert all(0 <= n <= 5 for n in plan["training_hits"].values())
    assert result["selected"]["blend"][0] == "A3"
    for picks in result["selected"].values():
        assert len(set(picks)) == 5
        assert set(picks) <= set(result["candidates"])
    folder = tmp_path / "runs" / result["run_id"]
    assert (folder / "report.html").exists()
    assert "Training hits" in (folder / "report.html").read_text(encoding="utf-8")
    assert len(list(csv.DictReader((folder / "ranking.csv").open()))) == 25
    (case / "truth.csv").write_text("unreadable and irrelevant")
    result2 = api.run(case, reference.toy(), tmp_path / "runs")
    assert result2["run_id"] != result["run_id"]
    assert result2["files"]["ranking.csv"] == result["files"]["ranking.csv"]
    assert result2["input_id"] == result["input_id"]


@pytest.mark.parametrize(
    ("before", "after"),
    [
        (",95,", ",NaN,"),
        (",95,", ",101,"),
        (",95,", ",-1,"),
        (",1,95,", ",0.1,95,"),
        ("A1,", "Unknown,"),
        ("replicate_id", "oops"),
        ("demo,", "other,"),
    ],
)
def test_invalid_observations_stop_inference(case, before, after):
    replace(case / "observations.csv", before, after)
    with pytest.raises(ValueError):
        api.run(case, reference.toy(), case.parent / "out")


@pytest.mark.parametrize(
    ("file", "before", "after"),
    [
        ("panel.csv", "activity", "binding"),
        ("panel.csv", "true", "yes"),
        ("panel.csv", "toy-v1:A1", "mutant"),
        ("compounds.csv", "Q,", "OTHER,"),
        ("config.json", "5", "true"),
        ("config.json", "90", "50"),
        ("config.json", "{", '{"bad":17,'),
    ],
)
def test_incompatible_inputs_fail(case, file, before, after):
    replace(case / file, before, after)
    with pytest.raises(ValueError):
        api.inspect(case, reference.toy())


def test_technical_replicates_cannot_cross_sources(case):
    file = case / "observations.csv"
    with file.open("a") as stream:
        stream.write("demo,A1,1,85,toy,2\n")
    summary = api.inspect(case, reference.toy())
    assert "replicates_cross_cutoff:A1" in summary["warnings"]
    replace(file, ",85,toy,", ",85,other,")
    with pytest.raises(ValueError):
        api.inspect(case, reference.toy())


def test_order_independence_and_stale_inspection(case, tmp_path):
    first = api.run(case, reference.toy(), tmp_path / "runs")
    for name in ("observations.csv", "panel.csv"):
        path = case / name
        header, *rows = path.read_text().splitlines()
        path.write_text("\n".join([header, *reversed(rows)]) + "\n")
    assert (
        api.run(case, reference.toy(), tmp_path / "runs")["files"]["ranking.csv"]
        == first["files"]["ranking.csv"]
    )
    with pytest.raises(ValueError, match="changed"):
        api.run(case, reference.toy(), tmp_path / "runs", expected_id=first["input_id"])


def test_empty_short_and_abstained_cases(case, tmp_path):
    replace(case / "config.json", "5", "12")
    assert api.run(case, reference.toy(), tmp_path / "runs")["status"] == "insufficient_candidates"
    replace(case / "config.json", "{", '{"min_similarity":0.55,')
    result = api.run(case, reference.toy(), tmp_path / "runs")
    assert result["assay_plan"]["maximum_tests"] == 0
    assert result["assay_plan"]["stop_at_inhibition_pct"] is None
    assert not result["assay_plan"]["training_hits"]
    assert result["status"] == "out_of_domain" and not any(result["selected"].values())
    replace(case / "panel.csv", "true", "false")
    assert api.run(case, reference.toy(), tmp_path / "runs")["status"] == "no_candidates"


def test_partial_truth_is_unknown_and_tampering_is_rejected(case, tmp_path):
    result = api.run(case, reference.toy(), tmp_path / "runs")
    folder = tmp_path / "runs" / result["run_id"]
    truth = tmp_path / "truth.csv"
    truth.write_text("compound_id,assay_id,inhibition_pct,source_id\ndemo,A3,10,eval\n")
    metrics = evaluate(folder, truth)
    assert metrics["additional_positive"] is None and metrics["policies"]["blend"]["hit"] is None
    with truth.open("a") as stream:
        stream.write("demo,A4,95,eval\n")
    metrics = evaluate(folder, truth)
    assert metrics["policies"]["blend"]["hit"] is True
    assert metrics["policies"]["blend"]["conditional_hit"] is None
    with truth.open("a") as stream:
        stream.write("".join(f"demo,A{i},10,eval\n" for i in range(5, 9)))
    assert evaluate(folder, truth)["policies"]["blend"]["conditional_hit"] is True
    (folder / "ranking.csv").write_text("changed")
    with pytest.raises(ValueError):
        evaluate(folder, truth)


def test_block_symlinked_inputs(case, tmp_path):
    original = case / "config.json"
    moved = tmp_path / "elsewhere"
    shutil.move(original, moved)
    try:
        original.symlink_to(moved)
    except OSError:
        pytest.skip("This account cannot create symbolic links.")
    with pytest.raises(ValueError):
        api.inspect(case, reference.toy())


RAW = Path("data/raw/informers-1.0.2/data")


@pytest.mark.skipif(not RAW.exists(), reason="Local PKIS1 files are optional.")
def test_structure_query_recomputes_reference_fingerprints(tmp_path):
    pytest.importorskip("rdkit")
    panel = reference.load(RAW)
    case = tmp_path / "chem"
    api.initialize(case, panel, smiles=panel.structures[panel.compounds[0]])
    result = api.run(case, panel, tmp_path / "out")
    assert result["representation"].startswith("Morgan")
    assert result["max_similarity"] < 0.60
    assert 0 < result["training_count"] < 366
    replace(case / "compounds.csv", panel.structures[panel.compounds[0]], "bad_smiles")
    with pytest.raises(ValueError):
        api.inspect(case, panel)


def test_negative_only_and_no_structure_support_do_not_fabricate_hits(case, tmp_path):
    panel = reference.toy()
    panel.similarity[:] = 0
    result = api.run(case, panel, tmp_path / "runs")
    assert not any(result["selected"].values())
    assert result["status"] == "insufficient_support"


def test_raw_evidence_is_escaped_in_html(case, tmp_path):
    replace(case / "observations.csv", "toy,", "<script>bad()</script>,")
    result = api.run(case, reference.toy(), tmp_path / "runs")
    html = (tmp_path / "runs" / result["run_id"] / "report.html").read_text(encoding="utf-8")
    assert "<script>" not in html and "&lt;script&gt;" in html


def test_malformed_numbers_have_a_line_number(case):
    replace(case / "observations.csv", ",1,95,", ",1 nM,95,")
    with pytest.raises(ValueError, match="observations.csv row 2"):
        api.inspect(case, reference.toy())
