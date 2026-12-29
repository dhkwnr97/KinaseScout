import csv
import json
from pathlib import Path

from kinasescout import reference, service
from kinasescout.preview import decision, evidence


def test_approval_matrix():
    baseline = json.loads(Path("docs/v0.5/approval_matrix.json").read_bytes())
    assert baseline["approved"] == [] and baseline["default"] == "HOLD"
    assert decision() == dict(
        status="HOLD", reason=baseline["reason"], atlas_id=None, probability=None
    )


def test_evidence_is_only_for_pinned_reference():
    with Path("docs/v0.5/construct_grades.csv").open() as f:
        rows = list(csv.DictReader(f))
    panel = reference.toy()
    assert evidence(panel, ["AKT2"]) == {}
    panel = reference.Panel("pkis1-p0", [], [], panel.hits, panel.similarity, reference.HASHES)
    result = evidence(panel, [r["assay"] for r in rows] + ["unknown"])
    assert len(result) == 44
    for r in rows:
        assert result[r["assay"]]["grade"] == r["grade"]
        assert result[r["assay"]]["uniprot"] == r["uniprot"]


def test_preview_offline_report(tmp_path):
    panel = reference.toy()
    case = tmp_path / "case"
    service.initialize(case, panel)
    result = service.run(case, panel, tmp_path / "out")
    folder = tmp_path / "out" / result["run_id"]
    assert (
        result["release_decision"] == service.inspect(case, panel)["release_decision"] == decision()
    )
    assert result["probability"] is result["assay_plan"]["batch_probability"] is None
    assert decision()["reason"] in (folder / "report.html").read_text(encoding="utf8")


def test_akt1_lot_and_template_are_separate():
    from kinasescout.preview import REVIEW_MANIFEST, review_evidence

    m = {"panel_id": "pkis1-review"}
    result = review_evidence(m, REVIEW_MANIFEST, ["AKT1"])["AKT1"]
    assert result["grade"] == "C" and not result["used_for_ranking"]
    assert result["certificate"]["lot"] == "25446AU"
    assert result["certificate"]["canonical_matches"] == 480
    assert result["template"]["differences"] == ["S473D", "G478S"]
    assert result["certificate"]["independent_review"] == "pending"
    assert not result["template"]["exact_construct"]
    assert not review_evidence(m, "bad", ["AKT1"])
    assert not review_evidence(m, REVIEW_MANIFEST, ["AKT2"])
    for label in (
        "pkis2-s4-review",
        "kcgs-v1-s8",
        "kirhub",
        "emd1",
        "emd10",
        "rbc",
        "lincs",
        "custom",
    ):
        assert not review_evidence({"panel_id": label}, REVIEW_MANIFEST, ["AKT1"])
