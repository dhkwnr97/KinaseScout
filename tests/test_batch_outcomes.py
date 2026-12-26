"""Regression boundaries for censored or unavailable follow-up assays."""

import csv

import pytest

from kinasescout import reference, service
from kinasescout.evaluate import evaluate


@pytest.mark.parametrize("count", range(6))
def test_follow_up_budget_and_unknowns(tmp_path, count):
    case = tmp_path / "case"
    panel = reference.toy()
    service.initialize(case, panel)
    path = case / "panel.csv"
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    allowed = {f"A{i}" for i in range(3, 3 + count)}
    for row in rows:
        if row["assay_id"] not in allowed | {"A1", "A2"}:
            row["eligible"] = "false"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    result = service.run(case, panel, tmp_path / "runs")
    assert result["assay_plan"]["maximum_tests"] == count
    assert result["assay_plan"]["batch_probability"] is result["probability"] is None
    assert all(set(picks) == allowed for picks in result["selected"].values())
    folder = tmp_path / "runs" / result["run_id"]
    truth = tmp_path / "truth.csv"

    def outcome(values):
        truth.write_text(
            "compound_id,assay_id,inhibition_pct,source_id\n"
            + "".join(f"demo,{key},{value},eval\n" for key, value in values.items())
        )
        return evaluate(folder, truth)["policies"]["blend"]["hit"]

    assert outcome({}) is None
    if count:
        assert outcome(dict.fromkeys(allowed, 89.9999)) is False
        assert outcome({"A3": 90}) is True
    if count > 1:
        assert outcome({"A3": 89}) is None
    with pytest.raises(ValueError, match="out-of-scope"):
        outcome({"A1": 95})


def test_no_selection_with_known_outcomes_is_not_failure(tmp_path):
    case = tmp_path / "case"
    panel = reference.toy()
    service.initialize(case, panel)
    path = case / "config.json"
    path.write_text(path.read_text().replace("{", '{"min_similarity":0.99,'))
    run = service.run(case, panel, tmp_path / "out")
    assert run["status"] == "out_of_domain"
    truth = tmp_path / "truth.csv"
    truth.write_text("compound_id,assay_id,inhibition_pct,source_id\ndemo,A3,90,eval\n")
    report = evaluate(tmp_path / "out" / run["run_id"], truth)
    assert report["additional_positive"] is True
    assert all(row["hit"] is None for row in report["policies"].values())
