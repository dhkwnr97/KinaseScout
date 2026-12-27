"""Scientific evidence stays outside ranking and never asserts a measured construct."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from kinasescout import chemistry, reference, service

RAW = Path("data/raw/informers-1.0.2/data")


def test_structure_provenance():
    pytest.importorskip("rdkit")
    audit = chemistry.audit_structure
    a = audit("C[C@H](F)Cl.[Cl-]")
    b = audit("C[C@@H](F)Cl")
    assert a["removed"] == ["[Cl-]"]
    assert a["parent_key"] != b["parent_key"]
    assert a["connectivity"] == b["connectivity"]
    assert audit("CC(F)Cl")["unassigned_centers"] == 1
    assert audit("c1ccccc1")["parent"] == audit("C1=CC=CC=C1")["parent"]
    assert audit("CCO")["parent"] == audit("OCC")["parent"]
    assert audit("CC[NH3+]")["parent"] != audit("CCN")["parent"]
    assert audit("O=c1cccc[nH]1")["parent"] != audit("Oc1ccccn1")["parent"]
    assert audit("CCN.O[C@H]([C@@H](O)C(=O)O)C(=O)O")["parent"] == "CCN"
    for invalid in ("CCO.CCN", "C.*", "Cl", "CC name", "CCN.O=[13C](O)C(O)C(O)C(=O)O"):
        with pytest.raises(ValueError):
            audit(invalid)


def test_panel_science():
    from kinasescout.science import assay_context

    panel = replace(reference.toy(), version="pkis1-p0", hashes=reference.HASHES)
    focus = ["KIT", "PLK1", "CLK2", "EGFR", "ERBB4"]
    assert assay_context(reference.toy(), focus) == {}
    assert assay_context(replace(panel, hashes={}), focus) == {}
    rows = assay_context(panel, focus)
    assert set(rows) == set(focus)
    for key in rows:
        assert rows[key]["atp_km_uM"] is None and rows[key]["substrate"] is None
        assert rows[key]["construct_verified"] is False and not rows[key]["used_for_ranking"]
    assert [(rows[k]["atp_uM"], rows[k]["enzyme_nM"], rows[k]["hours"]) for k in focus] == [
        (400, 2, 6),
        (15, 5, 3),
        (25, 0.2, 3),
        (3, 0.5, 3),
        (15, 1, 10),
    ]
    rows["KIT"]["atp_uM"] = -1
    assert assay_context(panel, ["KIT"])["KIT"]["atp_uM"] == 400


@pytest.mark.skipif(not RAW.exists(), reason="Fetch PKIS1 for the real assay panel")
def test_evidence_is_descriptive(tmp_path, monkeypatch):
    from kinasescout import science

    p = reference.load(RAW)
    rows = science.assay_context(p, p.assays)
    assert len(rows) == 192
    assert len({x["condition_row"] for x in rows.values()}) == 192
    assert all(
        x["chembl"] and x["gene"] and x["uniprot"] and not x["used_for_ranking"]
        for x in rows.values()
    )
    case = tmp_path / "case"
    service.initialize(case, p, reference_id="11959682")
    run = service.run(case, p, tmp_path / "out")
    plan = run["assay_plan"]
    assert set(plan["assay_context"]) == set(plan["ordered_assays"])
    assert len(plan["neighbors"]) == 5
    for key in plan["ordered_assays"]:
        w = [r["similarity"] for r in plan["neighbors"]]
        fractions = [r["inhibition_pct"][key] / 100 for r in plan["neighbors"]]
        assert np.average(np.square(fractions), weights=w) == pytest.approx(
            plan["breakdown"][key]["chemical"], abs=1e-12
        )
    html = (tmp_path / "out" / run["run_id"] / "report.html").read_text(encoding="utf8")
    assert "ATP" in html and plan["neighbors"][0]["reference_id"] in html
    monkeypatch.setattr(science, "assay_context", lambda *_: {})
    again = service.run(case, p, tmp_path / "out")
    assert again["assay_plan"]["assay_context"] == {}
    assert again["files"]["ranking.csv"] == run["files"]["ranking.csv"]


def test_assay_catalog_tamper(monkeypatch, tmp_path):
    from kinasescout import science

    panel = replace(reference.toy(), version="pkis1-p0", hashes=reference.HASHES)
    (tmp_path / "assays.csv").write_text("assay,gene\nKIT,EGFR\n")
    monkeypatch.setattr(science, "files", lambda _: tmp_path)
    science._catalog.cache_clear()
    with pytest.raises(ValueError, match="checksum"):
        science.assay_context(panel, ["KIT"])
