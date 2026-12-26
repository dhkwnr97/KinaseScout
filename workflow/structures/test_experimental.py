"""Independent checks for the offline Phase 02 experimental data adapter."""

import csv
import json
import os
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from workflow.structures import experimental as exp


def test_stereo_and_salt_are_not_silently_collapsed():
    a = exp.chemistry("C[C@H](F)O")
    b = exp.chemistry("C[C@@H](F)O")
    salt = exp.chemistry("C[C@H](F)O.[Na+]")
    assert a["parent_key"] != b["parent_key"]
    assert a["parent_key"] == salt["parent_key"]
    assert a["inchikey"] != salt["inchikey"]
    assert salt["multifragment"]


def test_zero_contact_requires_observation_and_valid_bits():
    assert exp.contact("0000000", False) is None
    assert exp.contact("0000000", True) is False
    assert exp.contact("0001000", True) is True
    for bits in ("0", "000000x"):
        with pytest.raises(ValueError):
            exp.contact(bits, True)


def test_excludes_alternates_allostery_and_repeated_experiments():
    one = dict(
        kinase="AKT1",
        kinase_ID=1,
        species="Human",
        pdb="1abc",
        chain="A",
        alt="",
        DFG="in",
        aC_helix="in",
        ligand="ABC",
        allosteric_ligand=0,
        quality_score=7,
        resolution=2,
        structure_ID=1,
    )
    many = [
        one,
        dict(one, chain="B", structure_ID=2),
        dict(one, pdb="2abc", alt="A", structure_ID=3),
        dict(one, pdb="3abc", allosteric_ligand="XYZ", structure_ID=4),
    ]
    assert exp.select(many)[0] == [one]


def test_wrong_chain_or_residue_cannot_supply_contact():
    atom = "ATOM     92  CA  LYS A 154      -9.613 -10.177   7.872  1.00 54.94           C  "
    assert exp.coordinates([atom], "B") == {}
    assert exp.coordinates([atom], "A") == {"154": ("K", -9.613, -10.177, 7.872)}
    assert exp.coordinates([atom.replace("  1.00", "  0.00")], "A") == {}
    with pytest.raises(ValueError):
        exp.coordinates([atom, atom], "A")


def test_bad_digest_is_rejected(tmp_path):
    p = tmp_path / "bad.txt"
    p.write_text("replacement")
    with pytest.raises(ValueError, match="hash"):
        exp.verified(p, "0" * 64)


@pytest.mark.skipif(not os.getenv("KINASESCOUT_AKT_SNAPSHOT"), reason="Local public data required")
def test_pilot_preserves_denominators_raw_coordinates_and_no_predictions(tmp_path):
    exp.build(Path(os.environ["KINASESCOUT_AKT_SNAPSHOT"]), tmp_path)
    with (tmp_path / "assay_map.csv").open() as handle:
        assays = list(csv.DictReader(handle))
    assert len(assays) == 192
    assert len({a["assay_id"] for a in assays}) == 192
    assert {a["eligible"] for a in assays} == {"False"}
    assert assays[3]["availability"] == "no_structure_returned"
    manifest = [
        json.loads(line)
        for line in (tmp_path / "structure_manifest.jsonl").read_text().splitlines()
    ]
    assert {m["pdb_id"] for m in manifest} == {"3QKL", "4EKL", "2JDO", "2X39"}
    residues = pq.read_table(tmp_path / "residue_map.parquet").to_pylist()
    contacts = pq.read_table(tmp_path / "ligand_contacts.parquet").to_pylist()
    assert len(residues) == len(contacts) == 340
    first = [i for i, r in enumerate(residues) if r["structure_id"] == 2544 and r["position"] == 1]
    assert len(first) == 1
    i = first[0]
    assert residues[i]["x"] == -9.613
    assert contacts[i]["contact"] is False
    assert contacts[i + 2]["contact"] is True
    with (tmp_path / "compound_map.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 3
    assert rows[0]["inchikey"] == "KNDPXYAMINMLED-UHFFFAOYSA-N"
    assert rows[0]["status"] == "full_key_match"


def test_missing_heavy_atoms_do_not_create_zero_distance():
    residue = "ATOM     92  CA  LYS A 154       1.000   1.000   1.000  1.00 54.94           C  "
    ligand = "HETATM 2686  C1  SMR A   1       4.000   5.000   1.000  1.00 31.64           C  "
    hydrogen = ligand.replace("  C1 ", "  H1 ").replace("4.000", "1.000").replace(" C  ", " H  ")
    assert exp.distances([residue, ligand, hydrogen], "A", "SMR") == {"154": 5.0}
    assert exp.distances([residue], "A", "SMR") == {}


@pytest.mark.skipif(not os.getenv("KINASESCOUT_AKT_SNAPSHOT"), reason="Local public data required")
def test_geometry_audit_respects_contact_orientation_and_review_flags(tmp_path):
    snapshot = Path(os.environ["KINASESCOUT_AKT_SNAPSHOT"])
    exp.build(snapshot, tmp_path)
    report = exp.audit_geometry(snapshot, tmp_path)
    assert report["nonzero_positions"] == 81
    assert 0 < report["max_positive_distance"] < 7
    assert report["review_structures"] == 4
    with (tmp_path / "geometry_qc.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 340
    assert {r["reviewer"] for r in rows} == {"pending"}
