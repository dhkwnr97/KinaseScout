"""Regression checks for exploratory-only evidence and features."""

import csv
import json
import re
from collections import Counter
from pathlib import Path

import pytest
from pocket_screen import shuffle, terms


def test_local_domain_and_structure_snapshot():
    root = Path("runs/v0.5/02")
    source = root / "construct44"
    directory = root / "klifs-screen"
    if not directory.exists():
        pytest.skip("No local public structure snapshot")
    with (source / "audit.csv").open(encoding="utf8") as f:
        audit = {r["assay_id"]: r for r in csv.DictReader(f)}
    with Path(__file__).with_name("construct_grades.csv").open() as f:
        grades = {r["assay"]: r for r in csv.DictReader(f)}
    assert audit.keys() == grades.keys()
    with (root / "akt-pilot/assay_map.csv").open() as f:
        atlas = {r["assay_id"]: r for r in csv.DictReader(f)}
    data = [t for path in directory.glob("[0-9]*.json") for t in json.loads(path.read_bytes())]
    assert len(data) == len({t["structure_ID"] for t in data}) == 8573
    for name, r in audit.items():
        seq = atlas[name]["pocket"]
        assert r["uniprot"] == atlas[name]["uniprot"] == grades[name]["uniprot"]
        matches = [
            t
            for t in data
            if str(t["kinase_ID"]) == r["klifs_id"]
            and t["pocket"] == seq
            and re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{85}", seq)
        ]
        assert len(matches) == int(grades[name]["matches"])
        if matches:
            start, end = map(int, r["annotated_domains"].split("-"))
            protein = json.loads((source / (r["uniprot"] + ".json")).read_bytes())
            assert protein["primaryAccession"] == r["uniprot"]
            assert re.search(".*?".join(seq), protein["sequence"]["value"][start - 1 : end])
            assert any(
                str(t["structure_ID"]) == grades[name]["klifs_structure"]
                and t["pdb"] == grades[name]["pdb"]
                and t["chain"] == grades[name]["chain"]
                for t in matches
            )


def test_grade_snapshot():
    with Path(__file__).with_name("construct_grades.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len({r["assay"] for r in rows}) == 44
    assert Counter(r["grade"] for r in rows) == {"B": 1, "C": 17, "D": 26}
    assert all(r["eligible"] == "False" for r in rows)
    assert [r["assay"] for r in rows if r["grade"] == "B"] == ["AKT2"]
    assert all((r["grade"] == "D") == (int(r["matches"]) == 0) for r in rows)


def test_identity_and_unavailable():
    records = [dict(sequence=s) for s in ["A" * 85, "A" * 84 + "K", "C" * 85, "", "", ""]]
    assert (
        terms(records, 0, [1, 2, 3, 4, 5]) == terms(records, 0, [5, 4, 3, 2, 1]) == (0.4, 84 / 85)
    )
    assert terms(records, 5, [0, 1, 2, 3, 4]) == (0, 0)
    assert terms(records, 0, [3, 4, 5]) == (0, 0)


def test_shuffle_preserves_family_and_missingness():
    records = [dict(sequence=str(i) if i else "", family=i // 6) for i in range(18)]
    out = shuffle(records)
    assert out == shuffle(records) and out != records
    assert [bool(r["sequence"]) for r in out] == [bool(r["sequence"]) for r in records]
    assert sorted((r["family"], r["sequence"]) for r in out) == sorted(
        (r["family"], r["sequence"]) for r in records
    )
