"""Candidate overlap only. No KiRHub outcome rows are read."""

import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl

from kinasescout import reference

ROOT = Path("data/raw")
REPLACEMENTS = str.maketrans(
    {"α": "alpha", "β": "beta", "δ": "delta", "γ": "gamma", "η": "eta", "ι": "iota", "θ": "theta"}
)


def name(s, greek=False):
    v = str(s or "").lower()
    return re.sub("[^a-z0-9]", "", v.translate(REPLACEMENTS) if greek else v)


def examine(labels, hugo, meta, header, strip, greek):
    def symbol(v):
        return (v or "").strip().upper() if strip else v

    key = defaultdict(list)
    for r in hugo:
        key[name(r[0], greek)].append(symbol(r[1]))
    matches = [key[name(a, greek)][0] for a in labels if len(key[name(a, greek)]) == 1]
    counts = Counter(matches)
    rbc = defaultdict(list)
    for r in meta:
        if r[2]:
            rbc[symbol(r[2])].append(name(r[1]))
    by_name = Counter(name(a) for a in header)
    by_reagent = Counter(name(r[1]) for r in meta)
    overlap = [k for k in matches if k in rbc]
    unique = [k for k in overlap if len(rbc[k]) == counts[k] == 1]
    candidates = [k for k in unique if by_name[rbc[k][0]] == by_reagent[rbc[k][0]] == 1]
    return dict(
        normalize_symbols=strip,
        translate_greek=greek,
        unique_names=len(matches),
        symbol_overlap=len(overlap),
        one_to_one=len(unique),
        s4_candidates=len(candidates),
    )


if __name__ == "__main__":
    p = reference.load(ROOT / "informers-1.0.2/data")
    workbook = next((ROOT / "KiRHub").glob("41587*.xlsx"))
    sha = reference.digest(workbook.read_bytes())
    assert sha == "d9eef358396b193834b0c4d48ccd8cadb43697a6458cdcb50415af5a7e4e0b03"
    b = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    meta = list(b["Table S2"].iter_rows(min_row=26, max_row=416, values_only=True))
    primary = list(b["Table S1"].iter_rows(min_row=13, max_row=104, max_col=2, values_only=True))
    header = next(b["Table S4"].iter_rows(min_row=9, max_row=9, values_only=True))[1:]
    b.close()
    original = next((ROOT / "PKIS").glob("3. PKIS*.xlsx"))
    assert (
        reference.digest(original.read_bytes())
        == "b3da1e71367f36f1baa9f78bc7a3d88b7a1e3df65bc707877c0e02ca84c007c3"
    )
    b = openpyxl.load_workbook(original, read_only=True, data_only=True)
    hugo = list(b["HUGO names"].iter_rows(min_row=2, max_col=2, values_only=True))
    b.close()
    report = dict(
        sha=sha,
        primary=len(primary),
        comma=sum("," in r[1] for r in primary),
        s2_rows=len(meta),
        s2_symbol=sum(bool(r[2]) for r in meta),
        s4_headers=len(header),
        s4_outcomes_read=False,
        stages=[
            examine(p.assays, hugo, meta, header, a, c)
            for a, c in [(False, False), (True, False), (True, True)]
        ],
    )
    out = Path("docs/v0.2/experiments/run")
    out.mkdir(parents=True, exist_ok=True)
    (out / "metadata.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(report)
