"""Rebuild trace tables locally from pinned files. No network or training."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import openpyxl
from rdkit import rdBase

from kinasescout import chemistry, reference
from kinasescout.research.inputs import FILES, REF, align, norm, require

# Explicit spelling expansions, scoped to the checksum-verified workbook.
ALIASES = {
    "CK1a": "CK1",
    "CK1.g1": "CK1-GAMMA1",
    "CK1.g2": "CK1-GAMMA2",
    "CK1.g3": "CK1-GAMMA3",
    "GSK3A": "GSK-3-ALPHA",
    "GSK3B": "GSK-3-BETA",
    "IKKA": "IKK-ALPHA",
    "IKKB": "IKK-BETA",
    "IKKE": "IKK-EPSILON",
    "LRRK2": "LRRK",
    "MRCKA": "MRCK-ALPHA",
    "MRCKB": "MRCK-BETA",
    "PDGFRA": "PDGFR-ALPHA",
    "PDGFRB": "PDGFR-BETA",
    "PHKG1": "PHK-GAMMA1",
    "PHKG2": "PHK-GAMMA2",
    "PI3K.alpha": "PI3-KINASE-ALPHA",
    "PI3K.delta": "PI3-KINASE-DELTA",
    "PIM1": "PIM-1-KINASE",
    "PKC.beta2": "PKCB",
}
PRODUCTS = {"CK1a": "AMP-CK1a", "LRRK2": "PV4873", "PKC.beta2": "P2251"}


def label_key(s):
    for greek, english in zip(
        "αβγδηθι", "alpha beta gamma delta eta theta iota".split(), strict=True
    ):
        s = s.replace(greek, english)
    key = norm(s)
    return {
        "mrckalpha": "mrcka",
        "mrckbeta": "mrckb",
        "pdgfralpha": "pdgfra",
        "pdgfrbeta": "pdgfrb",
    }.get(key, key)


def one(rows, key):
    values = list(rows)
    require(len(values) == 1, f"Ambiguous or missing join for {key}")
    return values[0]


def write_csv(path, rows):
    with path.open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def panel_rows(p, meta, w):
    heat = w["PKIS HeatMap 1uM"]
    std = w["HeatMap Stds"]
    cond = w["Assay and Panel information"]
    genes = w["HUGO names"]
    require("n=192" in std[2][0] and "n=192" in std[1][0], "control definition")
    with Path("docs/v0.5/construct_grades.csv").open() as f:
        reviewed = {r["assay"]: r for r in csv.DictReader(f)}
    rows = []
    for key in p.assays:
        j = one(
            (i for i, label in enumerate(heat[2]) if i >= 4 and label_key(label) == label_key(key)),
            key,
        )
        number = heat[0][j]
        z = one((i for i, k in enumerate(std[0]) if k == number), key)
        gene = one((g for g in genes[1:] if g[0].casefold() == heat[2][j].casefold()), key)
        matches = [
            (i, r)
            for i, r in enumerate(cond[1:], 2)
            if norm(str(r[0])) == norm(key) or r[0] == key + "-002"
        ]
        if key in ALIASES:
            require(not matches, key)
            matches = [(i, r) for i, r in enumerate(cond[1:], 2) if r[0] == ALIASES[key]]
        index, c = one(matches, key)
        if key in PRODUCTS:
            require(str(c[5]) == PRODUCTS[key], key)
        if key in reviewed:
            require(
                meta[key]["uniprot"] == reviewed[key]["uniprot"]
                and str(c[5]) == reviewed[key]["catalog"],
                key,
            )
        require(meta[key]["species"] == "Homo sapiens" and gene[1] != "mutant variant", key)
        require(all(isinstance(n, (int, float)) and n > 0 for n in c[1:4]), key)
        rows.append(
            dict(
                assay=key,
                gene=gene[1],
                uniprot=meta[key]["uniprot"],
                chembl=meta[key]["chembl"],
                nanosyn=number,
                heatmap_column=j + 1,
                condition_row=index,
                link="product_alias"
                if key in PRODUCTS
                else "expanded_alias"
                if key in ALIASES
                else "suffix"
                if c[0] == key + "-002"
                else "normalized",
                atp_uM=c[1],
                enzyme_nM=c[2],
                hours=c[3],
                control_sd_pct=std[2][z],
                supplier=c[4],
                product=c[5],
                reported_lot=c[6],
                control_mean_pct=std[1][z],
                condition_label=c[0],
            )
        )
    for column in ("nanosyn", "heatmap_column", "condition_row", "chembl"):
        require(len({r[column] for r in rows}) == 192, column)
    return rows


def structures(p, groups, out):
    source = {}
    names = {}
    with gzip.open(list(FILES)[1], "rt", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if "Nanosyn" in row["ASSAY"] and " 1 uM" in row["ASSAY"]:
                chembl = row["CHEMBL_ID"]
                require(source.setdefault(chembl, row["SMILES"]) == row["SMILES"], chembl)
                names.setdefault(chembl, set()).add(norm(row["COMPOUND_NAME"]))
    with rdBase.BlockLogs():
        source = {k: chemistry.audit_structure(s) for k, s in source.items()}
        rev = {r["full_key"]: k for k, r in source.items()}
        require(len(rev) == len(source) == 366, "source uniqueness")
        special = {"70682205": "CHEMBL1909346", "70696859": "CHEMBL1909348"}
        ledger = []
        for key in p.compounds:
            info = chemistry.audit_structure(p.structures[key])
            chembl = special.get(key, rev.get(info["full_key"]))
            other = source[chembl]
            require(other["parent_key"] == info["parent_key"], key)
            if other["parent"] != info["parent"]:
                require(
                    "[S+]" in info["parent"] and "[O-]" in info["parent"] and key not in special,
                    f"Unexpected representation change {key}",
                )
            match = other["full_key"] == info["full_key"]
            require(match == (key not in special), key)
            ledger.append(
                dict(
                    id=key,
                    chembl=chembl,
                    names=sorted(names[chembl]),
                    author=groups.get(key),
                    reference=info,
                    source=other,
                    status="parent_notation"
                    if other["parent"] != info["parent"]
                    else "full_key"
                    if match
                    else "salt_stereochemistry_unresolved",
                )
            )
    require(len({x["chembl"] for x in ledger}) == 366, "nonunique link")
    (out / "structures.json").write_text(json.dumps(ledger, indent=2), encoding="utf8")
    return ledger


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    p = reference.load(Path(REF))
    groups, meta, _ = align(Path("."), p)
    book = openpyxl.load_workbook(list(FILES)[2], read_only=True, data_only=True)
    try:
        w = {s.title: list(s.values) for s in book}
    finally:
        book.close()
    rows = panel_rows(p, meta, w)
    write_csv(out / "local_assays.csv", rows)
    private = {"supplier", "product", "reported_lot", "control_mean_pct", "condition_label"}
    write_csv(out / "assays.csv", [{k: v for k, v in r.items() if k not in private} for r in rows])
    print("Assays", len(rows), flush=True)
    ledger = structures(p, groups["groups"], out)
    summary = {
        "structures": len(ledger),
        "salts": sum(bool(x["reference"]["removed"]) for x in ledger),
        "unassigned": sum(bool(x["reference"]["unassigned_centers"]) for x in ledger),
        "eligible": len(groups["groups"]),
        "raw": {},
    }
    for dose in ("1", "0.1"):
        sheet = w[f"PKIS HeatMap {dose}uM"]
        require(
            sheet[:3] == w["PKIS HeatMap 1uM"][:3] and all(r[1] == float(dose) for r in sheet[3:]),
            "units",
        )
        data = np.array(
            [[r[item["heatmap_column"] - 1] for item in rows] for r in sheet[3:]], float
        )
        summary["raw"][dose] = dict(
            missing=int(np.isnan(data).sum()),
            negative=int((data < 0).sum()),
            over=int((data > 100).sum()),
        )
        if dose == "1":
            covered = []
            reconstructed = []
            expected = []
            for i, record in enumerate(ledger):
                links = [j for j, row in enumerate(sheet[3:]) if norm(row[0]) in record["names"]]
                covered.extend(links)
                if record["author"]:
                    reconstructed.append(data[links].mean(0))
                    expected.append(p.activity[i])
            require(sorted(covered) == list(range(369)), "source row coverage")
            x = np.clip(np.array(reconstructed) / 100, 0, 1)
            y = np.array(expected)
            require(np.allclose(x, y, rtol=0, atol=1e-10), "reconstructed inhibition")
            flips = int(((x >= 0.9) != (y >= 0.9)).sum())
            require(flips == 0, "cutoff disagreement")
            summary["cutoff_disagreements"] = flips
    (out / "audit.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    print(summary)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    main(ap.parse_args().out)
