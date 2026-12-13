"""Prospectively exclude variant and non-single protein records; preserve original split."""

import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from fetch import base, get
from prepare import PREP

from kinasescout.research.gnn import split
from kinasescout.research.inputs import read_table, require, save, table

rows = read_table(PREP / "filtered.tsv")
parents = sorted({r["parent"] for r in rows})
tasks = sorted({r["accession"] for r in rows})
idx = {p: i for i, p in enumerate(parents)}
y = np.full((len(idx), len(tasks)), np.nan)
keys = [""] * len(idx)
for r in rows:
    i = idx[r["parent"]]
    keys[i] = r["scaffold"] or r["inchikey"][:14]
    y[i, tasks.index(r["accession"])] = float(r["pchembl_value_Median"])
tr, va, cols = split(keys, y)
candidate = [tasks[j] for j in sorted(cols, key=lambda j: np.isfinite(y[:, j]).sum())[:18]]
ids = sorted({r["AID"] for r in rows if r["accession"] in candidate})
check = {}
for i in range(0, len(ids), 50):
    query = ",".join(ids[i : i + 50])
    url = (
        "https://www.ebi.ac.uk/chembl/api/data/assay.json?assay_chembl_id__in="
        + query
        + "&limit=50"
    )
    file = "audit-" + hashlib.sha256(query.encode()).hexdigest() + ".json"
    get(file, url)
    for a in json.loads((base / file).read_bytes())["assays"]:
        text = a["description"]
        if a["variant_sequence"] is not None:
            reason = "variant"
        elif re.search(r"mutant|mutation|[A-Z]\d{2,4}[A-Z]\b|variant|fusion|chimera", text, re.I):
            reason = "description"
        elif (
            a["assay_tax_id"] != 9606
            or a["confidence_score"] != 9
            or a["bao_label"] != "single protein format"
        ):
            reason = "format"
        else:
            reason = "eligible"
        check[a["assay_chembl_id"]] = dict(reason=reason, description=text, source=url)
require(set(check) == set(ids), "Incomplete assay coverage")
out = Path("tmp/neural-clean")
out.mkdir(exist_ok=True)
table(out / "review.tsv", [dict(aid=k, **v) for k, v in check.items()])
for r in rows:
    if r["accession"] not in candidate or check[r["AID"]]["reason"] != "eligible":
        y[idx[r["parent"]], tasks.index(r["accession"])] = np.nan
tr, va, cols = split(keys, y)
cols = sorted(cols, key=lambda j: np.isfinite(y[:, j]).sum())[:10]
y = y[:, cols]
keep = np.isfinite(y).any(1)
tr = np.isin(np.arange(len(y)), tr)[keep]
selected = np.array(tasks)[cols]
np.savez(
    out / "train.npz",
    parents=np.array(parents)[keep],
    queries=np.load(PREP / "train.npz")["queries"],
    y=y[keep],
    tr=tr,
    tasks=selected,
)
retained = [
    r for r in rows if r["accession"] in selected and check[r["AID"]]["reason"] == "eligible"
]
table(out / "retained.tsv", retained)
info = dict(
    audited=len(ids),
    exclusions=Counter(v["reason"] for v in check.values()),
    assays=len({r["AID"] for r in retained}),
    targets=selected.tolist(),
    n=len(retained),
    parents=int(sum(keep)),
    train=int(tr.sum()),
    validation=int((~tr).sum()),
    observed_train=np.isfinite(y[keep][tr]).sum(0).tolist(),
    observed_val=np.isfinite(y[keep][~tr]).sum(0).tolist(),
)
save(out / "clean.json", info)
print(info)
