"""Post-fit audit of the exact ChEMBL assay IDs used by the CPU pilot."""

import json
import re

import numpy as np
from fetch import base, get
from prepare import PREP

from kinasescout.research.inputs import read_table, table

tasks = set(np.load(PREP / "train.npz")["tasks"])
rows = [r for r in read_table(PREP / "filtered.tsv") if r["accession"] in tasks]
ids = sorted({r["AID"] for r in rows})
report = []
for i in range(0, len(ids), 40):
    url = (
        "https://www.ebi.ac.uk/chembl/api/data/assay.json?assay_chembl_id__in="
        + ",".join(ids[i : i + 40])
        + "&limit=50"
    )
    file = f"assays{i}.json"
    get(file, url)
    for a in json.loads((base / file).read_bytes())["assays"]:
        report.append(
            dict(
                aid=a["assay_chembl_id"],
                taxon=a["assay_tax_id"],
                confidence=a["confidence_score"],
                variant=a["variant_sequence"] is not None,
                explicit_wt=bool(re.search(r"\bwild[- ]?type\b|\bWT\b", a["description"], re.I)),
                description=a["description"],
                source=url,
            )
        )
table(PREP / "assays.tsv", report)
print(
    len(ids),
    len(report),
    sum(a["taxon"] == 9606 and a["confidence"] == 9 for a in report),
    sum(a["variant"] for a in report),
    sum(a["explicit_wt"] for a in report),
)
