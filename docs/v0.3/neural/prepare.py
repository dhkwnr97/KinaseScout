"""Exploratory only. No per-assay WT attestation. Never writes release inputs."""

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem

from kinasescout import reference
from kinasescout.research.curation import Chemistry
from kinasescout.research.external import quantitative
from kinasescout.research.gnn import split
from kinasescout.research.inputs import REF, require, save, sha, table, verify

D = Path("tmp/neural-data")
PREP = Path("tmp/neural-prep")


def prepare():
    audit = verify(Path("tmp/rc-audit"))["external"]
    panel = reference.load(Path(REF))
    drugs = []
    for f in sorted(D.glob("[A-Z]*.json")):
        data = json.loads(f.read_bytes())
        if "PropertyTable" not in data:
            continue
        records = data["PropertyTable"]["Properties"]
        require(len(records) == 1, "multiple CIDs")
        r = records[0]
        require(Chem.MolToInchiKey(Chem.MolFromSmiles(r["SMILES"])) == r["InChIKey"], f.name)
        drugs.append(dict(drug=f.stem, url=(D / (f.name + ".url.txt")).read_text(), **r))
    require(
        sorted(hashlib.sha256(r["drug"].encode()).hexdigest() for r in drugs)
        == audit["kirhub"]["name_hashes"],
        "Incomplete S1",
    )
    chem = Chemistry([*panel.structures.values(), *(r["SMILES"] for r in drugs)])
    human = {
        r["primaryAccession"]
        for p in D.glob("domains*.json")
        for r in json.loads(p.read_bytes())["results"]
        if r["organism"]["taxonId"] == 9606
    }
    PREP.mkdir(exist_ok=True)
    table(PREP / "crosswalk.tsv", drugs)
    source = audit["kinase200.csv.gz"]
    path = Path(source["path"])
    require(sha(path) == source["sha256"], "source drift")
    candidates = []
    with gzip.open(path, "rt") as f:
        for r in csv.DictReader(f):
            if (
                quantitative(r)
                and r["source"] == "ChEMBL31"
                and r["accession"] in human
                and r["type_IC50"] == "1"
                and r["all_doc_ids"] == r["doc_id"]
                and r["doc_id"].startswith("PMID:")
                and r["doc_id"][5:].isdigit()
                and r["doc_id"] not in {"PMID:26501955", "PMID:42010121"}
                and r["AID"].startswith("CHEMBL")
                and r["AID"][6:].isdigit()
                and float(r["pchembl_value_N"] or 0) == 1
            ):
                candidates.append(
                    {
                        k: r[k]
                        for k in ["SMILES", "doc_id", "AID", "accession", "pchembl_value_Median"]
                    }
                )
    counts = Counter(r["accession"] for r in candidates)
    print(len(drugs), len(candidates), counts.most_common(20), flush=True)
    exclude = Counter()
    pairs = defaultdict(list)
    for r in candidates:
        if counts[r["accession"]] < 200:
            continue
        try:
            reason, (parent, key, sc, sim) = chem.reject(r["SMILES"])
        except ValueError:
            reason = "parse"
        if reason:
            exclude[reason] += 1
            continue
        pairs[parent, r["accession"]].append(
            dict(**r, parent=parent, scaffold=sc, inchikey=key, sim=sim)
        )
    rows = [x[0] for x in pairs.values() if len(x) == 1]
    table(PREP / "filtered.tsv", rows)
    save(PREP / "reasons.json", dict(exclude))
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
    # CPU pilot, ten smallest tasks meeting the preregistered support floors.
    cols = sorted(cols, key=lambda j: np.isfinite(y[:, j]).sum())[:10]
    y = y[:, cols]
    keep = np.isfinite(y).any(1)
    tr = np.isin(np.arange(len(y)), tr)[keep]
    queries = [chem.profile(panel.structures[c])[0] for c in panel.compounds]
    np.savez(
        PREP / "train.npz",
        parents=np.array(parents)[keep],
        queries=queries,
        y=y[keep],
        tr=tr,
        tasks=np.array(tasks)[cols],
    )
    print(
        y[keep].shape, tr.sum(), np.isfinite(y[keep][tr]).sum(0), np.isfinite(y[keep][~tr]).sum(0)
    )


if __name__ == "__main__":
    prepare()
