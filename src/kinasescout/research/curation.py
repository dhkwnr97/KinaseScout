"""Optional, explicitly reviewed external inputs only. The study never resolves drug names online."""

import csv
import gzip
import hashlib
from collections import Counter, defaultdict

import numpy as np

from ..chemistry import SPECTATORS
from .external import quantitative
from .gnn import split
from .inputs import read_table, require, save, sha, table


class Chemistry:
    def __init__(self, blocked):
        from rdkit import Chem
        from rdkit.Chem import rdFingerprintGenerator

        self.salts = {Chem.CanonSmiles(s) for s in SPECTATORS}
        self.gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=2, fpSize=2048, includeChirality=True
        )
        profiles = [self.profile(s) for s in blocked]
        self.connectivity = {key[:14] for _, key, _, _ in profiles}
        self.scaffolds = {sc for _, _, sc, _ in profiles if sc}
        self.bits = [fp for _, _, _, fp in profiles]

    def profile(self, s):
        from rdkit import Chem
        from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

        mol = Chem.MolFromSmiles(s)
        require(mol is not None, "invalid molecule")
        parts = [
            m for m in Chem.GetMolFrags(mol, asMols=True) if Chem.MolToSmiles(m) not in self.salts
        ]
        require(
            len(parts) == 1 and any(a.GetAtomicNum() == 6 for a in parts[0].GetAtoms()),
            "ambiguous parent",
        )
        parent = parts[0]
        key = Chem.MolToInchiKey(parent)
        require(len(key) == 27, "invalid InChIKey")
        return (
            Chem.MolToSmiles(parent),
            key,
            MurckoScaffoldSmiles(mol=parent),
            self.gen.GetFingerprint(parent),
        )

    def reject(self, s):
        from rdkit import DataStructs

        parent, key, sc, fp = self.profile(s)
        sim = max(DataStructs.BulkTanimotoSimilarity(fp, self.bits))
        reason = None
        if key[:14] in self.connectivity:
            reason = "connectivity"
        elif sc and sc in self.scaffolds:
            reason = "scaffold"
        elif sim >= 0.60 - 1e-11:
            reason = "neighbor"
        return reason, (parent, key, sc, sim)


def curate(root, panel, external, folder, out):
    """Use the intersection of reviewed human WT assay provenance and exact single records."""
    crosswalk = read_table(folder / "kirhub.tsv")
    kir = external["kirhub"]
    require(
        len(crosswalk) == kir["drugs"] == 92
        and sorted(hashlib.sha256(r["drug"].encode()).hexdigest() for r in crosswalk)
        == kir["name_hashes"]
        and all(
            r["status"] == "verified" and r["source_url"].startswith("https://") for r in crosswalk
        ),
        "Unverified S1 crosswalk",
    )
    chem = Chemistry([*panel.structures.values(), *(r["smiles"] for r in crosswalk)])
    allow = {}
    for r in read_table(folder / "assays.tsv"):
        fields = ("source", "doc_id", "AID", "accession")
        k = tuple(r[f] for f in fields)
        require(k not in allow and all(k), "Duplicate or missing source identity")
        allow[k] = (
            r["taxon"] == "9606"
            and r["construct"] == "WT"
            and r["status"] == "verified"
            and r["use"] == "local_research"
            and r["independent_of"] == "PKIS1+KiRHub"
            and r["evidence_url"].startswith("https://")
            and bool(r["license"])
            and r["doc_id"] not in {"PMID:26501955", "PMID:42010121"}
        )
    data = external["kinase200.csv.gz"]
    path = root / data["path"]
    require(sha(path) == data["sha256"], "Training source changed")
    counts = Counter()
    groups = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf8") as f:
        for r in csv.DictReader(f):
            k = tuple(r[field] for field in ("source", "doc_id", "AID", "accession"))
            if (
                not quantitative(r)
                or not allow.get(k)
                or any(";" in v for v in k)
                or r["all_doc_ids"] != r["doc_id"]
                or float(r["pchembl_value_N"] or 0) != 1
            ):
                counts["source_or_endpoint"] += 1
                continue
            try:
                reason, (parent, key, sc, sim) = chem.reject(r["SMILES"])
            except ValueError:
                counts["unresolved_parent"] += 1
                continue
            if reason:
                counts[reason] += 1
                continue
            endpoint = next(c for c in ("IC50", "KD", "Ki") if r["type_" + c] == "1")
            task = (k[0], endpoint, k[3])
            groups[parent, task].append(
                dict(
                    parent=parent,
                    full_key=key,
                    connectivity=key[:14],
                    scaffold=sc,
                    nearest=sim,
                    endpoint=endpoint,
                    **{
                        a: r[a]
                        for a in (
                            "SMILES",
                            "Activity_ID",
                            "AID",
                            "accession",
                            "doc_id",
                            "source",
                            "pchembl_value_Median",
                        )
                    },
                )
            )
    unique = {k: v[0] for k, v in groups.items() if len(v) == 1}
    counts["duplicate_or_ambiguous"] = sum(len(v) for v in groups.values() if len(v) > 1)
    save(out / "gnn_exclusions.json", dict(counts))
    require(unique, "No eligible external observations")
    table(out / "gnn_retained.tsv", list(unique.values()))
    parents = sorted({p for p, _ in unique})
    tasks = sorted({t for _, t in unique})
    row = {p: i for i, p in enumerate(parents)}
    col = {t: j for j, t in enumerate(tasks)}
    labels = np.full((len(row), len(col)), np.nan)
    keys = [""] * len(row)
    for (p, t), r in unique.items():
        labels[row[p], col[t]] = float(r["pchembl_value_Median"])
        keys[row[p]] = r["scaffold"] or r["connectivity"]
    tr, va, cols = split(keys, labels)
    save(
        out / "gnn_split.json",
        dict(train=tr.tolist(), validation=va.tolist(), tasks=[tasks[j] for j in cols]),
    )
    return (
        parents,
        labels[:, cols],
        tr,
        va,
        [chem.profile(panel.structures[c])[0] for c in panel.compounds],
    )
