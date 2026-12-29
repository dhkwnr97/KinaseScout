"""Experimental Mode A scoring for isolated, complete assay panels."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from .chemistry import audit_structure
from .preview import review_evidence

FILES = ("compounds.csv", "assays.csv", "observations.csv")
READOUTS = {
    ("binding", "displacement"): ("identity", True),
    ("binding", "percent_control"): ("100-minus", False),
    ("enzyme", "inhibition"): ("identity", True),
    ("enzyme", "residual_activity"): ("100-minus", False),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def valid(text):
    return isinstance(text, str) and bool(text.strip()) and text == text.strip()


class Panel:
    """Preserve raw values and apply the declared cutoff in response percent."""

    def __init__(self, meta, structures, assays, raw):
        self.meta = m = dict(meta)
        if not all(
            valid(m.get(k)) for k in ("panel_id", "version", "source", "rights", "protocol_id")
        ):
            raise ValueError("Missing provenance.")
        if (
            m.get("unit") != "percent"
            or m.get("comparator") not in (">", ">=")
            or type(m.get("higher_is_stronger")) is not bool
            or READOUTS.get((m.get("endpoint"), m.get("readout")))
            != (m.get("normalization"), m.get("higher_is_stronger"))
        ):
            raise ValueError("Incompatible measurement protocol.")
        if (
            not all(
                type(m.get(k)) in (int, float) and np.isfinite(m[k])
                for k in ("cutoff", "concentration_uM")
            )
            or not 0 <= m["cutoff"] <= 100
            or m["concentration_uM"] <= 0
        ):
            raise ValueError("Invalid threshold or concentration.")
        self.structures = dict(structures)
        self.assays = list(assays)
        if (
            not structures
            or not assays
            or len(set(assays)) != len(assays)
            or not all(map(valid, [*structures, *assays]))
        ):
            raise ValueError("Invalid or duplicate identifiers.")
        self.keys = {k: audit_structure(s) for k, s in structures.items()}
        if len({v["connectivity"] for v in self.keys.values()}) != len(structures):
            raise ValueError("Repeated connectivity requires review.")
        self.raw = x = np.array(raw, dtype=float, copy=True)
        if (
            x.shape != (len(structures), len(assays))
            or not np.isfinite(x).all()
            or (x < 0).any()
            or (x > 100).any()
        ):
            raise ValueError("Expected a complete percent matrix in [0,100].")
        y = x if m["higher_is_stronger"] else 100 - x
        self.activity = y / 100
        self.hits = (y > m["cutoff"]) if m["comparator"] == ">" else (y >= m["cutoff"])

    def score(self, smiles, budget=5):
        from rdkit import Chem, DataStructs, rdBase
        from rdkit.Chem import rdFingerprintGenerator

        if type(budget) is not int or not 1 <= budget <= len(self.assays):
            raise ValueError("Invalid assay budget.")
        q = audit_structure(smiles)
        excluded = [k for k, v in self.keys.items() if v["connectivity"] == q["connectivity"]]
        ids = list(self.keys)
        ix = [ids.index(k) for k in sorted(ids) if k not in excluded]
        gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=2, fpSize=2048, includeChirality=True
        )

        def fp(row):
            return gen.GetFingerprint(Chem.MolFromSmiles(row["parent"]))

        sim = np.array(
            DataStructs.BulkTanimotoSimilarity(fp(q), [fp(self.keys[ids[i]]) for i in ix])
        )
        near = np.argsort(-sim, kind="stable")[:5]
        near = near[sim[near] > 0]
        if not len(near):
            raise ValueError("No positive similarity support after exclusion.")
        chemical = np.average(self.activity[np.array(ix)[near]] ** 2, axis=0, weights=sim[near])
        prior = self.hits[ix].mean(0)
        score = (chemical + prior) / 2
        order = np.lexsort((self.assays, -score))[:budget]
        return dict(
            protocol=self.meta,
            construct_evidence=review_evidence(
                self.meta, getattr(self, "manifest_sha256", None), [self.assays[j] for j in order]
            ),
            query=q["parent_key"],
            excluded=excluded,
            training=len(ix),
            fingerprint=f"chiral Morgan r2 2048 RDKit {rdBase.rdkitVersion}",
            neighbors=[dict(compound=ids[ix[j]], similarity=float(sim[j])) for j in near],
            policy="exploratory square_blend D0",
            probability="HOLD",
            ranking=[
                dict(
                    assay=self.assays[j],
                    score=float(score[j]),
                    chemical=float(chemical[j]),
                    prevalence=float(prior[j]),
                )
                for j in order
            ],
        )

    def export(self, folder):
        folder.mkdir(parents=True, exist_ok=False)
        m = self.meta
        with (folder / FILES[0]).open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound_id", "smiles"])
            w.writerows(self.structures.items())
        with (folder / FILES[1]).open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["assay_id", "protocol_id"])
            w.writerows((a, m["protocol_id"]) for a in self.assays)
        with (folder / FILES[2]).open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound_id", "assay_id", "value", "status", "concentration_uM"])
            for k, row in zip(self.structures, self.raw, strict=True):
                w.writerows(
                    (k, a, v, "measured", m["concentration_uM"])
                    for a, v in zip(self.assays, row, strict=True)
                )
        hashes = {n: digest((folder / n).read_bytes()) for n in FILES}
        (folder / "manifest.json").write_text(
            json.dumps(dict(m, SHA256=hashes), indent=2), encoding="utf8"
        )


def unique_fields(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate manifest key.")
    return dict(pairs)


def load(folder):
    """Read a minimal v0.6 preview bundle. Reject mixed or incomplete measurements."""
    manifest = (folder / "manifest.json").read_bytes()
    m = json.loads(manifest, object_pairs_hook=unique_fields)
    if not isinstance(m, dict) or not isinstance(m.get("SHA256"), dict):
        raise ValueError("Missing manifest checksums.")
    hashes = m.pop("SHA256", {})
    sources = m.get("source_sha256")
    if (
        isinstance(sources, dict)
        and "protocol.md" in sources
        and digest((folder / "protocol.md").read_bytes()) != sources["protocol.md"]
    ):
        raise ValueError("Protocol digest mismatch.")

    def rows(name, header):
        data = (folder / name).read_bytes()
        if digest(data) != hashes.get(name):
            raise ValueError(f"Unexpected digest for {name}")
        reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
        if next(reader, None) != header.split():
            raise ValueError(f"Unexpected columns in {name}")
        yield from reader

    compounds = {}
    for k, s in rows(FILES[0], "compound_id smiles"):
        if k in compounds:
            raise ValueError("Duplicate compound ID.")
        compounds[k] = s
    assays = {}
    for a, p in rows(FILES[1], "assay_id protocol_id"):
        if a in assays or p != m.get("protocol_id"):
            raise ValueError("Duplicate assay or mixed protocol.")
        assays[a] = len(assays)
    idx = {k: i for i, k in enumerate(compounds)}
    if len(idx) * len(assays) > 10_000_000:
        raise ValueError("Split large panels before local import.")
    x = np.full((len(idx), len(assays)), np.nan)
    for k, a, v, status, dose in rows(
        FILES[2], "compound_id assay_id value status concentration_uM"
    ):
        if (
            k not in idx
            or a not in assays
            or status != "measured"
            or float(dose) != m.get("concentration_uM")
        ):
            raise ValueError("Unknown ID, missing result or mixed dose.")
        i, j = idx[k], assays[a]
        if not np.isnan(x[i, j]) or not np.isfinite(float(v)):
            raise ValueError("Duplicate or invalid measurement.")
        x[i, j] = float(v)
    panel = Panel(m, compounds, list(assays), x)
    panel.manifest_sha256 = digest(manifest)
    return panel


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("smiles")
    cli.add_argument("--budget", type=int, default=5)
    args = cli.parse_args()
    result = load(args.folder).score(args.smiles, args.budget)
    result["manifest_sha256"] = digest((args.folder / "manifest.json").read_bytes())
    print(json.dumps(result, indent=2))
