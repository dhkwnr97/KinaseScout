"""Experimental pocket features and a strictly non-predictive structural QC report."""

import csv
import json
import sys
from collections import defaultdict
from datetime import date
from itertools import combinations
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial.distance import pdist

from kinasescout.research.inputs import require, sha


def matches(a, b):
    return np.array(
        [
            float(x == y) if x and y and x not in "-X?" and y not in "-X?" else np.nan
            for x, y in zip(a, b, strict=True)
        ]
    )


def sequence(a, b):
    mask = matches(a, b)
    return float(np.nanmean(mask)) if np.isfinite(mask).any() else None


def distance(x, y, minimum=70):
    x, y = np.asarray(x, float), np.asarray(y, float)
    require(x.shape == y.shape == (85, 3) and 2 <= minimum <= 85, "Invalid pocket alignment")
    common = np.isfinite(x).all(1) & np.isfinite(y).all(1)
    if common.sum() < minimum:
        return None
    return float(np.sqrt(np.mean((pdist(x[common]) - pdist(y[common])) ** 2)))


def geometry(x, y, scale, minimum=70):
    d = distance(x, y, minimum)
    if d is None or scale is None or not np.isfinite(scale) or scale <= 0:
        return None
    return float(np.exp(-0.5 * (d / scale) ** 2))


def parent_block(key):
    """Conservatively group by connectivity without asserting stereochemical identity."""
    block = key.strip().upper().split("-", 1)[0]
    require(bool(block), "Missing parent connectivity")
    return block


def allowed(records, held_series, held_parents, cutoff):
    """Build one anchor's training-only ATP neighborhood. Reject unknown provenance."""
    blocked = {parent_block(key) for key in held_parents}
    series = {str(k) for k in held_series}
    pool = [
        r
        for r in records
        if r.get("eligible") is True
        and r.get("site") == "ATP"
        and r.get("series") not in (None, "")
        and str(r["series"]) not in series
        and r.get("parent_key")
        and parent_block(r["parent_key"]) not in blocked
        and r.get("experiment_id")
        and r.get("release_date")
        and date.fromisoformat(r["release_date"]) <= cutoff
    ]
    require(len({r["assay_id"] for r in pool}) <= 1, "Multiple anchor assays")
    require(all(0 <= r["similarity"] <= 1 for r in pool), "Invalid ligand similarity")
    result = []
    seen, parents = set(), set()
    for row in sorted(pool, key=lambda r: (-r["similarity"], r["structure_id"])):
        experiment = row["experiment_id"].upper()
        parent = parent_block(row["parent_key"])
        if experiment in seen or parent in parents:
            continue
        result.append(row)
        seen.add(experiment)
        parents.add(parent)
        if len(result) == 5:
            break
    return result


def weights(records):
    if not records:
        return np.full(85, np.nan), dict(ligands=0, effective_n=0, max_similarity=None)
    c = np.array([r["contacts"] for r in records], float)
    sim = np.array([r["similarity"] for r in records], float)
    require(c.ndim == 2 and (np.isnan(c) | (c == 0) | (c == 1)).all(), "Invalid contacts")
    require(((0 <= sim) & (sim <= 1)).all(), "Invalid ligand similarity")
    v = sim**2
    den = v @ np.isfinite(c)
    w = np.divide(v @ np.nan_to_num(c), den, out=np.full_like(den, np.nan), where=den > 0)
    used = v * np.isfinite(c).any(axis=1)
    return w, dict(
        ligands=int((used > 0).sum()),
        max_similarity=float(np.sqrt(used.max())),
        effective_n=float(used.sum() ** 2 / (used @ used)) if used.any() else 0.0,
    )


def contact(a, b, w, *, positive=True):
    if not positive:
        return dict(score=None, reason="no_positive_anchor")
    match = matches(a, b)
    w = np.asarray(w, float)
    require(
        w.shape == match.shape and (np.isnan(w) | ((w >= 0) & (w <= 1))).all(), "Invalid weights"
    )
    keep = np.isfinite(match) & np.isfinite(w)
    total = float(np.nansum(w))
    if not total:
        return dict(score=None, reason="zero_weight")
    ratio = float(w[keep].sum() / total)
    if ratio < 0.8:
        return dict(score=None, reason="low_coverage", coverage=ratio)
    return dict(
        score=float(np.average(match[keep], weights=w[keep])),
        coverage=ratio,
        matched_k1=float(match[keep].mean()),
        reason=None,
    )


def read_pockets(root):
    records = [
        json.loads(line) for line in (root / "structure_manifest.jsonl").read_text().splitlines()
    ]
    data = {}
    for key in ("residue_map", "ligand_contacts"):
        rows = defaultdict(dict)
        for row in pq.read_table(root / f"{key}.parquet").to_pylist():
            positions = rows[row["structure_id"]]
            require(row["position"] not in positions, "Duplicate position")
            positions[row["position"]] = row
        data[key] = rows
    for rec in records:
        sid = rec["structure_id"]
        residues, contacts = (table[sid] for table in data.values())
        require(set(residues) == set(contacts) == set(range(1, 86)), "Position mismatch")
        order = range(1, 86)
        rec["coords"] = np.array(
            [[residues[i][k] if residues[i]["observed"] else None for k in "xyz"] for i in order],
            float,
        )
        rec["seq"] = [residues[i]["residue"] if residues[i]["observed"] else None for i in order]
        require(
            all(
                contacts[i]["site"] == rec["site"] and contacts[i]["ligand_id"] == rec["ligand_id"]
                for i in order
            ),
            "Incompatible contact map",
        )
        rec["contacts"] = [
            contacts[i]["contact"] if contacts[i]["observed"] else None for i in order
        ]
    return records


def pair_report(records, minimum):
    """Use one deterministic chain per experiment and match states before estimating scale."""
    unique = {}
    for r in sorted(records, key=lambda r: r["structure_id"]):
        unique.setdefault(r["experiment_id"].upper(), r)
    pairs = []
    for a, b in combinations(unique.values(), 2):
        state = (a["dfg"], a["alpha_c"])
        if not all(state) or state != (b["dfg"], b["alpha_c"]):
            continue
        d = distance(a["coords"], b["coords"], minimum)
        if d is not None:
            pairs.append((a, b, d))
    pos = [d for _, _, d in pairs if d > 0]
    scale = float(np.median(pos)) if pos else None
    by_state = defaultdict(list)
    for a, b, _ in pairs:
        key = (tuple(sorted((a["assay_id"], b["assay_id"]))), a["dfg"], a["alpha_c"])
        by_state[key].append(
            (sequence(a["seq"], b["seq"]), geometry(a["coords"], b["coords"], scale, minimum))
        )
    return [
        dict(
            minimum=minimum,
            targets="/".join(targets),
            dfg=d,
            alpha_c=c,
            pairs=len(v),
            length_scale=scale,
            K1=float(np.median([s for s, _ in v])),
            K2=float(np.median([s for _, s in v])) if scale else None,
        )
        for (targets, d, c), v in by_state.items()
    ]


def qc(root):
    records = read_pockets(root)
    require(
        all(r["eligible"] is False for r in records), "Revisit protocol for reviewed structures"
    )
    rows = [row for count in (60, 70, 80) for row in pair_report(records, count)]
    with (root / "sensitivity.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    # Use actual KLIFS contacts as a within-structure calculation check only.
    probes = []
    for r in records:
        w, info = weights([dict(r, similarity=1.0)])
        probes.append(
            dict(
                structure_id=r["structure_id"],
                K1=sequence(r["seq"], r["seq"]),
                K2=geometry(r["coords"], r["coords"], 1.0),
                K3=contact(r["seq"], r["seq"], w),
                **info,
            )
        )
    names = [
        "assay_map.csv",
        "structure_manifest.jsonl",
        "residue_map.parquet",
        "ligand_contacts.parquet",
        "sensitivity.csv",
    ]
    with (root / "atlas_manifest.json").open("x") as f:
        json.dump(
            dict(
                status="QC_ONLY",
                prediction_eligible=0,
                self_checks=probes,
                hashes={k: sha(root / k) for k in names},
            ),
            f,
            indent=2,
            allow_nan=False,
        )


if __name__ == "__main__":
    qc(Path(sys.argv[1]))
