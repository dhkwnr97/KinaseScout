"""Cross-check a sealed D1 pilot and prepare a default-deny independent validation record."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from study import metrics, write

from kinasescout import reference
from kinasescout.research.inputs import require, sha


def budget(hazards):
    remaining = 1.0
    cumulative = []
    cost = 0.0
    for h in hazards:
        require(0 <= h <= 1, "Invalid conditional probability")
        cost += remaining
        remaining *= 1 - h
        cumulative.append(1 - remaining)
    return cumulative, cost


def approvals():
    return dict(
        approved=[],
        default="HOLD",
        reason="No independent cohort or approved structures",
        dimensions="endpoint concentration population regime budget policy_id model_id atlas_id probability_bin structure_source".split(),
    )


def support(rows, assays):
    """An audited empty allowlist is the only supported pilot state."""
    require(
        all(r["eligible"] == "0" for r in assays.values()), "Recompute folds for reviewed targets"
    )
    counts = Counter()
    reasons = Counter()
    by_series = Counter()
    by_family = Counter()
    for row in rows:
        targets = [assays[key] for key in row["selected_assays"]]
        require(len(targets) == 5, "Unexpected budget")
        counts[sum(int(r["eligible"]) for r in targets)] += 1
        by_series[row["series_id"]] += 1
        by_family.update(r["family"] or "unknown" for r in targets)
        if row["positive"]:
            reasons["unverified"] += 1
        else:
            reasons["no_positive_anchor"] += 1
    return dict(
        distribution=[counts[k] for k in range(6)],
        k3=dict(reasons),
        lists_per_series=dict(by_series),
        picks_per_family=dict(by_family),
        approved_targets=0,
        common_supported_lists=0,
        status="NOT_ESTIMABLE",
    )


def check_controls(records, keys, seal):
    expected = {(k, m) for k in keys for m in seal["models"]}
    actual = {(r["compound_key"], r["model_id"]) for r in records}
    require(actual == expected and len(records) == len(expected), "Missing or duplicate controls")
    controls = {}
    for row in records:
        require(
            row["regime"] == seal["regime"] and row["policy_id"] == seal["policy"],
            "Policy or regime drift",
        )
        require(type(row["p"]) is float and 0 <= row["p"] <= 1, "Invalid probability")
        values = (row["disclosed"], row["positive"], row["selected_assays"])
        require(controls.setdefault(row["compound_key"], values) == values, "Unpaired comparison")


def main(run, atlas, ref, out):
    out.mkdir(parents=True)
    seal = json.loads((run / "seal.json").read_bytes())
    receipt = json.loads((run / "predictions.sha256.json").read_bytes())
    path = run / "oof_predictions.parquet"
    require(
        sha(path) == receipt["sha256"] and seal["split"] == sha(run / "split_audit.csv"),
        "Invalid run receipt",
    )
    records = pq.read_table(path).to_pylist()
    with (atlas / "coverage.csv").open() as stream:
        assays = {r["assay_id"]: r for r in csv.DictReader(stream)}
    with (run / "split_audit.csv").open() as stream:
        split = {r["compound_key"]: r for r in csv.DictReader(stream)}
    panel = reference.load(ref)
    require(list(assays) == panel.assays and seal["reference"] == panel.hashes, "Dictionary drift")
    groups = {}
    check_controls(records, split, seal)
    for row in records:
        key = row["compound_key"]
        sid, fold = row["series_id"], row["fold_id"]
        require(
            groups.setdefault(sid, fold) == fold == int(split[key]["fold_id"])
            and sid == int(split[key]["series_id"]),
            "Cross-fold leakage",
        )
        picks = row["selected_assays"]
        require(len(set(picks)) == 5 and row["disclosed"] not in picks, "Disclosure leakage")
    require(
        len(records)
        == len({(r["compound_key"], r["model_id"]) for r in records})
        == len(split) * len(seal["models"])
        == receipt["n"],
        "OOF accounting failure",
    )
    rows = [r for r in records if r["model_id"] == "B0"]
    coverage = support(rows, assays)
    write(out / "support.json", dict(coverage, coverage_sha256=sha(atlas / "coverage.csv")))
    counts = Counter()
    outcomes = []
    for row in rows:
        ix = panel.compounds.index(row["compound_key"])
        picks = [panel.assays.index(a) for a in row["selected_assays"]]
        observed = panel.assays.index(row["disclosed"])
        hits = panel.hits[ix]
        require(row["positive"] == bool(hits[observed]), "Anchor label mismatch")
        outcomes.append(int(hits[picks].any()))
        if hits[picks].any():
            counts["found"] += 1
        elif np.delete(hits, observed).any():
            counts["missed"] += 1
        else:
            counts["no_remaining_hit"] += 1
    result = json.loads((run / "comparison.json").read_bytes())
    y = np.array(outcomes)
    series = np.array([r["series_id"] for r in rows])
    anchor = np.array([r["p"] for r in rows])
    lookup = {(r["compound_key"], r["model_id"]): r["p"] for r in records}
    for model in seal["models"]:
        p = np.array([lookup[r["compound_key"], model] for r in rows])
        measured = metrics(p, y, series, anchor)
        for key in ("n", "hits", "brier", "log_loss", "paired_difference", "paired_ci95"):
            require(
                np.allclose(measured[key], result["models"][model][key], rtol=0, atol=1e-12),
                "Comparison does not match sealed predictions",
            )
    require(
        counts["found"] == result["models"]["B0"]["hits"] and sum(counts.values()) == len(split),
        "Outcome accounting failure",
    )
    write(
        out / "audit.json",
        dict(
            counts,
            unique_groups=len(groups),
            positive_groups=len({r["series_id"] for r in rows if r["positive"]}),
            observed=Counter(r["disclosed"] for r in rows),
            records=len(records),
        ),
    )
    write(out / "approval_matrix.json", approvals())
    write(
        out / "frozen_candidate.json",
        dict(
            candidate=None,
            model_for_future_comparison="B2",
            status="HOLD",
            reason="No eligible structure or independent cohort",
            b2_interval=result["models"]["B2"]["paired_ci95"],
            seal=sha(run / "seal.json"),
            diagnostics=sha(run / "diagnostics.json"),
            predictions=sha(path),
            independent_evidence=None,
        ),
    )
    print(dict(counts), coverage["distribution"], budget([0.5, 0.4]))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
