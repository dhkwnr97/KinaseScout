"""Audit locked exploratory predictions against the same B2 recommendations."""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from study import metrics, write

from kinasescout import reference
from kinasescout.research.inputs import require, sha


def read(path):
    return json.loads(path.read_bytes())


def compare(base, ref, out):
    panel = reference.load(ref)
    original = base / "20261218T0044Z"
    path = original / "oof_predictions.parquet"
    require(sha(path) == read(original / "predictions.sha256.json")["sha256"], "B2 drift")
    require(panel.hashes == read(original / "seal.json")["reference"], "Panel drift")
    control = [r for r in pq.read_table(path).to_pylist() if r["model_id"] == "B2"]
    keys = [r["compound_key"] for r in control]
    require(len(set(keys)) == len(keys) == 323, "B2 rows")
    predictions = {"B2": np.array([r["p"] for r in control])}
    constant = {
        r["compound_key"]: r["p"] for r in pq.read_table(path).to_pylist() if r["model_id"] == "B0"
    }
    predictions["B0"] = np.array([constant[k] for k in keys])
    diagnostics = {}
    support = {}
    spec = None
    for mode in ["availability", "identity", "shuffle"]:
        folder = base / ("proxy-" + mode)
        dest = folder / "oof_predictions.parquet"
        require(sha(dest) == read(folder / "receipt.json")["sha256"], "Prediction drift")
        ext = read(folder / "extension.json")
        require(ext["mode"] == mode and ext["baseline"] == sha(path), "Wrong baseline")
        if support:
            require({k: v for k, v in ext.items() if k != "mode"} == spec, "Different inputs")
        spec = {k: v for k, v in ext.items() if k != "mode"}
        rows = pq.read_table(dest).to_pylist()
        data = {r["compound_key"]: r for r in rows}
        require(len(rows) == len(data) == 323, "Prediction count")
        for b in control:
            r = data[b["compound_key"]]
            require(
                all(
                    b[k] == r[k]
                    for k in ["series_id", "fold_id", "selected_assays", "disclosed", "positive"]
                )
                and r["model_id"] == "proxy-" + mode,
                "Policy mismatch",
            )
        diagnostics[mode] = [read(folder / f"diag{k}.json")["passed"] for k in range(5)]
        require(all(diagnostics[mode]), "Sampler failure")
        predictions[mode] = np.array([data[k]["p"] for k in keys])
        record = read(folder / "support.json")
        support[mode] = np.array([record[k] for k in keys])
    require(np.array_equal(support["identity"], support["availability"]), "Support drift")
    counts = support["identity"][:, 0]
    require(np.array_equal(counts, support["shuffle"][:, 0]), "Shuffle availability")
    mask = counts > 0
    for name in ["identity", "availability", "shuffle"]:
        predictions[name] = np.where(mask, predictions[name], predictions["B2"])
    y = np.array(
        [
            panel.hits[
                panel.compounds.index(r["compound_key"]),
                [panel.assays.index(a) for a in r["selected_assays"]],
            ].any()
            for r in control
        ],
        int,
    )
    g = np.array([r["series_id"] for r in control])
    report = dict(
        diagnostics=diagnostics,
        coverage=dict(Counter(map(int, counts * 5))),
        changed=int(np.sum(support["identity"][:, 1] != support["shuffle"][:, 1])),
        groups=len(set(g)),
    )
    for label, idx in [("all", np.ones_like(mask)), ("supported", mask)]:
        report[label] = {
            m: metrics(p[idx], y[idx], g[idx], predictions["B2"][idx])
            for m, p in predictions.items()
        }
        for other in ["availability", "shuffle", "B0"]:
            report[label]["identity_vs_" + other] = metrics(
                predictions["identity"][idx], y[idx], g[idx], predictions[other][idx]
            )
    delta = (predictions["identity"] - y) ** 2 - (predictions["availability"] - y) ** 2
    report["omit_one_series_fixed_delta"] = {
        str(k): float(delta[g != k].mean()) for k in np.unique(g)
    }
    report["identity_changed_folds"] = dict(
        Counter(
            str(r["fold_id"])
            for i, r in enumerate(control)
            if support["identity"][i, 1] != support["shuffle"][i, 1]
        )
    )
    write(out, report)


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
