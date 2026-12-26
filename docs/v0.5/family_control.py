"""Post-baseline exploratory family-only control. Uses no ambiguous coordinates."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from inference import infer
from study import assign, metrics, selections, write

from kinasescout import reference
from kinasescout.research.inputs import require, sha


def extend(features, family, j, picks):
    available = [k for k in picks if family[j] and family[k]]
    return [
        *features[:-1],
        sum(family[j] == family[k] for k in available) / 5,
        len(available) / 5,
        features[-1],
    ]


def run(base, atlas, ref, out, mode="family"):
    from pocket_screen import screen, shuffle, terms

    require(mode in {"family", "availability", "identity", "shuffle"}, "Unknown model")
    out.mkdir(parents=True)
    panel = reference.load(ref)
    with (atlas / "assay_map.csv").open() as f:
        mapping = list(csv.DictReader(f))
    require(
        [r["assay_id"] for r in mapping] == panel.assays
        and all(r["eligible"] == "False" for r in mapping),
        "Mapping drift",
    )
    family = [r["family"] for r in mapping]
    extra = {}
    support = {}
    if mode != "family":
        records, hashes = screen(atlas, mapping)
        if mode == "shuffle":
            records = shuffle(records)
        extra = dict(
            sources=hashes, screen=sha(Path(__file__).with_name("pocket_screen.py")), mode=mode
        )

    def augment(v, a, p):
        row = extend(v, family, a, p)
        if mode == "family":
            return row
        coverage, identity = terms(records, a, p)
        return [*row[:-1], coverage, *([identity] if mode != "availability" else []), row[-1]]

    seal = json.loads((base / "seal.json").read_bytes())
    path = base / "oof_predictions.parquet"
    require(
        sha(path) == json.loads((base / "predictions.sha256.json").read_bytes())["sha256"]
        and sha(base / "split_audit.csv") == seal["split"]
        and panel.hashes == seal["reference"],
        "Baseline drift",
    )
    for name, h in seal["code"].items():
        require(sha(Path(__file__).with_name(name)) == h, "Method drift")
    write(
        out / "extension.json",
        dict(
            code=sha(Path(__file__)),
            baseline=sha(path),
            mapping=sha(atlas / "assay_map.csv"),
            seed=50800,
            **extra,
            scope="Exploratory B3-family after seeing B0-B2. Two terms are fraction matching and fraction comparable among five, including negative disclosures. Approved structural availability is constant zero. B2 priors for all nonstructural slopes.",
        ),
    )
    with (base / "split_audit.csv").open() as f:
        split = list(csv.DictReader(f))
    ids = [r["compound_key"] for r in split]
    g, folds = [np.array([int(r[k]) for r in split]) for k in ("series_id", "fold_id")]
    idx = [panel.compounds.index(k) for k in ids]
    x = panel.activity[idx]
    s = panel.similarity[np.ix_(idx, idx)]
    b = {r["compound_key"]: r for r in pq.read_table(path).to_pylist() if r["model_id"] == "B2"}
    results = []
    for k in range(5):
        train, test = np.flatnonzero(folds != k), np.flatnonzero(folds == k)
        inner = assign(g[train], 4)
        meta = {}
        for j in range(4):
            for i, a, p, v in selections(
                x, s, train[inner != j], train[inner == j], panel.assays, ids
            ):
                meta[i] = augment(v, a, p), (x[i, p] >= 0.9).any()
        features, y = map(np.array, zip(*(meta[i] for i in train), strict=True))

        def design(data, train=train, test=test, k=k):
            z = []
            for i, a, p, v in selections(data, s, train, test, panel.assays, ids):
                r = b[ids[i]]
                require(
                    [panel.assays[t] for t in p] == r["selected_assays"]
                    and panel.assays[a] == r["disclosed"]
                    and r["fold_id"] == k,
                    "Policy drift",
                )
                if mode != "family":
                    support[ids[i]] = terms(records, a, p)
                z.append(augment(v, a, p))
            return np.array(z)

        z = design(x)
        altered = x.copy()
        for i in test:
            a = panel.assays.index(b[ids[i]]["disclosed"])
            altered[i] = 1 - x[i]
            altered[i, a] = x[i, a]
        require(np.array_equal(z, design(altered)), "Leakage")
        p, diag = infer(features, z, y, g[train], 50800 + k)
        write(out / f"diag{k}.json", diag)
        print(k, diag["passed"], flush=True)
        for i, value in zip(test, p, strict=True):
            r = b[ids[i]]
            results.append(
                dict(
                    r,
                    model_id="B3-family" if mode == "family" else "proxy-" + mode,
                    p=float(value) if diag["passed"] else r["p"],
                    fallback_reason=None if diag["passed"] else "B2",
                )
            )
    write(out / "support.json", support)
    dest = out / "oof_predictions.parquet"
    pq.write_table(pa.Table.from_pylist(results), dest)
    dest.chmod(0o444)
    write(out / "receipt.json", dict(sha256=sha(dest)))
    rows = pq.read_table(dest).to_pylist()
    require(len(rows) == len(set(r["compound_key"] for r in rows)) == 323, "Missing row")
    y = np.array(
        [
            panel.hits[
                panel.compounds.index(r["compound_key"]),
                [panel.assays.index(a) for a in r["selected_assays"]],
            ].any()
            for r in rows
        ],
        int,
    )
    pred = np.array([r["p"] for r in rows])
    groups = np.array([r["series_id"] for r in rows])
    control = np.array([b[r["compound_key"]]["p"] for r in rows])
    write(out / "vs_B2.json", metrics(pred, y, groups, control))


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:5]), *sys.argv[5:])
