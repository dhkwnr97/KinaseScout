"""Audited D1 development study. All fits use training-only disclosures."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from inference import infer
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy.optimize import minimize
from scipy.special import expit, logit

from kinasescout import chemistry, policies, reference
from kinasescout.profiles import UnsupportedProfile, logistic
from kinasescout.research.inputs import require, sha, verify

SEED = 50500
BASE = "square_blend"


def groups(sim, author, parents):
    edges = np.asarray(sim) >= 0.60 - 1e-11
    for keys in (author, parents):
        require(len(keys) == len(edges) and all(keys), "Missing grouping information")
        k = np.asarray(keys)
        edges |= k[:, None] == k[None, :]
    return policies.components(edges, 1.0)


def assign(g, requested):
    """Greedy group allocation independent of the outcome matrix."""
    keys, counts = np.unique(g, return_counts=True)
    n = min(requested, len(keys))
    require(n >= 2, "Insufficient independent groups")
    sizes = np.zeros(n, int)
    lookup = {}
    for i in np.lexsort((keys, -counts)):
        j = int(np.argmin(sizes))
        sizes[j] += counts[i]
        lookup[keys[i]] = j
    return np.array([lookup[k] for k in g])


def brier(p, y):
    return float(np.mean((np.asarray(p) - np.asarray(y)) ** 2))


def design(scores, nearest, visible):
    values = sorted(map(float, scores))
    require(len(values) == 5, "Unsupported budget")
    return [values[-1], sum(values) / 5, float(nearest), float(visible), int(visible >= 0.90)]


def resample(delta, g):
    _, index, sizes = np.unique(g, return_inverse=True, return_counts=True)
    sums = np.bincount(index, weights=delta)
    draws = np.random.default_rng(SEED).integers(len(sizes), size=(2000, len(sizes)))
    paired = sums[draws].sum(1) / sizes[draws].sum(1)
    return tuple(np.quantile(paired, [0.025, 0.975]))


def selections(x, s, train, test, assays, ids):
    train = train[np.argsort(np.asarray(ids)[train])]
    ref = x[train]
    hits = ref >= 0.90
    j = int(np.lexsort((assays, -hits.mean(0)))[0])
    available = sorted(set(range(len(assays))) - {j}, key=assays.__getitem__)
    for i in test:
        sim = s[i, train]
        value = x[i, j]
        require(sim.max() > 0 and np.isfinite(value), "D1 requires support and a measured anchor")
        ranking = policies.rank(hits, sim, {j: value >= 0.90}, available, assays, 5, activity=ref)
        picks = ranking.orders[BASE]
        yield i, j, picks, design(ranking.scores[BASE][picks], sim.max(), value)


def predict_fold(x, s, g, folds, fold, assays, ids, diagnostics=None):
    train, test = np.flatnonzero(folds != fold), np.flatnonzero(folds == fold)
    require(not set(g[train]) & set(g[test]), "Outer leakage")
    inner = assign(g[train], 4)
    meta = {}
    for k in np.unique(inner):
        tr, te = train[inner != k], train[inner == k]
        require(not set(g[tr]) & set(g[te]), "Inner leakage")
        for i, _, picks, features in selections(x, s, tr, te, assays, ids):
            meta[i] = features, (x[i, picks] >= 0.9).any()
    features = np.array([meta[i][0] for i in train])
    y = np.array([meta[i][1] for i in train])
    outer = list(selections(x, s, train, test, assays, ids))
    z = np.array([item[-1] for item in outer])
    baseline = np.full(len(test), (y.sum() + 0.5) / (len(y) + 1))
    probs = {"B0": baseline}
    reasons = {}
    try:
        beta = logistic(features[:, :2], y)
        probs["B1"] = expit(beta[0] + z[:, :2] @ beta[1:])
    except UnsupportedProfile as exc:
        probs["B1"] = baseline
        reasons["B1"] = str(exc)
    if diagnostics is not None:
        diag = dict(
            fold=fold,
            inner_folds=len(set(inner)),
            training_n=len(train),
            training_hits=int(y.sum()),
        )
        if len(set(y)) == 2:
            p, info = infer(features, z, y, g[train], SEED + fold)
            diag.update(info)
            if info["passed"]:
                probs["B2"] = p
            else:
                reasons["B2"] = "chain_diagnostics"
        else:
            reasons["B2"] = "single_class"
        if "B2" in reasons:
            probs["B2"] = baseline
        diagnostics.append(diag)
    return [
        dict(
            compound_key=ids[i],
            series_id=int(g[i]),
            fold_id=fold,
            regime="D1",
            policy_id=BASE,
            disclosed=assays[j],
            positive=bool(row[-1]),
            selected_assays=[assays[a] for a in picks],
            predictions={m: float(p[t]) for m, p in probs.items()},
            fallback=reasons,
        )
        for t, (i, j, picks, row) in enumerate(outer)
    ]


def metrics(p, y, g, ref):
    logits = logit(np.clip(p, 1e-12, 1 - 1e-12))

    def loss(z):
        eta = z[0] + z[1] * logits
        return np.mean(np.logaddexp(0, eta) - y * eta)

    fit = minimize(loss, [0.0, 1.0], method="BFGS")
    bins = np.minimum((10 * p).astype(int), 9)
    delta = (p - y) ** 2 - (ref - y) ** 2
    return dict(
        n=len(y),
        hits=int(y.sum()),
        brier=brier(p, y),
        log_loss=float(loss([0, 1])),
        paired_difference=float(delta.mean()),
        paired_ci95=resample(delta, g),
        intercept_slope=fit.x.tolist() if fit.success and np.ptp(p) > 0 else None,
        deciles=[
            dict(
                bin=k,
                n=int((bins == k).sum()),
                hits=int(y[bins == k].sum()),
                mean=float(p[bins == k].mean()) if (bins == k).any() else None,
            )
            for k in range(10)
        ],
    )


def write(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, allow_nan=False)


def main(args):
    panel = reference.load(args.reference)
    audit = verify(args.audit)
    require(
        panel.hashes == audit["reference"] == reference.HASHES and panel.assays == audit["order"],
        "Unexpected audit or panel",
    )
    labels = audit["primary"]["groups"]
    ids = [k for k in panel.compounds if k in labels]
    require(len(ids) == 323, "Expected all 323 audited rows")
    ix = np.array([panel.compounds.index(k) for k in ids])
    parents = [
        Chem.MolToInchiKey(
            rdMolStandardize.FragmentParent(Chem.MolFromSmiles(panel.structures[k]))
        ).split("-")[0]
        for k in ids
    ]
    mg = chemistry.morgan(panel, panel.structures[ids[0]])[0]
    g = groups(mg[np.ix_(ix, ix)], [labels[k] for k in ids], parents)
    folds = assign(g, 5)
    out = args.run
    print("Groups", len(set(g)), "sizes", np.bincount(folds), flush=True)
    with (out / "split_audit.csv").open("x", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["compound_key", "series_id", "author", "parent_block", "fold_id"])
        w.writerows(zip(ids, g, [labels[k] for k in ids], parents, folds, strict=True))
    write(
        out / "seal.json",
        dict(
            split=sha(out / "split_audit.csv"),
            reference=panel.hashes,
            audit=sha(args.audit / "manifest.json"),
            protocol=sha(out / "protocol.md"),
            code={
                p.name: sha(p) for p in [Path(__file__), Path(__file__).with_name("inference.py")]
            },
            seed=SEED,
            policy=BASE,
            regime="D1",
            models=["B0", "B1", "B2"],
        ),
    )
    x, s = panel.activity[ix], panel.similarity[np.ix_(ix, ix)]
    diagnostics, rows = [], []
    for fold in range(folds.max() + 1):
        batch = predict_fold(x, s, g, folds, int(fold), panel.assays, ids, diagnostics)
        # Perturb only undisclosed labels. The model inputs and every recommendation must agree.
        altered = x.copy()
        for item in batch:
            i = ids.index(item["compound_key"])
            j = panel.assays.index(item["disclosed"])
            altered[i] = 1 - x[i]
            altered[i, j] = x[i, j]
        check = predict_fold(altered, s, g, folds, int(fold), panel.assays, ids, [])
        require(batch == check, "Outer truth affected predictions")
        rows.extend(batch)
        print(fold, diagnostics[-1], flush=True)
    require(len(rows) == len({r["compound_key"] for r in rows}) == len(ids), "Missing OOF row")
    write(out / "diagnostics.json", diagnostics)
    records = []
    for row in rows:
        predictions = row.pop("predictions")
        reasons = row.pop("fallback")
        for model, p in predictions.items():
            records.append(dict(row, model_id=model, p=p, fallback_reason=reasons.get(model)))
    path = out / "oof_predictions.parquet"
    with path.open("xb") as stream:
        pq.write_table(pa.Table.from_pylist(records), stream)
    digest = sha(path)
    write(out / "predictions.sha256.json", dict(sha256=digest, n=len(records)))
    path.chmod(0o444)
    require(sha(path) == digest, "Prediction seal mismatch")
    locked = pq.read_table(path).to_pylist()
    base = [r for r in locked if r["model_id"] == "B0"]
    y = np.array(
        [
            (
                x[
                    ids.index(r["compound_key"]),
                    [panel.assays.index(a) for a in r["selected_assays"]],
                ]
                >= 0.9
            ).any()
            for r in base
        ],
        int,
    )
    clusters = np.array([r["series_id"] for r in base])
    pred = {m: np.array([r["p"] for r in locked if r["model_id"] == m]) for m in ("B0", "B1", "B2")}
    results = {}
    for m, p in pred.items():
        part = [r for r in locked if r["model_id"] == m]
        require(
            all(
                (a["compound_key"], a["selected_assays"])
                == (b["compound_key"], b["selected_assays"])
                for a, b in zip(base, part, strict=True)
            ),
            "Policy changed",
        )
        results[m] = dict(
            metrics(p, y, clusters, pred["B0"]),
            fallback=sum(r["fallback_reason"] is not None for r in part),
            list_matches=len(part),
        )
    positive = np.array([r["positive"] for r in base])
    write(
        out / "comparison.json",
        dict(
            compounds=len(ids),
            excluded=len(panel.compounds) - len(ids),
            groups=len(set(g)),
            largest_group=int(np.unique(g, return_counts=True)[1].max()),
            eligible_for_structure=0,
            unknown=0,
            abstained=0,
            models=results,
            positive_subset={
                m: metrics(p[positive], y[positive], clusters[positive], pred["B0"][positive])
                for m, p in pred.items()
            }
            if positive.any()
            else {},
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("reference", "audit", "run"):
        parser.add_argument("--" + key, type=Path, required=True)
    main(parser.parse_args())
