"""Exploratory v0.2 design study. Run with the v0.1.0 checkout, never with external truth."""
# ruff: noqa: E402

import argparse
import csv
import json
import os
import sys
from pathlib import Path

for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator as gen
from rdkit.Chem.Scaffolds import MurckoScaffold

from kinasescout import benchmark, chemistry, policies, reference

SEED = 20261212


def read_matrix(folder, panel):
    raw = reference.verified((folder / reference.ACTIVITY).read_bytes(), reference.ACTIVITY)
    rows = csv.reader(raw.splitlines(), delimiter=" ", skipinitialspace=True)
    assert next(rows)[1:] == panel.compounds
    kept = [r for r in rows if r and "_" not in r[0]]
    assert [r[0] for r in kept] == panel.assays
    a = np.array([r[1:] for r in kept], float).T
    assert np.array_equal(a >= 0.9, panel.hits)
    return a


def parents(panel):
    drop = {Chem.CanonSmiles(s) for s in chemistry.SPECTATORS}
    out = []
    for key in panel.compounds:
        parts = Chem.GetMolFrags(Chem.MolFromSmiles(panel.structures[key]), asMols=True)
        (parent,) = [m for m in parts if Chem.MolToSmiles(m) not in drop]
        out.append(parent)
    return out


def representations(panel):
    mols = parents(panel)
    m, _, _ = chemistry.morgan(panel, panel.structures[panel.compounds[0]])
    mats = {"morgan": m}
    for name, generator in {
        "count": gen.GetMorganGenerator(radius=2, includeChirality=True),
        "feature": gen.GetMorganGenerator(
            radius=2,
            includeChirality=True,
            atomInvariantsGenerator=gen.GetMorganFeatureAtomInvGen(),
        ),
        "pair": gen.GetAtomPairGenerator(includeChirality=True),
    }.items():
        fps = [generator.GetSparseCountFingerprint(mol) for mol in mols]
        mats[name] = np.array([DataStructs.BulkTanimotoSimilarity(f, fps) for f in fps])
    mats["multi"] = np.mean(list(mats.values()), axis=0)
    scaffolds = np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols])
    return mats, scaffolds


def near(s, target):
    idx = np.argsort(-s, kind="stable")[:5]
    idx = idx[s[idx] > 0]
    assert len(idx) > 0
    return np.average(target[idx], axis=0, weights=s[idx])


def soft_cover(s, y, allowed, labels):
    ix = np.argsort(-s, kind="stable")[:5]
    w = s[ix].copy()
    a = y[ix]
    ids = list(allowed)
    out = []
    for _ in range(5):
        gain = w @ a
        j = ids[np.lexsort((labels[ids], -gain[ids]))[0]]
        ids.remove(j)
        out.append(j)
        w *= 1 - a[:, j]
    return out


def recommend(a, s, other, obs, x, cand, labels, krr, kb, adjustment):
    # No access to query truth beyond x. All neighbor ties use sorted compound IDs.
    b = a >= 0.90
    z = a**2
    base = policies.rank(b, s, dict(zip(obs, x >= 0.90, strict=True)), list(cand), labels, 5)
    lab = np.asarray(labels)
    scores = dict(base.scores)
    del scores["coverage"]
    scores["linear"] = near(s, a)
    scores["square"] = near(s, z)
    scores["square_blend"] = (scores["square"] + scores["cohit"]) / 2
    scores["linear_blend"] = (scores["linear"] + scores["cohit"]) / 2
    scores["square_prevalence"] = (scores["square"] + scores["prevalence"]) / 2
    corrected = scores["square"] + (x**2 - scores["square"][obs]) @ adjustment
    scores["oof_corrected"] = corrected
    scores["oof_blend"] = (corrected + scores["cohit"]) / 2
    scores["binary_tie_square"] = scores["neighbor"]
    for name, sim in other.items():
        scores["sq_" + name] = near(sim, z)
    scores["krr_binary"] = kb
    scores["krr_square"] = krr
    # Shrunk cross-output correction. Raw covariance, not a calibrated posterior.
    center = z - z.mean(0)
    co = center[:, obs].T @ center / (len(z) - 1)
    reg = co[:, obs] + np.diag(np.diag(co[:, obs]) + 1e-6)
    for key, mu in [("obs_only", z.mean(0)), ("sq_corr", scores["square"]), ("krr_corr", krr)]:
        scores[key] = mu + (x**2 - mu[obs]) @ np.linalg.solve(reg, co)
    var = a[:, obs].var(axis=0) + 1e-6
    match = np.exp(-0.5 * (((a[:, obs] - x) ** 2) / var).mean(axis=1))
    scores["obs_reweight"] = near(s * match, z)
    # Control: new training activity signal only below 90%, with all hits set to 1.
    scores["subthreshold"] = near(s, np.where(b, 1.0, z))
    scores["hit_strength"] = near(s, np.where(b, z, 0.0))
    orders = {}
    for key, score in scores.items():
        tie = (lab[cand],)
        if key == "binary_tie_square":
            tie += (-scores["square"][cand],)
        orders[key] = cand[np.lexsort((*tie, -score[cand]))]
    for key in ["blend", "neighbor", "cohit", "prevalence"]:
        assert orders[key][:5].tolist() == base.orders[key]
    orders["coverage"] = np.array(base.orders["coverage"])
    orders["soft_cover"] = np.array(soft_cover(s, z, cand, lab))
    for order in orders.values():
        assert len(set(order[:5])) == 5 and set(order[:5]) <= set(cand)
    return orders


def residual_operator(k, groups, z, obs):
    # Inner leave-component-out, contained entirely inside one outer training block.
    sim = np.where(groups[:, None] == groups[None, :], 0.0, k)
    ix = np.argsort(-sim, axis=1, kind="stable")[:, :5]
    w = np.take_along_axis(sim, ix, axis=1)
    assert np.all(w.sum(axis=1) > 0)
    residual = z - np.einsum("ij,ijk->ik", w / w.sum(axis=1, keepdims=True), z[ix])
    c = np.cov(residual, rowvar=False)
    block = c[np.ix_(obs, obs)]
    return np.linalg.solve(block + np.diag(np.diag(block) + 1e-6), c[obs])


def count_results(p, a, group, s, mats):
    labels = np.array(p.assays)
    ids = np.array(p.compounds)
    rows = []
    for g in np.unique(group):
        train = np.flatnonzero(group != g)
        train = train[np.argsort(ids[train])]
        test = np.flatnonzero(group == g)
        t = a[train]
        b = t >= 0.90
        order = np.lexsort((labels, -b.mean(0)))
        obs, cand = order[:5], order[5:]
        k = s[np.ix_(train, train)]
        stack = np.hstack((t**2, b))
        center = stack.mean(0)
        # One fixed ridge parameter. No CV selection on the test rows.
        alpha = np.linalg.solve(k + 0.1 * np.eye(len(train)), stack - center)
        adjustment = residual_operator(k, group[train], t**2, obs)
        for i in test:
            sim = s[i, train]
            pred = center + sim @ alpha
            aux = {n: m[i, train] for n, m in mats.items()}
            orders = recommend(
                t, sim, aux, obs, a[i, obs], cand, p.assays, *np.split(pred, 2), adjustment
            )
            truth = p.hits[i]
            h = int(truth[cand].sum())
            counts = b[:, cand[truth[cand]]].sum(axis=0)
            rows.append(
                dict(
                    g=int(g),
                    eligible=h > 0,
                    pos=int(truth[obs].sum()),
                    h=h,
                    sparse=h > 0 and max(counts) <= 5,
                    zero=h > 0 and max(counts) == 0,
                    near=float(sim.max()),
                    orders=orders,
                    y=truth,
                )
            )
    return rows


def save_csv(folder, name, rows):
    with (folder / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def summarize(name, rows, tables):
    groups = np.array([r["g"] for r in rows])
    eligible = np.array([r["eligible"] for r in rows])
    initial = np.array([r["pos"] > 0 for r in rows])

    def success(method, k=5):
        return np.array([int(r["y"][r["orders"][method][:k]].any()) for r in rows])

    ref = success("blend")
    sq = success("square")
    mix = success("square_blend")
    for key in rows[0]["orders"]:
        y = success(key)
        d = y - ref
        ci = np.array(benchmark.interval(d, groups)) * 100
        cond = np.array(benchmark.interval(d[eligible], groups[eligible])) * 100
        dsq = y - sq
        cisq = np.array(benchmark.interval(dsq, groups)) * 100
        dm = y - mix
        cm = np.array(benchmark.interval(dm, groups)) * 100
        tables["results"].append(
            dict(
                split=name,
                policy=key,
                n=len(y),
                groups=len(set(groups)),
                eligible=eligible.sum(),
                eligible_groups=len(set(groups[eligible])),
                success=y.sum(),
                yield_pct=round(y.mean() * 100, 3),
                hit5_pct=round(y[eligible].mean() * 100, 3),
                wins_vs_blend=(d > 0).sum(),
                losses_vs_blend=(d < 0).sum(),
                d_yield_pp=round(d.mean() * 100, 3),
                lo_pp=round(ci[0], 3),
                hi_pp=round(ci[1], 3),
                d_hit5_pp=round(d[eligible].mean() * 100, 3),
                hit_lo=round(cond[0], 3),
                hit_hi=round(cond[1], 3),
                wins_vs_sq=(dsq > 0).sum(),
                losses_vs_sq=(dsq < 0).sum(),
                d_yield_vs_sq_pp=round(dsq.mean() * 100, 3),
                sq_lo=round(cisq[0], 3),
                sq_hi=round(cisq[1], 3),
                all_neg_success=y[~initial].sum(),
                obs_pos_success=y[initial].sum(),
                wins_vs_mix=(dm > 0).sum(),
                losses_vs_mix=(dm < 0).sum(),
                vs_mix_pp=round(dm.mean() * 100, 3),
                mix_lo=round(cm[0], 3),
                mix_hi=round(cm[1], 3),
            )
        )
    for key in ["blend", "square", "square_blend", "oof_blend", "krr_square", "sq_multi"]:
        tables["oracle"].append(
            dict(
                split=name,
                policy=key,
                eligible=eligible.sum(),
                **{"L" + str(k): success(key, k).sum() for k in [5, 10, 16, 20, 30, 60, 187]},
            )
        )
    masks = {
        "all": np.ones(len(rows), bool),
        "all_negative": ~initial,
        "observed_pos": initial,
        "rare_only": np.array([r["sparse"] for r in rows]),
        "zero_only": np.array([r["zero"] for r in rows]),
        "one_left": np.array([r["h"] == 1 for r in rows]),
        "multi_left": np.array([r["h"] >= 2 for r in rows]),
    }
    for label, m in masks.items():
        tables["strata"].append(
            dict(
                split=name,
                stratum=label,
                n=m.sum(),
                eligible=eligible[m].sum(),
                blend=ref[m].sum(),
                square=sq[m].sum(),
                win=((sq > ref) & m).sum(),
                loss=((sq < ref) & m).sum(),
                mix=mix[m].sum(),
                mix_win=((mix > ref) & m).sum(),
                mix_loss=((mix < ref) & m).sum(),
            )
        )
    for g in sorted(set(groups)):
        m = groups == g
        tables["groups"].append(
            dict(
                split=name,
                component=g,
                n=m.sum(),
                eligible=eligible[m].sum(),
                blend=ref[m].sum(),
                square=sq[m].sum(),
                wins=((sq > ref) & m).sum(),
                losses=((sq < ref) & m).sum(),
                net=(sq - ref)[m].sum(),
                mix=mix[m].sum(),
                mix_net=(mix - ref)[m].sum(),
            )
        )
    u = [len(set(r["orders"]["blend"][:5]) | set(r["orders"]["square"][:5])) for r in rows]
    print(
        name,
        len(set(groups)),
        int(eligible.sum()),
        int(ref.sum()),
        int(sq.sum()),
        sum(u),
        "union assays, same sets:",
        u.count(5),
    )
    return int(ref.sum()), int(eligible.sum()), sum(u)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, default=Path("data/raw/informers-1.0.2/data"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    p = reference.load(args.reference)
    a = read_matrix(args.reference, p)
    mats, scaff = representations(p)
    s = p.similarity
    m = mats["morgan"]
    union = np.maximum(s, m)
    tables = {k: [] for k in ("results", "oracle", "strata", "groups")}
    info = dict(
        python=sys.version.split()[0],
        rdkit=rdBase.rdkitVersion,
        numpy=np.__version__,
        hashes=p.hashes,
        seed=SEED,
        shape=list(a.shape),
        zeros=int((a == 0).sum()),
        ones=int((a == 1).sum()),
        splits={},
        spectrum={},
    )
    for key, y in [("activity", a), ("binary", p.hits)]:
        e = np.linalg.svd(y - y.mean(0), compute_uv=False) ** 2
        info["spectrum"][key] = dict(
            top10=float(e[:10].sum() / e.sum()),
            rank80=int(np.searchsorted(e.cumsum(), 0.8 * e.sum()) + 1),
            participation=float(e.sum() ** 2 / (e @ e)),
        )
    for key, graph, score, threshold in [
        ("sup60", s, s, 0.60),
        ("mg60", m, m, 0.60),
        ("sup50", s, s, 0.50),
        ("union60", union, m, 0.60),
        ("murcko", None, m, None),
    ]:
        group = (
            policies.components(graph, threshold)
            if graph is not None
            else np.unique(scaff, return_inverse=True)[1]
        )
        rows = count_results(p, a, group, score, mats)
        base, n, cost = summarize(key, rows, tables)
        if key in ("sup60", "mg60"):
            expected = benchmark.fixed_panel(p, rebuild=key == "mg60")
            assert n == expected["eligible"] and base == round(expected["yield"]["blend"] * len(a))
        cross = group[:, None] != group
        info["splits"][key] = dict(
            groups=len(np.unique(group)),
            largest=int(np.unique(group, return_counts=True)[1].max()),
            max_cross_supplied=float(s[cross].max()),
            max_cross_morgan=float(m[cross].max()),
            sum_union_blend_square=cost,
            sum_union_blend_mix=sum(
                len(set(r["orders"]["blend"][:5]) | set(r["orders"]["square_blend"][:5]))
                for r in rows
            ),
        )
    for key, rows in tables.items():
        save_csv(args.out, key + ".csv", rows)
    (args.out / "audit.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
