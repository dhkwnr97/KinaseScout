"""Sensitivity to the activity cutoff, source filters and cluster weighting."""

from pathlib import Path

import numpy as np
import probe

from kinasescout import benchmark, chemistry, policies, reference


def study(key, p, a, group, s, mask, cutoff=0.90):
    labels = np.array(p.assays)
    ids = np.array(p.compounds)
    found = []
    for g in np.unique(group[mask]):
        train = np.flatnonzero(mask & (group != g))
        train = train[np.argsort(ids[train])]
        y = a[train] >= cutoff
        order = np.lexsort((labels, -y.mean(0)))
        obs, cand = order[:5], order[5:]
        z = a[train] ** 2
        alpha = np.linalg.solve(s[np.ix_(train, train)] + 0.1 * np.eye(len(train)), z - z.mean(0))
        for i in np.flatnonzero(mask & (group == g)):
            sim = s[i, train]
            x = a[i, obs]
            known = dict(zip(obs, x >= cutoff, strict=True))
            base = policies.rank(y, sim, known, list(cand), p.assays, 5)
            sq = probe.near(sim, z)
            truth = a[i] >= cutoff
            scores = {
                "blend": base.scores["blend"],
                "mean_square": z.mean(0),
                "square": sq,
                "square_blend": (sq + base.scores["cohit"]) / 2,
                "krr_square": z.mean(0) + sim @ alpha,
            }
            hit = {}
            for k, v in scores.items():
                idx = cand[np.lexsort((labels[cand], -v[cand]))]
                hit[k] = int(truth[idx[:5]].any())
            found.append((g, int(truth[cand].any()), any(known.values()), hit))
    groups = np.array([row[0] for row in found])
    uniq, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    eligible = sum(row[1] for row in found)
    positive = np.array([row[2] for row in found])
    h = {k: np.array([row[3][k] for row in found]) for k in found[0][3]}
    data = []
    for k, y in h.items():
        delta = y - h["blend"]
        net = np.bincount(inv, weights=delta)
        macro = net / counts
        limits = 100 * np.array(benchmark.interval(delta, groups))
        macro_ci = 100 * np.array(benchmark.interval(macro, uniq))
        drop = 100 * (delta.sum() - net) / (len(y) - counts)
        data.append(
            dict(
                split=key,
                cutoff=cutoff,
                policy=k,
                n=len(y),
                groups=len(uniq),
                eligible=eligible,
                success=y.sum(),
                obs_positive=positive.sum(),
                pos_win=y[positive].sum(),
                wins=(delta > 0).sum(),
                losses=(delta < 0).sum(),
                yield_diff_pp=round(100 * delta.mean(), 3),
                lo=round(limits[0], 3),
                hi=round(limits[1], 3),
                group_diff_pp=round(100 * macro.mean(), 3),
                glo=round(macro_ci[0], 3),
                ghi=round(macro_ci[1], 3),
                singleton_net=int(net[counts == 1].sum()),
                size2_4_net=int(net[(counts >= 2) & (counts <= 4)].sum()),
                size5plus_net=int(net[counts >= 5].sum()),
                omit_min=round(drop.min(), 3),
                omit_max=round(drop.max(), 3),
            )
        )
    return data


if __name__ == "__main__":
    folder = Path("data/raw/informers-1.0.2/data")
    p = reference.load(folder)
    a = probe.read_matrix(folder, p)
    m, _, _ = chemistry.morgan(p, p.structures[p.compounds[0]])
    s = p.similarity
    output = Path("docs/v0.2/experiments/run")
    output.mkdir(parents=True, exist_ok=True)
    results = []
    for key, graph, sim, t in [
        ("sup60", s, s, 0.60),
        ("mg60", m, m, 0.60),
        ("sup50", s, s, 0.50),
        ("union60", np.maximum(s, m), m, 0.60),
    ]:
        group = policies.components(graph, t)
        for cut in [0.85, 0.90, 0.95]:
            results += study(key, p, a, group, sim, np.ones(len(a), bool), cut)
    probe.save_csv(output, "sensitivity.csv", results)
