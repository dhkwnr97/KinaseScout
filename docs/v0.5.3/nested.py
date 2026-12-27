"""Re-fit the frozen research challenger and check for leakage on PKIS1."""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import selector

from kinasescout import reference
from kinasescout.research.inputs import require
from kinasescout.research.robustness import SEED, compare, replay, study_data, summarize, summary


def allocate(g, seed):
    groups, sizes = np.unique(g, return_counts=True)
    rng = np.random.default_rng(seed)
    # Shuffle group order before assigning to the least populated fold.
    fills = np.zeros(5, int)
    out = np.empty(len(g), int)
    for k in rng.permutation(len(groups)):
        f = fills.argmin()
        out[g == groups[k]] = f
        fills[f] += sizes[k]
    return out


def fit(d, train, test):
    policy, stats = selector.select(d, train)
    a, b, c = policy
    x = d.x[train]
    j = selector.anchor(x, d.a)
    r = selector.stage_a(d, train, test, x, d.x[test, j])
    selector.stage_b(d, r, a)
    selector.stage_c(d, r, b)
    require(
        all(np.all(np.sort(q, axis=1) == np.delete(np.arange(192), j)) for q in r.q.values()),
        "candidate breach",
    )
    return policy, stats, r


def run(args):
    d, iteration = args
    fixed = iteration is None
    split = d.fold if fixed else allocate(d.g, SEED + iteration)
    r0 = replay(d, d.sim, split)
    selected = np.empty_like(r0.q)
    trace = []
    # Negative controls only. No auxiliary field is passed into prediction.
    rng = np.random.default_rng(SEED)
    for f in range(5):
        train, test = np.flatnonzero(split != f), np.flatnonzero(split == f)
        policy, stats, r = fit(d, train, test)
        require(
            np.array_equal(r0.q[test], r.q["R0"][:, :5]) and np.all(r0.j[test] == r.j), "R0 drift"
        )
        selected[test] = r.q[policy[-1]][:, :5]
        trace.append(dict(fold=f, n=len(test), steps=list(policy)))
        if fixed:
            from copy import copy

            changed = copy(d)
            changed.x = d.x.copy()
            changed.x[test] = 1 - d.x[test]
            changed.x[test, r.j] = d.x[test, r.j]
            changed.low = d.low.copy()
            changed.low[test] = np.nan
            changed.diag = rng.permutation(d.diag)
            again, checks, other = fit(changed, train[::-1], test)
            require((again, checks) == (policy, stats) and other.j == r.j, "selection leak")
            for field in ("scores", "q"):
                require(
                    all(
                        np.array_equal(v, getattr(other, field)[k])
                        for k, v in getattr(r, field).items()
                    ),
                    "hidden label leak",
                )
            changed.low[test] = rng.random(changed.low[test].shape)
            changed.diag = rng.permutation(d.diag)
            again, checks, other = fit(changed, train, test)
            require(
                (again, checks) == (policy, stats)
                and np.array_equal(other.q[again[-1]], r.q[policy[-1]]),
                "auxiliary leak",
            )
    effect = compare(r0.truth, r0.q, selected, d.g)
    # Restrict the binary digest to the disclosure and the two ordered top fives.
    content = np.column_stack([r0.j, r0.q, selected]).astype("<i2").tobytes()
    result = dict(
        seed=None if fixed else SEED + iteration,
        steps=trace,
        net=effect["net"],
        baseline=summary(r0),
        candidate=summarize(r0.truth, selected),
        sha256=hashlib.sha256(content).hexdigest(),
    )
    if fixed:
        weak = np.zeros(len(d.x), bool)
        for i in range(len(r0.j)):
            t = np.flatnonzero(split != split[i])
            t = t[np.argsort(d.ids[t])]
            near = t[np.argsort(-d.sim[i, t], kind="stable")[:5]]
            positive = np.flatnonzero(r0.truth[i])
            weak[i] = bool(len(positive) and d.x[np.ix_(near, positive)].max() < 0.50)
        low = compare(r0.truth[weak], r0.q[weak], selected[weak], d.g[weak])
        result.update(
            paired=effect,
            weak=dict(
                n=int(weak.sum()),
                hits=summary(r0, weak)["hits"][-1],
                candidate_hits=summarize(r0.truth[weak], selected[weak])["hits"][-1],
                wins=low["wins"],
                losses=low["losses"],
            ),
            r0_chosen=sum(v["n"] for v in trace if v["steps"][-1] == "R0"),
            runtime_fallback=0,
            unsupported=int((r0.maximum <= 0).sum()),
            probabilities_held=len(d.ids),
        )
    return result


def gates(fixed, repeats):
    a, b = fixed["baseline"], fixed["candidate"]
    e = fixed["paired"]
    require(len(repeats) == 10 and a["n"] == b["n"] == 323, "incomplete analysis")
    return dict(
        net=e["net"] >= 7 and b["hits"][-1] >= 59 and e["macro_delta"] > 0,
        preservation=e["losses"] == 0,
        early=all((b["hits"][j] - a["hits"][j]) / 323 >= -0.01 for j in (0, 1)),
        cost=b["sequential"] <= a["sequential"],
        stable=sum(z["net"] > 0 for z in repeats) >= 8
        and min(v["net_without"] for v in e["groups"]) >= 0,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--negative-controls",
        type=Path,
        help="Optional local audit directory for aligned 01.npz and 02.tsv",
    )
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new output file")
    d = study_data(reference.load(args.reference), morgan=True)
    selector.features(d)
    if args.negative_controls:
        import csv

        path = args.negative_controls
        with np.load(path / "01.npz", allow_pickle=False) as z:
            require(
                np.array_equal(z["ids"], d.ids) and np.array_equal(z["assays"], d.a),
                "dose alignment",
            )
            d.low = z["low"]
        with (path / "02.tsv").open(encoding="utf-8-sig") as stream:
            diag = list(csv.DictReader(stream, delimiter="\t"))
        require([r["id"] for r in diag] == d.ids.tolist(), "diagnostic alignment")
        d.diag = np.array([[r["D"], r["band"], r["first"]] for r in diag])
    else:
        d.low = np.zeros_like(d.x)
        d.diag = np.arange(len(d.x))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        fixed, *repeats = pool.map(run, [(d, k) for k in [None, *range(10)]])
    passed = gates(fixed, repeats)
    result = dict(
        fixed=fixed,
        repeats=repeats,
        gates=passed,
        independent=False,
        decision="HOLD" if all(passed.values()) else "NO_GAIN",
    )
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(result["decision"], passed)


if __name__ == "__main__":
    main()
