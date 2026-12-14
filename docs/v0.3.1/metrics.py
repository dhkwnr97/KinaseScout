"""Aggregate fixed out-of-fold predictions. No model selection."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit


def calibration(y, p):
    z = logit(p.ravel().clip(1e-12, 1 - 1e-12))
    a = y.ravel()

    def obj(b):
        eta = b[0] + b[1] * z
        d = expit(eta) - a
        return np.logaddexp(0, np.where(a, -eta, eta)).sum(), np.array([d.sum(), (d * z).sum()])

    opt = minimize(obj, [0, 1], jac=True, method="L-BFGS-B")
    if not opt.success:
        raise RuntimeError(opt.message)
    return [
        float(np.mean((y - p) ** 2)),
        float(np.mean(np.logaddexp(0, np.where(a, -z, z)))),
        *opt.x,
    ]


def interval(delta, g, seed=31):
    keys, idx = np.unique(g, return_inverse=True)
    n = np.bincount(idx)
    sums = np.bincount(idx, weights=delta)
    samples = np.random.default_rng(seed).integers(len(keys), size=(10000, len(keys)))
    boot = sums[samples].sum(1) / n[samples].sum(1)
    loo = (sums.sum() - sums) / (len(g) - n)
    return [np.mean(sums / n), *np.quantile(boot, [0.025, 0.975]), loo.min(), loo.max()]


def summarize(path):
    d = np.load(path)
    y, g, p, o = d["y"], d["g"], d["p"], d["order"]
    assert len(set(d["q"])) == len(g)
    ix = np.arange(len(g))[:, None]
    batch = o[:, 0]
    actual = y[ix, batch]
    base = actual.any(1).astype(int)
    expected = {"supplied90": 43, "morgan90": 41, "union60": 91}
    label = path.stem[6:]
    if label in expected:
        assert base.sum() == expected[label]
        review = Path("tmp/neural-reviewed/predictions.jsonl")
        if review.is_file():
            with review.open(encoding="utf8") as f:
                rows = {
                    r["i"]: r
                    for r in map(json.loads, f)
                    if r["policy"] == "square_blend" and r["split"] == label
                }
            if rows:
                assert set(rows) == set(d["q"])
                np.testing.assert_array_equal(
                    d["targets"][ix, batch], [rows[i]["picks"] for i in d["q"]]
                )
                print("Ordered selections verified", label, len(rows))
    print(label, len(g), len(set(g)), y.size, y.sum(), y.any(1).sum())
    assert np.all(np.diff(np.sort(d["cond"], axis=1), axis=1) > 0)
    assert np.array_equal(d["cond"][:, 0], batch[:, 0])
    assert np.isfinite(p).all() and np.all((p >= 0) & (p <= 1))
    print("model hits conditional wins losses equal_delta CI_low CI_high LOO_min LOO_max")
    for m in range(10):
        hits = y[ix, o[:, m]].any(1)
        delta = hits - base
        print(
            ["E0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "SD0.5", "SD2"][m],
            hits.sum(),
            round(hits.sum() / y.any(1).sum(), 4),
            (delta > 0).sum(),
            (delta < 0).sum(),
            *np.round(interval(delta, g), 5),
        )
    print("model Brier logloss intercept slope (all then fixed top five)")
    for m in [1, 2, 4, 5, 6, 7]:
        a = p[:, m]
        print(m, *np.round(calibration(y, a) + calibration(actual, a[ix, batch]), 6))
    for m in [1, 6]:
        marginals = p[:, m][ix, batch]
        print(
            "diagnostic only model mean lower union upper observed",
            m,
            *np.round(
                [marginals.max(1).mean(), marginals.sum(1).clip(max=1).mean(), base.mean()], 6
            ),
        )
    score = (p[:, 6] - y) ** 2 - (p[:, 1] - y) ** 2
    for seed in [31, 73]:
        print(
            "Brier delta mean equal CI LOO",
            seed,
            *np.round([score.mean(), *interval(score.mean(1), g, seed)], 7),
        )
    for mask in [d["support"] < 5, d["support"] >= 5]:
        print(
            "support n actual E1 E6",
            mask.sum(),
            *np.round([b[mask].mean() for b in [y, p[:, 1], p[:, 6]]], 6),
        )
    for fraction in [0.25, 0.5, 0.75, 1]:
        subset = np.argsort(-d["similarity"], kind="stable")[: round(len(y) * fraction)]
        print(
            "coverage n E0 E6 miss",
            len(subset),
            *np.round([1 - y[ix, o[:, m]].any(1)[subset].mean() for m in [0, 6]], 4),
        )
    print(
        "overlap E6 vs prior SD half,double",
        *[np.mean((o[:, 6, :, None] == o[:, m, None, :]).any(2)) for m in [8, 9]],
    )
    print(
        "policy successes tests mean_tests mean_to_hit_if_success discoveries_per100 utility rounds"
    )
    for m, order in enumerate([batch, batch, d["cond"]]):
        outcome = y[ix, order]
        hit = outcome.any(1)
        first = np.where(hit, outcome.argmax(1) + 1, 5)
        cost = first if m else np.full(len(y), 5)
        print(
            m,
            hit.sum(),
            cost.sum(),
            *np.round(
                [
                    cost.mean(),
                    first[hit].mean(),
                    100 * hit.sum() / cost.sum(),
                    10 * hit.sum() - cost.sum(),
                    cost.sum() if m else len(y),
                ],
                4,
            ),
        )
        if m == 2:
            print("D2 minus D1 success equal CI LOO", *np.round(interval(hit - base, g), 5))
    for lo, hi in zip(
        [0, 0.01, 0.05, 0.1, 0.25, 0.5], [0.01, 0.05, 0.1, 0.25, 0.5, 1.01], strict=True
    ):
        a = p[:, 6]
        mask = (a >= lo) & (a < hi)
        if mask.any():
            print("E6 bin", lo, mask.sum(), round(a[mask].mean(), 5), round(y[mask].mean(), 5))


if __name__ == "__main__":
    for path in sorted(Path("tmp").glob("bayes_*.npz")):
        summarize(path)
