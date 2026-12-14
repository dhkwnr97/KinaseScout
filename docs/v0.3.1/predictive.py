"""Exploratory predictive diagnostics on the original 31 chemical series."""

from pathlib import Path

import numpy as np
from bayes import features, fit
from scipy.special import expit
from sklearn.model_selection import GroupKFold

from kinasescout import reference
from kinasescout.research.inputs import REF, read_table, verify


def main(model=6):
    p = reference.load(Path(REF))
    clean = verify(Path("tmp/rc-audit"))["primary"]["groups"]
    mapping = {
        r["assay_id"]: r["family"] or "unknown"
        for r in read_table(Path("tmp/rc-targets/mapping.tsv"))
    }
    ids, names = np.array(p.compounds), np.array(p.assays)
    fam = np.unique([mapping.get(n, "unknown") for n in names], return_inverse=True)[1]
    g = np.array([clean.get(i, "") for i in ids])
    print(
        "mapped",
        sum(mapping.get(n, "unknown") != "unknown" for n in names),
        "levels",
        len(set(fam)),
    )
    d = np.load("tmp/bayes_supplied90.npz")
    print("fold seed observed prior_lo median hi laplace_lo median hi Hessian_condition")
    predictions = []
    for k, key in enumerate(np.unique(g[g != ""])):
        q = np.flatnonzero(g == key)
        t = np.flatnonzero((g != "") & (g != key))

        def make(r, v):
            return features(p.activity, p.similarity, g, ids, names, r, v)

        inner = [make(t[r], t[v])[:3] for r, v in GroupKFold(4).split(t, groups=g[t])]
        train = tuple(map(np.concatenate, zip(*inner, strict=True)))
        test = make(t, q)

        def simulate(Z, prior, prec, H, mode, k=k, test=test):
            for seed in [31, 73]:
                rng = np.random.default_rng([seed, k])
                noise = rng.standard_normal((len(prior), 256))
                values = []
                for b in [
                    prior[:, None] + noise / np.sqrt(prec[:, None]),
                    mode[:, None] + np.linalg.solve(np.linalg.cholesky(H).T, noise),
                ]:
                    counts = (rng.random((Z.shape[0], 256)) < expit(Z @ b)).sum(0)
                    values.extend(np.percentile(counts, [2.5, 50, 97.5]))
                print(k, seed, test[2].sum(), *np.round(values, 2), round(np.linalg.cond(H), 2))

        pred = fit(train, test, fam, model, check=simulate)
        if model == 6:
            np.testing.assert_allclose(pred, d["p"][d["g"] == key, 6].ravel(), atol=1e-7)
        predictions.append(pred.reshape(len(q), -1))
    if model == 10:
        from metrics import calibration, interval

        prob = np.vstack(predictions)
        rows = np.arange(len(prob))[:, None]
        y = d["y"]
        top = d["order"][:, 0]
        picks = np.lexsort((names[d["targets"]], -prob), axis=1)[:, :5]
        delta = y[rows, picks].any(1).astype(int) - y[rows, top].any(1)
        print("E10 hits", y[rows, picks].any(1).sum(), "equal CI LOO", *interval(delta, d["g"]))
        print(
            "E10 Brier loss intercept slope all and E0 top five",
            *calibration(y, prob),
            *calibration(y[rows, top], prob[rows, top]),
        )


if __name__ == "__main__":
    import sys

    main(10 if "--shrink" in sys.argv else 6)
