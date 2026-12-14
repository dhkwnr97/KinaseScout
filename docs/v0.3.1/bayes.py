"""Run from the checkout with the audit and study dependency groups."""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.model_selection import GroupKFold

from kinasescout import reference
from kinasescout.research.inputs import REF, read_table, verify
from kinasescout.research.replay import splits


def features(a, s, g, ids, names, t, q):
    assert not set(g[t]) & set(g[q])
    t = t[np.argsort(ids[t])]
    h = (a[t] >= 0.9).astype(float)
    p = h.mean(0)
    o = np.lexsort((names, -p))[:5]
    u = np.setdiff1d(np.arange(len(p)), o)
    v = a[np.ix_(q, o)]
    pos = (v >= 0.9).astype(float)
    sim = s[np.ix_(q, t)]
    ix = np.argsort(-sim, kind="stable")[:, :5]
    w = np.take_along_axis(sim, ix, 1)
    den = w.sum(1, keepdims=True)
    w = w / np.where(den, den, 1)
    b = np.einsum("ij,ijk->ik", w, a[t][ix] ** 2)
    b[den[:, 0] == 0] = (a[t] ** 2).mean(0)

    def co(k):
        r = pos @ ((h[:, o].T @ h + k * p) / (h[:, o].sum(0)[:, None] + k))
        return np.where(pos.sum(1, keepdims=True) > 0, r / pos.sum(1, keepdims=True).clip(1), p)

    c = co(1)
    ne = 1 / np.maximum((w * w).sum(1), 1e-12)
    x = np.stack(
        np.broadcast_arrays(
            (b + c) / 2,
            b,
            c,
            co(10),
            p,
            sim.max(1)[:, None],
            np.where(den[:, 0] > 0, ne, 0)[:, None],
            v.max(1)[:, None],
            h.sum(0),
        ),
        axis=-1,
    )
    return x[:, u].reshape(-1, x.shape[-1]), np.tile(u, len(q)), (a[np.ix_(q, u)] >= 0.9).ravel(), u


def fit(train, test, fam, m, scale=1, check=False):
    x, i, y = train
    z, j = test[:2]
    if m == 10:
        x, z = x.copy(), z.copy()
        x[:, 2] = x[:, 1] - x[:, 2]
        z[:, 2] = z[:, 1] - z[:, 2]
    cols = {
        10: [0, 2, 4, 5, 6, 7],
        1: [0],
        2: [1, 2],
        4: [1, 2],
        5: [1, 2],
        6: [1, 3, 4, 5, 6, 7],
        7: [1, 3, 4, 5, 6, 7],
    }[m]
    mu = x[:, cols].mean(0)
    sd = x[:, cols].std(0).clip(0.01)
    from scipy.sparse import csr_matrix, hstack

    def matrix(a, k):
        parts = [csr_matrix(np.column_stack([np.ones(len(k)), (a[:, cols] - mu) / sd]))]
        for labels in ([np.arange(len(fam))] if m >= 4 else []) + ([fam] if m >= 5 else []):
            parts.append(
                csr_matrix(
                    (np.ones(len(k)), (np.arange(len(k)), labels[k])),
                    shape=(len(k), labels.max() + 1),
                )
            )
        return hstack(parts, format="csr")

    X = matrix(x, i)
    Z = matrix(z, j)
    prior = np.zeros(X.shape[1])
    prior[0] = -4
    prec = np.full_like(prior, 1 / scale**2)
    prec[: 1 + len(cols)] = 0.25
    prec[0] = 0.04
    if m == 10:
        prior[:2] = [-5.5, 0.35]
        prec[:] = 1 / 0.35**2
        prec[:7] = 1 / np.array([0.8, 0.25, 0.1, 0.15, 0.15, 0.15, 0.15]) ** 2

    def objective(b):
        eta = X @ b
        d = b - prior
        return np.logaddexp(0, np.where(y, -eta, eta)).sum() + 0.5 * d @ (prec * d), X.T @ (
            expit(eta) - y
        ) + prec * d

    opt = minimize(
        objective, prior, jac=True, method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-10}
    )
    if not opt.success:
        raise RuntimeError(opt.message)
    if check:
        p = expit(X @ opt.x)
        H = (X.T @ X.multiply((p * (1 - p))[:, None])).toarray() + np.diag(prec)
        rng = np.random.default_rng(31)
        if callable(check):
            check(Z, prior, prec, H, opt.x)
            return expit(Z @ opt.x)
        draws = opt.x[:, None] + np.linalg.solve(
            np.linalg.cholesky(H).T, rng.normal(size=(len(prior), 256))
        )
        counts = (rng.random((len(j), 256)) < expit(Z @ draws)).sum(0)
        print(
            "Laplace first fold observed and simulated 95%",
            test[2].sum(),
            np.percentile(counts, [2.5, 97.5]),
        )
    return expit(Z @ opt.x)


def run(label, a, s, g, ids, names, fam):
    data = []
    for k, key in enumerate(np.unique(g[g != ""])):
        q = np.flatnonzero(g == key)
        t = np.flatnonzero((g != "") & (g != key))

        def make(r, v):
            return features(a, s, g, ids, names, r, v)

        inner = [make(t[r], t[v])[:3] for r, v in GroupKFold(4).split(t, groups=g[t])]
        train = tuple(map(np.concatenate, zip(*inner, strict=True)))
        test = make(t, q)
        x, j, y, u = test
        pred = [x[:, 0], None, None, (x[:, 1] + x[:, 3]) / 2]
        for m in [1, 2, 4, 5, 6, 7]:
            f = np.random.default_rng(31).permutation(fam) if m == 7 else fam
            r = fit(train, test, f, m, check=k == 0 and m == 6)
            if m < 3:
                pred[m] = r
            else:
                pred.append(r)
        for scale in [0.5, 2]:
            pred.append(fit(train, test, fam, 6, scale))
        P = np.array(pred).reshape(len(pred), len(q), -1).transpose(1, 0, 2)
        tie = np.argsort(np.argsort(names[u]))
        orders = np.lexsort((np.broadcast_to(tie, P.shape), -P), axis=-1)[:, :, :5]
        h = (a[np.ix_(t, u)] >= 0.9).astype(float)
        cond = []
        for score, first in zip(P[:, 0], orders[:, 0, 0], strict=True):
            # Precompute the branch after a negative first result.
            updated = (
                score
                + (h[h[:, first] == 0].sum(0) + h.mean(0)) / (1 + (h[:, first] == 0).sum())
                - h.mean(0)
            )
            updated[first] = -np.inf
            cond.append([first, *np.lexsort((tie, -updated))[:4]])
        data.append(
            (
                q,
                g[q],
                P,
                y.reshape(len(q), -1),
                orders,
                np.array(cond),
                x[:, 8].reshape(len(q), -1),
                j.reshape(len(q), -1),
                x[:, 5].reshape(len(q), -1)[:, 0],
            )
        )
        if k % 10 == 0:
            print(label, k, flush=True)
    arrays = list(map(np.concatenate, zip(*data, strict=True)))
    np.savez_compressed(
        "tmp/bayes_" + label + ".npz",
        **dict(zip("q g p y order cond support targets similarity".split(), arrays, strict=True)),
    )
    print(label, np.take_along_axis(arrays[3], arrays[4][:, 0], 1).any(1).sum())


if __name__ == "__main__":
    p = reference.load(Path(REF))
    clean = verify(Path("tmp/rc-audit"))["primary"]["groups"]
    mapping = {
        r["assay_id"]: r["family"] or "unknown"
        for r in read_table(Path("tmp/rc-targets/mapping.tsv"))
    }

    def families(names):
        return np.unique([mapping.get(n, "unknown") for n in names], return_inverse=True)[1]

    for label, g, s, _ in splits(p, clean):
        if label in sys.argv[1:]:
            run(
                label,
                p.activity,
                s,
                g,
                np.array(p.compounds),
                np.array(p.assays),
                families(p.assays),
            )
    if "enzyme" in sys.argv:
        from rdkit import Chem, DataStructs
        from rdkit.Chem import rdFingerprintGenerator

        d = np.load("tmp/panel031/enzyme.npz")
        gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=2, fpSize=2048, includeChirality=True
        )
        bits = [gen.GetFingerprint(Chem.MolFromSmiles(n)) for n in d["parents"]]
        s = np.array([DataStructs.BulkTanimotoSimilarity(b, bits) for b in bits])
        run(
            "enzyme",
            np.clip(1 - d["remaining_pct"] / 100, 0, 1),
            s,
            d["groups"].astype(str),
            d["parents"],
            d["assays"],
            families(d["assays"]),
        )
