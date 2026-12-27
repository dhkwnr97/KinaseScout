"""Frozen v0.6 development selector. Offline comparison only."""

from types import SimpleNamespace

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors as desc
from rdkit.Chem import rdFingerprintGenerator as fg
from sklearn.ensemble import RandomForestRegressor

from kinasescout import chemistry
from kinasescout.research.inputs import require
from kinasescout.research.robustness import assign

SEED = 60601
A = ["R0", "R15", "R30", "M5", "F5"] + [f"{k}{v}" for k in "MF" for v in (0.1, 1, 10)] + ["RF"]
B = ["B50", "B90"]
C = ["score", "union"]
NAMES = A + B + C
DESCRIPTORS = "MolWt MolLogP TPSA NumHDonors NumHAcceptors NumRotatableBonds NumAromaticRings FractionCSP3 HeavyAtomCount RingCount NumHeteroatoms NumAliphaticRings MolMR LabuteASA".split()


def features(d):
    spectators = {Chem.CanonSmiles(s) for s in chemistry.SPECTATORS}
    mols = []
    for s in d.smiles:
        (m,) = [
            v
            for v in Chem.GetMolFrags(Chem.MolFromSmiles(s), asMols=True)
            if Chem.MolToSmiles(v) not in spectators
        ]
        mols.append(m)
    d.desc = np.array([[getattr(desc, name)(m) for name in DESCRIPTORS] for m in mols])
    audit = dict(rdkit=rdBase.rdkitVersion, descriptors=DESCRIPTORS)
    for key in "MF":
        gen = fg.GetMorganGenerator(
            radius=2,
            fpSize=2048,
            includeChirality=True,
            atomInvariantsGenerator=fg.GetMorganFeatureAtomInvGen() if key == "F" else None,
        )
        bits = [gen.GetFingerprint(m) for m in mols]
        raw = sum(len(gen.GetSparseCountFingerprint(m).GetNonzeroElements()) for m in mols)
        folded = sum(b.GetNumOnBits() for b in bits)
        k = np.array([DataStructs.BulkTanimotoSimilarity(b, bits) for b in bits])
        require(np.allclose(k, k.T) and np.all(k.diagonal() == 1), "fingerprint")
        if key == "M":
            require(np.array_equal(k, d.mg), "Morgan drift")
        else:
            d.feat = k
        audit[key] = dict(
            zero=sum(not b.GetNumOnBits() for b in bits),
            folding_collision=1 - folded / raw,
            duplicates=len(bits) - len({b.ToBinary() for b in bits}),
        )
    return audit


def nearest(sim, y, k):
    ix = np.argsort(-sim, axis=1, kind="stable")[:, :k]
    rows = []
    for idx, w in zip(ix, sim, strict=True):
        idx = idx[w[idx] > 0]
        rows.append(np.average(y[idx], axis=0, weights=w[idx]) if len(idx) else y.mean(0))
    return np.array(rows)


def ridge(k, s, y, lam):
    mu = y.mean(0)
    try:
        z = mu + s @ np.linalg.solve(k + lam * np.eye(len(k)), y - mu)
        z[:, np.ptp(y, axis=0) == 0] = y[0, np.ptp(y, axis=0) == 0]
        if np.isfinite(z).all():
            return z
    except np.linalg.LinAlgError:
        pass
    return np.tile(mu, (len(s), 1))


def predict(d, t, v, x, names, audit=None):
    y = x * x
    out = {}
    if "RF" in names:
        a, b = d.desc[t], d.desc[v]
        fill = np.nanmedian(a, axis=0)
        a, b = [np.where(np.isfinite(r), r, fill) for r in (a, b)]
        keep = np.ptp(a, axis=0) > 0
        if keep.any():
            model = RandomForestRegressor(
                n_estimators=300, min_samples_leaf=5, max_features=0.5, n_jobs=1, random_state=SEED
            )
            out["RF"] = model.fit(a[:, keep], y).predict(b[:, keep])
        else:
            out["RF"] = np.tile(y.mean(0), (len(v), 1))
    for code, mat in zip("RMF", [d.sim, d.mg, d.feat], strict=True):
        s = mat[np.ix_(v, t)]
        for name in names:
            if not name.startswith(code) or name == "RF":
                continue
            if name in A[:5]:
                out[name] = nearest(s, y, int(name[1:]) or 5)
            else:
                k = mat[np.ix_(t, t)]
                lam = float(name[1:])
                eig = np.linalg.eigvalsh(k)
                require(
                    np.allclose(k, k.T) and np.all(k.diagonal() == 1) and eig[0] >= -1e-8,
                    "invalid kernel",
                )
                raw = ridge(k, s, y, lam)
                out[name] = np.clip(raw, 0, 1)
                if audit is not None:
                    audit[name] = [
                        float(eig[0]),
                        float((eig[-1] + lam) / (eig[0] + lam)),
                        float(((raw < 0) | (raw > 1)).mean()),
                        *[
                            int((np.diff(np.sort(z, axis=1), axis=1) == 0).sum())
                            for z in (raw, out[name])
                        ],
                    ]
    return out


def order(score, a, j):
    ids = np.argsort(a)
    ids = ids[ids != j]
    return ids[np.argsort(-score[:, ids], axis=1, kind="stable")]


def anchor(x, a):
    return int(np.lexsort((a, -(x >= 0.9).mean(0)))[0])


def stage_a(d, t, v, x, visible, extra=None):
    require(not set(d.g[t]) & set(d.g[v]) and np.isfinite(x).all(), "split")
    idx = np.argsort(d.ids[t])
    t, x = t[idx], x[idx]
    h = x >= 0.9
    p = h.mean(0)
    j = anchor(x, d.a)
    co = np.where(visible[:, None] >= 0.9, (h[h[:, j]].sum(0) + p) / (h[:, j].sum() + 1), p)
    audit = {}
    z = predict(d, t, v, x, A, audit)
    scores = {k: (z[k] + co) / 2 for k in A}
    q = {k: order(s, d.a, j) for k, s in scores.items()}
    return SimpleNamespace(
        t=t, v=v, x=x, visible=visible, j=j, co=co, z=z, scores=scores, q=q, p=p, audit=audit
    )


def residuals(d, t, x, name):
    folds = assign(d.g[t], 3)
    e = x * x
    for f in range(3):
        tr, te = folds != f, folds == f
        require(not set(d.g[t[tr]]) & set(d.g[t[te]]), "residual overlap")
        e[te] -= predict(d, t[tr], t[te], x[tr], [name])[name]
    return e


def correction(z, j, visible, mean, cov, rho):
    if visible is None or cov[j, j] <= 1e-12:
        return z.copy()
    w = cov[:, j].copy() * (1 - rho)
    w[j] = 0
    return np.clip(z + (visible**2 - z[:, j] - mean[j])[:, None] * w / (cov[j, j] + 1e-6), 0, 1)


def stage_b(d, r, name):
    e = residuals(d, r.t, r.x, name)
    r.errors = e
    for key, rho in zip(B, [0.5, 0.9], strict=True):
        r.z[key] = correction(r.z[name], r.j, r.visible, e.mean(0), np.cov(e.T), rho)
        r.scores[key] = (r.z[key] + r.co) / 2
        r.q[key] = order(r.scores[key], d.a, r.j)


def utility(w, h, picks):
    return w @ h[:, picks].any(1)


def swap(q, new, score, w, h, a, union):
    result = q.copy()
    if len(q) < 5 or w.sum() <= 0:
        return result
    w = w / w.sum()
    pool = sorted((set(q[:20]) | set(new[:20])) - set(q[:5]), key=lambda k: (-score[k], a[k]))
    if not pool:
        return result
    if union:
        if w @ w > 0.2 + 1e-12:
            return result
        best = (0.0,)
        choice = None
        for k in (4, 3):
            left = np.delete(q[:5], k)
            free = w * (~h[:, left].any(1))
            gains = free @ h[:, pool] - free @ h[:, q[k]]
            for j, gain in zip(pool, gains, strict=True):
                if score[j] < score[q[k]] or gain <= 1e-12:
                    continue
                if gain > best[0] + 1e-12 or (
                    abs(gain - best[0]) <= 1e-12 and (-score[j], a[j]) < best[1:]
                ):
                    best = (gain, -score[j], a[j])
                    choice = (k, j)
        if choice is None:
            return result
        k, j = choice
    else:
        k = 4 if score[q[4]] <= score[q[3]] else 3
        j = pool[0]
        if score[j] <= score[q[k]]:
            return result
    i = np.flatnonzero(q == j)[0]
    result[i], result[k] = q[k], j
    return result


def stage_c(d, r, name):
    w = d.sim[np.ix_(r.v, r.t)] ** 2 * np.exp(-abs(r.visible[:, None] - r.x[:, r.j]) / 0.2)
    h = r.x >= 0.9
    for key in C:
        r.q[key] = np.array(
            [
                swap(q, b, s, u, h, d.a, key == "union")
                for q, b, s, u in zip(r.q["R0"], r.q[name], r.scores[name], w, strict=True)
            ]
        )
        require(
            np.array_equal(r.q[key][:, :3], r.q["R0"][:, :3])
            and all(
                len(set(q[:5]) ^ set(b[:5])) in (0, 2)
                for q, b in zip(r.q[key], r.q["R0"], strict=True)
            ),
            "replacement",
        )


def first(x, q):
    h = np.take_along_axis(x, q[:, :5], axis=1) >= 0.9
    return np.where(h.any(1), h.argmax(1) + 1, 6)


def choose(stats, names):
    best = max(stats[k][0] for k in names)
    options = [k for k in names if stats[k][0] >= best - 1]
    key = min(options, key=lambda k: (-stats[k][1], -stats[k][2], stats[k][3], NAMES.index(k)))
    return key if stats[key][0] > 0 and stats[key][1] >= 0 else "R0"


def select(d, idx):
    split = assign(d.g[idx], 4)
    rows = []
    for k in range(4):
        t, v = idx[split != k], idx[split == k]
        rows.append(stage_a(d, t, v, d.x[t], d.x[v, anchor(d.x[t], d.a)]))
    g = np.concatenate([d.g[r.v] for r in rows])
    _, gi, n = np.unique(g, return_inverse=True, return_counts=True)
    stats = {}

    def decide(keys):
        for key in keys:
            y = np.concatenate([first(d.x[r.v], r.q[key]) for r in rows])
            if key == "R0":
                base = y
            delta = (y <= 5).astype(int) - (base <= 5)
            stats[key] = [
                int(delta.sum()),
                round(float(np.mean(np.bincount(gi, weights=delta) / n)), 12),
                int((y == 1).sum()),
                int(np.minimum(y, 5).sum()),
            ]
        return choose(stats, keys)

    a = decide(A)
    for r in rows:
        stage_b(d, r, a)
    b = decide(list(dict.fromkeys(["R0", a, *B])))
    for r in rows:
        stage_c(d, r, b)
    c = decide(list(dict.fromkeys(["R0", b, *C])))
    return (a, b, c), stats
