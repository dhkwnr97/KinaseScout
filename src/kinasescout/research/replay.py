"""Generate sealed recommendations using training folds and an explicit disclosure callback."""

import json

import numpy as np

from .. import policies
from ..chemistry import morgan
from ..pockets import kernels, shuffles
from ..residuals import adjust, krr, residuals, shrink
from ..selectors import select, top
from .inputs import require, token
from .targets import usable


def designs(rows, proxy):
    models = {}
    for mode in ["pocket", "proxy"] if proxy else ["pocket"]:
        ix = np.array([i for i, r in enumerate(rows) if usable(r, mode == "proxy")], int)
        if not len(ix):
            continue
        families = [rows[i]["family"] for i in ix]
        labels = [
            tuple(rows[i][k] for k in ("uniprot", "isoform", "construct", "mutations", "partners"))
            for i in ix
        ]
        k = kernels([rows[i]["pocket"] for i in ix], families)
        for key, gram in k.items():
            models[mode + "_" + key] = (ix, gram)
        models[mode + "_empirical"] = (ix, None)
        models[mode + "_positive_only"] = (ix, k["onehot"])
        for j, g in enumerate(shuffles(k["onehot"], families, labels)):
            models[f"{mode}_perm{j:03d}"] = (ix, g)
    return models


def predict_fold(train, s, groups, q, reveal, assays, cutoff, models, batch, chemistry=None):
    y = train >= cutoff
    order = np.lexsort((assays, -y.mean(0)))
    o, u = order[:5], order[5:]
    visible = reveal(o)
    z = train**2
    mean, cov = residuals(z, s, groups)
    prior = crossfit_query(z, q)
    regress = krr(z, s, q)
    updates = {"empirical_all": (np.arange(len(assays)), cov)}
    for key, (ix, g) in models.items():
        c = cov[np.ix_(ix, ix)]
        updates[key] = (ix, c if g is None else shrink(c, g))
    records = []
    for i, w in enumerate(q):
        disclosed = dict(zip(o, visible[i], strict=True))
        hits = {j: x >= cutoff for j, x in disclosed.items()}
        base = policies.rank(
            y, w, hits, u.tolist(), assays, 5, activity=train if cutoff == 0.90 else None
        )
        h = base.scores["cohit"]
        b = prior[i]
        r = (b + h) / 2
        if cutoff == 0.9:
            require(np.array_equal(r, base.scores["square_blend"]), "Baseline drift")

        def record(
            name, scores, picks=None, reason=None, count=None, *, i=i, b=b, h=h, hits=hits, w=w
        ):
            if picks is None:
                picks = top(scores, assays, u, 5)
            require(
                len(set(picks)) == 5 and set(picks) <= set(u) and np.isfinite(scores[picks]).all(),
                "Invalid mask or score",
            )
            row = dict(
                query=i,
                policy=name,
                picks=picks,
                scores=scores[picks].tolist(),
                fallback=reason,
                mapped_observed=count,
            )
            if "_perm" not in name:
                row.update(
                    square=b[picks].tolist(),
                    cohit=h[picks].tolist(),
                    initial_positive=any(hits.values()),
                    nearest=float(w.max()),
                )
            records.append(row)

        record("square_blend", r)
        for name, features in (chemistry or {}).items():
            record(name, (features[i] + h) / 2)
        record("blend", base.scores["blend"])
        record("krr_square", regress[i])
        if batch:
            a, g = select(y, w, hits, r, assays, u, 5)
            for name, (picks, gains) in zip(("marginal", "greedy"), (a, g), strict=True):
                record(name, gains, picks, None if w.any() else "zero_weight")
        for name, (ix, c) in updates.items():
            loc = {
                j: disclosed[t]
                for j, t in enumerate(ix)
                if t in disclosed and (not name.endswith("_positive_only") or hits[t])
            }
            scores = r.copy()
            if loc:
                delta = adjust(b[ix], mean[ix], c, loc)
                scores[ix] = (delta + h[ix]) / 2
            record(name, scores, reason=None if loc else "no_mapped_observation", count=len(loc))
    return o.tolist(), u.tolist(), records


def crossfit_query(z, q):
    rows = []
    for sim in q:
        idx = np.argsort(-sim, kind="stable")[:5]
        idx = idx[sim[idx] > 0]
        rows.append(np.average(z[idx], axis=0, weights=sim[idx]) if len(idx) else z.mean(0))
    return np.asarray(rows)


def splits(panel, clean):
    sup = panel.similarity
    mg = morgan(panel, next(iter(panel.structures.values())))[0]
    union = policies.components(np.maximum(sup, mg), 0.6).astype(str)
    author = np.array([clean.get(c, "") for c in panel.compounds])
    if clean:
        for space, s in [("supplied", sup), ("morgan", mg)]:
            for threshold in [90, 80, 95]:
                yield f"{space}{threshold}", author, s, threshold / 100
        yield "union60_complete", np.where(author != "", union, ""), mg, 0.9
    yield "union60", union, mg, 0.9
    for key, s, t in [("sup60", sup, 0.6), ("mg60", mg, 0.6), ("sup50", sup, 0.5)]:
        yield key, policies.components(s, t).astype(str), s, 0.9


def generate(panel, clean, models, batch, out, stamp, pilot=None):
    ids = np.array(panel.compounds)
    with (
        (out / "folds.jsonl").open("w", encoding="utf8") as folds,
        (out / "predictions.jsonl").open("w", encoding="utf8") as file,
    ):
        for split, groups, s, cut in splits(panel, clean):
            primary = split in ("supplied90", "morgan90")
            regression = split in ("sup60", "mg60", "sup50")
            active = {
                k: v for k, v in models.items() if not regression and (primary or "_perm" not in k)
            }
            for g in np.unique(groups[groups != ""]):
                tr = np.flatnonzero((groups != g) & (groups != ""))
                tr = tr[np.argsort(ids[tr])]
                test = np.flatnonzero(groups == g)
                require(not set(groups[tr]) & set(groups[test]), "Outer group leakage")

                def disclose(observed, test=test):
                    return panel.activity[np.ix_(test, observed)]

                o, u, preds = predict_fold(
                    panel.activity[tr],
                    s[np.ix_(tr, tr)],
                    groups[tr],
                    s[np.ix_(test, tr)],
                    disclose,
                    panel.assays,
                    cut,
                    active,
                    batch and not regression,
                    pilot.predict(tr, test, groups[tr], panel.activity[tr] ** 2)
                    if pilot is not None and (primary or split == "union60")
                    else None,
                )
                mask = dict(
                    observed=[panel.assays[j] for j in o], candidates=[panel.assays[j] for j in u]
                )
                fold = dict(
                    split=split,
                    fold=str(g),
                    train=ids[tr].tolist(),
                    test=ids[test].tolist(),
                    inner=groups[tr].tolist(),
                    mask_hash=token(mask),
                    **mask,
                )
                folds.write(json.dumps(dict(**fold, key=token([stamp, fold]))) + "\n")
                for rec in preds:
                    i = test[rec.pop("query")]
                    rec.update(
                        split=split,
                        fold=str(g),
                        compound=panel.compounds[i],
                        picks=[panel.assays[j] for j in rec["picks"]],
                    )
                    file.write(json.dumps(rec, allow_nan=False, separators=(",", ":")) + "\n")
