"""Retrospective PKIS1 evaluation. No service code imports these outcomes."""

import csv
from importlib.resources import files
from types import SimpleNamespace

import numpy as np

from .. import chemistry, policies, reference
from .inputs import require

SEED = 60601
DRAWS = 10000


def group_table():
    data = files(__package__).joinpath("pkis1_groups.csv").read_bytes().replace(b"\r\n", b"\n")
    require(
        reference.digest(data)
        == "6ce5c7dd18e51fc1061be6dd028b18760c521dadf28d85280239964399c927cd",
        "Group checksum mismatch",
    )
    return np.array(list(csv.reader(data.decode("ascii").splitlines()))[1:], dtype=int)


def assign(g, requested):
    """Deterministic whole-component folds, largest first."""
    keys, counts = np.unique(g, return_counts=True)
    require(2 <= requested <= len(keys), "Insufficient independent components")
    sizes = np.zeros(requested, int)
    lookup = {}
    for i in np.lexsort((keys, -counts)):
        j = int(np.argmin(sizes))
        sizes[j] += counts[i]
        lookup[keys[i]] = j
    return np.array([lookup[k] for k in g])


def study_data(panel, morgan=False):
    require(
        panel.version == "pkis1-p0"
        and all(
            panel.hashes.get(k) == reference.HASHES[k]
            for k in (reference.ACTIVITY, reference.DISTANCE)
        ),
        "Use the pinned PKIS1 panel.",
    )
    ix, lo, g, hi = group_table().T
    data = SimpleNamespace(
        ids=np.asarray(panel.compounds)[ix],
        a=np.asarray(panel.assays),
        x=panel.activity[ix],
        sim=panel.similarity[np.ix_(ix, ix)],
        g=g,
        fold=assign(g, 5),
        groups={"050": lo, "060": g, "070": hi},
    )
    if morgan:
        require(
            bool(panel.structures)
            and panel.hashes.get(reference.STRUCTURES) == reference.HASHES[reference.STRUCTURES],
            "Fetch pinned structures for Morgan.",
        )
        data.smiles = [panel.structures[k] for k in data.ids]
        data.mg = chemistry.morgan(panel, data.smiles[0])[0][np.ix_(ix, ix)]
        require(
            not np.any((data.mg >= 0.6 - 1e-11) & np.not_equal.outer(g, g)), "Morgan group drift"
        )
    return data


def paired(values, groups):
    """Same component draw for both policies, ratio of totals for each draw."""
    values = np.asarray(values)
    require(
        values.ndim == 1
        and len(values) > 0
        and values.shape == np.shape(groups)
        and np.isfinite(values).all(),
        "Unaligned component values",
    )
    keys, ix, n = np.unique(groups, return_inverse=True, return_counts=True)
    totals = np.bincount(ix, weights=values)
    bounds = None
    if len(keys) > 1:
        rng = np.random.Generator(np.random.PCG64(SEED))
        draws = rng.integers(len(keys), size=(DRAWS, len(keys)))
        ratio = totals[draws].sum(1) / n[draws].sum(1)
        bounds = np.quantile(ratio, [0.025, 0.975], method="linear").tolist()
    return dict(mean=float(values.mean()), macro=float((totals / n).mean()), ci95=bounds)


def _found(truth, picks):
    require(
        truth.ndim == 2
        and truth.dtype == np.bool_
        and picks.shape == (len(truth), 5)
        and np.issubdtype(picks.dtype, np.integer)
        and (picks >= 0).all()
        and (picks < truth.shape[1]).all()
        and (np.diff(np.sort(picks), axis=1) > 0).all(),
        "Expected five distinct valid assays per row",
    )
    return np.take_along_axis(truth, picks, axis=1)


def summarize(truth, picks):
    found = _found(truth, picks)
    eligible = int(truth.any(1).sum())
    hit = [int(found[:, :k].any(1).sum()) for k in (1, 3, 5)]
    cost = np.where(found.any(1), found.argmax(1) + 1, 5)
    total = int(truth.sum())
    return dict(
        n=len(picks),
        eligible=eligible,
        hits=hit,
        hit5=hit[-1] / len(picks) if len(picks) else None,
        conditional=hit[-1] / eligible if eligible else None,
        pairs=int(found.sum()),
        available_pairs=total,
        pair_recall=int(found.sum()) / total if total else None,
        sequential=int(cost.sum()),
        batch=int(picks.size),
    )


def compare(truth, base, new, g):
    g = np.asarray(g)
    a, b = _found(truth, base), _found(truth, new)
    y, z = a.any(1), b.any(1)
    delta = z.astype(int) - y
    effect = paired(delta, g)
    retained = int((a & (base[:, :, None] == new[:, None, :]).any(2)).sum())
    wins = int((z & ~y).sum())
    losses = int((y & ~z).sum())
    groups = []
    for k in np.unique(g):
        d = delta[g == k]
        groups.append(
            dict(
                group=int(k),
                n=len(d),
                wins=int((d > 0).sum()),
                losses=int((d < 0).sum()),
                net_without=int(delta.sum() - d.sum()),
            )
        )
    return dict(
        wins=wins,
        losses=losses,
        net=wins - losses,
        loss_rate=losses / int(y.sum()) if y.any() else None,
        retained_pairs=retained,
        lost_pairs=int(a.sum()) - retained,
        added_pairs=int(b.sum()) - retained,
        delta=effect["mean"],
        delta_ci95=effect["ci95"],
        macro_delta=effect["macro"],
        groups=groups,
        changed=int((base != new).any(1).sum()),
    )


def replay(d, sim, fold, mode="D1", *, fixed=None, service=False):
    """Disclosure and mask are separate. D1+ hides the other four screening results."""
    truth = d.x >= 0.90
    group = policies.components(sim, 0.60) if service else fold
    picks = []
    rows = []
    masks = []
    seen = []
    maxima = []
    exposed = []
    for i in range(len(d.x)):
        t = np.flatnonzero(group != group[i])
        t = t[np.argsort(d.ids[t])]
        require(len(t) > 0, "Empty training set")
        train = truth[t]
        top = np.lexsort((d.a, -train.mean(0)))[:5]
        if fixed is not None:
            mask = visible = [int(fixed[i])]
        elif mode == "D0":
            mask = visible = []
        elif mode == "D1":
            mask = visible = top[:1].tolist()
        elif mode == "D5":
            mask = visible = top.tolist()
        elif mode == "D1+":
            mask = top.tolist()
            visible = top[truth[i, top]][:1].tolist()
            if not visible:
                continue
        else:
            mask = visible = [d.a.tolist().index(mode)]
        candidates = [k for k in range(len(d.a)) if k not in mask]
        obs = {k: bool(truth[i, k]) for k in visible}
        weights = sim[i, t]
        require(weights.max() > 0, "Unsupported query in frozen complete-panel study")
        r = policies.rank(train, weights, obs, candidates, d.a, 5, activity=d.x[t])
        q = r.orders["square_blend"]
        require(len(q) == 5 and not set(mask).intersection(q), "Disclosure overlap")
        rows.append(i)
        picks.append(q)
        masks.append(mask)
        seen.append(visible[0] if visible else -1)
        maxima.append(weights.max())
        exposed.append(bool((d.g[t] == d.g[i]).any()))
    hidden = truth[rows].copy()
    if rows:
        np.put_along_axis(hidden, np.asarray(masks, dtype=int), False, axis=1)
    return SimpleNamespace(
        rows=np.array(rows, int),
        truth=hidden,
        q=np.asarray(picks, int).reshape(-1, 5),
        j=np.array(seen, int),
        maximum=np.array(maxima),
        same=np.array(exposed, bool),
    )


def summary(r, ix=slice(None)):
    return summarize(r.truth[ix], r.q[ix])


def benchmark(panel, morgan=False):
    d = study_data(panel, morgan)
    sim = d.mg if morgan else d.sim
    base = replay(d, sim, d.fold)
    d5 = replay(d, sim, d.fold, "D5")
    positive = replay(d, sim, d.fold, "D1+")
    require(np.array_equal(positive.truth, d5.truth[positive.rows]), "D1+ mask mismatch")
    regimes = {
        "D1": summary(base),
        "D0": summary(replay(d, sim, d.fold, "D0")),
        "D5": summary(d5),
        "D1+": summary(positive),
        "D5_positive_subset": summary(d5, positive.rows),
        "EGFR": summary(replay(d, sim, d.fold, "EGFR")),
    }
    thresholds = {}
    for key, groups in d.groups.items():
        split = assign(groups, 5)
        live = base if key == "060" else replay(d, sim, split)
        held = base if key == "060" else replay(d, sim, split, fixed=base.j)
        require(np.array_equal(held.truth, base.truth), "Incompatible outcome masks")
        a, b, c = [summary(z)["hits"][-1] for z in (base, held, live)]
        thresholds[key] = dict(
            groups=len(np.unique(groups)),
            changed_disclosures=int((live.j != base.j).sum()),
            dynamic=summary(live),
            transported=summary(held),
            training_net=b - a,
            disclosure_net=c - b,
            KIT=summary(replay(d, sim, split, "KIT")),
            PLK1=summary(replay(d, sim, split, "PLK1")),
        )
    svc = replay(d, sim, d.fold, fixed=base.j, service=True)
    flags = base.maximum < 0.30
    return dict(
        protocol="PKIS1 development 0.5.3",
        independent=False,
        probability=None,
        representation="chiral_morgan" if morgan else "supplied",
        regimes=regimes,
        thresholds=thresholds,
        uncertainty=paired(_found(base.truth, base.q).any(1), d.g),
        support=dict(
            below_030=summary(base, flags),
            at_least_030=summary(base, ~flags),
            unsupported=int((base.maximum <= 0).sum()),
        ),
        service=dict(
            all=summary(svc),
            same_component=summary(svc, svc.same),
            absent_component=summary(svc, ~svc.same),
            grouped_on_same=summary(base, svc.same),
            grouped_on_absent=summary(base, ~svc.same),
        ),
    )
