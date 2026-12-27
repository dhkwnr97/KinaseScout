"""Descriptive stress tests. The product always uses the original 90% labels."""

import argparse
import json
from collections import Counter
from dataclasses import replace
from pathlib import Path

import numpy as np
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

from kinasescout import chemistry, policies, reference
from kinasescout.research.inputs import REF, require


def same(a):
    x = np.asarray(a)
    return x[:, None] == x[None, :]


def split(edges):
    g = policies.components(edges, 1.0)
    keys, counts = np.unique(g, return_counts=True)
    sizes = np.zeros(5, int)
    assign = {}
    for i in np.lexsort((keys, -counts)):
        k = int(np.argmin(sizes))
        assign[keys[i]] = k
        sizes[k] += counts[i]
    fold = np.array([assign[v] for v in g])
    require(sizes.min() > 0 and not (edges & ~same(fold)).any(), "invalid grouping")
    return fold, len(keys)


def replay(x, ids, names, sim, fold, cut=0.9, drop=()):
    # Fixed at the 90% endpoint even for label-perturbation experiments.
    allow = ~np.isin(ids, drop)
    orders = {}
    hits = {}
    for f in range(5):
        train = np.flatnonzero((fold != f) & allow)
        t = train[np.argsort(ids[train])]
        a = x[t]
        known = np.lexsort((names, -(a >= 0.9).mean(axis=0)))[0]
        candidates = [i for i in range(len(names)) if i != known]
        labels = a >= cut
        base = labels.mean(axis=0)
        related = labels[labels[:, known]]
        positive = (related.sum(axis=0) + base) / (len(related) + 1)
        for i in np.flatnonzero((fold == f) & allow):
            w = sim[i, t]
            ix = np.argsort(-w, kind="stable")[:5]
            ix = ix[w[ix] > 0]
            require(len(ix) > 0, "no support")
            q = np.average(a[ix] ** 2, axis=0, weights=w[ix])
            c = positive if x[i, known] >= cut else base
            order = np.lexsort((names, -(q + c)))
            picks = order[order != known][:5].tolist()
            if cut == 0.9:
                r = policies.rank(
                    labels, w, {known: x[i, known] >= 0.9}, candidates, names, 5, activity=a
                )
                require(picks == r.orders["square_blend"], "formula discrepancy")
            orders[ids[i]] = (int(known), *picks)
            hits[ids[i]] = bool((x[i, picks] >= 0.9).any())
    return orders, hits


def main(out):
    ledger = json.loads((out / "structures.json").read_text(encoding="utf8"))
    p = reference.load(Path(REF))
    require([r["id"] for r in ledger] == p.compounds, "ID alignment")
    rows = [r for r in ledger if r["author"]]
    ids = np.array([r["id"] for r in rows])
    idx = [p.compounds.index(k) for k in ids]
    require(len(idx) == 323, "population")
    names = np.array(p.assays)
    x = p.activity[idx]
    sims = {"supplied": p.similarity[np.ix_(idx, idx)]}
    for key in ("reference", "source"):
        structures = {r["id"]: r[key]["smiles"] for r in ledger}
        matrix = chemistry.morgan(replace(p, structures=structures), structures[ids[0]])[0]
        sims[key] = matrix[np.ix_(idx, idx)]
    m = sims["reference"]
    shared = same([r["author"] for r in rows]) | same(
        [r["reference"]["connectivity"] for r in rows]
    )
    scaffold = [MurckoScaffoldSmiles(smiles=r["reference"]["parent"]) or r["id"] for r in rows]
    primary = shared | (m >= 0.60 - 1e-11)
    fold, n = split(primary)
    require(n == 29, "group drift")
    primary_orders, primary_hits = replay(x, ids, names, sims["supplied"], fold)

    def compare(mat, assignment=fold, **kw):
        orders, hits = replay(x, ids, names, mat, assignment, **kw)
        return dict(
            n=len(hits),
            hits=sum(hits.values()),
            wins=sum(hits[k] and not primary_hits[k] for k in hits),
            losses=sum(primary_hits[k] and not hits[k] for k in hits),
            changed=sum(orders[k] != primary_orders[k] for k in hits),
            changed_anchor=sum(orders[k][0] != primary_orders[k][0] for k in hits),
        )

    results = {"split": {}, "representations": {}, "label_stress": {}}
    for title, edges in (
        ("0.50", shared | (m >= 0.50 - 1e-11)),
        ("0.60", primary),
        ("0.70", shared | (m >= 0.70 - 1e-11)),
        ("scaffold", primary | same(scaffold)),
    ):
        assignment, count = split(edges)
        results["split"][title] = dict(groups=count, **compare(sims["supplied"], assignment))
    for name, sim in sims.items():
        nearest = np.where(~same(fold), sim, 0).max(1)
        results["representations"][name] = dict(
            median=float(np.median(nearest)),
            max=float(nearest.max()),
            cross_ge60=int((nearest >= 0.6 - 1e-11).sum()),
            **compare(sim),
        )
    alt = [replay(x, ids, names, sims[k], fold) for k in ("reference", "source")]
    results["source_vs_reference_morgan"] = dict(
        pairs=int(np.triu(sims["source"] != m, 1).sum()),
        changed=sum(alt[0][0][k] != alt[1][0][k] for k in ids),
        different_outcomes=sum(alt[0][1][k] != alt[1][1][k] for k in ids),
    )
    for cut in (0.89, 0.91):
        results["label_stress"][str(cut)] = dict(
            flipped_labels=int(((x >= cut) != (x >= 0.90)).sum()),
            **compare(sims["supplied"], cut=cut),
        )
    special = [r["id"] for r in rows if r["status"] == "salt_stereochemistry_unresolved"]
    require(len(special) == 2, "salt cases")
    results["without_two"] = {k: compare(sims[k], drop=special) for k in ("supplied", "reference")}
    results["links"] = dict(Counter(r["status"] for r in ledger))
    results["eligible_links"] = dict(Counter(r["status"] for r in rows))
    require(
        sum(primary_hits.values()) == 52
        and results["representations"]["reference"]["hits"] == 50
        and results["representations"]["reference"]["changed"] == 217,
        "primary replay",
    )
    print(json.dumps(results, indent=2))
    (out / "sensitivity.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    main(ap.parse_args().out)
