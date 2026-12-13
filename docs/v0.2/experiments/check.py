"""Check frozen design outputs and deterministic control behavior. No external outcomes."""

import csv
from collections import Counter
from pathlib import Path

import numpy as np
import probe

from kinasescout import reference


def flip(values):
    # Conditional sensitivity only. Enumeration is not a justification of exchangeability.
    mass = Counter({0: 1})
    for net in values:
        if not net:
            continue
        previous = mass
        mass = Counter()
        for key, n in previous.items():
            mass[key + net] += n
            mass[key - net] += n
    return sum(n for key, n in mass.items() if abs(key) >= abs(sum(values))) / sum(mass.values())


def controls():
    folder = Path("data/raw/informers-1.0.2/data")
    p = reference.load(folder)
    a = probe.read_matrix(folder, p)
    g = probe.policies.components(p.similarity, 0.60)
    tr = np.flatnonzero(g != g[0])
    tr = tr[np.argsort(np.array(p.compounds)[tr])]
    s = p.similarity[0, tr]
    labels = np.array(p.assays)
    t = a[tr]
    order = np.lexsort((labels, -(t >= 0.9).mean(0)))
    observed, candidates = order[:5], order[5:]
    y = np.hstack((t**2, t >= 0.9))
    k = p.similarity[np.ix_(tr, tr)]
    center = y.mean(0)
    pred = np.array(np.split(center + s @ np.linalg.solve(k + 0.1 * np.eye(len(k)), y - center), 2))
    adj = probe.residual_operator(k, g[tr], t**2, observed)

    def get(x, perm):
        inverse = np.argsort(perm)
        o, c = inverse[observed], inverse[candidates]
        r = probe.recommend(
            t[:, perm],
            s,
            {},
            o,
            x[observed],
            c,
            labels[perm].tolist(),
            *pred[:, perm],
            adj[:, perm],
        )
        return {key: perm[v[:5]].tolist() for key, v in r.items()}

    same = np.arange(len(labels))
    ref = get(a[0], same)
    changed = a[0].copy()
    changed[candidates] = 1 - changed[candidates]
    assert ref == get(changed, same)
    assert ref == get(a[0], np.random.default_rng(114).permutation(same))
    assert np.isclose(flip([1, 1, 1, 1]), 0.125)


if __name__ == "__main__":
    controls()
    out = Path("docs/v0.2/experiments/run")

    def read(name):
        with (out / name).open(encoding="utf8") as f:
            return list(csv.DictReader(f))

    results = read("results.csv")
    groups = read("groups.csv")
    rows = []
    assert len(results) == 135 and len({(a["split"], a["policy"]) for a in results}) == 135
    for key in ["sup60", "mg60", "sup50", "union60", "murcko"]:
        z = [int(r["mix_net"]) for r in groups if r["split"] == key]
        policies = {r["policy"]: r for r in results if r["split"] == key}
        assert len(policies) == 27
        assert sum(z) == int(policies["square_blend"]["success"]) - int(
            policies["blend"]["success"]
        )
        rows.append(
            dict(
                split=key,
                nonzero=sum(v != 0 for v in z),
                net=sum(z),
                descriptive_p=round(flip(z), 8),
            )
        )
    probe.save_csv(out, "sign_sensitivity.csv", rows)
    assert all(
        int(r["success"]) == 90
        for r in results
        if r["split"] in ("sup60", "mg60") and r["policy"] == "square_blend"
    )
    assert [r["n_first_80pct"] for r in read("power.csv")] == [
        "463",
        "920",
        "1362",
        "337",
        "498",
        "658",
    ]
    assert len(read("shape.csv")) == 12
    assert len(read("dose.csv")) == 8
    assert len(read("source_sensitivity.csv")) == 15
    assert len(read("sensitivity.csv")) == 60
    print("Reconciliation, assay order, hidden-label boundary and power checks passed.")
