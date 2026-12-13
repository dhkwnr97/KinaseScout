"""Paired fixed-prediction summaries and predeclared release decisions."""

import numpy as np


def effects(base, trial, groups):
    d = np.subtract(np.asarray(trial, int), np.asarray(base, int))
    ids, inv, n = np.unique(groups, return_inverse=True, return_counts=True)
    sums = np.bincount(inv, weights=d)
    rng = np.random.Generator(np.random.PCG64(20261212))
    draws = rng.integers(len(n), size=(10000, len(n)))

    def ci(values):
        return np.percentile(100 * values, [2.5, 97.5]).tolist()

    drop = {str(k): int(d.sum() - v) for k, v in zip(ids, sums, strict=True)}
    return dict(
        wins=int((d > 0).sum()),
        losses=int((d < 0).sum()),
        net=int(d.sum()),
        both_hit=int(np.logical_and(base, trial).sum()),
        both_miss=int(np.logical_not(np.logical_or(base, trial)).sum()),
        delta_pp=float(d.mean() * 100),
        macro_pp=float((sums / n).mean() * 100),
        ci95=ci(sums[draws].sum(1) / n[draws].sum(1)),
        macro_ci95=ci((sums / n)[draws].mean(1)),
        drop_net=drop,
        dependent=bool(d.sum() > 0 and min(drop.values()) <= 0),
        outside_four=int(
            sum(
                v
                for k, v in zip(ids, sums, strict=True)
                if str(k)[:2] not in {"10", "05", "03", "07"}
            )
        ),
    )


def decide(summary, modules, optional):
    decisions = []

    def add(space, name, status, reason, value=None, against="square_blend"):
        decisions.append(
            dict(
                space=space,
                module=name,
                status=status,
                success=value,
                against=against,
                reason=reason,
            )
        )

    for space in ["supplied90", "morgan90"]:
        if space not in summary:
            add(space, "core", "blocked", "Incomplete source alignment")
            continue
        section = summary[space]
        full = summary["union60"]["methods"]
        methods = section["methods"]
        for key, row in methods.items():
            if key in ("square_blend", "blend"):
                continue
            n = row["success"]
            if key == "proxy_onehot":
                null = section["permutations"].get("proxy", {})
                add(
                    space,
                    key,
                    "inconclusive",
                    f"Unverified proxy. Net {row['net']:+d} vs required +7, family {methods['proxy_family']['success']}, permutation q95 {null.get('q95')}, union {full[key]['success']}/366 vs 91.",
                    n,
                    "square_blend,proxy_family,permutation95",
                )
            elif key == "gnn":
                controls = ["morgan_ridge", "fp_mlp", "random_graph", "direct_graph"]
                tests = [row] + [row["vs_" + c] for c in controls]
                ok = all(t["net"] >= 7 and t["macro_pp"] > 0 for t in tests) and all(
                    full[key]["success"] >= full[a]["success"] for a in controls + ["square_blend"]
                )
                add(
                    space,
                    key,
                    "passed_internal" if ok else "rejected",
                    "Require all matched controls and union floor",
                    n,
                    ",".join(["square_blend", *controls]),
                )
            elif key == "esm_pocket":
                controls = ["pocket_onehot", "esm_domain"]
                tests = [row] + [row["vs_" + a] for a in controls]
                null = section["permutations"].get("esm", {})
                status = "inconclusive"
                if null.get("count", 0) >= 100:
                    ok = (
                        all(t["net"] >= 7 and t["macro_pp"] > 0 for t in tests)
                        and all(
                            full[key]["success"] >= full[a]["success"]
                            for a in controls + ["square_blend"]
                        )
                        and n > null["q95"]
                    )
                    status = "passed_internal" if ok else "rejected"
                add(
                    space,
                    key,
                    status,
                    "Require matched-mask gains and shuffle superiority",
                    n,
                    "square_blend,pocket_onehot,esm_domain,permutation95",
                )
            elif key == "greedy":
                tests = [row, row["vs_marginal"]]
                ok = all(t["net"] >= 7 and t["macro_pp"] > 0 for t in tests) and all(
                    full[key]["success"] >= full[a]["success"] for a in ("marginal", "square_blend")
                )
                add(
                    space,
                    key,
                    "passed_internal" if ok else "rejected",
                    "Require +7 and positive macro vs both, no union loss",
                    n,
                    "marginal,square_blend",
                )
            elif key == "pocket_onehot":
                controls = ["pocket_" + k for k in ["empirical", "identity", "family", "mask"]]
                null = section["permutations"].get("pocket", {})
                status = "inconclusive"
                if null.get("count", 0) >= 100:
                    ok = (
                        row["net"] >= 7
                        and row["macro_pp"] > 0
                        and full[key]["success"] >= 91
                        and n > max(methods[k]["success"] for k in controls)
                        and n > null["q95"]
                    )
                    status = "passed_internal" if ok else "rejected"
                add(
                    space,
                    key,
                    status,
                    "Require +7, positive macro, union >=91 and superiority over all structural controls",
                    n,
                    ",".join(["square_blend", *controls, "permutation95"]),
                )
            else:
                add(
                    space,
                    key,
                    "inconclusive" if key.startswith("proxy_") else "rejected",
                    "Unverified construct proxy, exploratory only"
                    if key.startswith("proxy_")
                    else "Control only, no promotion rule",
                    n,
                )
        if "core" in modules and "pocket_onehot" not in methods:
            add(space, "pocket_onehot", "blocked", "No verified construct with eligible pocket")
    for name, reason in optional.items():
        if name in modules and reason:
            add("both", name, "inconclusive" if reason == "budget exceeded" else "blocked", reason)
    return decisions
