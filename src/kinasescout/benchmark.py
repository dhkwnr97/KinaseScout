"""Retrospective benchmarks. No inference endpoint accepts hidden outcomes."""

from collections import defaultdict
from math import comb

import numpy as np

from .policies import components, rank
from .reference import Panel


def fixed_panel(
    panel: Panel, *, rebuild: bool = False, threshold: float = 0.60, union: bool = False
) -> dict:
    """Reveal five assays chosen using training rows alone, then choose five more."""
    matrix = panel.similarity
    representation = "Supplied similarities"
    if rebuild or union:
        from .chemistry import morgan

        if not panel.structures:
            raise ValueError("The Morgan simulation requires the pinned structures.")
        matrix, _, representation = morgan(panel, panel.structures[panel.compounds[0]])
    split_matrix = np.maximum(matrix, panel.similarity) if union else matrix
    group = components(split_matrix, threshold)
    z = np.zeros(len(group), bool)
    found = defaultdict(list)
    for i in range(len(group)):
        train = np.flatnonzero(group != group[i])
        train = train[np.argsort(np.asarray(panel.compounds)[train])]
        training = panel.hits[train]
        order = np.lexsort((panel.assays, -training.mean(axis=0)))
        observed = {j: bool(panel.hits[i, j]) for j in order[:5]}
        candidates = order[5:].tolist()
        weights = matrix[i, train]
        estimate = rank(
            training,
            weights,
            observed,
            candidates,
            panel.assays,
            5 if weights.any() else 0,
            activity=None if panel.activity is None else panel.activity[train],
        )
        truth = panel.hits[i]
        positives = int(truth[candidates].sum())
        z[i] = positives > 0
        for name, indices in estimate.orders.items():
            found[name].append(float(truth[indices].any()))
        found["random"].append(random_hit(len(candidates), positives, 5))
    delta = np.subtract(found["blend"], found["neighbor"])[z]
    comparison = {}
    if "square_blend" in found:
        diff = np.subtract(found["square_blend"], found["blend"])
        comparison["square_blend_vs_blend"] = {
            "yield_difference": float(diff.mean()),
            "yield_ci95": interval(diff, group) if len(np.unique(group)) >= 2 else None,
            "wins": int((diff > 0).sum()),
            "losses": int((diff < 0).sum()),
            "ties": int((diff == 0).sum()),
        }
    eligible_groups = len(np.unique(group[z]))
    return {
        "protocol": "training-top-five",
        "representation": representation,
        "sha256": panel.hashes,
        "threshold": threshold,
        "union_split": union,
        "success": {k: int(sum(v)) for k, v in found.items() if k != "random"},
        **comparison,
        "compounds": len(z),
        "eligible": int(z.sum()),
        "groups": len(np.unique(group)),
        "eligible_groups": eligible_groups,
        "candidate_count": len(panel.assays) - 5,
        "yield": {k: float(np.mean(v)) for k, v in found.items()},
        "hit_at_5": {
            k: float(np.array(v)[z].mean()) if z.any() else None for k, v in found.items()
        },
        "blend_minus_neighbor": float(delta.mean()) if z.any() else None,
        "interval": interval(delta, group[z]) if eligible_groups >= 2 else None,
        "better_worse_tied": [
            int((delta > 0).sum()),
            int((delta < 0).sum()),
            int((delta == 0).sum()),
        ],
        "bootstrap_draws": 10000,
        "seed": 20261212,
    }


def random_hit(u: int, h: int, k: int) -> float:
    """Chance of at least one positive in a uniform sample without replacement."""
    if not (0 <= k <= u and 0 <= h <= u):
        raise ValueError("Invalid population, hit count or budget.")
    return 1 - comb(u - h, k) / comb(u, k)


def interval(delta: np.ndarray, groups: np.ndarray) -> list[float]:
    """Paired cluster bootstrap over fixed predictions, weighted by compound."""
    unique, inverse, counts = np.unique(groups, return_inverse=True, return_counts=True)
    sums = np.bincount(inverse, weights=delta)
    draws = np.random.default_rng(20261212).integers(len(unique), size=(10000, len(unique)))
    differences = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
    return np.percentile(differences, [2.5, 97.5]).tolist()


def replay(panel: Panel, eligible: np.ndarray, threshold: float) -> dict:
    group = components(panel.similarity, threshold)
    results = defaultdict(list)
    for i in eligible:
        train = group != group[i]
        truth = panel.hits[i]
        positives = np.flatnonzero(truth)
        per_mask = defaultdict(list)
        for visible in positives:
            candidates = [j for j in range(len(truth)) if j != visible]
            prediction = rank(
                panel.hits[train],
                panel.similarity[i, train],
                {int(visible): True},
                candidates,
                panel.assays,
                5,
                pilot=True,
            )
            for policy, indices in prediction.orders.items():
                per_mask[policy].append(truth[indices].any())
        for name, values in per_mask.items():
            results[name].append(float(np.mean(values)))
        results["random"].append(random_hit(len(truth) - 1, len(positives) - 1, 5))
    delta = np.subtract(results["blend"], results["neighbor"])
    unique, sizes = np.unique(group, return_counts=True)
    return {
        "threshold": threshold,
        "groups": len(unique),
        "test_groups": len(np.unique(group[eligible])),
        "largest_group": int(sizes.max()),
        "max_cross_similarity": float(panel.similarity[group[:, None] != group].max()),
        "hit_at_5": {k: float(np.mean(v)) for k, v in results.items()},
        "blend_minus_neighbor": float(delta.mean()),
        "interval": interval(delta, group[eligible]),
        "better_worse_tied": [
            int((delta > 0).sum()),
            int((delta < 0).sum()),
            int((delta == 0).sum()),
        ],
    }


def pilot(panel: Panel) -> dict:
    if panel.version != "pkis1-p0":
        raise ValueError("P0 requires the pinned PKIS1 reference.")
    totals = panel.hits.sum(axis=1)
    eligible = np.flatnonzero(totals >= 2)
    return {
        "protocol": "P0",
        "compounds": len(totals),
        "assays": len(panel.assays),
        "counts": [int((totals == 0).sum()), int((totals == 1).sum()), len(eligible)],
        "masks": int(totals[eligible].sum()),
        "sha256": panel.hashes,
        "seed": 20261212,
        "bootstrap_draws": 10000,
        "splits": [replay(panel, eligible, t) for t in (0.60, 0.50)],
    }
