"""Offline paired evaluation. The inference service has no access to this module."""

from collections import Counter

import numpy as np

from ..policies import components, rank
from ..profiles import (
    UnsupportedProfile,
    _folds,
    baseline_scores,
    compare,
    expit,
    logistic,
    prepare,
)
from ..selectors import top
from .bayesian import DRAWS, HARM, SEED, paired

BASE = "square_blend"
POLICIES = ("anchor_stack", "twin")


def _mask(x, assays):
    order = np.lexsort((assays, -(x >= 0.90).mean(axis=0)))
    return sorted(order[:5]), sorted(order[5:], key=assays.__getitem__)


def _calibrator(x, kernel, groups, assays):
    """Learn a batch-event diagnostic from inner predictions on all training rows."""
    features = np.empty((len(x), 2))
    event = np.empty(len(x), bool)
    try:
        folds = _folds(groups)
        for fold in range(4):
            test = folds == fold
            train = ~test
            o, u = _mask(x[train], assays)
            sim = kernel[np.ix_(test, train)]
            base = baseline_scores(x[train], sim, o, x[np.ix_(test, o)])[:, u]
            idx = np.argsort(-base, axis=1, kind="stable")[:, :5]
            scores = np.take_along_axis(base, idx, axis=1)
            features[test] = np.column_stack((scores[:, 0], scores.mean(axis=1)))
            measured = np.take_along_axis(x[np.ix_(test, u)], idx, axis=1)
            event[test] = (measured >= 0.90).any(axis=1) & (sim.max(axis=1) > 0)
        rate = (event.sum() + 0.5) / (len(x) + 1)
        try:
            beta = logistic(features, event)
        except UnsupportedProfile:
            beta = np.array([np.log(rate / (1 - rate)), 0, 0])
        return beta, rate
    except UnsupportedProfile:
        return None


def _calibration(rows):
    if not rows:
        return {"n": 0}
    p, rate, truth = np.asarray(rows).T
    bins = np.minimum((10 * p).astype(int), 9)
    gaps = np.bincount(bins, weights=p - truth)
    return dict(
        n=len(p),
        mean_prediction=float(p.mean()),
        observed=float(truth.mean()),
        brier=float(np.mean((p - truth) ** 2)),
        constant_brier=float(np.mean((rate - truth) ** 2)),
        ece10=float(np.abs(gaps).sum() / len(p)),
    )


def replay(panel, *, series=None, author_only=False):
    """Reveal five training-prevalence leaders and use identical budgets and masks.

    Optional series labels join chemical components transitively. The author-only
    sensitivity analysis instead uses the original 0.3.1 audited group definition.
    """
    x, sim, assays = panel.activity, panel.similarity, panel.assays
    if x is None or len(assays) < 10:
        raise ValueError("The replay requires a continuous panel with at least ten assays.")
    if author_only and series is None:
        raise ValueError("Author groups are required.")
    group = components(sim, 0.60)
    if series is not None:
        labels = np.asarray(series, str)
        if labels.shape != group.shape or (labels == "").any():
            raise ValueError("Expected one nonempty series per compound.")
        group = (
            labels if author_only else components(np.maximum(sim, labels[:, None] == labels), 0.60)
        )
    if len(np.unique(group)) < 2:
        raise ValueError("At least two independent holdout groups are required.")
    found = {key: np.zeros(len(x), bool) for key in (BASE, *POLICIES)}
    eligible = np.zeros(len(x), bool)
    fallback = {key: Counter() for key in POLICIES}
    changed = Counter()
    diagnostics = []
    for g in np.unique(group):
        train = np.flatnonzero(group != g)
        train = train[np.argsort(np.asarray(panel.compounds)[train])]
        ref, kernel, groups = x[train], sim[np.ix_(train, train)], group[train]
        o, u = _mask(ref, assays)
        anchor = prepare(ref, kernel, groups, o, u)
        calibration = _calibrator(ref, kernel, groups, assays)
        for i in np.flatnonzero(group == g):
            similarity = sim[i, train]
            visible = dict(zip(o, x[i, o], strict=True))
            binary = {j: value >= 0.9 for j, value in visible.items()}
            budget = 5 if similarity.any() else 0
            ranked = rank(panel.hits[train], similarity, binary, u, assays, budget, activity=ref)
            baseline = ranked.orders[BASE]
            choices = {BASE: baseline}
            for name in POLICIES:
                if not budget:
                    fallback[name]["insufficient_support"] += 1
                    choices[name] = []
                    continue
                result = compare(name, ranked, ref, similarity, visible, u, anchor)
                if result.reason:
                    fallback[name][result.reason] += 1
                choices[name] = top(result.scores, assays, u, budget)
                changed[name] += int(set(choices[name]) != set(baseline))
            # Only after all selections are fixed may a hidden outcome enter evaluation.
            eligible[i] = panel.hits[i, u].any()
            for name, picks in choices.items():
                found[name][i] = panel.hits[i, picks].any()
            if calibration is not None:
                beta, rate = calibration
                scores = ranked.scores[BASE][baseline]
                p = expit(beta @ [1, scores[0], scores.mean()]) if budget else 0
                diagnostics.append((p, rate, found[BASE][i]))
    return dict(
        protocol="training-top-five",
        threshold=None if author_only else 0.60,
        split="author" if author_only else ("union" if series is not None else "similarity"),
        sha256=panel.hashes,
        compounds=len(x),
        eligible=int(eligible.sum()),
        groups=len(np.unique(group)),
        assays=len(assays),
        success={k: int(v.sum()) for k, v in found.items()},
        bootstrap_draws=DRAWS,
        seed=SEED,
        harm_margin=HARM,
        comparisons={
            name: dict(
                all=paired(found[BASE], found[name], group),
                eligible=paired(found[BASE][eligible], found[name][eligible], group[eligible]),
                changed_sets=changed[name],
                fallback=dict(fallback[name]),
            )
            for name in POLICIES
        },
        calibration=_calibration(diagnostics),
    )
