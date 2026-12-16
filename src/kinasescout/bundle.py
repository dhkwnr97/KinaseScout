"""Bind explicit policies to a case. External models require a release-pinned bundle."""

import json

import numpy as np

from .case import _unique
from .reference import digest
from .residuals import adjust, residuals, shrink
from .selectors import top

APPROVED = frozenset()
PROFILE_POLICIES = ("anchor_stack", "twin")


def bind(panel, case, summary, policy, bundle):
    base = summary["default_policy"]
    requested = base if policy is None else policy
    summary.update(requested_policy=requested, effective_policy=requested, fallback_reason=None)
    artifact = None
    if requested in PROFILE_POLICIES:
        if panel.activity is None or bundle is not None:
            raise ValueError("Profile policies require a continuous panel and no bundle.")
        from . import profiles  # noqa: F401

        summary["warnings"].append("experimental_profile_policy")
    elif requested == "pocket_onehot":
        if panel.activity is None or bundle is None or bundle.is_symlink() or not bundle.is_file():
            raise ValueError("A pinned pocket bundle and continuous panel are required.")
        data = bundle.read_bytes()
        sha = digest(data)
        if sha not in APPROVED:
            raise ValueError("Bundle is not approved for this release.")
        artifact = json.loads(data, object_pairs_hook=_unique)
        if (
            artifact["assays"] != panel.assays
            or artifact["reference"] != panel.hashes
            or artifact["space"] != ("morgan" if case.smiles else "supplied")
            or artifact["decision"] != "passed_internal"
            or not all(artifact[k] for k in ("mapping_sha256", "training_sha256", "model_sha256"))
        ):
            raise ValueError("Bundle context mismatch")
        summary["bundle_sha256"] = sha
    elif requested not in {base, "blend"} or bundle is not None:
        raise ValueError("Unsupported policy or bundle. No research policy is enabled by default.")
    if policy is not None:
        summary["input_id"] = digest(
            json.dumps([case.input_id, requested, summary.get("bundle_sha256")]).encode()
        )
    summary["default_policy"] = requested
    return artifact


def correct(ranked, summary, panel, model, train, matrix, group, fractions, candidates, budget):
    from .pockets import kernels

    seq = model["pockets"]
    ix = np.array([i for i, a in enumerate(panel.assays) if a in seq], int)
    reason = None
    if not fractions:
        reason = "no_observations"
    elif not set(ix).intersection(fractions) or not set(ix).intersection(candidates):
        reason = "insufficient_mapping"
    elif len(np.unique(group[train])) < 2:
        reason = "no_inner_groups"
    else:
        try:
            mean, cov = residuals(
                panel.activity[train] ** 2, matrix[np.ix_(train, train)], group[train]
            )
            gram = kernels([seq[panel.assays[j]] for j in ix], ["one"] * len(ix))["onehot"]
            cov[np.ix_(ix, ix)] = shrink(cov[np.ix_(ix, ix)], gram)
            chemical = adjust(ranked.scores["square"], mean, cov, fractions, mapped=ix)
            scores = (chemical + ranked.scores["cohit"]) / 2
            ranked.scores["pocket_onehot"] = scores
            ranked.orders["pocket_onehot"] = top(scores, panel.assays, candidates, budget)
        except np.linalg.LinAlgError:
            reason = "solver_failure"
    if reason:
        summary.update(
            default_policy="square_blend", effective_policy="square_blend", fallback_reason=reason
        )
