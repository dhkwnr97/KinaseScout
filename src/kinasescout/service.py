"""Shared inspection and inference service for local clients."""

import csv
import io
import json
import platform
import tempfile
import uuid
from importlib.metadata import version
from pathlib import Path

import numpy as np

from .bundle import bind, correct
from .case import Case, initialize, read
from .chemistry import morgan
from .policies import components, rank
from .reference import Panel, digest
from .report import render

__all__ = ["initialize", "inspect", "run"]


def _prepare(
    folder: Path, panel: Panel, policy=None, bundle=None
) -> tuple[Case, np.ndarray, np.ndarray, dict, tuple]:
    case = read(folder, panel)
    if case.smiles:
        matrix, sim, representation = morgan(panel, case.smiles)
    else:
        matrix = panel.similarity
        sim = matrix[panel.compounds.index(case.reference_id)]
        representation = "Synthetic" if panel.version == "toy-v1" else "Supplied ECFP4 distances"
    group = components(matrix, 0.60)
    blocked = np.unique(group[sim >= 0.60 - 1e-11])
    training = np.flatnonzero(~np.isin(group, blocked))
    training = training[np.argsort(np.asarray(panel.compounds)[training])]
    weights = sim[training]
    maximum = float(weights.max(initial=0))
    warnings = case.warnings.copy()
    if case.smiles:
        warnings.append("exploratory_morgan_space")
    if panel.version == "toy-v1":
        warnings.append("synthetic_example")
    if not case.candidates:
        status = "no_candidates"
    elif not maximum:
        status = "insufficient_support"
    elif maximum < case.minimum:
        status = "out_of_domain"
    elif len(case.candidates) < case.budget:
        status = "insufficient_candidates"
    else:
        status = "ok"
    summary = {
        "input_id": case.input_id,
        "reference": panel.version,
        "default_policy": "square_blend" if panel.activity is not None else "blend",
        "representation": representation,
        "concentration_uM": 1,
        "cutoff_pct": 90,
        "budget": case.budget,
        "min_similarity": case.minimum,
        "observed_count": len(case.observed),
        "candidate_count": len(case.candidates),
        "training_count": len(training),
        "max_similarity": maximum,
        "warnings": warnings,
        "status": status,
    }
    model = bind(panel, case, summary, policy, bundle)
    return case, training, weights, summary, (matrix, group, model)


def inspect(folder: Path, panel: Panel, *, policy=None, bundle=None) -> dict:
    return _prepare(folder, panel, policy, bundle)[3]


def run(
    folder: Path,
    panel: Panel,
    out: Path,
    *,
    expected_id: str | None = None,
    policy=None,
    bundle=None,
) -> dict:
    case, train, weights, summary, (matrix, group, model) = _prepare(folder, panel, policy, bundle)
    if expected_id is not None and summary["input_id"] != expected_id:
        raise ValueError("Input changed after inspection. Inspect it again.")
    lookup = {key: i for i, key in enumerate(panel.assays)}
    observed = {lookup[k]: v >= 90 for k, v in case.observed.items()}
    candidates = [lookup[k] for k in case.candidates]
    budget = case.budget if summary["status"] in ("ok", "insufficient_candidates") else 0
    selected = {name: [] for name in ("prevalence", "neighbor", "cohit", "blend", "coverage")}
    if panel.activity is not None:
        selected.update(square=[], square_blend=[])
    if not budget and model is not None:
        summary.update(
            effective_policy="square_blend",
            default_policy="square_blend",
            fallback_reason=summary["status"],
        )
    rows = []
    if budget:
        ranked = rank(
            panel.hits[train],
            weights,
            observed,
            candidates,
            panel.assays,
            budget,
            activity=None if panel.activity is None else panel.activity[train],
        )
        if model is not None:
            fractions = {lookup[k]: v / 100 for k, v in case.observed.items()}
            correct(
                ranked, summary, panel, model, train, matrix, group, fractions, candidates, budget
            )
            selected["pocket_onehot"] = []
        for method, indices in ranked.orders.items():
            for position, j in enumerate(indices, 1):
                key = panel.assays[j]
                selected[method].append(key)
                rows.append(
                    {
                        "compound_id": case.compound,
                        "assay_id": key,
                        "rank": position,
                        "policy": method,
                        "score": float(ranked.scores[method][j]),
                        "selected": True,
                        "neighbor_count": ranked.neighbors,
                        "max_similarity": summary["max_similarity"],
                        "status": summary["status"],
                        "reason_code": "marginal_gain" if method == "coverage" else "top_score",
                    }
                )
    picks = selected[summary["default_policy"]]
    nearest = np.sort(weights[weights > 0])[-5:]
    effective = float(nearest.sum() ** 2 / (nearest @ nearest)) if nearest.size else 0.0
    summary["assay_plan"] = {
        "ordered_assays": picks,
        "maximum_tests": len(picks),
        "goal": "one_additional_hit",
        "stop_at_inhibition_pct": 90 if picks else None,
        "effective_neighbors": effective,
        "training_count": len(train),
        "training_hits": {key: int(panel.hits[train, lookup[key]].sum()) for key in picks},
        "batch_probability": None,
    }
    run_id = uuid.uuid4().hex
    summary.update(
        {
            "run_id": run_id,
            "mode": "inference",
            "schema": 1,
            "compound_id": case.compound,
            "versions": {
                "kinasescout": version("kinasescout"),
                "numpy": np.__version__,
                "python": platform.python_version(),
            },
            "input_sha256": case.hashes,
            "reference_sha256": panel.hashes,
            "candidates": case.candidates,
            "excluded": case.excluded,
            "selected": selected,
            "selected_count": len(selected[summary["default_policy"]]),
            "observed_performance": None,
            "probability": None,
            "evidence": {
                f"E{i:03d}": {
                    "assay_id": k,
                    "inhibition_pct": v,
                    "source_id": case.sources[k],
                    "concentration_uM": 1,
                }
                for i, (k, v) in enumerate(case.observed.items(), 1)
            },
        }
    )
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer,
        fieldnames="compound_id assay_id rank policy score selected neighbor_count max_similarity status reason_code".split(),
    )
    writer.writeheader()
    writer.writerows(rows)
    artifacts = {
        "ranking.csv": buffer.getvalue().encode(),
        "report.html": render(summary, rows).encode(),
    }
    summary["files"] = {name: digest(data) for name, data in artifacts.items()}
    manifest = json.dumps(summary, sort_keys=True, indent=2, allow_nan=False).encode()
    artifacts["run.json"] = manifest
    artifacts["run.sha256"] = (digest(manifest) + "  run.json\n").encode()
    out.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out) as temp:
        stage = Path(temp) / "payload"
        stage.mkdir()
        for name, data in artifacts.items():
            (stage / name).write_bytes(data)
        stage.rename(out / run_id)
    return summary
