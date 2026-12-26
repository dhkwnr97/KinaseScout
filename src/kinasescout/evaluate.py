"""Evaluate a frozen case without changing it. Never register this as an MCP tool."""

import json
from pathlib import Path

from .case import percent, records
from .reference import digest


def frozen_run(folder: Path) -> dict:
    payload = (folder / "run.json").read_bytes()
    if (folder / "run.sha256").read_text().strip() != digest(payload) + "  run.json":
        raise ValueError("Run receipt mismatch.")
    run = json.loads(payload)
    for name in ("ranking.csv", "report.html"):
        if digest((folder / name).read_bytes()) != run["files"][name]:
            raise ValueError("Frozen output checksum mismatch.")
    return run


def evaluate(folder: Path, truth: Path) -> dict:
    run = frozen_run(folder)
    data = truth.read_bytes()
    rows = records(
        data.decode("utf-8-sig"),
        "compound_id assay_id inhibition_pct source_id".split(),
        "truth.csv",
    )
    labels = {}
    for n, r in enumerate(rows, 2):
        key = r["assay_id"]
        if (
            r["compound_id"] != run["compound_id"]
            or key not in run["candidates"]
            or not r["source_id"]
            or key in labels
        ):
            raise ValueError(f"Invalid, repeated or out-of-scope label at truth.csv row {n}.")
        labels[key] = percent(r["inhibition_pct"]) >= run["cutoff_pct"]

    def any_hit(keys):
        # An empty recommendation has no observable follow-up event.
        if not keys:
            return None
        if any(labels.get(k) for k in keys):
            return True
        return False if all(k in labels for k in keys) else None

    complete = len(labels) == len(run["candidates"])
    positive = any_hit(run["candidates"])
    report = {}
    for name, selected in run["selected"].items():
        hit = any_hit(selected)
        report[name] = {"hit": hit, "conditional_hit": hit if complete and positive else None}
    return {
        "run_id": run["run_id"],
        "truth_sha256": digest(data),
        "complete": complete,
        "measured": len(labels),
        "additional_positive": positive,
        "policies": report,
    }
