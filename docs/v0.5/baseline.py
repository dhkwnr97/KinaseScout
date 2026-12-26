"""Capture immutable CLI/stdio fixtures and the exact selections of the tagged replay."""

import argparse
import asyncio
import json
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import mcp
import numpy as np
from mcp.client.stdio import stdio_client

from kinasescout import policies, reference
from kinasescout.research import profile_replay as replay
from kinasescout.research.inputs import require, sha, token, verify


def save(path, obj):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(obj, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def ordered(panel):
    """Observe the original selectors without changing rankings or using hidden outcomes."""
    rank, top = replay.rank, replay.top
    rows = []

    def capture_rank(hits, sim, visible, candidates, assays, budget, **kwargs):
        result = rank(hits, sim, visible, candidates, assays, budget, **kwargs)
        require(budget == 5, "Unexpected D5 abstention")
        rows.append(
            {"observed": sorted(map(int, visible)), replay.BASE: result.orders[replay.BASE]}
        )
        return result

    def capture_top(*args):
        picks = top(*args)
        row = rows[-1]
        row[replay.POLICIES[len(row) - 2]] = picks
        return picks

    with patch.object(replay, "rank", capture_rank), patch.object(replay, "top", capture_top):
        result = replay.replay(panel)
    groups = policies.components(panel.similarity, 0.60)
    for row, i in zip(rows, np.argsort(groups, kind="stable"), strict=True):
        for key in (replay.BASE, *replay.POLICIES):
            require(len(set(row[key]) - set(row["observed"])) == 5, "Invalid D5 selection")
        row["compound"] = panel.compounds[i]
    return result, rows


async def interfaces(folder, path, cid):
    base = ["--reference", str(path)] if cid else ["--toy"]
    case = folder / "inputs" / (cid or "toy")
    out = folder / (cid or "toy")
    module = ["-m", "kinasescout"]

    def cli(command, *args):
        return json.loads(
            subprocess.check_output(
                [sys.executable, *module, command, *base, "--input", str(case), *args]
            )
        )

    cli("init", *(["--reference-id", cid] if cid else []))
    if cid == "11959682":
        with (case / "observations.csv").open("a", encoding="utf-8", newline="") as stream:
            stream.write("query,AKT2,1,91.13,PKIS1-processed,1\n")
    scan = cli("inspect")
    job = cli("run", "--expected-id", scan["input_id"], "--out", str(out / "cli"))
    params = mcp.StdioServerParameters(
        command=sys.executable,
        args=[*module, "mcp", *base, "--root", str(case.parent), "--output-root", str(out / "mcp")],
    )
    async with stdio_client(params) as pipes, mcp.ClientSession(*pipes) as session:
        await session.initialize()
        inspect = await session.call_tool("inspect_input", {"relative_dir": case.name})
        require(
            not inspect.isError and inspect.structuredContent["input_id"] == scan["input_id"],
            "CLI/stdio inspection mismatch",
        )
        answer = await session.call_tool("run_analysis", {"input_id": scan["input_id"]})
        require(not answer.isError, "stdio run failed")
        response = answer.structuredContent
    picks = job["selected"][job["default_policy"]]
    require(
        picks == response["selected"] and job["assay_plan"] == response["assay_plan"],
        "CLI/stdio recommendation mismatch",
    )
    require(job["assay_plan"]["batch_probability"] is None, "Unexpected probability")
    if cid == "11959682":
        require(all("AKT2" not in items for items in job["selected"].values()), "AKT2 repeated")
    for record in (job, response):
        record.pop("run_id")
    job.pop("report")
    return {"cli": job, "mcp": response, "inspect": scan}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("reference", "audit", "run"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    panel = reference.load(args.reference)
    audit = verify(args.audit)
    require(
        panel.hashes == audit["reference"] == reference.HASHES and audit["order"] == panel.assays,
        "Reference or order mismatch",
    )
    run = args.run.resolve()
    official = json.loads((run / "baseline-fixed040.json").read_bytes())
    for key, expected in {
        "fixed040": (366, 131, 90, 91, 88),
        "supplied90": (323, 113, 43, 38, 39),
        "morgan90": (323, 113, 41, 37, 36),
    }.items():
        entry = official[key]
        observed = (
            entry["compounds"],
            entry["eligible"],
            *(entry["success"][k] for k in (replay.BASE, *replay.POLICIES)),
        )
        require(observed == expected and entry["sha256"] == panel.hashes, key)
    split = dict(
        assays=panel.assays,
        compounds=panel.compounds,
        assay_order_hash=token(panel.assays),
        reference=panel.hashes,
        audit=sha(args.audit / "manifest.json"),
        protocol=sha(run / "protocol.md"),
        author=audit["primary"]["groups"],
        d5_component=policies.components(panel.similarity, 0.60).tolist(),
        regime="D5",
        policy=replay.BASE,
        seed=official["fixed040"]["seed"],
    )
    save(run / "splits_manifest.json", split)
    folder = run / "fixtures"
    folder.mkdir()
    fixtures = {
        key or "toy": asyncio.run(interfaces(folder, args.reference.resolve(), key))
        for key in ("11959682", "16236469", "")
    }
    save(folder / "expected.json", fixtures)
    digests = []
    for repeat in (1, 2):
        result, rows = ordered(panel)
        require(result == official["fixed040"], "Tagged aggregate changed")
        path = run / f"ordered-{repeat}.json"
        save(path, rows)
        digests.append(sha(path))
        print(repeat, len(rows), digests[-1], flush=True)
    require(digests[0] == digests[1], "Selection order drift")


if __name__ == "__main__":
    main()
