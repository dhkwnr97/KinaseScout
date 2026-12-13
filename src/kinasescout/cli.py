"""Command-line entry point. All non-server commands return JSON on success."""

import argparse
import csv
import json
from importlib.metadata import version
from pathlib import Path

from . import reference, service
from .benchmark import fixed_panel, pilot
from .evaluate import evaluate


def parser() -> argparse.ArgumentParser:
    root = argparse.ArgumentParser(
        prog="kinasescout", description="Prioritize follow-up kinase assays."
    )
    root.add_argument("--version", action="version", version=version("kinasescout"))
    commands = root.add_subparsers(dest="command", required=True)
    download = commands.add_parser("fetch", help="Fetch three pinned public PKIS1 files.")
    download.add_argument("--dest", type=Path, required=True)
    bench = commands.add_parser("benchmark", help="Replay the held-out PKIS1 pilot.")
    bench.add_argument("--reference", type=Path, required=True)
    bench.add_argument(
        "--scenario",
        choices=("pilot", "fixed", "fixed-morgan", "fixed-strict", "fixed-union"),
        default="pilot",
    )
    evaluate_cmd = commands.add_parser(
        "evaluate", help="Check a saved run against a separate truth CSV."
    )
    evaluate_cmd.add_argument("--run", type=Path, required=True)
    evaluate_cmd.add_argument("--truth", type=Path, required=True)
    for name, help_text in (
        ("init", "Create a new case."),
        ("inspect", "Validate a case."),
        ("run", "Write a new, immutable run."),
        ("mcp", "Start the local stdio server."),
    ):
        cmd = commands.add_parser(name, help=help_text)
        group = cmd.add_mutually_exclusive_group(required=True)
        group.add_argument("--toy", action="store_true", help="Use synthetic example data.")
        group.add_argument(
            "--reference", type=Path, help="Path to the pinned PKIS1 data directory."
        )
        if name == "mcp":
            cmd.add_argument("--root", type=Path, required=True)
            cmd.add_argument("--output-root", type=Path, required=True)
        else:
            cmd.add_argument("--input", type=Path, required=True, help="Case folder.")
        if name == "init":
            identity = cmd.add_mutually_exclusive_group()
            identity.add_argument("--reference-id", default="")
            identity.add_argument("--smiles", default="")
        if name == "run":
            cmd.add_argument("--out", type=Path, default=Path("runs"))
    return root


def dispatch(args):
    if args.command == "fetch":
        reference.fetch(args.dest)
        return {"reference": str(args.dest), "sha256": reference.HASHES}
    if args.command == "evaluate":
        return evaluate(args.run, args.truth)
    if args.command == "benchmark":
        panel = reference.load(args.reference)
        if args.scenario == "pilot":
            return pilot(panel)
        return fixed_panel(
            panel,
            rebuild=args.scenario == "fixed-morgan",
            threshold=0.50 if args.scenario == "fixed-strict" else 0.60,
            union=args.scenario == "fixed-union",
        )
    panel = reference.toy() if args.toy else reference.load(args.reference)
    if args.command == "init":
        service.initialize(args.input, panel, args.reference_id, args.smiles)
        return {"input": str(args.input), "reference": panel.version}
    if args.command == "inspect":
        return service.inspect(args.input, panel)
    if args.command == "mcp":
        from .connector import serve

        return serve(args.root, args.output_root, panel)
    run = service.run(args.input, panel, args.out)
    return {"report": str(args.out / run["run_id"] / "report.html"), **run}


def main() -> int:
    root = parser()
    args = root.parse_args()
    try:
        result = dispatch(args)
        if result is not None:
            print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, csv.Error, KeyError, OverflowError) as err:
        root.error(str(err))
    return 0
