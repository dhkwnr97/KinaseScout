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
        choices=(
            "pilot",
            "fixed",
            "fixed-morgan",
            "fixed-strict",
            "fixed-union",
            "bayes",
            "robustness",
            "robustness-morgan",
        ),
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
        if name in ("run", "inspect"):
            cmd.add_argument(
                "--policy",
                help="Optional ranking policy. Experimental anchor_stack and twin require the bayes extra and continuous data.",
            )
            cmd.add_argument("--bundle", type=Path)
        if name == "run":
            cmd.add_argument("--expected-id")
        if name == "mcp":
            cmd.add_argument("--annotations", action="store_true")
    for name in ["audit-inputs", "prepare-targets", "study", "explain", "plugin"]:
        cmd = commands.add_parser(name)
        cmd.add_argument("--out", type=Path, required=True)
        if name in ("audit-inputs", "study"):
            cmd.add_argument("--protocol", type=Path, required=True)
        if name in ("audit-inputs", "plugin"):
            cmd.add_argument("--root", type=Path, required=True)
        if name in ("prepare-targets", "study"):
            cmd.add_argument("--audit", type=Path, required=True)
        if name in ("prepare-targets", "explain"):
            cmd.add_argument("--mapping", type=Path)
        if name == "prepare-targets":
            mode = cmd.add_mutually_exclusive_group()
            mode.add_argument("--offline", action="store_true")
            mode.add_argument("--allow-network", action="store_true")
            cmd.add_argument("--ids", type=Path)
            cmd.add_argument("--cache", type=Path)
        if name == "study":
            cmd.add_argument("--targets", type=Path, required=True)
            cmd.add_argument("--modules", default="core")
            cmd.add_argument("--esm-cache", type=Path)
            cmd.add_argument("--gnn-curation", type=Path)
            cmd.add_argument("--exploratory-proxy", action="store_true")
            cmd.add_argument("--reason", default="Initial locked replay")
        if name == "explain":
            cmd.add_argument("--run", type=Path, required=True)
            cmd.add_argument("--sites", type=Path)
            cmd.add_argument("--afk", type=Path)
        if name == "plugin":
            cmd.add_argument("--output-root", type=Path, required=True)
            options = cmd.add_mutually_exclusive_group(required=True)
            options.add_argument("--toy", action="store_true")
            options.add_argument("--reference", type=Path)
    return root


def dispatch(args):
    if args.command == "audit-inputs":
        from .research.inputs import audit

        r = audit(args.root, args.protocol, args.out)
        return dict(
            out=str(args.out),
            primary=r["primary"]["status"],
            n=r["primary"]["n"],
            external=r["external"],
        )
    if args.command == "prepare-targets":
        from .research.targets import prepare

        return prepare(args.audit, args.out, args.cache, args.ids, args.allow_network, args.mapping)
    if args.command == "study":
        from .research.compare import study

        r = study(
            args.audit,
            args.targets,
            args.protocol,
            args.out,
            args.modules.split(","),
            args.exploratory_proxy,
            args.reason,
            args.esm_cache,
            args.gnn_curation,
        )
        return dict(out=str(args.out), id=r["id"], decisions=r["decisions"])
    if args.command == "explain":
        from .afk import explain

        return explain(args.run, args.sites, args.afk, args.out, args.mapping)
    if args.command == "plugin":
        from .plugin import build

        return build(args.root, args.output_root, args.out, args.reference)
    if args.command == "fetch":
        reference.fetch(args.dest)
        return {"reference": str(args.dest), "sha256": reference.HASHES}
    if args.command == "evaluate":
        return evaluate(args.run, args.truth)
    if args.command == "benchmark":
        panel = reference.load(args.reference)
        if args.scenario in ("robustness", "robustness-morgan"):
            from .research.robustness import benchmark

            return benchmark(panel, morgan=args.scenario == "robustness-morgan")
        if args.scenario == "pilot":
            return pilot(panel)
        if args.scenario == "bayes":
            from .research.profile_replay import replay

            return replay(panel)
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
        return service.inspect(args.input, panel, policy=args.policy, bundle=args.bundle)
    if args.command == "mcp":
        from .connector import serve

        return serve(args.root, args.output_root, panel, args.annotations)
    run = service.run(
        args.input,
        panel,
        args.out,
        expected_id=args.expected_id,
        policy=args.policy,
        bundle=args.bundle,
    )
    return {"report": str(args.out / run["run_id"] / "report.html"), **run}


def main() -> int:
    root = parser()
    args = root.parse_args()
    try:
        result = dispatch(args)
        if result is not None:
            print(json.dumps(result, indent=2, allow_nan=False))
    except (ImportError, OSError, ValueError, csv.Error, KeyError, OverflowError) as err:
        root.error(str(err))
    return 0
