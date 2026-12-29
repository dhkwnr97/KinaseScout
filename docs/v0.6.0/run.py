"""Run a single desktop analysis with the unchanged KinaseScout engine."""

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dependencies(structure):
    if sys.version_info < (3, 11):  # noqa: UP036
        raise SystemExit("Install Python 3.11 or later and retry in the execution environment.")
    try:
        import numpy

        if not (1, 26) <= tuple(map(int, numpy.__version__.split(".")[:2])) < (3, 0):
            raise ImportError
    except (ImportError, OSError):
        raise SystemExit(
            "Install numpy>=1.26,<3 in the active virtual environment and retry."
        ) from None
    if structure:
        try:
            from rdkit import Chem
            from rdkit.Chem import rdFingerprintGenerator

            assert Chem and rdFingerprintGenerator
        except (ImportError, OSError):
            raise SystemExit(
                "Install rdkit>=2024.9 in the active virtual environment for structures and retry."
            ) from None


def read_structure(path):
    if path.stat().st_size > 2_000_000:
        raise ValueError("Provide a single structure file under 2 MB.")
    ext = path.suffix.lower()
    if ext in (".sdf", ".mol"):
        from rdkit import Chem

        with path.open("rb") as f:
            records = list(Chem.ForwardSDMolSupplier(f))
        if len(records) != 1 or records[0] is None:
            raise ValueError("Select one valid molecule.")
        return Chem.MolToSmiles(records[0], isomericSmiles=True)
    with path.open(encoding="utf-8-sig", newline="") as f:
        if ext == ".csv":
            rows = list(csv.reader(f))
            if len(rows) == 2:
                keys = [k.strip().lower() for k in rows[0]]
                if keys.count("smiles") == 1 and len(keys) == len(rows[1]):
                    return rows[1][keys.index("smiles")].strip()
        if ext in (".smi", ".txt"):
            lines = [line.strip() for line in f if line.strip()]
            if len(lines) == 1:
                return lines[0].split()[0] if ext == ".smi" else lines[0]
    raise ValueError("Supply one SMILES, a single-row SMILES CSV, or a single SDF/MOL record.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="?")
    parser.add_argument("--structure", type=Path)
    parser.add_argument("--smiles")
    parser.add_argument(
        "--panels",
        nargs="+",
        choices=["pkis1-review", "pkis2", "s8", "emd1", "emd10", "rbc", "lincs", "kirhub"],
    )
    parser.add_argument("--custom", type=Path)
    parser.add_argument("--reference-id")
    parser.add_argument("--reference", type=Path, default=HERE / "reference")
    parser.add_argument("--budget", type=int)
    parser.add_argument("--out", type=Path, default=Path("reports"))
    args = parser.parse_args()
    if sum(bool(x) for x in (args.case, args.structure, args.reference_id, args.smiles)) != 1:
        parser.error("Choose one prepared case, structure file or PKIS1 ID.")
    if args.budget is not None and not 1 <= args.budget <= 192:
        parser.error("Choose between 1 and 192 assays.")
    dependencies(bool(args.structure or args.smiles))
    sys.path.insert(0, str(HERE / "engine"))
    if args.panels or args.custom:
        if not (args.structure or args.smiles):
            parser.error("Panel comparison requires a structure.")
        from kinasescout import panel_report

        folders = [str(HERE / "panels" / n) for n in (args.panels or [])]
        if args.custom:
            folders.append(str(args.custom.resolve()))
        sys.argv = [
            sys.argv[0],
            *folders,
            "--smiles",
            args.smiles or read_structure(args.structure),
            "--budget",
            str(args.budget or 5),
            "--out",
            str(args.out.resolve()),
            "--evidence",
            str(HERE / "evidence.json"),
        ]
        return panel_report.main()
    if args.case == "pkis-demo":
        args.case = None
        args.reference_id = "16236469"
    from kinasescout import reference, service

    try:
        panel = reference.load(args.reference)
    except (OSError, ValueError) as exc:
        raise SystemExit(
            f"Missing or invalid PKIS1 reference. Reinstall the plugin or supply a verified PKIS1 folder via --reference. {exc}"
        ) from exc
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "case"
        if args.case:
            source = (
                HERE / "examples" / args.case
                if args.case in ("pkis-demo", "exclusion-demo")
                else Path(args.case).resolve()
            )
            folder.mkdir()
            for name in ("compounds.csv", "observations.csv", "config.json", "panel.csv"):
                path = source / name
                if path.is_symlink() or not path.is_file() or path.stat().st_size > 2_000_000:
                    raise ValueError(f"Invalid case file: {name}")
                (folder / name).write_bytes(path.read_bytes())
            with (folder / "compounds.csv").open(encoding="utf-8-sig") as f:
                if any(row.get("smiles") for row in csv.DictReader(f)):
                    dependencies(True)
        else:
            service.initialize(
                folder,
                panel,
                reference_id=args.reference_id or "",
                smiles=args.smiles or (read_structure(args.structure) if args.structure else ""),
            )
        if args.budget is not None:
            config = folder / "config.json"
            settings = json.loads(config.read_bytes())
            settings["budget"] = args.budget
            config.write_text(json.dumps(settings), encoding="utf8")
        out = args.out.resolve()
        result = service.run(folder, panel, out)
    directory = out / result["run_id"]
    for name, expected in result["files"].items():
        if reference.digest((directory / name).read_bytes()) != expected:
            raise RuntimeError("Report verification failed.")
    plan = result["assay_plan"]
    print(
        json.dumps(
            dict(
                run_id=result["run_id"],
                budget=result["budget"],
                selected=plan["ordered_assays"],
                breakdown=plan["breakdown"],
                construct_evidence=plan["construct_evidence"],
                training_hits=plan["training_hits"],
                training_count=plan["training_count"],
                query_max_similarity=result["max_similarity"],
                decision=result["release_decision"],
                report=str(directory / "report.html"),
                ranking=str(directory / "ranking.csv"),
                warnings=result["warnings"],
            )
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
