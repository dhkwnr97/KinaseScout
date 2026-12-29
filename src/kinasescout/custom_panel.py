"""Prepare one complete, unreplicated custom panel for offline Mode A use."""

import argparse
import csv
import io
import json
from pathlib import Path

from .multipanel import Panel, digest, load, unique_fields


def example(folder):
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "protocol.md").write_text(
        "Fictional example. One normalized percent value per pair, no replicates. Hit if inhibition >=90%.",
        encoding="utf8",
    )
    (folder / "panel.json").write_text(
        json.dumps(
            dict(
                panel_id="fictional",
                version="1",
                protocol_id="demo",
                concentration_uM=1,
                source="synthetic",
                rights="example",
                endpoint="enzyme",
                readout="inhibition",
                normalization="identity",
                higher_is_stronger=True,
                comparator=">=",
                cutoff=90,
                unit="percent",
            ),
            indent=2,
        ),
        encoding="utf8",
    )
    (folder / "matrix.csv").write_text(
        "compound_id,smiles,A,B,C,D,E\na,CCO,90,0,5,10,25\nb,CCN,2,98,15,25,30\nc,CCC,5,4,50,30,26\n",
        encoding="utf8",
    )


def pack(folder, dest):
    inputs = {f: (folder / f).read_bytes() for f in ("protocol.md", "panel.json", "matrix.csv")}
    if not inputs["protocol.md"].decode("utf-8-sig").strip():
        raise ValueError("A protocol is required.")
    meta = json.loads(inputs["panel.json"], object_pairs_hook=unique_fields)
    if set(meta) != set(
        "panel_id version protocol_id concentration_uM source rights endpoint readout normalization higher_is_stronger comparator cutoff unit".split()
    ):
        raise ValueError("Expected exactly the documented protocol fields.")
    reader = csv.reader(
        io.StringIO(inputs["matrix.csv"].decode("utf-8-sig"), newline=""), strict=True
    )
    header = next(reader, None)
    if (
        not header
        or header[:2] != ["compound_id", "smiles"]
        or len(header) < 3
        or len(set(header)) != len(header)
    ):
        raise ValueError("Invalid custom matrix header.")
    structures = {}
    raw = []
    for r in reader:
        if len(r) != len(header) or r[0] in structures:
            raise ValueError("Duplicate compound or malformed row.")
        structures[r[0]] = r[1]
        raw.append([float(v) for v in r[2:]])
    if len(raw) * len(header[2:]) > 10_000_000:
        raise ValueError("Split large panels before local import.")
    meta["source_sha256"] = {k: digest(v) for k, v in inputs.items()}
    panel = Panel(meta, structures, header[2:], raw)
    panel.export(dest)
    (dest / "protocol.md").write_bytes(inputs["protocol.md"])
    check = load(dest)
    if (
        check.assays != panel.assays
        or check.structures != panel.structures
        or not (check.raw == panel.raw).all()
    ):
        raise ValueError("Custom import failed its round-trip check.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="action", required=True)
    commands.add_parser("example").add_argument("folder", type=Path)
    run = commands.add_parser("pack")
    run.add_argument("folder", type=Path)
    run.add_argument("dest", type=Path)
    args = cli.parse_args()
    if args.action == "example":
        example(args.folder)
    else:
        pack(args.folder, args.dest)
