"""Local CPU consumer for a single public Phase 01 fixture. No remote runner."""

import argparse
import json
import os
import platform
import subprocess
from hashlib import sha256
from pathlib import Path

from infra.dags import atlas_queue as queue

ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "workflow"
PROFILE = ROOT / "profiles" / "local"


def _inputs():
    paths = [
        WORKFLOW / "Snakefile",
        WORKFLOW / "rules/atlas.smk",
        WORKFLOW / "worker.py",
        WORKFLOW / "uv.lock",
        PROFILE / "config.yaml",
        WORKFLOW / "fixtures/expected.json",
        Path(__file__),
        Path(queue.__file__),
    ]
    recipe = sha256(f"01:synthetic/map-v1:no-fold:no-seed:{platform.python_version()}".encode())
    for path in paths:
        recipe.update(sha256(path.read_bytes()).digest())
    raw = {p.name: p.read_bytes().hex() for p in sorted((WORKFLOW / "fixtures").glob("*.txt"))}
    data = json.dumps(raw, sort_keys=True).encode()
    return data, {"sha256": sha256(data).hexdigest(), "recipe": recipe.hexdigest()}


def stage(root):
    """Initialize a fresh, private queue from only the repository fixture."""
    data, record = _inputs()
    shared = root.stat().st_mode & 0o777 == 0o770
    if shared:
        # SQLite's default file mode can prevent a second UID from submitting.
        ledger = root / "run_ledger.sqlite"
        ledger.touch(exist_ok=False)
        ledger.chmod(0o660)
    with (root / record["sha256"]).open("xb") as stream:
        stream.write(data)
    with (root / "changes.json").open("x") as stream:
        json.dump([record], stream)
    if shared:
        for name in ("changes.json", record["sha256"]):
            (root / name).chmod(0o640)
        batch = root / queue.discover(root)["batch_id"]
        batch.mkdir()
        batch.chmod(0o770)


def run(root):
    event = queue.discover(root)
    if event is None:
        return False
    data, record = _inputs()
    if json.loads((root / "changes.json").read_bytes()) != [record]:
        raise ValueError("fixture or worker environment changed")
    queue.freeze(root, event)
    if not queue.claim(root, event):
        return False
    folder = root / event["batch_id"]
    work = folder / "work"
    (work / "inputs").mkdir(parents=True)
    for name, encoded in json.loads(data).items():
        (work / "inputs" / name).write_bytes(bytes.fromhex(encoded))
    threads = dict.fromkeys(["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"], "1")
    subprocess.run(
        [
            "snakemake",
            "--snakefile",
            str(WORKFLOW / "Snakefile"),
            "--profile",
            str(PROFILE),
            "--cores",
            "1",
            "--resources",
            "mem_mb=1024",
            "gpu=0",
            "--quiet",
        ],
        cwd=work,
        check=True,
        env={**os.environ, **threads},
    )
    (manifest_path,) = work.glob("releases/*/release_manifest.json")
    manifest = json.loads(manifest_path.read_bytes())
    (rows,) = work.glob("staging/*/*/validated.json")
    states = {r["item"]: r["status"] for r in json.loads(rows.read_bytes())}
    expected = json.loads((WORKFLOW / "fixtures/expected.json").read_bytes())
    if states != expected or sha256(rows.read_bytes()).hexdigest() != manifest["logical_digest"]:
        raise ValueError("fixture audit failed")
    output = manifest["file_hashes"]["atlas.npz"]
    os.link(manifest_path.with_name("atlas.npz"), folder / "artifact")
    if root.stat().st_mode & 0o777 == 0o770:
        (folder / "artifact").chmod(0o640)
    receipt = {"batch_id": event["batch_id"], "quality": "PASS", "sha256": output}
    temp = folder / "audit.tmp"
    temp.write_text(json.dumps(receipt))
    if root.stat().st_mode & 0o777 == 0o770:
        temp.chmod(0o640)
    os.link(temp, folder / "audit.json")
    temp.unlink()
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["stage", "run"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    (stage if args.action == "stage" else run)(args.directory.resolve())
