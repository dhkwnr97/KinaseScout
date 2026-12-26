"""Run the six-rule DAG offline. Set KS_EVIDENCE to preserve independent runs."""

import csv
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import duckdb
import numpy as np
import psutil
import pytest

ROOT = Path(__file__).resolve().parents[2]
WF = ROOT / "workflow"
sys.path.insert(0, str(ROOT / "src"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def one(directory, pattern):
    (path,) = directory.glob(pattern)
    return path


def parquet(path):
    with duckdb.connect(config={"threads": 1}) as conn:
        rel = conn.read_parquet(str(path))
        return [dict(zip(rel.columns, row, strict=True)) for row in rel.fetchall()]


@pytest.fixture(scope="session")
def evidence(tmp_path_factory):
    folder = Path(os.getenv("KS_EVIDENCE", tmp_path_factory.mktemp("proof"))).resolve()
    folder.mkdir(exist_ok=True)
    return folder


def fresh(evidence, name):
    work = evidence / name
    shutil.copytree(WF / "fixtures", work / "inputs", ignore=shutil.ignore_patterns("*.json"))
    return work


def allocated(work):
    return sum(p.stat().st_blocks * 512 for p in work.rglob("*") if p.is_file())


def run(work, label, *, fail=False, extra=(), env=None):
    cmd = [
        "snakemake",
        "--snakefile",
        WF / "Snakefile",
        "--profile",
        ROOT / "profiles/local",
        *extra,
    ]
    log = work.parent / f"{label}.log"
    start = time.monotonic()
    before = allocated(work)
    peak = 0
    with (
        log.open("wb") as out,
        psutil.Popen(cmd, cwd=work, stdout=out, stderr=subprocess.STDOUT, env=env) as p,
    ):
        while p.poll() is None:
            rss = 0
            for child in [p, *p.children(recursive=True)]:
                try:
                    rss += child.memory_info().rss
                except psutil.NoSuchProcess:
                    continue
            peak = max(peak, rss)
            time.sleep(0.02)
    usage = work.parent / "resource_usage.csv"
    with usage.open("a") as f:
        writer = csv.writer(f)
        if f.tell() == 0:
            writer.writerow(
                ["case", "returncode", "peak_tree_rss_bytes", "allocated_delta_bytes", "elapsed_s"]
            )
        writer.writerow(
            [
                label,
                p.returncode,
                peak,
                allocated(work) - before,
                round(time.monotonic() - start, 3),
            ]
        )
    assert (p.returncode != 0) == fail, log.read_text()[-2200:]
    assert 0 < peak < 8 * 1024**3
    return log.read_text()


def check_output(work):
    from kinasescout.atlas import read_atlas

    expected = json.loads((WF / "fixtures/expected.json").read_text())
    release = one(work, "releases/*/release_manifest.json")
    info = json.loads(release.read_text())
    rows = json.loads(one(work, "staging/*/*/validated.json").read_text())
    snapshot = json.loads(one(work, "snapshots/*/snapshot_manifest.json").read_text())
    assert snapshot["missing_fraction"] == pytest.approx(1 / 9)
    assert len(rows) == 12
    assert {r["item"]: r["status"] for r in rows} == expected
    quarantine = parquet(one(work, "staging/*/*/quarantine.parquet"))
    assert [(r["item"], r["reason"], r["retryable"]) for r in quarantine] == [
        ("10", "ambiguous", False),
        ("11", "broken", False),
    ]
    commits = parquet(one(work, "staging/*/*/committed_outputs.parquet"))
    assert len(commits) == len({c["task_key"] for c in commits}) == 12
    for c in commits:
        artifact = work / c["artifact_uri"]
        assert c["file_sha256"] == sha(artifact)
        (record,) = parquet(artifact)
        assert (
            c["logical_digest"]
            == hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
        )
    attempts = parquet(one(work, "staging/*/*/task_attempts.parquet"))
    assert len({a["task_key"] for a in attempts if a["status"] == "ok"}) == 12
    assert info["file_hashes"]["atlas.npz"] == sha(release.parent / "atlas.npz")
    targets, distances = read_atlas(release.parent / "atlas.npz")
    assert targets.tolist() == [1, 2, 3, 4, 5, 6, 7, 8, 12]
    assert np.isnan(distances[-1])
    assert distances[:-1].tolist() == list(range(1, 9))
    return info["logical_digest"]


def test_replay_and_increment(evidence):
    work = fresh(evidence, "base")
    run(work, "base")
    digest = check_output(work)
    graph = run(work, "graph", extra=("--dag", "dot"))
    (evidence / "workflow.dot").write_text(graph[graph.index("digraph") :])
    files = {
        p: (p.stat().st_mtime_ns, sha(p))
        for p in work.glob("*/*/**/*")
        if p.is_file() and ".snakemake" not in p.parts
    }
    assert "localrule" not in run(work, "replay")
    assert check_output(work) == digest
    for path, unchanged in files.items():
        assert unchanged == (path.stat().st_mtime_ns, sha(path))
    raw = work / "inputs/02.txt"
    new = json.loads(raw.read_text())
    new["points"][1] = [3, 4, 0]
    raw.write_text(json.dumps(new))
    log = run(work, "increment")
    for rule in ["fetch", "normalize", "map", "features", "validate", "pack"]:
        assert log.count(f"localrule {rule}:") == 1
    assert len(list(work.glob("snapshots/*/raw/*.txt"))) == 13
    assert len(list(work.glob("derived/*/features.parquet"))) == 13
    for path, unchanged in files.items():
        assert unchanged == (path.stat().st_mtime_ns, sha(path))
    releases = [json.loads(p.read_text()) for p in work.glob("releases/*/release_manifest.json")]
    assert len({r["logical_digest"] for r in releases}) == 2
    changed = [p for p in work.glob("derived/*/features.parquet") if p not in files]
    assert len(changed) == 1
    (row,) = parquet(changed[0])
    assert (row["item"], row["distance"]) == ("02", 5.0)


def test_interrupted_shard(evidence):
    work = fresh(evidence, "resume")
    # Terminate the actual writer while its first Parquet shard exceeds 512 bytes.
    hook = work / "fault"
    hook.mkdir()
    (hook / "sitecustomize.py").write_text(
        "import sys, signal, resource\n"
        "if sys.argv[0].endswith('worker.py') and sys.argv[1:3] == ['features', '03']:\n"
        "    signal.signal(signal.SIGXFSZ, signal.SIG_DFL)\n"
        "    resource.setrlimit(resource.RLIMIT_FSIZE, (512, 512))\n"
    )
    run(work, "kill", fail=True, env=dict(os.environ, PYTHONPATH=str(hook)))
    partial = one(work, "derived/*/*.partial")
    assert partial.stat().st_size == 512
    assert not (partial.parent / "features.parquet").exists()
    assert not list(work.glob("releases/*/release_manifest.json"))
    (evidence / "failure.json").write_text(
        json.dumps(
            dict(
                size=partial.stat().st_size,
                published=(partial.parent / "features.parquet").exists(),
                partial_sha256=sha(partial),
                shard=str(partial.relative_to(work)),
            )
        )
    )
    run(work, "resume")
    check_output(work)
    assert not partial.exists()
    history = parquet(one(work, "staging/*/*/task_attempts.parquet"))
    retries = [r for r in history if r["item"] == "03"]
    assert [r["status"] for r in retries] == ["failed", "ok"]
    assert retries[0]["exit_code"] == -signal.SIGXFSZ
    assert len({r["attempt_id"] for r in retries}) == 2
    assert len({r["task_key"] for r in retries}) == 1


def test_unknown_schema(evidence):
    work = fresh(evidence, "schema")
    source = work / "inputs/04.txt"
    source.write_text(json.dumps(dict(json.loads(source.read_text()), version=2)))
    assert "unsupported schema" in run(work, "schema", fail=True)
    assert not list(work.glob("releases/*/release_manifest.json"))


def test_three_cold_builds(evidence):
    digests = []
    for i in range(3):
        work = fresh(evidence, f"cold{i}")
        run(work, work.name)
        digests.append(check_output(work))
    assert len(set(digests)) == 1


def test_reader_rejects_misaligned_arrays(tmp_path):
    from kinasescout.atlas import read_atlas

    file = tmp_path / "bad.npz"
    np.savez(file, targets=[1, 2], distances=[1.0])
    with pytest.raises(ValueError, match="arrays"):
        read_atlas(file)


def test_source_integrity(evidence):
    work = fresh(evidence, "corrupt")
    header = work / "inputs/01.txt"
    raw = work / "snapshots" / sha(header) / "raw/01.txt"
    raw.parent.mkdir(parents=True)
    raw.write_bytes(b"modified")
    assert "raw digest mismatch" in run(work, "corrupt", fail=True)
    assert raw.read_bytes() == b"modified"


@pytest.mark.parametrize("key, value", [("unit", "nm"), ("targets", [1])])
def test_invalid_measurement(evidence, key, value):
    work = fresh(evidence, key)
    source = work / "inputs/04.txt"
    source.write_text(json.dumps({**json.loads(source.read_text()), key: value}))
    assert "invalid target key, unit" in run(work, key, fail=True)
    assert not list(work.glob("releases/*/release_manifest.json"))
