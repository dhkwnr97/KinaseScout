"""Small offline builders for the synthetic two-point fixture."""

import hashlib
import json
import math
import platform
import subprocess
import sys
import uuid
from datetime import UTC, datetime
from pathlib import Path


def utc():
    return datetime.now(UTC).isoformat()


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def encode(value):
    return json.dumps(value, sort_keys=True, allow_nan=False).encode()


def write_json(path, data):
    tmp = path.with_suffix(".partial")
    tmp.write_bytes(encode(data))
    tmp.replace(path)


def connect():
    import duckdb

    return duckdb.connect(config={"threads": 1, "memory_limit": "256MB"})


def fetch(expected, source, dest):
    blob = source.read_bytes()
    if sha(blob) != str(expected):
        raise ValueError("source changed during fetch")
    tmp = dest.with_suffix(".partial")
    tmp.write_bytes(blob)
    tmp.replace(dest)


def normalize(source, dest):
    item = source.stem
    obj = dict(item=item, sha256=sha(source.read_bytes()), unit=None, points=None, targets=[])
    try:
        raw = json.loads(source.read_bytes())
    except json.JSONDecodeError:
        obj["status"] = "broken"
    else:
        if (
            not isinstance(raw, dict)
            or raw.get("version") != 1
            or set(raw) != {"version", "points", "targets", "unit"}
            or not isinstance(raw["targets"], list)
            or not all(type(t) is int and 1 <= t <= 12 for t in raw["targets"])
        ):
            raise ValueError("unsupported schema")
        points = raw["points"]
        if points is not None and not (
            isinstance(points, list)
            and len(points) == 2
            and all(
                isinstance(p, list)
                and len(p) == 3
                and all(type(x) in (int, float) and math.isfinite(x) for x in p)
                for p in points
            )
        ):
            raise ValueError("unsupported schema for coordinates")
        obj.update(points=points, unit=raw["unit"], targets=raw["targets"], status="ok")
    write_json(dest, obj)


def map_target(source, dest):
    obj = json.loads(source.read_bytes())
    targets = obj.pop("targets")
    obj["target"] = None
    if obj["status"] == "ok":
        if len(targets) != 1:
            obj["status"] = "ambiguous"
        else:
            obj["target"] = targets[0]
            if obj["points"] is None:
                obj["status"] = "missing"
    write_json(dest, obj)


def features(item, source, dest):
    row = json.loads(source.read_bytes())
    if row["item"] != str(item):
        raise ValueError("unexpected item")
    distance = math.dist(*row["points"]) if row["status"] == "ok" else None
    with connect() as db:
        db.execute("""CREATE TABLE feature (
            item VARCHAR, sha256 VARCHAR, target INTEGER, status VARCHAR,
            unit VARCHAR, distance DOUBLE)""")
        db.execute(
            "INSERT INTO feature VALUES (?, ?, ?, ?, ?, ?)",
            [row["item"], row["sha256"], row["target"], row["status"], row["unit"], distance],
        )
        tmp = dest.with_suffix(".partial")
        db.table("feature").write_parquet(str(tmp))
        tmp.replace(dest)


def attempt(item, source, dest):
    started = utc()
    result = subprocess.run([sys.executable, __file__, "features", item, source, dest], check=False)
    entry = dict(
        task_key=dest.parent.name,
        item=str(item),
        attempt_id=uuid.uuid4().hex,
        run_id=Path.cwd().name,
        node_alias="local",
        arch=platform.machine(),
        image_digest="NA-native",
        started_utc=started,
        ended_utc=utc(),
        status="failed" if result.returncode else "ok",
        exit_code=result.returncode,
        retryable=result.returncode < 0,
        output_digest=None if result.returncode else sha(dest.read_bytes()),
    )
    write_json(dest.parent / f"attempt-{entry['attempt_id']}.json", entry)
    result.check_returncode()
    attempts = [json.loads(p.read_bytes()) for p in dest.parent.glob("attempt-*.json")]
    write_json(dest.parent / "attempts.json", sorted(attempts, key=lambda r: r["started_utc"]))


def records(rel):
    names = rel.columns
    return [dict(zip(names, r, strict=True)) for r in rel.fetchall()]


def validate(output, manifest, *files):
    audit = output.parent
    with connect() as db:
        db.read_parquet([str(p) for p in files]).create_view("shards")
        # Deduplicate exact source content before checking target key uniqueness.
        db.execute("""CREATE TABLE reviewed AS
            SELECT item, sha256, target,
              CASE WHEN row_number() OVER (PARTITION BY sha256 ORDER BY item)>1
                   THEN 'duplicate' ELSE status END AS status, unit, distance
            FROM shards ORDER BY item""")
        if db.sql("""SELECT count(*) != 12 OR count(DISTINCT item) != 12
            OR count(*) FILTER (WHERE target NOT BETWEEN 1 AND 12
               OR (status IN ('ok','missing') AND target IS NULL)
               OR (status != 'broken' AND unit IS DISTINCT FROM 'angstrom')
               OR (status='ok' AND (distance IS NULL OR NOT isfinite(distance)))
               OR (status NOT IN ('ok','duplicate') AND distance IS NOT NULL)) > 0
            OR count(DISTINCT target) FILTER (WHERE status IN ('ok','missing'))
              != count(*) FILTER (WHERE status IN ('ok','missing'))
            FROM reviewed""").fetchone()[0]:
            raise ValueError("invalid target key, unit or missing feature")
        rows = records(db.sql("SELECT * FROM reviewed ORDER BY item"))
        shards = records(db.sql("SELECT * FROM shards ORDER BY item"))
        commits = []
        sources = {}
        history = []
        for num, (row, file) in enumerate(zip(shards, files, strict=True), 1):
            item = row["item"]
            digest = row["sha256"]
            raw = Path("snapshots") / digest / "raw" / f"{item}.txt"
            attempts = json.loads((file.parent / "attempts.json").read_bytes())
            file_sha = sha(file.read_bytes())
            if (
                item != f"{num:02}"
                or sha(raw.read_bytes()) != digest
                or attempts[-1]["item"] != item
                or attempts[-1]["task_key"] != file.parent.name
                or attempts[-1]["output_digest"] != file_sha
            ):
                raise ValueError("unverified raw or feature identity")
            history.extend(attempts)
            sources[item] = digest
            commits.append(
                dict(
                    task_key=file.parent.name,
                    artifact_uri=str(file),
                    logical_digest=sha(encode(row)),
                    file_sha256=file_sha,
                )
            )
        db.sql("""SELECT item, status AS reason, false AS retryable FROM reviewed
                  WHERE status IN ('ambiguous','broken') ORDER BY item""").write_parquet(
            str(audit / "quarantine.parquet")
        )
        for name, entries in [
            ("task_attempts", sorted(history, key=lambda e: e["started_utc"])),
            ("committed_outputs", commits),
        ]:
            db.execute(
                "CREATE OR REPLACE TABLE entries AS SELECT unnest(? , recursive := true)", [entries]
            )
            db.table("entries").write_parquet(str(audit / f"{name}.parquet"))
        missing = db.sql("""SELECT avg((distance IS NULL)::INT) FROM reviewed
                            WHERE status IN ('ok','missing')""").fetchone()[0]
        write_json(output, rows)
        write_json(
            manifest,
            dict(
                snapshot_id=manifest.parent.name,
                source="synthetic",
                retrieved_utc=utc(),
                sha256=sha(encode(sources)),
                files=sources,
                license_scope="MIT synthetic only",
                schema_version=1,
                missing_fraction=missing,
            ),
        )


def pack(source, manifest, dest):
    import numpy as np

    rows = json.loads(source.read_bytes())
    usable = sorted(
        (r for r in rows if r["status"] in ("ok", "missing")), key=lambda r: r["target"]
    )
    targets = [r["target"] for r in usable]
    tmp = dest.with_suffix(".partial")
    with tmp.open("wb") as f:
        np.savez(
            f,
            targets=np.array(targets, dtype="<i4"),
            distances=np.array([r["distance"] for r in usable], dtype="<f8"),
            allow_pickle=False,
        )
    tmp.replace(dest)
    write_json(
        dest.parent / "release_manifest.json",
        dict(
            atlas_id=dest.parent.name,
            reference_hash=json.loads(manifest.read_bytes())["sha256"],
            assay_order_hash=sha(encode(targets)),
            format_version=1,
            logical_digest=sha(encode(rows)),
            file_hashes={dest.name: sha(dest.read_bytes())},
            sizes={dest.name: dest.stat().st_size},
            source_scope="synthetic fixture only",
        ),
    )


if __name__ == "__main__":
    actions = dict(
        fetch=fetch,
        normalize=normalize,
        map=map_target,
        features=features,
        attempt=attempt,
        validate=validate,
        pack=pack,
    )
    actions[sys.argv[1]](*[Path(p) for p in sys.argv[2:]])
