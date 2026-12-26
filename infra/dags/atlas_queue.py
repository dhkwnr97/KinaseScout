"""Single-host, append-only input feed and SQLite queue for the weekly DAG."""

import json
import os
import re
import sqlite3
import time
from contextlib import closing, contextmanager
from email.utils import parsedate_to_datetime
from hashlib import sha256
from tempfile import NamedTemporaryFile


def fetch(request, *, sleep=time.sleep, clock=time.time):
    """Retry a read returning (HTTP status, Retry-After) up to three times."""
    for attempt in range(4):
        status, after = request()
        if 200 <= status < 300:
            return status
        if status in {401, 403}:
            raise PermissionError(status)
        if status != 429 and not 500 <= status < 600:
            raise ValueError(status)
        if attempt == 3:
            raise TimeoutError(status)
        delay = 2**attempt
        if status == 429 and after:
            delay = (
                int(after)
                if after.isdigit()
                else max(0, parsedate_to_datetime(after).timestamp() - clock())
            )
        sleep(delay)


@contextmanager
def _transaction(root):
    with closing(sqlite3.connect(root / "run_ledger.sqlite")) as db, db:
        db.execute("BEGIN IMMEDIATE")
        db.execute("""CREATE TABLE IF NOT EXISTS run_ledger (
            position INTEGER PRIMARY KEY,
            batch_id TEXT UNIQUE NOT NULL,
            state TEXT NOT NULL CHECK (state IN ('queued','claimed','verified'))
        )""")
        yield db


def _next(root, db):
    feed = json.loads((root / "changes.json").read_bytes())
    history = db.execute("SELECT batch_id,state FROM run_ledger ORDER BY position").fetchall()
    if len(feed) < len(history):
        raise ValueError("feed truncated")
    seen = set()
    for position, row in enumerate(feed):
        source, recipe = row["sha256"], row["recipe"]
        if not all(re.fullmatch("[0-9a-f]{64}", key) for key in (source, recipe)):
            raise ValueError("invalid source or recipe hash")
        key = sha256(f"03:{source}:{recipe}".encode()).hexdigest()
        if key in seen:
            raise ValueError("duplicate feed entry")
        seen.add(key)
        if position < len(history):
            previous, state = history[position]
            if key != previous:
                raise ValueError("snapshot history changed")
            if state == "verified":
                continue
        return position, {"batch_id": key, "uri": (root / source).as_uri(), "sha256": source}
    return len(feed), None


def discover(root):
    with _transaction(root) as db:
        return _next(root, db)[1]


def _verify(path, expected):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError("artifact digest mismatch")


def freeze(root, event):
    if event is None or event != discover(root):
        raise ValueError("snapshot is no longer pending")
    _verify(root / event["sha256"], event["sha256"])
    return event


def submit(root, event):
    """Commit one durable Snakemake request. Workers claim it separately."""
    with _transaction(root) as db:
        position, expected = _next(root, db)
        if event is None or event != expected:
            raise ValueError("stale request")
        db.execute(
            "INSERT INTO run_ledger VALUES (?, ?, 'queued') ON CONFLICT(batch_id) DO NOTHING",
            (position, event["batch_id"]),
        )
    return event


def claim(root, event):
    """Only the winner may start a job. Uncertain starts require reconciliation."""
    with _transaction(root) as db:
        return (
            db.execute(
                "UPDATE run_ledger SET state='claimed' WHERE batch_id=? AND state='queued'",
                (event["batch_id"],),
            ).rowcount
            == 1
        )


def audit(root, event):
    key = event["batch_id"]
    if not re.fullmatch("[0-9a-f]{64}", key):
        raise ValueError("invalid batch id")
    folder = root / key
    receipt = json.loads((folder / "audit.json").read_bytes())
    if receipt["batch_id"] != key or receipt["quality"] != "PASS":
        raise ValueError("worker quality audit rejected")
    _verify(folder / "artifact", receipt["sha256"])
    return {**event, "output_sha256": receipt["sha256"]}


def candidate(root, event):
    """Persist a local manifest last. A retry can reconcile a completed link."""
    checked = audit(root, event)
    if "output_sha256" in event and checked != event:
        raise ValueError("output changed after audit")
    key = checked["batch_id"]
    manifest = root / key / "candidate.json"
    data = json.dumps(checked, sort_keys=True).encode()
    with _transaction(root) as db:
        row = db.execute(
            "SELECT state, position FROM run_ledger WHERE batch_id=?", (key,)
        ).fetchone()
        if not row or row[0] not in {"claimed", "verified"}:
            raise ValueError("unclaimed job")
        _next(root, db)
        source = json.loads((root / "changes.json").read_bytes())[row[1]]["sha256"]
        if checked["sha256"] != source or checked["uri"] != (root / source).as_uri():
            raise ValueError("candidate source changed")
        _verify(root / source, source)
        with NamedTemporaryFile(dir=manifest.parent, delete=False) as temp:
            temp.write(data)
            temp.flush()
            os.fsync(temp.fileno())
        try:
            os.link(temp.name, manifest)
        except FileExistsError:
            _verify(manifest, sha256(data).hexdigest())
        finally:
            os.unlink(temp.name)
        db.execute("UPDATE run_ledger SET state='verified' WHERE batch_id=?", (key,))
