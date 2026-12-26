"""Offline Phase 03 failures. No Airflow, HTTP, or Docker daemon required."""

import json
import sqlite3
import subprocess
import sys
import unittest
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from infra.dags import atlas_queue as queue


def digest(data):
    return sha256(data).hexdigest()


class RetryTests(unittest.TestCase):
    def test_throttle_and_transient_then_one_success(self):
        replies = iter([(429, "7"), (503, None), (200, None)])
        pauses = []
        self.assertEqual(queue.fetch(lambda: next(replies), sleep=pauses.append), 200)
        self.assertEqual(pauses, [7, 2])
        self.assertIsNone(next(replies, None))

    def test_retry_after_date(self):
        replies = iter([(429, "Thu, 01 Jan 1970 00:00:08 GMT"), (204, None)])
        pauses = []
        queue.fetch(lambda: next(replies), sleep=pauses.append, clock=lambda: 5)
        self.assertEqual(pauses, [3])

    def test_permanent_errors_do_not_retry(self):
        for code, error in [(401, PermissionError), (403, PermissionError), (422, ValueError)]:
            replies = iter([(code, None), (200, None)])
            with self.assertRaises(error):
                queue.fetch(replies.__next__, sleep=self.fail)
            self.assertEqual(next(replies), (200, None))

    def test_three_retries_max(self):
        pauses = []
        with self.assertRaises(TimeoutError):
            queue.fetch(lambda: (503, None), sleep=pauses.append)
        self.assertEqual(pauses, [1, 2, 4])


class BuildTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.ledger = self.root / "run_ledger.sqlite"
        self.feed = []
        for raw in (b"A", b"B", b"C"):
            (self.root / digest(raw)).write_bytes(raw)
            self.feed.append({"sha256": digest(raw), "recipe": digest(b"recipe")})
        self.write_feed()

    def write_feed(self):
        (self.root / "changes.json").write_text(json.dumps(self.feed))

    def enqueue(self):
        event = queue.discover(self.root)
        self.assertIsNotNone(event)
        queue.freeze(self.root, event)
        queue.submit(self.root, event)
        return event

    def approve(self, event):
        result = self.root / event["batch_id"]
        result.mkdir(exist_ok=True)
        (result / "artifact").write_bytes(b"valid")
        receipt = {"batch_id": event["batch_id"], "quality": "PASS", "sha256": digest(b"valid")}
        (result / "audit.json").write_text(json.dumps(receipt))
        queue.audit(self.root, event)
        queue.candidate(self.root, event)

    def test_duplicate_submissions_create_one_job(self):
        scheduled = self.enqueue()
        manual = self.enqueue()
        self.assertEqual(manual, scheduled)
        self.assertEqual(set(manual), {"batch_id", "uri", "sha256"})
        self.assertTrue(queue.claim(self.root, scheduled))
        self.assertFalse(queue.claim(self.root, manual))
        queue.submit(self.root, scheduled)
        self.assertFalse(queue.claim(self.root, scheduled))

    def test_collision_and_restart_from_last_verified_snapshot(self):
        first = self.enqueue()
        self.assertTrue(queue.claim(self.root, first))
        self.approve(first)
        second = self.enqueue()
        self.assertEqual(second["sha256"], digest(b"B"))
        # A separate worker disappears after committing the claim, before reporting.
        crash = subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                "import os,sys; from pathlib import Path; "
                "from infra.dags import atlas_queue as q; "
                "p=Path(sys.argv[1]); os._exit(23 if q.claim(p,q.discover(p)) else 1)",
                str(self.root),
            ],
            check=False,
        )
        self.assertEqual(crash.returncode, 23)
        with self.assertRaises(FileNotFoundError):
            queue.audit(self.root, second)
        self.assertFalse((self.root / second["batch_id"] / "candidate.json").exists())
        self.assertEqual(self.enqueue(), second)
        self.assertFalse(queue.claim(self.root, second))
        self.approve(second)
        third = self.enqueue()
        self.assertEqual(third["sha256"], digest(b"C"))
        self.assertTrue(queue.claim(self.root, third))
        self.approve(third)
        queue.candidate(self.root, third)
        self.assertIsNone(queue.discover(self.root))
        self.assertFalse((self.root / "releases").exists())
        with sqlite3.connect(self.ledger) as db:
            self.addCleanup(db.close)
            rows = db.execute("SELECT state FROM run_ledger").fetchall()
            self.assertEqual(rows, [("verified",)] * 3)

    def test_hash_mismatch_cannot_advance(self):
        first = self.enqueue()
        self.assertTrue(queue.claim(self.root, first))
        result = self.root / first["batch_id"]
        result.mkdir()
        receipt = {"batch_id": first["batch_id"], "quality": "PASS", "sha256": digest(b"ok")}
        (result / "audit.json").write_text(json.dumps(receipt))
        (result / "artifact").write_bytes(b"truncated")
        with self.assertRaises(ValueError):
            queue.candidate(self.root, first)
        self.assertFalse((result / "candidate.json").exists())
        self.assertEqual(queue.discover(self.root), first)

    def test_wrong_input_and_reordered_history_rejected(self):
        first = self.enqueue()
        self.assertTrue(queue.claim(self.root, first))
        self.approve(first)
        (self.root / digest(b"B")).write_bytes(b"wrong")
        with self.assertRaises(ValueError):
            self.enqueue()
        self.feed.reverse()
        self.write_feed()
        with self.assertRaises(ValueError):
            queue.discover(self.root)

    def test_tampered_event_cannot_register_false_provenance(self):
        event = self.enqueue()
        self.assertTrue(queue.claim(self.root, event))
        with self.assertRaises(ValueError):
            self.approve({**event, "sha256": digest(b"forged")})
        self.assertFalse((self.root / event["batch_id"] / "candidate.json").exists())

    def test_failed_audit_cannot_advance(self):
        event = self.enqueue()
        self.assertTrue(queue.claim(self.root, event))
        result = self.root / event["batch_id"]
        result.mkdir()
        receipt = {"batch_id": event["batch_id"], "quality": "FAIL", "sha256": digest(b"ok")}
        (result / "audit.json").write_text(json.dumps(receipt))
        (result / "artifact").write_bytes(b"ok")
        with self.assertRaises(ValueError):
            queue.candidate(self.root, event)
        self.assertFalse((result / "candidate.json").exists())
