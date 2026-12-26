"""Opt in from the frozen Phase 01 Linux CPU environment."""

import json
import os
import sqlite3
import unittest
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from infra import worker
from infra.dags import atlas_queue as queue


@unittest.skipUnless(os.environ.get("KS_TEST_CPU") == "1", "Phase 01 environment required")
class WorkerTests(unittest.TestCase):
    def test_duplicate_trigger_one_physical_build(self):
        with TemporaryDirectory() as scratch:
            root = Path(scratch)
            worker.stage(root)
            initial = queue.discover(root)
            self.assertIsNotNone(initial)
            for _ in range(2):
                queue.submit(root, queue.freeze(root, initial))
            self.assertTrue(worker.run(root))
            self.assertFalse(worker.run(root))
            queue.candidate(root, queue.audit(root, initial))
            jobs = list(root.glob("*/work/releases/*/release_manifest.json"))
            self.assertEqual(len(jobs), 1)
            manifest = json.loads(jobs[0].read_bytes())
            candidate = json.loads((root / initial["batch_id"] / "candidate.json").read_bytes())
            self.assertEqual(candidate["output_sha256"], manifest["file_hashes"]["atlas.npz"])
            self.assertIsNone(queue.discover(root))
            with closing(sqlite3.connect(root / "run_ledger.sqlite")) as db:
                db.row_factory = sqlite3.Row
                ledger = [dict(row) for row in db.execute("SELECT * FROM run_ledger")]
            self.assertEqual(
                ledger, [{"position": 0, "batch_id": initial["batch_id"], "state": "verified"}]
            )
            print(
                json.dumps(
                    {
                        "requests": 2,
                        "jobs": len(jobs),
                        "manifest": manifest,
                        "run_ledger": ledger,
                        "feed": json.loads((root / "changes.json").read_bytes()),
                    }
                )
            )
