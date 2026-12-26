"""Inspect generated credentials in an isolated temporary directory only."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from infra.compose.provision import provision
from infra.worker import stage


class Credentials(unittest.TestCase):
    def test_shared_ledger_in_private_rootless_queue(self):
        with TemporaryDirectory() as tmp:
            target = Path(tmp) / "private"
            provision(target)
            queue = target / "queue"
            stage(queue)
            self.assertEqual(target.stat().st_mode & 0o777, 0o700)
            self.assertEqual(queue.stat().st_mode & 0o777, 0o770)
            self.assertEqual((queue / "run_ledger.sqlite").stat().st_mode & 0o777, 0o660)

    def test_roles_are_separate_and_no_anonymous_access_is_configured(self):
        with TemporaryDirectory() as tmp:
            target = Path(tmp) / "private"
            provision(target)
            self.assertTrue((target / "s3.json").is_file())
            users = json.loads((target / "s3.json").read_bytes())["identities"]
            self.assertEqual(
                {u["name"] for u in users}, {"ingest", "worker", "aggregate", "release"}
            )
            self.assertEqual(len({u["credentials"][0]["accessKey"] for u in users}), 4)
            for user in users:
                self.assertTrue(user["credentials"][0]["secretKey"])
                self.assertFalse(any("*" in a or ":" not in a for a in user["actions"]))
                if user["name"] != "release":
                    self.assertNotIn("Write:ks-releases", user["actions"])
            with self.assertRaises(FileExistsError):
                provision(target)
