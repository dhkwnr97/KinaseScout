"""Run Compose's offline resolver in WSL2. No container or daemon needed."""

import json
import shutil
import subprocess
import unittest
from pathlib import Path

COMPOSE = Path(__file__).resolve().parents[1] / "compose" / "compose.yaml"


@unittest.skipUnless(shutil.which("docker"), "run under WSL2 with Compose")
class ComposeTests(unittest.TestCase):
    def render(self, profile):
        process = subprocess.run(
            [
                "docker",
                "compose",
                "--env-file",
                "/dev/null",
                "-f",
                str(COMPOSE),
                "--profile",
                profile,
                "config",
                "--format",
                "json",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(process.returncode, 0, process.stderr)
        return json.loads(process.stdout)

    def test_local_storage_only(self):
        config = self.render("storage")
        self.assertEqual(set(config["services"]), {"seaweedfs"})
        storage = config["services"]["seaweedfs"]
        ports = [(p["host_ip"], p["target"]) for p in storage["ports"]]
        self.assertEqual(ports, [("127.0.0.1", 8333)])
        self.assertEqual([s["source"] for s in storage["secrets"]], ["s3"])
        self.assertIn("-s3.config=/run/secrets/s3", storage["command"])
        self.assertIn("-s3.iam=false", storage["command"])

    def test_scheduler_without_admin_ports_or_storage_credentials(self):
        config = self.render("scheduler")
        self.assertEqual(
            set(config["services"]),
            {
                "postgres",
                "migrate",
                "api",
                "scheduler",
                "dag-processor",
            },
        )
        for name, service in config["services"].items():
            self.assertFalse(service.get("ports"))
            self.assertNotIn("s3", [s["source"] for s in service["secrets"]])
            self.assertNotIn("latest", service["image"])
            if name != "postgres":
                self.assertEqual(service["environment"]["AIRFLOW__CORE__EXECUTOR"], "LocalExecutor")
        self.assertTrue(all(n["internal"] for n in config["networks"].values()))
