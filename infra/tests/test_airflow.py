"""Optional checks inside the pinned Airflow Python environment."""

import importlib.util
import sys
import unittest
from pathlib import Path
from unittest.mock import patch


@unittest.skipUnless(importlib.util.find_spec("airflow"), "Airflow environment required")
class AirflowTests(unittest.TestCase):
    def test_weekly_build_has_one_linear_path(self):
        directory = Path(__file__).resolve().parents[1] / "dags"
        with patch.object(sys, "path", [str(directory), *sys.path]):
            from weekly_atlas import weekly_atlas

        self.assertEqual(weekly_atlas.max_active_runs, 1)
        self.assertFalse(weekly_atlas.catchup)
        path = ["changes", "snapshot", "snakemake_request", "quality", "candidate"]
        self.assertEqual(len(weekly_atlas.tasks), len(path))
        for before, after in zip(path, path[1:], strict=False):
            self.assertEqual(weekly_atlas.get_task(before).downstream_task_ids, {after})
