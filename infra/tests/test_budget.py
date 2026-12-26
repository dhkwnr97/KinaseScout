"""Use only simulated leases. No provider SDK is needed."""

import unittest

from infra.mock_lease import SCENARIOS, estimate, simulate


class BudgetTest(unittest.TestCase):
    def test_ceiling_and_identity(self):
        self.assertEqual(estimate(61, 60, 10, [1, 2, 3, 4]), 30)
        for cap, permission in [(None, True), (29, True), (30, False)]:
            self.assertEqual(simulate("normal", cap, permission)["created"], 0)
        for bad in (-1, True, 1.1):
            with self.assertRaises(ValueError):
                estimate(61, 60, bad, [0] * 4)

    def test_termination(self):
        for scenario in SCENARIOS:
            result = simulate(scenario, 30, True)
            self.assertEqual(result["created"], 1)
            self.assertEqual(result["remaining"], [])
            self.assertEqual(result["foreign_changes"], 0)
            self.assertEqual(result["cleanup_status"], "verified_simulation")
            self.assertLessEqual(result["elapsed_s"], 61)

    def test_private_data_never_staged(self):
        for entry in ("../public", "kubeconfig", "cases/private", "K3S_TOKEN", "id_rsa"):
            with self.assertRaises(ValueError):
                simulate("normal", 30, True, (entry,))
