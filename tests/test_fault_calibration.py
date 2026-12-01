import json
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.special import expit, logit

from fault_replay import FAULTS, Attempt, feasibility_probability, run_fault_method, shared_initial, validator_examples
from run_benchmark import audit_pool


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config.json").read_text(encoding="utf-8"))


class FaultCalibrationTests(unittest.TestCase):
    def test_strict_contract_vs_mutants_and_numeric_boundary(self):
        cases = validator_examples()
        for mode in FAULTS:
            result = cases[mode]["strict"]
            self.assertEqual(result["status"], "solver_failed" if mode == "solver_failed" else "invalid_curves")
            self.assertEqual(result["budget_charge"], 1)
            self.assertIsNone(result["loss"])
            self.assertFalse(result["accepted"])
        self.assertTrue(cases["missing_high_bias"]["available_curves_mutant"]["accepted"])
        self.assertTrue(cases["truncated_high_bias"]["endpoint_padding_mutant"]["accepted"])
        for label, accepted in (("closed_boundary", True), ("above_boundary", False)):
            self.assertEqual(cases[label]["strict"]["status"], "ok")
            self.assertEqual(cases[label]["strict"]["accepted"], accepted)

    def test_only_accepted_candidates_form_an_accepted_curve_pair(self):
        reference = np.ones((2, 32))
        x = np.zeros((4, 8))
        x[:, 4] = [0.0, 0.4, 0.2, 0.7]
        ids = np.array([1, 2, 3, 4])
        currents = np.asarray([reference * factor for factor in (1.05, 1.052, 1.03, 1.038)])
        audit = audit_pool(currents[:2], x[:2], ids[:2], reference, np.ones(2), None, CONFIG, pool_theta=x[:2])
        self.assertIsNone(audit["similar_curve_different_parameter_pair"])
        self.assertEqual(audit["accepted_count"], 0)
        self.assertEqual(audit["accepted_parameter_ranges"]["count"], 0)
        audit = audit_pool(currents, x, ids, reference, np.ones(2), None, CONFIG, pool_theta=x)
        self.assertEqual(audit["accepted_candidate_ids"], [3, 4])
        self.assertEqual(audit["similar_curve_different_parameter_pair"]["candidate_ids"], [3, 4])

    def test_weighted_ei_learns_only_from_attempts_and_preserves_budget(self):
        coordinates = np.random.default_rng(1).random((12, 8))
        queried = []

        def evaluate(index, phase):
            self.assertNotIn(index, queried)
            queried.append(index)
            loss = 0.03 + 0.01 * index if index % 3 else None
            return Attempt(index, phase, "", "ok", {"loss": loss})

        shared = shared_initial(list(range(8)), 3, evaluate, 3)
        self.assertEqual(queried, [0, 1, 2, 3, 4])
        self.assertEqual([item.phase for item in shared[-2:]], ["sobol_fallback", "sobol_fallback"])
        with patch("fault_replay.feasibility_probability", wraps=feasibility_probability) as fit:
            result = run_fault_method("weighted_ei", coordinates, shared, 8, evaluate, CONFIG["gp"])
        self.assertEqual(len(result), 8)
        self.assertEqual([attempt.index for attempt in result], queried)
        self.assertEqual(len(fit.call_args_list), 3)
        for step, call in enumerate(fit.call_args_list, len(shared)):
            trained, labels, options = call.args
            ids_seen = queried[:step]
            np.testing.assert_allclose(trained, coordinates[ids_seen])
            np.testing.assert_array_equal(labels, [index % 3 != 0 for index in ids_seen])
            self.assertEqual(len(options), len(coordinates) - step)
            self.assertTrue(0 < result[step].valid_probability < 1)

    def test_feasibility_weights_satisfy_the_regularized_likelihood(self):
        coordinates = np.random.default_rng(4).uniform(size=(64, 8))
        valid = coordinates[:, 0] + 0.4 * coordinates[:, 4] < 1.05
        probes = np.vstack([np.zeros(8), np.eye(8)])
        logits = logit(feasibility_probability(coordinates, valid, probes))
        intercept, weights = logits[0], logits[1:] - logits[0]
        residual = expit(intercept + coordinates @ weights) - valid
        self.assertAlmostEqual(residual.sum(), 0, places=8)
        np.testing.assert_allclose(coordinates.T @ residual + weights, 0, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
