import json
import unittest
from pathlib import Path

import numpy as np

from curves import acceptance_limit, align_curve, all_curves_pass, curve_errors, reference_scales
from optimizers import sobol_order
from prepare_data import barrier_ev
from run_benchmark import run_method
from score_evaluation import score_result


ROOT = Path(__file__).resolve().parents[1]


class CalibrationBoundaryTests(unittest.TestCase):
    def test_average_cannot_hide_a_failed_required_curve(self):
        ref = json.loads((ROOT / "examples/reference.json").read_text(encoding="utf-8"))
        result = json.loads((ROOT / "examples/evaluation.json").read_text(encoding="utf-8"))
        scored = score_result(ref, result, 1e-12, 0.04)
        self.assertAlmostEqual(scored["loss"], 0.05)
        self.assertLess(np.mean(list(scored["per_curve"].values())), 0.04)
        self.assertFalse(scored["accepted"])
        result["curves"].pop()
        self.assertEqual(score_result(ref, result, 1e-12, 0.04)["status"], "invalid_curves")
        result["status"] = "solver_failed"
        failed = score_result(ref, result, 1e-12, 0.04)
        self.assertEqual(failed["budget_charge"], 1)
        self.assertIsNone(failed["loss"])

    def test_closed_acceptance_threshold(self):
        self.assertTrue(all_curves_pass([0.0625, 0.01], 0.0625, 2))
        limit = acceptance_limit(0.0625)
        self.assertTrue(all_curves_pass([limit, 0.01], 0.0625, 2))
        self.assertFalse(all_curves_pass([np.nextafter(limit, 1), 0.01], 0.0625, 2))
        self.assertFalse(all_curves_pass([0.0], 0.0625, 2))

    def test_nominal_barrier_uses_the_published_nickel_work_function(self):
        theta = np.zeros((2, 8))
        theta[:, 1] = [4.98, 4.60]
        np.testing.assert_allclose(barrier_ev(theta), [0.03, 0.41])

    def test_alignment_covers_both_endpoints(self):
        np.testing.assert_allclose(align_curve([2, 1, 0], [4, 2, 0], [0, 0.5, 2]), [0, 1, 4])
        with self.assertRaises(ValueError):
            align_curve([0, 1], [0, 2], [0, 1.001])
        with self.assertRaises(ValueError):
            align_curve([0, 0, 1], [0, 0, 2], [0, 1])

    def test_scores_preserve_current_units_and_require_every_curve(self):
        reference = np.array([[0.0, 1.0], [0.0, 4.0]])
        candidate = reference * 1.1
        expected = curve_errors(candidate, reference, reference_scales(reference, 1e-3))
        np.testing.assert_allclose(expected, [0.1, 0.1])
        np.testing.assert_allclose(curve_errors(reference, reference, reference_scales(reference, 1e-3)), [0, 0])
        np.testing.assert_allclose(
            curve_errors(candidate * 1000, reference * 1000, reference_scales(reference * 1000, 1.0)), expected,
        )
        with self.assertRaises(ValueError):
            curve_errors(candidate[:1], reference, reference_scales(reference, 1e-3))

    def test_all_methods_share_initial_points_and_only_query_unseen_rows(self):
        rng = np.random.default_rng(97)
        parameters = rng.uniform(size=(24, 8))
        expected_curves = rng.uniform(size=(24, 2, 8))
        reference = expected_curves[1]
        scales = reference_scales(reference, 1e-12)
        order = sobol_order(parameters, 10, 11)
        self.assertEqual(order, sobol_order(parameters, 10, 11))
        config = json.loads((ROOT / "config.json").read_text(encoding="utf-8"))
        initial = expected_curves[order[:5]]
        for method in config["methods"]:
            called = []

            def evaluate(index):
                self.assertNotIn(index, called + order[:5])
                called.append(index)
                return expected_curves[index]

            chosen, errors, _, _ = run_method(method, parameters, reference, scales, order, initial, evaluate, config, 11)
            self.assertEqual(chosen.tolist(), order[:5] + called)
            self.assertEqual(len(chosen), 10)
            self.assertEqual(len(set(chosen)), len(chosen))
            np.testing.assert_allclose(errors, curve_errors(expected_curves[chosen], reference, scales))


if __name__ == "__main__":
    unittest.main()
