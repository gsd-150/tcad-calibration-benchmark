import unittest
from copy import deepcopy

from score_evaluation import WindowedScorer, score_result


def transfer_fixture():
    reference = {"x_unit": "V", "y_unit": "A", "curves": []}
    rules = {"current_unit": "A", "curves": {}}
    for key, bias in (("low", 0.1), ("high", 1.0)):
        reference["curves"].append({
            "id": key, "condition": {"drain_V": bias}, "x": list(range(8)),
            "y": [-1e-11, 1e-10, 2e-10, 3e-10, None, 1e-5, 2e-5, 1e-3],
            "valid_points": [True, True, True, True, False, True, True, True],
        })
        rules["curves"][key] = {
            "current_sign": 1, "reference_noise_floor": 5e-11, "numerical_zero_drift_floor": 1e-10,
            "compliance_limit": 1e-3,
            "on": {"gate_range_V": [5, 7], "min_points": 2, "linear_relative_rmse": 0.04},
            "subthreshold": {"gate_range_V": [0, 4], "min_points": 2, "log10_rmse_decades": 0.15},
        }
    result = deepcopy(reference)
    result["status"] = "ok"
    return reference, rules, result


class WindowedScoringTests(unittest.TestCase):
    def test_reference_masks_are_frozen_and_drop_noise_drift_quality_and_compliance(self):
        reference, rules, result = transfer_fixture()
        scorer = WindowedScorer(reference, rules)
        audit = scorer.reference_audit()["low"]
        self.assertEqual(audit["effective_current_floor"], 1e-10)
        self.assertEqual(audit["windows"]["on"]["selected_indices"], [5, 6])
        self.assertEqual(audit["windows"]["on"]["at_or_above_compliance"], 1)
        self.assertEqual(audit["windows"]["subthreshold"]["selected_indices"], [2, 3])
        self.assertEqual(audit["windows"]["subthreshold"]["at_or_below_floor"], 2)
        self.assertEqual(audit["windows"]["subthreshold"]["invalid_quality"], 1)
        result["curves"][0]["y"][1] *= -1
        reference["curves"][0]["y"][2] *= -1
        rules["curves"]["low"]["subthreshold"]["min_points"] = 3
        score = scorer.score(result)
        self.assertTrue(score["accepted"])
        self.assertEqual(score["loss"], 0.0)
        self.assertEqual(score["per_curve"]["low"]["valid_points_by_window"], {"on": 2, "subthreshold": 2})

    def test_wrong_sign_and_zero_in_either_required_subthreshold_window_are_invalid(self):
        reference, rules, result = transfer_fixture()
        scorer = WindowedScorer(reference, rules)
        for index in (0, 1):
            for current, reason in ((-2e-10, "Wrong current polarity"), (0.0, "Zero subthreshold current")):
                with self.subTest(curve=index, current=current):
                    candidate = deepcopy(result)
                    candidate["curves"][index]["y"][2] = current
                    score = scorer.score(candidate)
                    self.assertEqual(score["status"], "invalid_curves")
                    self.assertEqual(score["budget_charge"], 1)
                    self.assertFalse(score["accepted"])
                    self.assertIsNone(score["loss"])
                    self.assertIn(reason, score["reason"])

    def test_low_nonzero_candidate_current_keeps_its_log_residual(self):
        reference, rules, result = transfer_fixture()
        result["curves"][1]["y"][2:4] = [2e-11, 3e-11]
        scorer = WindowedScorer(reference, rules)
        score = scorer.score(result)
        self.assertEqual(score["status"], "ok")
        self.assertFalse(score["accepted"])
        self.assertAlmostEqual(score["loss"], 1.0 / 0.15)
        self.assertAlmostEqual(score["per_curve"]["high"]["log10_rmse_decades"], 1.0)
        self.assertEqual(score["per_curve"]["high"]["linear_relative_rmse"], 0.0)
        self.assertEqual(score["per_curve"]["low"]["log10_rmse_decades"], 0.0)
        for document in (reference, result):
            for curve in document["curves"]:
                curve["y"][4] = 0.0
        self.assertTrue(score_result(reference, result, 1e-12, 0.04)["accepted"])

    def test_linear_boundary_and_declared_negative_current_convention(self):
        reference, rules, result = transfer_fixture()
        for document in (reference, result):
            for curve in document["curves"]:
                curve["y"] = [(-value if value is not None else None) for value in curve["y"]]
        for rule in rules["curves"].values():
            rule["current_sign"] = -1
        scorer = WindowedScorer(reference, rules)
        result["curves"][0]["y"][5:7] = [-1.04e-5, -2.08e-5]
        score = scorer.score(result)
        self.assertTrue(score["accepted"])
        self.assertAlmostEqual(score["loss"], 1.0)
        result["curves"][0]["y"][5:7] = [-1.041e-5, -2.082e-5]
        score = scorer.score(result)
        self.assertEqual(score["status"], "ok")
        self.assertFalse(score["accepted"])
        self.assertAlmostEqual(score["per_curve"]["low"]["linear_relative_rmse"], 0.041)

    def test_interpolation_requires_usable_neighbors_and_complete_sweep(self):
        reference, rules, result = transfer_fixture()
        scorer = WindowedScorer(reference, rules)
        low = result["curves"][0]
        low["x"] = [7, 6, 5, 3, 1, 0]
        low["y"] = [1e-3, 2e-5, 1e-5, 3e-10, 1e-10, -1e-11]
        low["valid_points"] = [True] * 6
        self.assertTrue(scorer.score(result)["accepted"])
        low["valid_points"][4] = False
        score = scorer.score(result)
        self.assertEqual(score["status"], "invalid_curves")
        self.assertIn("at Vg=2 V", score["reason"])
        for field in ("x", "y", "valid_points"):
            low[field].pop(0)
        self.assertIn("full grid", scorer.score(result)["reason"])

    def test_reference_preflight_rejects_bad_configuration_before_any_attempt(self):
        reference, rules, _ = transfer_fixture()
        rules["curves"]["low"]["subthreshold"]["min_points"] = 3
        with self.assertRaisesRegex(ValueError, "2 valid reference points"):
            WindowedScorer(reference, rules)
        rules["curves"]["low"]["subthreshold"]["min_points"] = 2
        rules["curves"]["low"]["compliance_limit"] = None
        reference["curves"][0]["valid_points"][-1] = False
        self.assertEqual(WindowedScorer(reference, rules).reference_audit()["low"]["windows"]["on"]["selected_indices"], [5, 6])
        reference["curves"][0]["y"][2] = -2e-10
        with self.assertRaisesRegex(ValueError, "Reference polarity"):
            WindowedScorer(reference, rules)

    def test_missing_curves_and_solver_failures_consume_attempts_without_a_loss(self):
        reference, rules, result = transfer_fixture()
        scorer = WindowedScorer(reference, rules)
        result["curves"].pop()
        self.assertEqual(scorer.score(result)["status"], "invalid_curves")
        score = scorer.score({"status": "solver_failed", "reason": "example solver fault"})
        self.assertEqual(score, {
            "status": "solver_failed", "reason": "example solver fault",
            "budget_charge": 1, "accepted": False, "loss": None,
        })


if __name__ == "__main__":
    unittest.main()
