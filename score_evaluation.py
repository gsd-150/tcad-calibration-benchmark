"""Validate and score a simulator result using the documented JSON contract."""

import argparse
import json
from copy import deepcopy
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

import numpy as np

from curves import acceptance_limit, align_curve, all_curves_pass, curve_errors, reference_scales


WINDOW_METRICS = {"on": "linear_relative_rmse", "subthreshold": "log10_rmse_decades"}


def indexed_curves(document):
    curves = {curve["id"]: curve for curve in document["curves"]}
    if not curves or len(curves) != len(document["curves"]):
        raise ValueError("Curve IDs must be unique and nonempty.")
    return curves


def matching_result_curves(reference, expected, result):
    actual = indexed_curves(result)
    if set(expected) != set(actual) or any(reference[unit] != result[unit] for unit in ("x_unit", "y_unit")):
        raise ValueError("The required curves and both units must match the reference.")
    for identifier, curve in expected.items():
        if actual[identifier]["condition"] != curve["condition"]:
            raise ValueError(f"Wrong operating conditions for {identifier}.")
    return actual


def unscored(status, reason=None):
    score = {"status": status, "budget_charge": 1, "accepted": False, "loss": None}
    if reason is not None:
        score["reason"] = reason
    return score


def score_result(reference, result, scale_floor, tolerance):
    expected = indexed_curves(reference)
    grids = [np.asarray(curve["x"], dtype=float) for curve in expected.values()]
    reference_values = np.stack([
        align_curve(grid, curve["y"], grid) for grid, curve in zip(grids, expected.values())
    ])
    scales = reference_scales(reference_values, scale_floor)
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Tolerance must be nonnegative and finite.")
    if result["status"] != "ok":
        return unscored(result["status"])
    try:
        actual = matching_result_curves(reference, expected, result)
        aligned = [align_curve(actual[key]["x"], actual[key]["y"], grid) for key, grid in zip(expected, grids)]
        errors = curve_errors(np.stack(aligned), reference_values, scales)
    except (KeyError, TypeError, ValueError) as exc:
        return unscored("invalid_curves", str(exc))
    return {
        "status": "ok", "budget_charge": 1,
        "accepted": all_curves_pass(errors, tolerance, len(expected)),
        "loss": float(errors.max()), "per_curve": dict(zip(expected, errors.tolist())),
    }


def finite_number(value, name):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{name} must be a finite number.")
    return value


def flagged_samples(curve):
    grid = np.asarray(curve["x"], dtype=float)
    current = np.asarray(curve["y"], dtype=float)
    if grid.ndim != 1 or current.shape != grid.shape:
        raise ValueError("A sweep needs paired voltage and current samples.")
    flags = np.asarray(curve.get("valid_points", np.ones(grid.shape, dtype=bool)))
    if flags.shape != grid.shape or flags.dtype.kind != "b":
        raise ValueError("valid_points must contain one boolean per sample.")
    return grid, current, flags


@dataclass(frozen=True)
class TransferWindows:
    grid: np.ndarray
    sign: int
    current: np.ndarray
    masks: dict
    tolerances: dict
    audit: dict

    @classmethod
    def freeze(cls, reference, rule):
        grid, raw_current, quality = flagged_samples(reference)
        current = align_curve(grid, np.where(quality, raw_current, 0), grid)
        sign = finite_number(rule["current_sign"], "current_sign")
        if sign not in (-1, 1):
            raise ValueError("current_sign must be 1 or -1.")
        current *= sign
        noise = finite_number(rule["reference_noise_floor"], "reference_noise_floor")
        drift = finite_number(rule["numerical_zero_drift_floor"], "numerical_zero_drift_floor")
        if min(noise, drift) < 0:
            raise ValueError("Current floors must be nonnegative.")
        floor = max(noise, drift)
        compliance = rule["compliance_limit"]
        if compliance is None and "valid_points" in reference:
            compliance = np.inf  # The recorded reference flags already exclude compliance-limited points.
        elif finite_number(compliance, "compliance_limit") <= floor:
            raise ValueError("compliance_limit must exceed the effective current floor.")

        magnitude = np.abs(current)
        reliable = quality & (magnitude > floor) & (magnitude < compliance)
        masks, ranges, tolerances = {}, {}, {}
        audit = {"effective_current_floor": floor, "windows": {}}
        for window, metric in WINDOW_METRICS.items():
            settings = rule[window]
            lower, upper = (finite_number(value, f"{window}.gate_range_V") for value in settings["gate_range_V"])
            minimum = settings["min_points"]
            tolerance = finite_number(settings[metric], metric)
            if lower >= upper or type(minimum) is not int or minimum < 1 or tolerance <= 0:
                raise ValueError(f"{window} needs an increasing range, a positive point count and a positive tolerance.")
            in_range = (grid >= lower) & (grid <= upper)
            selected = in_range & reliable
            if np.any(current[selected] <= 0):
                raise ValueError(f"Reference polarity disagrees with current_sign in {window}.")
            count = int(selected.sum())
            if count < minimum:
                raise ValueError(f"{window} has {count} valid reference points, needs at least {minimum}.")
            masks[window], ranges[window], tolerances[metric] = selected, (lower, upper), tolerance
            audit["windows"][window] = {
                "selected_indices": np.flatnonzero(selected).tolist(),
                "selected_gate_V": grid[selected].tolist(),
                "invalid_quality": int((in_range & ~quality).sum()),
                "at_or_below_floor": int((in_range & quality & (magnitude <= floor)).sum()),
                "at_or_above_compliance": int((in_range & quality & (magnitude >= compliance)).sum()),
            }
        on, subthreshold = ranges["on"], ranges["subthreshold"]
        if max(on[0], subthreshold[0]) <= min(on[1], subthreshold[1]):
            raise ValueError("On and subthreshold voltage ranges must be disjoint.")
        return cls(grid.copy(), int(sign), current, masks, tolerances, audit)

    def measure(self, candidate):
        voltage, current, quality = flagged_samples(candidate)
        usable = quality & np.isfinite(current)
        aligned = self.sign * align_curve(voltage, np.where(usable, current, 0), self.grid)
        on, subthreshold = self.masks["on"], self.masks["subthreshold"]
        required = self.grid[on | subthreshold]
        if not usable.all():
            order = np.argsort(voltage)
            sorted_voltage = voltage[order]
            right = np.searchsorted(sorted_voltage, required)
            left = right - (sorted_voltage[right] != required)
            missing = ~(usable[order[left]] & usable[order[right]])
            if missing.any():
                raise ValueError(f"Missing valid interpolation samples at Vg={required[missing][0]:g} V.")
        wrong_sign = (on | subthreshold) & (aligned < 0)
        zero_subthreshold = subthreshold & (aligned == 0)
        if wrong_sign.any():
            raise ValueError(f"Wrong current polarity at Vg={self.grid[wrong_sign][0]:g} V.")
        if zero_subthreshold.any():
            raise ValueError(f"Zero subthreshold current at Vg={self.grid[zero_subthreshold][0]:g} V.")
        on_reference = self.current[on]
        # Rescale both sides of the linear metric before squaring small currents.
        scale = on_reference.max()
        with np.errstate(over="raise", invalid="raise"):
            linear_residual = (aligned[on] - on_reference) / scale
            linear = np.sqrt(np.mean(linear_residual ** 2) / np.mean((on_reference / scale) ** 2))
            log_residual = np.log10(aligned[subthreshold]) - np.log10(self.current[subthreshold])
            log_error = np.sqrt(np.mean(log_residual ** 2))
        return {"linear_relative_rmse": float(linear), "log10_rmse_decades": float(log_error)}


class WindowedScorer:
    """Freeze two transfer-curve masks once for a series of candidate evaluations."""

    def __init__(self, reference, policy):
        self._units = {name: reference[name] for name in ("x_unit", "y_unit")}
        if self._units["x_unit"] != "V" or not self._units["y_unit"] or policy["current_unit"] != self._units["y_unit"]:
            raise ValueError("The reference must use volts and the policy must match its current unit.")
        curves = indexed_curves(reference)
        rules = policy["curves"]
        if len(curves) != 2 or set(curves) != set(rules):
            raise ValueError("The policy must cover exactly the two reference curve IDs.")
        self._conditions = {key: {"condition": deepcopy(curve["condition"])} for key, curve in curves.items()}
        biases = {finite_number(curve["condition"]["drain_V"], "drain_V") for curve in curves.values()}
        if len(biases) != 2:
            raise ValueError("The two reference drain biases must be distinct.")

        self._windows = {}
        for key, curve in curves.items():
            try:
                self._windows[key] = TransferWindows.freeze(curve, rules[key])
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"{key}: {exc}") from exc

    def reference_audit(self):
        return {key: deepcopy(windows.audit) for key, windows in self._windows.items()}

    def score(self, result):
        try:
            status = result["status"]
            if not isinstance(status, str) or not status:
                raise ValueError("The result needs a status.")
            if status != "ok":
                return unscored(status, result.get("reason"))
            actual = matching_result_curves(self._units, self._conditions, result)
        except (KeyError, TypeError, ValueError) as exc:
            return unscored("invalid_curves", str(exc))

        per_curve = {}
        loss = 0.0
        for key, windows in self._windows.items():
            try:
                errors = windows.measure(actual[key])
                ratio = max(errors[metric] / tolerance for metric, tolerance in windows.tolerances.items())
                if not isfinite(ratio):
                    raise ValueError("The normalized error is outside the finite numeric range.")
            except (KeyError, TypeError, ValueError, OverflowError, FloatingPointError) as exc:
                return unscored("invalid_curves", f"{key}: {exc}")
            loss = max(loss, ratio)
            per_curve[key] = {
                **errors,
                "valid_points_by_window": {name: int(mask.sum()) for name, mask in windows.masks.items()},
            }
        return {
            "status": "ok", "budget_charge": 1, "accepted": loss <= acceptance_limit(1.0),
            "loss": loss, "per_curve": per_curve,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--result", type=Path)
    parser.add_argument("--scale-floor", type=float)
    parser.add_argument("--tolerance", type=float)
    parser.add_argument("--policy", type=Path, help="Transfer-curve windows and tolerances. Omit --result for reference preflight.")
    args = parser.parse_args()
    if args.policy is None and (args.result is None or args.scale_floor is None or args.tolerance is None):
        parser.error("Whole-curve scoring requires --result, --scale-floor and --tolerance.")
    if args.policy is not None and (args.scale_floor is not None or args.tolerance is not None):
        parser.error("Windowed scoring takes its current floors and tolerances from --policy.")
    try:
        reference = json.loads(args.reference.read_text(encoding="utf-8"))
        result = json.loads(args.result.read_text(encoding="utf-8")) if args.result is not None else None
        if args.policy is None:
            score = score_result(reference, result, args.scale_floor, args.tolerance)
        else:
            policy = json.loads(args.policy.read_text(encoding="utf-8"))
            scorer = WindowedScorer(reference, policy)
            score = {"status": "ready", "curve_windows": scorer.reference_audit()} if args.result is None else scorer.score(result)
    except (OSError, KeyError, TypeError, ValueError, OverflowError) as exc:
        parser.error(str(exc))
    print(json.dumps(score, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
