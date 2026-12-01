"""Return controlled curve failures and compare failure handling during EI."""

import hashlib
import time
from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from optimizers import gp_posterior, scalar_ei
from score_evaluation import score_result


FAULTS = ("solver_failed", "missing_high_bias", "truncated_high_bias")
METHODS = ("fixed_penalty", "success_only", "weighted_ei")
HASH_RULES = {"random": "fault-control-v1", "mode": "fault-mode-v1"}


def fault_masks(ids, coordinates, count):
    if not 0 < count < len(ids):
        raise ValueError("Each fault mask must keep some candidates valid.")

    def hash_key(prefix, index):
        identifier = int(ids[index])
        digest = hashlib.sha256(f"{prefix}:{identifier:05d}".encode("utf-8")).digest()
        return digest, identifier

    risk = coordinates[:, 0] + 0.6 * (1 - coordinates[:, 1]) + 0.4 * coordinates[:, 7]
    selections = {
        "structured": np.lexsort((ids, -risk))[:count],
        "random": sorted(range(len(ids)), key=lambda index: hash_key(HASH_RULES["random"], index))[:count],
    }
    masks = {}
    for scenario, selected in selections.items():
        mask = np.full(len(ids), "", dtype="<U24")
        for order, index in enumerate(sorted(selected, key=lambda index: hash_key(HASH_RULES["mode"], index))):
            mask[index] = FAULTS[order % len(FAULTS)]
        masks[scenario] = mask
    return masks


def curve_document(grid, biases, current):
    return {
        "status": "ok",
        "x_unit": "V",
        "y_unit": "public_csv_y",
        "curves": [
            {"id": f"transfer_{bias:g}V", "condition": {"drain_V": float(bias)}, "x": grid.tolist(), "y": values.tolist()}
            for bias, values in zip(biases, current)
        ],
    }


def return_with_fault(document, mode, truncated_points):
    if mode == "":
        return document
    if mode == "solver_failed":
        return {**document, "status": "solver_failed", "curves": []}
    low, high = document["curves"]
    if mode == "missing_high_bias":
        return {**document, "curves": [low]}
    if mode == "truncated_high_bias":
        truncated = {**high, "x": high["x"][:truncated_points], "y": high["y"][:truncated_points]}
        return {**document, "curves": [low, truncated]}
    raise ValueError(f"Unknown fault mode: {mode}")


def validator_examples():
    grid = np.arange(32, dtype=float)
    biases = np.array([0.1, 1.0])
    current = np.stack([np.ones_like(grid), np.minimum(1 + grid / 12, 2)])
    reference = curve_document(grid, biases, current)
    complete = curve_document(grid, biases, 1.01 * current)
    results = {}
    for mode in FAULTS:
        defective = return_with_fault(complete, mode, 24)
        results[mode] = {"strict": score_result(reference, defective, 1e-12, 0.04)}
        if mode == "missing_high_bias":
            reduced_reference = {**reference, "curves": reference["curves"][:1]}
            results[mode]["available_curves_mutant"] = score_result(reduced_reference, defective, 1e-12, 0.04)
        if mode == "truncated_high_bias":
            low, high = defective["curves"]
            padded = {**high, "x": grid.tolist(), "y": np.interp(grid, high["x"], high["y"]).tolist()}
            results[mode]["endpoint_padding_mutant"] = score_result(
                reference, {**defective, "curves": [low, padded]}, 1e-12, 0.04
            )
    for label, ratio in (("closed_boundary", 1.04), ("above_boundary", 1.040001)):
        result = curve_document(grid, biases, np.stack([ratio * current[0], current[1]]))
        results[label] = {"strict": score_result(reference, result, 1e-12, 0.04)}
    return results


def feasibility_probability(train_x, valid, query_x):
    labels = np.asarray(valid, dtype=float)
    if labels.min() == labels.max():
        return np.full(len(query_x), (labels.sum() + 1) / (len(labels) + 2))
    design = np.column_stack([np.ones(len(train_x)), train_x])
    signs = 2 * labels - 1

    penalty_hessian = np.eye(design.shape[1])
    penalty_hessian[0, 0] = 0

    def stationary_equations(coefficients):
        margins = signs * (design @ coefficients)
        misclassification = expit(-margins)
        gradient = design.T @ (-signs * misclassification) + penalty_hessian @ coefficients
        curvature = misclassification * (1 - misclassification)
        hessian = design.T @ (design * curvature[:, None]) + penalty_hessian
        return gradient, hessian

    # This convex objective has a unique stationary point with both labels present.
    # Solving the gradient equations avoids line-search failures at roundoff scale.
    fit = root(
        stationary_equations, np.zeros(design.shape[1]), jac=True, method="hybr", options={"xtol": 1e-10}
    )
    residual = np.linalg.norm(fit.fun, ord=np.inf)
    if not np.isfinite(fit.x).all() or not np.isfinite(residual) or residual > 1e-8:
        raise RuntimeError(f"Feasibility model failed to fit: {fit.message} (gradient norm {residual:.3g})")
    return expit(fit.x[0] + query_x @ fit.x[1:])


@dataclass(frozen=True)
class Attempt:
    index: int
    phase: str
    fault: str
    raw_status: str
    score: dict
    selection_seconds: float = 0.0
    valid_probability: float | None = None

    @property
    def loss(self):
        return self.score["loss"]


def shared_initial(order, size, evaluate, minimum_valid):
    shared = [evaluate(index, "initial") for index in order[:size]]
    valid = sum(attempt.loss is not None for attempt in shared)
    for index in order[size:]:
        if valid >= minimum_valid:
            break
        attempt = evaluate(index, "sobol_fallback")
        shared.append(attempt)
        valid += attempt.loss is not None
    return shared


def run_fault_method(method, coordinates, shared, budget, evaluate, gp):
    attempts = list(shared)
    if len(attempts) == budget:
        return attempts
    if method == "fixed_penalty":
        initial_loss = [attempt.loss for attempt in attempts if attempt.loss is not None]
        low, high = np.quantile(initial_loss, [0.25, 0.75])
        penalty = max(initial_loss) + max(0.01, high - low)
    elif method == "extreme_penalty":
        penalty = 100.0
    else:
        penalty = None

    while len(attempts) < budget:
        start = time.perf_counter()
        chosen = np.array([attempt.index for attempt in attempts])
        losses = np.asarray([attempt.loss for attempt in attempts], dtype=float)
        valid = np.isfinite(losses)
        available = np.ones(len(coordinates), dtype=bool)
        available[chosen] = False
        unused = np.flatnonzero(available)
        query = coordinates[unused]
        if penalty is None:
            train_x, train_y = coordinates[chosen[valid]], losses[valid]
        else:
            train_x, train_y = coordinates[chosen], np.where(valid, losses, penalty)
        posterior = gp_posterior(
            train_x, train_y[:, None], query, gp["matern_length_scales"],
            gp["normalized_noise_variance"], gp["output_covariance_shrinkage"],
        )
        acquisition = scalar_ei(posterior, losses[valid].min())
        probability = None
        if method == "weighted_ei":
            probability = feasibility_probability(coordinates[chosen], valid, query)
            acquisition *= probability
        if not np.isfinite(acquisition).all():
            raise ValueError("Acquisition scores must be finite.")
        best = int(acquisition.argmax())
        elapsed = time.perf_counter() - start
        result = evaluate(int(unused[best]), "search")
        attempts.append(replace(
            result, selection_seconds=elapsed,
            valid_probability=float(probability[best]) if probability is not None else None,
        ))
    return attempts
