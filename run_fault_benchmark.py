"""Compare three EI strategies on fixed structured and random return failures."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from calibration_analysis import paired_comparison, parameter_ranges, parameter_recovery, summarize
from curves import reference_scales
from fault_replay import (
    FAULTS, HASH_RULES, METHODS, Attempt, curve_document, fault_masks,
    return_with_fault, run_fault_method, shared_initial, validator_examples,
)
from optimizers import sobol_order
from prepare_data import PARAMETERS, barrier_ev, normalize_parameters
from run_benchmark import audit_pool, dump, load_dataset, run_manifest, validate_settings
from score_evaluation import score_result


def write_run(trace, curves, label, attempts, checkpoints, audit, data, target_row, pool, pool_x):
    target, seed, scenario, method = label
    ids, theta, current = (data[field] for field in ("ids", "theta", "current"))
    best = None
    running_best = {}
    first_accepted = None
    passed_indices = []
    failures = Counter()
    for step, attempt in enumerate(attempts, 1):
        result = attempt.score
        if attempt.loss is None:
            failures[attempt.fault or result["status"]] += 1
        elif best is None or attempt.loss < best.loss:
            best = attempt
        if result["accepted"]:
            passed_indices.append(attempt.index)
            if first_accepted is None:
                first_accepted = step
        best_loss = best.loss if best is not None else None
        if step in checkpoints:
            running_best[str(step)] = best_loss
        errors = list(result.get("per_curve", {}).values()) or [None, None]
        candidate_row = pool[attempt.index]
        trace.writerow([
            target, seed, scenario, method, step, int(ids[candidate_row]), attempt.phase,
            attempt.raw_status, result["status"], attempt.fault, result.get("reason", ""), result["budget_charge"],
            int(result["accepted"]), *errors, attempt.loss, best_loss,
            attempt.valid_probability, attempt.selection_seconds, *theta[candidate_row],
        ])

    reference = current[target_row]
    fitted_row = pool[best.index] if best is not None else None
    best_id = int(ids[fitted_row]) if fitted_row is not None else None
    if fitted_row is not None:
        for bias, actual, fitted in zip(data["drain_v"], reference, current[fitted_row]):
            curves.writerows(
                [target, seed, scenario, method, best_id, bias, vg, a, f]
                for vg, a, f in zip(data["gate_v"], actual, fitted)
            )
    reference_theta = theta[target_row]
    reference_x = normalize_parameters(reference_theta, data["lower"], data["upper"], data["log_mask"])
    return {
        "target": target, "seed": seed, "scenario": scenario, "method": method,
        "best_candidate": best_id,
        "best_loss": best.loss if best is not None else None,
        "per_curve": list(best.score["per_curve"].values()) if best is not None else None,
        "oracle_gap": best.loss - audit["oracle_loss"] if best is not None else None,
        "passed": first_accepted is not None,
        "first_accepted": first_accepted,
        "pool_accepted_count": audit["accepted_count"],
        "invalid_attempts": failures.total(),
        "failure_counts": dict(failures),
        "observed_accepted_parameter_ranges": parameter_ranges(theta[pool[passed_indices]], pool_x[passed_indices]),
        "checkpoints": running_best,
        **parameter_recovery(
            reference_theta, reference_x,
            theta[fitted_row] if fitted_row is not None else None,
            pool_x[best.index] if best is not None else None,
        ),
        "selection_seconds": sum(attempt.selection_seconds for attempt in attempts),
    }


def run(config_path, profile_name, output, extreme_penalty=False):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    profile, settings = config["profiles"][profile_name], config["faults"]
    minimum_valid = settings["minimum_valid_initial"]
    truncated_points = settings["truncated_high_bias_points"]
    dataset_path = config_path.parent / config["dataset"]
    data = load_dataset(dataset_path)
    ids, theta, current = (data[field] for field in ("ids", "theta", "current"))
    grid, biases = data["gate_v"], data["drain_v"]
    pool = np.flatnonzero(data["split"] == "pool")
    pool = pool[np.argsort(ids[pool])]
    targets = np.flatnonzero(data["split"] == profile["split"])
    validate_settings(config, profile, len(pool), len(targets))
    targets = targets[:profile["target_count"]]
    initial_size, budget = profile["initial"], profile["budget"]
    if not 2 <= minimum_valid <= budget or not 2 <= truncated_points < len(grid):
        raise ValueError("The initial-valid minimum and truncated sweep length must fit the experiment.")
    if extreme_penalty and profile_name != "pilot":
        raise ValueError("The extreme penalty is restricted to the development pilot.")

    pool_x = normalize_parameters(theta[pool], data["lower"], data["upper"], data["log_mask"])
    orders = {seed: sobol_order(pool_x, budget, seed) for seed in profile["seeds"]}
    masks = fault_masks(ids[pool], pool_x, settings["masked_candidates"])
    methods = (*METHODS, "extreme_penalty") if extreme_penalty else METHODS
    tolerance, floor = config["acceptance_tolerance"], config["reference_scale_floor"]
    checkpoints = sorted({initial_size, (initial_size + budget) // 2, budget})
    output.mkdir(parents=True, exist_ok=False)
    manifest = run_manifest(
        config_path, dataset_path, config, profile_name, data, targets, len(pool),
        ("score_evaluation.py", "fault_replay.py", "run_fault_benchmark.py"),
    )
    mask_path = output / "fault_mask.json"
    dump(mask_path, {
        "dataset_sha256": manifest["dataset_sha256"],
        "structured_rule": "u_mobility + 0.6*(1-u_chi0) + 0.4*u_bandtailwidth",
        "hash_prefixes": HASH_RULES, "fault_order": FAULTS,
        "scenarios": {
            name: {str(ids[pool[index]]): str(mode) for index, mode in enumerate(mask) if mode}
            for name, mask in masks.items()
        },
    })
    manifest["fault_mask_sha256"] = hashlib.sha256(mask_path.read_bytes()).hexdigest()
    manifest["methods"] = methods
    manifest["scenarios"] = list(masks)
    manifest["shared_valid_counts"] = {
        name: {str(seed): int((mask[order[:initial_size]] == "").sum()) for seed, order in orders.items()}
        for name, mask in masks.items()
    }
    dump(output / "run_inputs.json", manifest)
    dump(output / "validator_checks.json", validator_examples())

    records, audits = [], []
    with (output / "iterations.csv").open("w", newline="", encoding="utf-8") as trace_file, (
        output / "best_curves.csv"
    ).open("w", newline="", encoding="utf-8") as curve_file:
        trace, curves = csv.writer(trace_file), csv.writer(curve_file)
        trace.writerow([
            "target", "seed", "scenario", "method", "evaluation", "candidate", "phase",
            "raw_status", "status", "fault", "reason", "budget_charge", "accepted", "error_0p1", "error_1p0",
            "loss", "best_loss", "valid_probability", "selection_seconds", *PARAMETERS,
        ])
        curves.writerow(["target", "seed", "scenario", "method", "candidate", "vd_V", "vg_V", "reference_y", "candidate_y"])
        for number, target_row in enumerate(targets, 1):
            target = int(ids[target_row])
            reference = current[target_row]
            reference_doc = curve_document(grid, biases, reference)
            scales = reference_scales(reference, floor)
            for scenario, mask in masks.items():
                def evaluate(index, phase):
                    mode = str(mask[index])
                    full = curve_document(grid, biases, current[pool[index]])
                    returned = return_with_fault(full, mode, truncated_points)
                    return Attempt(index, phase, mode, returned["status"], score_result(reference_doc, returned, floor, tolerance))

                histories = []
                for seed, order in orders.items():
                    shared = shared_initial(order, initial_size, evaluate, minimum_valid)
                    for method in methods:
                        history = run_fault_method(method, pool_x, shared, budget, evaluate, config["gp"])
                        histories.append((seed, method, history))
                valid = mask == ""
                audit = audit_pool(
                    current[pool[valid]], pool_x[valid], ids[pool[valid]], reference, scales,
                    None, config, pool_theta=theta[pool[valid]],
                )
                audit.update(target=target, scenario=scenario, barrier_eV=float(barrier_ev(theta[target_row])))
                audits.append(audit)
                for seed, method, attempts in histories:
                    records.append(write_run(
                        trace, curves, (target, seed, scenario, method), attempts, checkpoints, audit,
                        data, target_row, pool, pool_x,
                    ))
                trace_file.flush()
                curve_file.flush()
                print(f"[{number}/{len(targets)}] target {target:05d}, {scenario} complete", flush=True)

    reports, comparisons = {}, {}
    for scenario in masks:
        scoped = [row for row in records if row["scenario"] == scenario]
        reports[scenario] = summarize(scoped, methods, checkpoints)
        comparisons[scenario] = {
            f"{method}_minus_{baseline}": {
                field: paired_comparison(scoped, method, baseline, field)
                for field in ("best_loss", "invalid_attempts", "passed")
            }
            for method, baseline in (
                ("weighted_ei", "success_only"), ("weighted_ei", "fixed_penalty"), ("fixed_penalty", "success_only")
            )
        }
    dump(output / "summary.json", {"summary": reports, "paired_comparisons": comparisons, "runs": records})
    dump(output / "diagnostics.json", {"tasks": audits})
    print(f"Results saved to {output}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config.json"))
    parser.add_argument("--profile", choices=("smoke", "pilot", "formal"), default="smoke")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--extreme-penalty", action="store_true", help="Include the Loss=100 stress control in the pilot.")
    args = parser.parse_args()
    run(args.config, args.profile, args.out, args.extreme_penalty)
