"""Replay the Bennett development pilot with two scoring windows per drain bias."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from curves import acceptance_limit, curve_errors, reference_scales
from fault_replay import Attempt, curve_document, run_fault_method
from optimizers import sobol_order
from prepare_data import normalize_parameters
from run_benchmark import dump, load_dataset, run_manifest
from score_evaluation import WINDOW_METRICS, WindowedScorer


ROOT = Path(__file__).resolve().parent


def summarize_run(history, pool_ids):
    best = min((entry for entry in history if entry.loss is not None), key=lambda entry: entry.loss)
    hits = [step for step, entry in enumerate(history, 1) if entry.score["accepted"]]
    return {
        "attempts": len(history),
        "unscored": sum(entry.loss is None for entry in history),
        "accepted_count": len(hits),
        "first_accepted_attempt": hits[0] if hits else None,
        "best_candidate": int(pool_ids[best.index]),
        "best_loss": best.loss,
        "best_per_curve": best.score["per_curve"],
    }


def audit_pool(score_candidate, pool_ids, legacy_losses, legacy_tolerance, policy):
    legacy_limit = acceptance_limit(legacy_tolerance)
    ratio_limit = acceptance_limit(1.0)
    counts = {"unscored": 0, "accepted": 0, "legacy_accepted": int((legacy_losses <= legacy_limit).sum()),
              "legacy_and_on_pass_subthreshold_fails": 0}
    accepted_ids = []
    example = None
    for index, candidate_id in enumerate(pool_ids):
        score = score_candidate(index)
        if score["loss"] is None:
            counts["unscored"] += 1
            continue
        if score["accepted"]:
            counts["accepted"] += 1
            accepted_ids.append(int(candidate_id))
        if score["accepted"] or legacy_losses[index] > legacy_limit:
            continue
        on_passes = all(
            metrics["linear_relative_rmse"] / policy["curves"][key]["on"]["linear_relative_rmse"] <= ratio_limit
            for key, metrics in score["per_curve"].items()
        )
        if on_passes:
            counts["legacy_and_on_pass_subthreshold_fails"] += 1
            if example is None or legacy_losses[index] < example["legacy_loss"]:
                example = {"candidate": int(candidate_id), "legacy_loss": float(legacy_losses[index]), **score}
    return {**counts, "accepted_ids": accepted_ids, "example_log_rejection": example}


def run(output):
    config_path = ROOT / "config.json"
    policy_path = ROOT / "examples/transfer_window_policy.bennett.json"
    config = json.loads(config_path.read_text(encoding="utf-8"))
    policy = json.loads(policy_path.read_text(encoding="utf-8"))
    profile = config["profiles"]["pilot"]
    initial, budget = profile["initial"], profile["budget"]
    dataset_path = ROOT / config["dataset"]
    data = load_dataset(dataset_path)
    pool = np.flatnonzero(data["split"] == "pool")
    pool = pool[np.argsort(data["ids"][pool])]
    pool_ids, pool_current = data["ids"][pool], data["current"][pool]
    coordinates = normalize_parameters(data["theta"][pool], data["lower"], data["upper"], data["log_mask"])
    targets = np.flatnonzero(data["split"] == profile["split"])[:profile["target_count"]]
    grid, biases = data["gate_v"], data["drain_v"]
    metric_columns = [(key, metric) for key in policy["curves"] for metric in WINDOW_METRICS.values()]

    output.mkdir(parents=True, exist_ok=False)
    dump(output / "run_inputs.json", {
        **run_manifest(config_path, dataset_path, config, "pilot", data, targets, len(pool),
                       ("fault_replay.py", "score_evaluation.py", "run_windowed_pilot.py")),
        "mode": "bennett_offline_windowed",
        "policy_sha256": hashlib.sha256(policy_path.read_bytes()).hexdigest(),
        "policy": policy,
    })
    reports = []
    with (output / "iterations.csv").open("w", encoding="utf-8", newline="") as stream:
        trace = csv.writer(stream)
        trace.writerow(["target", "seed", "method", "attempt", "candidate", "phase", "status", "budget_charge", "accepted",
                        "loss", "legacy_loss", "reason", *(f"{key}/{metric}" for key, metric in metric_columns)])
        for row in targets:
            target = int(data["ids"][row])
            reference = data["current"][row]
            reference_document = curve_document(grid, biases, reference)
            scorer = WindowedScorer(reference_document, policy)
            if scorer.score(reference_document)["loss"] != 0.0:
                raise ValueError(f"The reference for {target} failed its own scoring preflight.")
            dump(output / f"reference_{target}.json", reference_document)

            def score_candidate(index):
                return scorer.score(curve_document(grid, biases, pool_current[index]))

            def evaluate(index, phase):
                return Attempt(index, phase, "", "ok", score_candidate(index))

            legacy_losses = curve_errors(pool_current, reference, reference_scales(reference, config["reference_scale_floor"])).max(axis=-1)
            runs = []
            for seed in profile["seeds"]:
                order = sobol_order(coordinates, budget, seed)
                shared = [evaluate(index, "initial") for index in order[:initial]]
                valid_initial = sum(entry.loss is not None for entry in shared)
                if valid_initial < config["faults"]["minimum_valid_initial"]:
                    raise ValueError(f"Target {target} has too few valid shared attempts for the GP fit.")
                histories = {
                    "sobol": shared + [evaluate(index, "search") for index in order[initial:]],
                    "scalar_gp_ei": run_fault_method("success_only", coordinates, shared, budget, evaluate, config["gp"]),
                }
                for method, history in histories.items():
                    runs.append({"seed": seed, "method": method, **summarize_run(history, pool_ids)})
                    for step, entry in enumerate(history, 1):
                        score = entry.score
                        per_curve = score.get("per_curve", {})
                        trace.writerow([
                            target, seed, method, step, int(pool_ids[entry.index]), entry.phase, score["status"],
                            score["budget_charge"], score["accepted"], score["loss"], legacy_losses[entry.index],
                            score.get("reason", ""), *(per_curve.get(key, {}).get(metric) for key, metric in metric_columns),
                        ])
            reports.append({"target": target, "windows": scorer.reference_audit(), "runs": runs,
                            "pool_after_search": audit_pool(score_candidate, pool_ids, legacy_losses, config["acceptance_tolerance"], policy)})
    dump(output / "summary.json", reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
