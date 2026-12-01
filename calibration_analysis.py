"""Summarize curve replay by independent reference target."""

from collections import Counter, defaultdict

import numpy as np

from prepare_data import PARAMETERS, barrier_ev


def parameter_ranges(theta, normalized):
    if not len(theta):
        return {"count": 0, "parameters": {}}
    return {
        "count": len(theta),
        "parameters": {
            key: {
                "min": float(theta[:, index].min()),
                "max": float(theta[:, index].max()),
                "normalized_span": float(np.ptp(normalized[:, index])),
            }
            for index, key in enumerate(PARAMETERS)
        },
    }


def parameter_recovery(reference, reference_x, fitted, fitted_x):
    return {
        "reference_parameters": dict(zip(PARAMETERS, reference.tolist())),
        "best_parameters": dict(zip(PARAMETERS, fitted.tolist())) if fitted is not None else None,
        "nominal_barrier_meV": float(barrier_ev(reference) * 1000),
        "absolute_barrier_error_meV": float(abs(barrier_ev(fitted) - barrier_ev(reference)) * 1000)
        if fitted is not None else None,
        "absolute_normalized_parameter_errors": np.abs(fitted_x - reference_x).tolist()
        if fitted_x is not None else None,
    }


def by_target(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["target"]].append(row)
    return groups


def target_median(rows, value):
    """Take the seed median inside each target, then the median across targets."""
    medians = []
    for group in by_target(rows).values():
        observed = [measurement for row in group if (measurement := value(row)) is not None]
        if observed:
            medians.append(float(np.median(observed)))
    return float(np.median(medians)) if medians else None


def paired_comparison(records, method, baseline, field):
    base = {(row["target"], row["seed"]): row[field] for row in records if row["method"] == baseline}
    differences = []
    for row in records:
        if row["method"] != method:
            continue
        prior = base.get((row["target"], row["seed"]))
        if prior is not None and row[field] is not None:
            differences.append({"target": row["target"], "delta": float(row[field]) - float(prior)})
    target_deltas = {
        str(target): float(np.median([row["delta"] for row in group]))
        for target, group in sorted(by_target(differences).items())
    }
    return {
        "median_delta": target_median(differences, lambda row: row["delta"]),
        "paired_runs": len(differences),
        "paired_targets": len(target_deltas),
        "target_deltas": target_deltas,
    }


def accuracy_strata(rows):
    result = {}
    for label, low_barrier in (("barrier_at_most_35_meV", True), ("barrier_above_35_meV", False)):
        group = [row for row in rows if (row["nominal_barrier_meV"] <= 35) == low_barrier]
        fitted = [row for row in group if row["best_candidate"] is not None]
        result[label] = {
            "targets": len(by_target(group)),
            "runs_with_fit": len(fitted),
            "median_absolute_barrier_error_meV": target_median(fitted, lambda row: row["absolute_barrier_error_meV"]),
            "median_absolute_normalized_parameter_errors": {
                key: target_median(fitted, lambda row: row["absolute_normalized_parameter_errors"][index])
                for index, key in enumerate(PARAMETERS)
            },
        }
    return result


def summarize(records, methods, checkpoints):
    summary = {}
    for method in methods:
        rows = [row for row in records if row["method"] == method]
        reachable = [row for row in rows if row["pool_accepted_count"] > 0]
        hits = sum(row["passed"] for row in rows)
        reachable_hits = sum(row["passed"] for row in reachable)
        failures = Counter()
        for row in rows:
            failures.update(row["failure_counts"])
        summary[method] = {
            "runs": len(rows),
            "targets": len(by_target(rows)),
            "median_best_loss": {
                str(step): target_median(rows, lambda row: row["checkpoints"][str(step)])
                for step in checkpoints
            },
            "median_oracle_gap": target_median(rows, lambda row: row["oracle_gap"]),
            "number_reaching_tolerance": hits,
            "rate_reaching_tolerance": hits / len(rows),
            "reachable_targets": len(by_target(reachable)),
            "runs_with_reachable_target": len(reachable),
            "number_reaching_tolerance_in_reachable_targets": reachable_hits,
            "rate_reaching_tolerance_in_reachable_targets": reachable_hits / len(reachable) if reachable else None,
            "runs_without_valid_result": sum(row["best_candidate"] is None for row in rows),
            "median_first_accepted_among_reached": target_median(rows, lambda row: row["first_accepted"]),
            "median_invalid_attempts": target_median(rows, lambda row: row["invalid_attempts"]),
            "failure_counts": dict(failures),
            "parameter_recovery_by_stratum": accuracy_strata(rows),
        }
        if method != "sobol" and "sobol" in methods:
            summary[method]["paired_median_loss_delta_vs_sobol"] = paired_comparison(
                records, method, "sobol", "best_loss"
            )["median_delta"]
    return summary
