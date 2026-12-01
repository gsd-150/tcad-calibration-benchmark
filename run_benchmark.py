"""Compare calibration strategies using a budgeted public-curve replay."""

import argparse
import csv
import hashlib
import json
import platform
import time
from collections import Counter
from pathlib import Path

import numpy as np
import scipy
from scipy.spatial.distance import cdist

from calibration_analysis import paired_comparison, parameter_ranges, parameter_recovery, summarize
from curves import ACCEPTANCE_ROUNDOFF, acceptance_limit, curve_errors, reference_scales
from optimizers import curve_ei, fit_curve_basis, gp_posterior, scalar_ei, sobol_order
from prepare_data import PARAMETERS, barrier_ev, normalize_parameters


def load_dataset(path):
    with np.load(path, allow_pickle=False) as source:
        data = {key: source[key] for key in source.files}
    ids, splits, theta, current = (data[name] for name in ("ids", "split", "theta", "current"))
    grid, biases = data["gate_v"], data["drain_v"]
    if tuple(data["parameter_names"]) != PARAMETERS or theta.shape != (len(ids), len(PARAMETERS)):
        raise ValueError("The parameter columns must match the Bennett data schema.")
    if (
        len(set(ids)) != len(ids) or len(np.unique(theta, axis=0)) != len(ids)
        or splits.shape != ids.shape or not set(splits) <= {"pool", "dev", "test"}
        or np.any((ids >= 25000) != (splits == "test"))
    ):
        raise ValueError("Pool, development and test records must be disjoint.")
    if (
        current.shape != (len(ids), len(biases), len(grid)) or not np.isfinite(current).all()
        or not np.isfinite(theta).all() or not np.all(np.diff(grid) > 0)
        or not np.array_equal(biases, [0.1, 1.0])
    ):
        raise ValueError("The data must contain two complete drain-bias curves on the declared grid.")
    return data


def validate_settings(config, profile, pool_count, target_count):
    methods, gp, pca = (config[name] for name in ("methods", "gp", "curve_gp"))
    if not methods or len(set(methods)) != len(methods) or set(methods) - {"sobol", "scalar_gp", "curve_gp"}:
        raise ValueError("Choose unique method names from sobol, scalar_gp and curve_gp.")
    if not 2 <= profile["initial"] <= profile["budget"] <= pool_count:
        raise ValueError("Need 2 <= initial <= budget <= pool size.")
    if not 1 <= profile["target_count"] <= target_count or not profile["seeds"] or len(set(profile["seeds"])) != len(profile["seeds"]):
        raise ValueError("Profile needs sufficient targets and unique seeds.")
    if (
        not gp["matern_length_scales"] or not all(np.isfinite(x) and x > 0 for x in gp["matern_length_scales"])
        or not np.isfinite(gp["normalized_noise_variance"]) or gp["normalized_noise_variance"] <= 0
        or not 0 < gp["output_covariance_shrinkage"] <= 1
    ):
        raise ValueError("GP kernel lengths, noise and shrinkage must be valid.")
    if not 0 < pca["pca_variance_fraction"] <= 1 or min(pca["pca_max_components"], pca["posterior_draws"], pca["query_chunk"]) < 1:
        raise ValueError("Invalid PCA or posterior sampling settings.")


def run_method(method, pool_x, reference, scales, order, initial, evaluate, config, seed):
    """Only shared and actually evaluated curves enter the optimizer state."""
    chosen = list(order[:len(initial)])
    curves = list(initial)
    errors = list(curve_errors(np.stack(curves), reference, scales))
    costs = [0.0] * len(chosen)
    gp, pca = config["gp"], config["curve_gp"]
    basis = None
    if method == "curve_gp":
        basis = fit_curve_basis(np.stack(curves) / scales[:, None], pca["pca_variance_fraction"], pca["pca_max_components"])
    rng = np.random.default_rng(seed)
    while len(chosen) < len(order):
        start = time.perf_counter()
        if method == "sobol":
            index = order[len(chosen)]
        else:
            available = np.ones(len(pool_x), dtype=bool)
            available[chosen] = False
            unused = np.flatnonzero(available)
            losses = np.max(np.array(errors), axis=1)
            observed = losses[:, None] if basis is None else basis.encode(np.stack(curves) / scales[:, None])
            posterior = gp_posterior(
                pool_x[chosen], observed, pool_x[unused], gp["matern_length_scales"],
                gp["normalized_noise_variance"], gp["output_covariance_shrinkage"],
            )
            acquisition = scalar_ei(posterior, losses.min()) if basis is None else curve_ei(
                posterior, basis, reference / scales[:, None], losses.min(), pca["posterior_draws"], pca["query_chunk"], rng,
            )
            if not np.isfinite(acquisition).all():
                raise ValueError("Acquisition scores must be finite.")
            index = int(unused[np.argmax(acquisition)])
        costs.append(time.perf_counter() - start)
        observed_curve = evaluate(index)
        errors.append(curve_errors(observed_curve, reference, scales))
        chosen.append(index)
        curves.append(observed_curve)
    return np.array(chosen), np.stack(errors), np.array(costs), basis


def similar_curve_pair(currents, coordinates, ids, worst, scales, limits):
    if len(ids) < 2:
        return None
    width = currents.shape[-1]
    best = None
    minimum = limits["parameter_pair_distance"]
    # Search all accepted candidates while bounding the pairwise matrix size.
    for start in range(0, len(ids), 128):
        stop = min(start + 128, len(ids))
        distances = cdist(coordinates[start:stop], coordinates, metric="chebyshev")
        eligible = (distances >= minimum) & (np.arange(len(ids)) > np.arange(start, stop)[:, None])
        if best is not None:
            eligible &= distances > best["normalized_parameter_linf"]
        if not eligible.any():
            continue
        curve_distance = np.zeros_like(distances)
        for bias, scale in enumerate(scales):
            rms = cdist(currents[start:stop, bias], currents[:, bias]) / (np.sqrt(width) * scale)
            np.maximum(curve_distance, rms, out=curve_distance)
        eligible &= curve_distance <= limits["curve_pair_tolerance"]
        if not eligible.any():
            continue
        row, right = np.unravel_index(np.where(eligible, distances, -np.inf).argmax(), distances.shape)
        left = start + row
        best = {
            "candidate_ids": [int(ids[left]), int(ids[right])],
            "normalized_parameter_linf": float(distances[row, right]),
            "normalized_curve_distance": float(curve_distance[row, right]),
            "losses": worst[[left, right]].tolist(),
            "absolute_normalized_parameter_differences": dict(zip(
                PARAMETERS, np.abs(coordinates[left] - coordinates[right]).tolist()
            )),
        }
    return best


def audit_pool(pool_current, pool_x, pool_ids, reference, scales, basis, config, *, pool_theta=None):
    """Inspect the oracle only after all three selection histories are complete."""
    per_curve = curve_errors(pool_current, reference, scales)
    worst, mean = per_curve.max(axis=1), per_curve.mean(axis=1)
    optimum, mean_best = int(worst.argmin()), int(mean.argmin())
    tolerance = config["acceptance_tolerance"]
    accepted_limit = acceptance_limit(tolerance)
    limits = config["diagnostics"]
    accepted = worst <= accepted_limit
    near_best = worst <= worst[optimum] + limits["near_best_tolerance"]
    pair = similar_curve_pair(
        pool_current[accepted], pool_x[accepted], pool_ids[accepted], worst[accepted], scales, limits
    )
    result = {
        "oracle_candidate": int(pool_ids[optimum]),
        "oracle_loss": float(worst[optimum]),
        "oracle_per_curve": per_curve[optimum].tolist(),
        "mean_score_best_candidate": int(pool_ids[mean_best]),
        "mean_score_best_per_curve": per_curve[mean_best].tolist(),
        "mean_pass_max_fail_count": int(np.sum((mean <= accepted_limit) & ~accepted)),
        "per_curve_tolerance": tolerance,
        "accepted_count": int(accepted.sum()),
        "accepted_candidate_ids": pool_ids[accepted].tolist(),
        "near_best_count_checked": int(near_best.sum()),
        "similar_curve_different_parameter_pair": pair,
    }
    if pool_theta is not None:
        result["accepted_parameter_ranges"] = parameter_ranges(pool_theta[accepted], pool_x[accepted])
        result["near_best_parameter_ranges"] = parameter_ranges(pool_theta[near_best], pool_x[near_best])
    if basis is not None:
        normalized = pool_current / scales[:, None]
        reconstructed = (basis.encode(normalized) @ basis.vectors + basis.center).reshape(normalized.shape)
        reconstructed_loss = np.sqrt(np.mean((reconstructed - reference / scales[:, None]) ** 2, axis=-1)).max(axis=-1)
        top = min(20, len(worst))
        observed_top = np.argsort(worst, kind="stable")[:top]
        reconstructed_top = np.argsort(reconstructed_loss, kind="stable")[:top]
        result["pca"] = {
            "components": len(basis.vectors), "initial_explained_variance": basis.explained_variance,
            "top_count": top, "top_rank_overlap": len(set(observed_top) & set(reconstructed_top)),
            "reconstructed_best_candidate": int(pool_ids[reconstructed_loss.argmin()]),
            "reconstructed_best_actual_loss": float(worst[reconstructed_loss.argmin()]),
        }
    return result


def dump(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run_manifest(config_path, dataset_path, config, profile_name, data, targets, pool_count, extra_sources=()):
    directory = Path(__file__).resolve().parent
    sources = ("curves.py", "calibration_analysis.py", "optimizers.py", "prepare_data.py", "run_benchmark.py", *extra_sources)
    with dataset_path.open("rb") as stream:
        dataset_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    return {
        "profile": profile_name,
        "source_commit": str(data["source_commit"]),
        "dataset_sha256": dataset_hash,
        "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "source_sha256": {name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in sources},
        "config": config,
        "acceptance_roundoff": ACCEPTANCE_ROUNDOFF,
        "pool_size": pool_count,
        "targets": data["ids"][targets].tolist(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }


def run(config_path, profile_name, output):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    profile = config["profiles"][profile_name]
    dataset_path = config_path.parent / config["dataset"]
    data = load_dataset(dataset_path)
    pool_indices = np.flatnonzero(data["split"] == "pool")
    pool_indices = pool_indices[np.argsort(data["ids"][pool_indices])]
    targets = np.flatnonzero(data["split"] == profile["split"])
    validate_settings(config, profile, len(pool_indices), len(targets))
    targets = targets[:profile["target_count"]]
    pool_theta, pool_current, pool_ids = (data[name][pool_indices] for name in ("theta", "current", "ids"))
    pool_x = normalize_parameters(pool_theta, data["lower"], data["upper"], data["log_mask"])
    initial_count, budget = profile["initial"], profile["budget"]
    checkpoints = sorted({initial_count, (initial_count + budget) // 2, budget})
    accepted_limit = acceptance_limit(config["acceptance_tolerance"])
    output.mkdir(parents=True, exist_ok=False)
    dump(output / "run_inputs.json", run_manifest(
        config_path, dataset_path, config, profile_name, data, targets, len(pool_indices)
    ))

    def evaluate(index):
        return pool_current[index].copy()

    records, audits = [], []
    with (output / "iterations.csv").open("w", newline="", encoding="utf-8") as trace, (output / "best_curves.csv").open("w", newline="", encoding="utf-8") as overlay:
        trace_writer, overlay_writer = csv.writer(trace), csv.writer(overlay)
        trace_writer.writerow(["target", "seed", "method", "evaluation", "candidate", "phase", "error_0p1", "error_1p0", "loss", "best_loss", "selection_seconds", *PARAMETERS])
        overlay_writer.writerow(["target", "seed", "method", "candidate", "vd_V", "vg_V", "reference_y", "candidate_y"])
        for target_number, row in enumerate(targets, 1):
            target_id = int(data["ids"][row])
            reference = data["current"][row]
            reference_theta = data["theta"][row]
            reference_x = normalize_parameters(reference_theta, data["lower"], data["upper"], data["log_mask"])
            scales = reference_scales(reference, config["reference_scale_floor"])
            for seed in profile["seeds"]:
                order = sobol_order(pool_x, budget, seed)
                initial = np.stack([evaluate(index) for index in order[:initial_count]])
                histories = {
                    method: run_method(method, pool_x, reference, scales, order, initial, evaluate, config, seed)
                    for method in config["methods"]
                }
                basis = histories["curve_gp"][-1] if "curve_gp" in histories else None
                audit = audit_pool(pool_current, pool_x, pool_ids, reference, scales, basis, config, pool_theta=pool_theta)
                audit.update(target=target_id, seed=seed, barrier_eV=float(barrier_ev(data["theta"][row])))
                audits.append(audit)
                for method, (chosen, errors, cost, _) in histories.items():
                    losses = errors.max(axis=1)
                    best_so_far = np.minimum.accumulate(losses)
                    accepted = losses <= accepted_limit
                    hits = np.flatnonzero(accepted)
                    accepted_indices = chosen[accepted]
                    best = int(losses.argmin())
                    index, candidate_id = chosen[best], int(pool_ids[chosen[best]])
                    for i, candidate in enumerate(chosen):
                        trace_writer.writerow([target_id, seed, method, i + 1, int(pool_ids[candidate]), "initial" if i < initial_count else "search", *errors[i], losses[i], best_so_far[i], cost[i], *pool_theta[candidate]])
                    for bias, actual, fitted in zip(data["drain_v"], reference, pool_current[index]):
                        overlay_writer.writerows([target_id, seed, method, candidate_id, bias, v, a, f] for v, a, f in zip(data["gate_v"], actual, fitted))
                    records.append({
                        "target": target_id, "seed": seed, "method": method, "best_candidate": candidate_id,
                        "best_loss": float(losses[best]), "per_curve": errors[best].tolist(),
                        "oracle_gap": float(losses[best] - audit["oracle_loss"]),
                        "passed": bool(len(hits)),
                        "first_accepted": int(hits[0]) + 1 if len(hits) else None,
                        "pool_accepted_count": audit["accepted_count"],
                        "invalid_attempts": 0,
                        "failure_counts": {},
                        "observed_accepted_parameter_ranges": parameter_ranges(pool_theta[accepted_indices], pool_x[accepted_indices]),
                        "checkpoints": {str(i): float(best_so_far[i - 1]) for i in checkpoints},
                        **parameter_recovery(reference_theta, reference_x, pool_theta[index], pool_x[index]),
                        "selection_seconds": float(cost.sum()),
                    })
            trace.flush()
            overlay.flush()
            print(f"[{target_number}/{len(targets)}] target {target_id:05d} complete", flush=True)
    comparisons = {}
    if {"curve_gp", "scalar_gp"} <= set(config["methods"]):
        comparisons["curve_gp_minus_scalar_gp"] = paired_comparison(records, "curve_gp", "scalar_gp", "best_loss")
    dump(output / "summary.json", {
        "summary": summarize(records, config["methods"], checkpoints),
        "paired_comparisons": comparisons,
        "runs": records,
    })
    dump(output / "diagnostics.json", {"split_counts": dict(Counter(data["split"].tolist())), "tasks": audits})
    print(f"Results saved to {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config.json"))
    parser.add_argument("--profile", choices=("smoke", "pilot", "formal"), default="smoke")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.config, args.profile, args.out)
