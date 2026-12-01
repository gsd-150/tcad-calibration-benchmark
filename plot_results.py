"""Plot the first recorded case or a selected case and seed."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


COLORS = {"sobol": "#64748b", "scalar_gp": "#1263a8", "curve_gp": "#8b5425"}
LABELS = {"sobol": "Sobol", "scalar_gp": "Error GP + EI", "curve_gp": "PCA + multi-output GP + EI"}


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def plot(run_dir, target, seed):
    rows = read_rows(run_dir / "iterations.csv")
    first = next(row for row in rows if target is None or int(row["target"]) == target)
    target = first["target"]
    seed = first["seed"] if seed is None else str(seed)
    trace = [row for row in rows if row["target"] == target and row["seed"] == seed]
    overlays = [row for row in read_rows(run_dir / "best_curves.csv") if row["target"] == target and row["seed"] == seed]
    if not trace or not overlays:
        raise ValueError("No completed result for the requested case and seed.")
    methods = list(dict.fromkeys(row["method"] for row in trace))
    initial = sum(row["phase"] == "initial" and row["method"] == methods[0] for row in trace)
    fig, ax = plt.subplots(figsize=(8.4, 4.4), layout="constrained")
    for method in methods:
        history = [row for row in trace if row["method"] == method][initial - 1:]
        ax.step([int(row["evaluation"]) for row in history], [100 * float(row["best_loss"]) for row in history],
                where="post", color=COLORS[method], linewidth=1.8, label=LABELS[method])
    diagnostics = json.loads((run_dir / "diagnostics.json").read_text(encoding="utf-8"))
    audit = next(row for row in diagnostics["tasks"] if str(row["target"]) == target and str(row["seed"]) == seed)
    ax.axhline(100 * audit["oracle_loss"], color="#475569", linestyle=":", linewidth=1, label="Pool optimum")
    ax.axhline(100 * audit["per_curve_tolerance"], color="#94a3b8", linestyle="--", linewidth=1, label="Per-curve tolerance")
    ax.set(
        title=f"Calibration after shared initialization | case {target}, seed {seed}",
        xlabel="Candidate queries (including initial design)", ylabel="Best worst-curve NRMSE (%)",
        xlim=(initial, int(trace[-1]["evaluation"])), ylim=(0, None),
    )
    ax.grid(axis="y", alpha=0.18)
    ax.legend(frameon=False)
    fig.savefig(run_dir / f"progress_{target}_{seed}.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(9.9, 3.8), layout="constrained")
    for ax, bias in zip(axes, sorted({row["vd_V"] for row in overlays}, key=float)):
        required = [row for row in overlays if row["vd_V"] == bias]
        baseline = [row for row in required if row["method"] == methods[0]]
        ax.plot([float(row["vg_V"]) for row in baseline], [float(row["reference_y"]) for row in baseline], color="#161b22", linewidth=2.1, label="Reference")
        for method in methods:
            series = [row for row in required if row["method"] == method]
            ax.plot([float(row["vg_V"]) for row in series], [float(row["candidate_y"]) for row in series], color=COLORS[method], linestyle="--", label=LABELS[method])
        ax.set(title=f"Drain bias {bias} V", xlabel="Gate bias (V)")
        ax.grid(axis="y", alpha=0.18)
    axes[0].set_ylabel("Drain current (source CSV scale)")
    axes[-1].legend(frameon=False, fontsize=8)
    fig.savefig(run_dir / f"curves_{target}_{seed}.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--target", type=int)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    plot(args.run_dir, args.target, args.seed)
