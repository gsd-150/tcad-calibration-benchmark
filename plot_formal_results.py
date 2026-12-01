"""Plot formal curve replay outcomes and a representative accepted pair."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_results import COLORS, LABELS, read_rows


SCENARIOS = {"structured": ("Structured", "#1263a8"), "random": ("Equal-rate random", "#a45722")}


def paired_dots(ax, fault, metric, factor, unit):
    for index, (scenario, (label, color)) in enumerate(SCENARIOS.items()):
        result = fault["paired_comparisons"][scenario]["weighted_ei_minus_success_only"][metric]
        differences = np.sort(np.array(list(result["target_deltas"].values())) * factor)
        groups = defaultdict(list)
        for pos, value in enumerate(differences):
            groups[round(float(value), 9)].append(pos)
        offsets = np.zeros(len(differences))
        for positions in groups.values():
            count = len(positions)
            if count > 1:
                span = min(0.32, 0.045 * (count - 1))
                offsets[positions] = np.linspace(-span, span, count)
        ax.scatter(differences, 1 - index + offsets, s=22, color=color, alpha=0.72, label=label, zorder=3)
        ax.scatter(
            result["median_delta"] * factor, 1 - index, s=78, color=color,
            marker="D", edgecolors="white", linewidths=1.2, zorder=5,
        )
    ax.axvline(0, color="#64748b", linewidth=1.1, linestyle="--")
    ax.set_yticks([0, 1], [item[0] for item in reversed(list(SCENARIOS.values()))])
    ax.set(ylim=(-0.48, 1.48), xlabel=unit)
    ax.grid(axis="x", alpha=0.22)


def plot_overview(root):
    clean = root / "clean"
    fault = json.loads((root / "fault" / "summary.json").read_text(encoding="utf-8"))
    details = json.loads((clean / "run_inputs.json").read_text(encoding="utf-8"))
    config = details["config"]
    schedule = config["profiles"][details["profile"]]
    first, budget = schedule["initial"], schedule["budget"]
    history = defaultdict(list)
    for row in read_rows(clean / "iterations.csv"):
        step = int(row["evaluation"])
        if step >= first:
            history[row["method"], int(row["target"]), step].append(float(row["best_loss"]))

    fig = plt.figure(figsize=(11.0, 7.35), layout="constrained")
    fig.suptitle("Eight-parameter TCAD calibration replay", fontsize=17, fontweight="bold")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.25, 1))
    clean_ax = fig.add_subplot(grid[0, :])
    steps = range(first, budget + 1)
    for method in config["methods"]:
        losses = [100 * np.median([np.median(history[method, target, step]) for target in details["targets"]]) for step in steps]
        clean_ax.step(steps, losses, where="post", color=COLORS[method], lw=2, label=LABELS[method])
    clean_ax.axhline(100 * config["acceptance_tolerance"], color="#64748b", ls="--", lw=1.1, label="Acceptance threshold")
    clean_ax.set(
        title="A  Complete curves", xlabel="Candidate attempts, including shared initialization",
        ylabel="Median best max NRMSE (%)", xlim=(first, budget),
    )
    clean_ax.grid(axis="y", alpha=0.22)
    clean_ax.legend(frameon=False, ncol=2, loc="best")

    failed_ax = fig.add_subplot(grid[1, 0])
    failed_ax.set_title("B  Change in invalid attempts")
    paired_dots(failed_ax, fault, "invalid_attempts", 1, "Weighted EI − success-only EI (attempts)")
    error_ax = fig.add_subplot(grid[1, 1])
    error_ax.set_title("C  Change in best error at 64 attempts")
    paired_dots(error_ax, fault, "best_loss", 100, "Weighted EI − success-only EI (percentage points)")
    fig.supxlabel("Dots show target-level paired medians across seeds. Diamonds show the median across targets.", fontsize=9)
    fig.savefig(root / "formal_overview.png", dpi=180)
    plt.close(fig)


def plot_accepted_pair(root, dataset):
    diagnostics = json.loads((root / "clean" / "diagnostics.json").read_text(encoding="utf-8"))
    cases = [case for case in diagnostics["tasks"] if case["similar_curve_different_parameter_pair"]]
    if not cases:
        return
    chosen = max(cases, key=lambda case: (case["similar_curve_different_parameter_pair"]["normalized_parameter_linf"], -case["target"]))
    pair = chosen["similar_curve_different_parameter_pair"]
    data = np.load(dataset, allow_pickle=False)
    index = {int(candidate): position for position, candidate in enumerate(data["ids"])}
    target = chosen["target"]
    candidate_a, candidate_b = pair["candidate_ids"]
    fig = plt.figure(figsize=(10.4, 6.85), layout="constrained")
    grid = fig.add_gridspec(2, 2)
    fig.suptitle(f"Two accepted parameter sets for reference {target}", fontsize=17, fontweight="bold")
    for j, bias in enumerate(data["drain_v"]):
        ax = fig.add_subplot(grid[0, j])
        series = (
            (target, "Reference", "#171d25", "-", 2.2),
            (candidate_a, f"Candidate {candidate_a}", "#1263a8", "--", 1.8),
            (candidate_b, f"Candidate {candidate_b}", "#a45722", ":", 2.0),
        )
        for identifier, label, color, style, width in series:
            ax.plot(data["gate_v"], data["current"][index[identifier], j], color=color, linestyle=style, linewidth=width, label=label)
        ax.set(title=f"Drain bias {bias:g} V", xlabel="Gate bias (V)", ylabel="Drain current (source CSV scale)")
        ax.grid(axis="y", alpha=0.22)
        if j == 1:
            ax.legend(frameon=False)
    axes = fig.add_subplot(grid[1, :])
    changes = pair["absolute_normalized_parameter_differences"]
    axes.bar(list(changes), list(changes.values()), color="#1263a8", width=0.58)
    axes.set(ylabel="Absolute difference on [0, 1]", title="Parameter distances", ylim=(0, 1))
    axes.grid(axis="y", alpha=0.22)
    fig.supxlabel(
        f"Candidate errors: {100 * pair['losses'][0]:.2f}% and {100 * pair['losses'][1]:.2f}%. "
        f"Maximum normalized curve distance: {100 * pair['normalized_curve_distance']:.2f}%.",
        fontsize=9,
    )
    fig.savefig(root / "accepted_parameter_pair.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_root", type=Path)
    parser.add_argument("--dataset", type=Path, default=Path("data/bennett_8d.npz"))
    args = parser.parse_args()
    plot_overview(args.result_root)
    plot_accepted_pair(args.result_root, args.dataset)
