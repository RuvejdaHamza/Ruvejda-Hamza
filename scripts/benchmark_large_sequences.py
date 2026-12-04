"""Compare all project optimizers on identical longer HP sequences.

Run from the repository root with:
    python scripts/benchmark_large_sequences.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from itertools import combinations

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

import matplotlib.pyplot as plt
import pandas as pd

from hp_folding.experiment_runner import (
    DEFAULT_ROOT_SEEDS,
    _run_one,
    build_budget_study_cases,
)


LENGTHS = (40, 50)
SELECTED_CASES = {"syn_H70_N40", "real_HBB_N40", "syn_H70_N50", "real_HBB_N50"}
RUN_COUNT = 3
ENERGY_BUDGET = 500
POPULATION_SIZE = 20
ALGORITHMS = (
    "simulated_annealing",
    "genetic_algorithm",
    "hybrid_ga_sa",
)
OUTPUT_DIR = ROOT / "results" / "large_sequence_comparison"


def main() -> None:
    cases = tuple(
        case for case in build_budget_study_cases()
        if case.length in LENGTHS and case.case_id in SELECTED_CASES
    )
    seeds = DEFAULT_ROOT_SEEDS[:RUN_COUNT]
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_dir = OUTPUT_DIR / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, object]] = []
    total_runs = len(cases) * RUN_COUNT * len(ALGORITHMS)
    current_run = 0
    for case in cases:
        for replicate, root_seed in enumerate(seeds, start=1):
            for algorithm in ALGORITHMS:
                current_run += 1
                print(
                    f"[{current_run}/{total_runs}] {case.case_id} | "
                    f"{algorithm} | run {replicate}/{RUN_COUNT}",
                    flush=True,
                )
                records.append(
                    _run_one(
                        case,
                        algorithm,
                        replicate,
                        root_seed,
                        ENERGY_BUDGET,
                        POPULATION_SIZE,
                    )
                )

    runs = pd.DataFrame.from_records(records)
    runs.to_csv(OUTPUT_DIR / "runs.csv", index=False, encoding="utf-8")
    matched = runs[runs.status.eq("completed") & runs.valid_best_structure].copy()
    summary = (
        matched.groupby(["case_id", "protein_length", "sequence_type", "algorithm"], as_index=False)
        .agg(
            runs=("best_energy", "count"),
            mean_best_energy=("best_energy", "mean"),
            std_best_energy=("best_energy", "std"),
            median_runtime_seconds=("runtime_seconds", "median"),
            mean_energy_evaluations=("energy_evaluations", "mean"),
        )
    )
    summary.to_csv(OUTPUT_DIR / "summary_by_sequence.csv", index=False, encoding="utf-8")

    paired = matched.pivot_table(
        index=["case_id", "protein_length", "replicate", "root_seed"],
        columns="algorithm",
        values="best_energy",
        aggfunc="first",
    ).dropna(subset=list(ALGORITHMS))
    paired.to_csv(OUTPUT_DIR / "paired_energy.csv", encoding="utf-8")
    comparisons = []
    for left, right in combinations(ALGORITHMS, 2):
        diff = paired[left] - paired[right]
        comparisons.append(
            {
                "algorithm_a": left,
                "algorithm_b": right,
                "paired_runs": len(diff),
                "a_better": int((diff < 0).sum()),
                "tie": int((diff == 0).sum()),
                "b_better": int((diff > 0).sum()),
                "mean_energy_difference_a_minus_b": float(diff.mean()),
            }
        )
    pd.DataFrame(comparisons).to_csv(OUTPUT_DIR / "paired_comparison.csv", index=False)

    by_length = (
        matched.groupby(["protein_length", "algorithm"], as_index=False)
        .agg(
            mean_best_energy=("best_energy", "mean"),
            std_best_energy=("best_energy", "std"),
            median_runtime_seconds=("runtime_seconds", "median"),
        )
    )
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for algorithm in ALGORITHMS:
        rows = by_length[by_length.algorithm.eq(algorithm)].sort_values("protein_length")
        ax.errorbar(
            rows.protein_length,
            rows.mean_best_energy,
            yerr=rows.std_best_energy.fillna(0),
            marker="o",
            capsize=4,
            linewidth=2,
            label=algorithm,
        )
    ax.set(title="Best energy by sequence length", xlabel="Length (residues)", ylabel="Mean best energy (lower is better)")
    ax.set_xticks(list(LENGTHS))
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_dir / "energy_by_length.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    for algorithm in ALGORITHMS:
        rows = by_length[by_length.algorithm.eq(algorithm)].sort_values("protein_length")
        ax.plot(rows.protein_length, rows.median_runtime_seconds, marker="o", linewidth=2, label=algorithm)
    ax.set(title="Median runtime by sequence length", xlabel="Length (residues)", ylabel="Seconds (log scale)")
    ax.set_yscale("log")
    ax.set_xticks(list(LENGTHS))
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_dir / "runtime_by_length.png", dpi=180)
    plt.close(fig)

    matrix = summary.pivot(index=["protein_length", "case_id"], columns="algorithm", values="mean_best_energy")
    matrix = matrix.reindex(columns=ALGORITHMS).sort_index()
    fig, ax = plt.subplots(figsize=(10, max(6, len(matrix) * 0.32)))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap="viridis_r")
    ax.set_xticks(range(len(ALGORITHMS)), ALGORITHMS, rotation=18, ha="right")
    ax.set_yticks(range(len(matrix)), [f"N={n} {case}" for n, case in matrix.index], fontsize=7)
    ax.set_xlabel("Algorithm")
    ax.set_ylabel("Same input sequence")
    ax.set_title("Mean best energy for each sequence")
    fig.colorbar(image, ax=ax, label="Mean best energy (lower is better)")
    fig.tight_layout()
    fig.savefig(plot_dir / "energy_by_sequence.png", dpi=180)
    plt.close(fig)

    print("\nFinished.")
    print(f"Valid matched runs: {len(paired)} of {total_runs}")
    print(f"Cases: {len(cases)}; lengths: {LENGTHS}; replicates: {RUN_COUNT}; budget: {ENERGY_BUDGET}")
    print("Mean best energy by length:")
    print(by_length.pivot(index="protein_length", columns="algorithm", values="mean_best_energy").round(2))
    print(f"\nResults and plots: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()

