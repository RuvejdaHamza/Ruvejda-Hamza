"""Create fair, same-sequence comparisons from archived experiment runs."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


ALGORITHMS = ["genetic_algorithm", "hybrid_ga_sa", "simulated_annealing"]
PAIR_KEYS = ["case_id", "sequence", "protein_length", "replicate", "root_seed"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_csv", nargs="?", default="results/experiment_runs.csv")
    parser.add_argument("--output-dir", default="results/analysis/matched_sequences")
    args = parser.parse_args()

    output = Path(args.output_dir)
    plot_dir = output / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    runs = pd.read_csv(args.input_csv)
    runs = runs[runs["algorithm"].isin(ALGORITHMS)].copy()

    # Keep only paired repetitions with one identical input sequence and all algorithms.
    algorithm_count = runs.groupby(PAIR_KEYS, dropna=False)["algorithm"].transform("nunique")
    matched = runs[algorithm_count.eq(len(ALGORITHMS))].copy()
    matched = matched[matched["status"].eq("completed") & matched["valid_best_structure"]]
    matched.to_csv(output / "matched_runs.csv", index=False)

    by_sequence = (
        matched.groupby(["case_id", "sequence", "protein_length", "algorithm"], as_index=False)
        .agg(
            runs=("best_energy", "count"),
            mean_best_energy=("best_energy", "mean"),
            std_best_energy=("best_energy", "std"),
            median_runtime_seconds=("runtime_seconds", "median"),
            mean_energy_evaluations=("energy_evaluations", "mean"),
        )
    )
    by_sequence.to_csv(output / "same_sequence_summary.csv", index=False)

    paired = matched.pivot_table(index=PAIR_KEYS, columns="algorithm", values="best_energy")
    paired = paired.dropna(subset=ALGORITHMS)
    pairwise = []
    for left, right in ((ALGORITHMS[0], ALGORITHMS[1]), (ALGORITHMS[0], ALGORITHMS[2]), (ALGORITHMS[1], ALGORITHMS[2])):
        delta = paired[left] - paired[right]
        pairwise.append({
            "algorithm_a": left,
            "algorithm_b": right,
            "paired_runs": len(delta),
            "a_better": int((delta < 0).sum()),
            "tie": int((delta == 0).sum()),
            "b_better": int((delta > 0).sum()),
            "mean_energy_a_minus_b": delta.mean(),
        })
    pd.DataFrame(pairwise).to_csv(output / "paired_win_counts.csv", index=False)

    length_summary = (
        matched.groupby(["protein_length", "algorithm"], as_index=False)
        .agg(mean_best_energy=("best_energy", "mean"), std_best_energy=("best_energy", "std"))
    )
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for algorithm in ALGORITHMS:
        rows = length_summary[length_summary.algorithm.eq(algorithm)].sort_values("protein_length")
        ax.errorbar(rows.protein_length, rows.mean_best_energy, yerr=rows.std_best_energy,
                    marker="o", capsize=4, linewidth=2, label=algorithm)
    ax.set(title="Best energy by length (same sequences and paired runs)",
           xlabel="Protein sequence length (residues)", ylabel="Mean best energy (lower is better)")
    ax.set_xticks(sorted(matched.protein_length.unique()))
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_dir / "matched_energy_by_length.png", dpi=180)
    plt.close(fig)

    matrix = by_sequence.pivot(index=["protein_length", "case_id"], columns="algorithm", values="mean_best_energy")
    matrix = matrix.reindex(columns=ALGORITHMS).sort_index()
    fig, ax = plt.subplots(figsize=(10, max(7, len(matrix) * 0.24)))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap="viridis_r")
    ax.set_xticks(range(len(ALGORITHMS)), ALGORITHMS, rotation=15, ha="right")
    ax.set_yticks(range(len(matrix)), [f"N={n}  {case}" for n, case in matrix.index], fontsize=7)
    ax.set_xlabel("Algorithm")
    ax.set_ylabel("Identical input sequence (case, length)")
    ax.set_title("Mean best energy for each identical sequence")
    fig.colorbar(image, ax=ax, label="Mean best energy (lower is better)")
    fig.tight_layout()
    fig.savefig(plot_dir / "matched_energy_by_sequence.png", dpi=180)
    plt.close(fig)

    print(f"Matched run triplets: {len(paired)}")
    print(f"Matched sequences/cases: {by_sequence.case_id.nunique()}")
    print(f"Energy budget values: {sorted(matched.energy_budget_used.dropna().unique().tolist())}")
    print(length_summary.pivot(index="protein_length", columns="algorithm", values="mean_best_energy").round(3))


if __name__ == "__main__":
    main()
