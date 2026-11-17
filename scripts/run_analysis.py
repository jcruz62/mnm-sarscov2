"""
Step 2: test for clustering of same-branch mutations and make the figures.

Usage
    python scripts/run_analysis.py --input data/processed/branch_mutations.tsv.gz --label real
    python scripts/run_analysis.py --input data/processed/simulated_branch_mutations.tsv.gz --label simulated

Outputs (with the label in the file names)
    results/<label>_excess_close_pairs.csv
    results/<label>_excess_close_pairs_type_stratified.csv
    results/<label>_summary.txt
    figures/<label>_distance_distributions.png
    figures/<label>_obs_exp_ratio.png
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Make "from mnm import analysis" work when running this script directly.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from mnm import analysis  # noqa: E402

plt.rcParams.update({"figure.dpi": 150, "axes.spines.top": False, "axes.spines.right": False})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--permutations", type=int, default=200)
    arguments = parser.parse_args()

    Path("results").mkdir(exist_ok=True)
    Path("figures").mkdir(exist_ok=True)

    raw_table = pd.read_csv(filepath_or_buffer=arguments.input, sep="\t")
    mutation_table = analysis.parse_mutation_strings(branch_table=raw_table)
    summary_lines = [
        f"Branches: {mutation_table['branch_id'].nunique():,}",
        f"Mutations: {len(mutation_table):,}",
    ]

    # Plain null (shuffle branches) and a stricter null (shuffle within substitution type).
    plain_summary, observed, null_example = analysis.excess_close_pairs(
        mutation_table=mutation_table, number_of_permutations=arguments.permutations)
    stratified_summary, _, _ = analysis.excess_close_pairs(
        mutation_table=mutation_table, number_of_permutations=arguments.permutations,
        stratify_by="substitution")

    plain_summary.to_csv(path_or_buf=f"results/{arguments.label}_excess_close_pairs.csv", index=False)
    stratified_summary.to_csv(
        path_or_buf=f"results/{arguments.label}_excess_close_pairs_type_stratified.csv", index=False)

    ks_statistic, ks_p_value = analysis.ks_test(observed_distances=observed, null_distances=null_example)
    summary_lines.append(f"KS test (observed vs one null draw): D = {ks_statistic:.4f}, p = {ks_p_value:.2e}")
    summary_lines.append("\nExcess close pairs (plain null):\n" + plain_summary.to_string(index=False))
    summary_lines.append("\nExcess close pairs (substitution-type-stratified null):\n"
                         + stratified_summary.to_string(index=False))
    summary_text = "\n".join(summary_lines)
    print(summary_text)
    Path(f"results/{arguments.label}_summary.txt").write_text(data=summary_text + "\n")

    # Figure 1: cumulative distribution (ECDF) of distances on a log x-axis.
    # An ECDF avoids the bin-width artifacts a histogram has on a log scale.
    figure, axis = plt.subplots(figsize=(8, 4.5))
    for values, color, line_label in [(null_example, "#9AA5B1", "Permutation null (one draw)"),
                                      (observed, "#D1495B", "Observed")]:
        clean_values = np.sort(values[~np.isnan(values)])
        cumulative_share = np.arange(1, len(clean_values) + 1) / len(clean_values)
        axis.step(clean_values, cumulative_share, where="post", color=color, linewidth=1.8, label=line_label)
    axis.set_xscale(value="log")
    axis.set_xlabel("Distance to nearest same-branch mutation (bp, log scale)")
    axis.set_ylabel("Share of mutations with nearest neighbor <= x")
    axis.set_title(f"Nearest-neighbor distances ({arguments.label.replace("_", " ")} data)")
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(fname=f"figures/{arguments.label}_distance_distributions.png", bbox_inches="tight")
    plt.close(fig=figure)

    # Figure 2: observed / expected ratio by distance threshold, both nulls.
    figure, axis = plt.subplots(figsize=(7, 4))
    axis.plot(plain_summary["threshold_bp"], plain_summary["obs_to_exp_ratio"],
              marker="o", color="#2E6FBA", label="Null: shuffle branches")
    axis.plot(stratified_summary["threshold_bp"], stratified_summary["obs_to_exp_ratio"],
              marker="s", color="#E8A33D", label="Null: shuffle within substitution type")
    axis.axhline(y=1, color="grey", linestyle="--", linewidth=1)
    axis.set_xscale(value="log")
    axis.set_xlabel("Distance threshold d (bp)")
    axis.set_ylabel("Observed / expected pairs within d")
    axis.set_title(f"Excess of close same-branch mutations ({arguments.label.replace("_", " ")} data)")
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(fname=f"figures/{arguments.label}_obs_exp_ratio.png", bbox_inches="tight")
    plt.close(fig=figure)


if __name__ == "__main__":
    main()
