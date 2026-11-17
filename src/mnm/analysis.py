"""
Core analysis: are mutations on the same phylogenetic branch closer together
than expected by chance?

Input: a table with one row per mutation on a branch
    branch_id   position   ref   alt
(see scripts/extract_branch_mutations.py for how it is built from the UShER tree)

Main steps
1. nearest_neighbor_distances(): for every mutation on a branch with >= 2
   mutations, the distance (bp) to the closest other mutation on the SAME branch.
2. permute_branches(): the null model. Shuffle which mutation sits on which
   branch while keeping the number of mutations on every branch fixed.
3. excess_close_pairs(): observed vs. expected count of nearest-neighbor
   distances <= d bp, with a permutation p-value. This is the effect size
   the original project was missing (it only reported a KS p-value).
"""

import numpy as np
import pandas as pd
from scipy import stats

SARS_COV_2_GENOME_LENGTH = 29903  # bp, Wuhan-Hu-1 reference (NC_045512.2)


def parse_mutation_strings(branch_table):
    """
    Turn rows like (branch_id="node_12", mutation="C241T") into
    columns ref="C", position=241, alt="T", substitution="C>T".
    """
    mutation_text = branch_table["mutation"].astype(str)
    parsed = mutation_text.str.extract(pat=r"^([ACGT])(\d+)([ACGT])$")
    parsed.columns = ["ref", "position", "alt"]
    output = branch_table.drop(columns=["mutation"]).join(other=parsed)
    output = output.dropna(subset=["position"])
    output["position"] = output["position"].astype(int)
    output["substitution"] = output["ref"] + ">" + output["alt"]
    return output.reset_index(drop=True)


def nearest_neighbor_distances(branch_ids, positions):
    """
    Distance from each mutation to the nearest other mutation on the same branch.

    branch_ids : 1-D array (any hashable labels), one per mutation
    positions  : 1-D integer array of genome positions, same length

    Returns a float array of the same length; NaN for mutations that are
    alone on their branch. Fully vectorized so it scales to millions of rows.
    """
    branch_codes = pd.factorize(values=np.asarray(branch_ids))[0]
    positions = np.asarray(positions, dtype=np.int64)

    # Sort by branch, then by position. np.lexsort sorts by the LAST key first.
    order = np.lexsort(keys=(positions, branch_codes))
    sorted_branch = branch_codes[order]
    sorted_position = positions[order]

    # Gap to the previous / next mutation, only if it is on the same branch.
    gap_previous = np.full(shape=len(order), fill_value=np.inf)
    gap_next = np.full(shape=len(order), fill_value=np.inf)
    same_branch_as_previous = sorted_branch[1:] == sorted_branch[:-1]
    differences = np.diff(sorted_position).astype(float)
    gap_previous[1:] = np.where(same_branch_as_previous, differences, np.inf)
    gap_next[:-1] = np.where(same_branch_as_previous, differences, np.inf)

    nearest_sorted = np.minimum(gap_previous, gap_next)
    nearest_sorted[np.isinf(nearest_sorted)] = np.nan

    # Undo the sort so the output lines up with the input rows.
    nearest = np.empty_like(nearest_sorted)
    nearest[order] = nearest_sorted
    return nearest


def permute_branches(branch_ids, random_generator, strata=None):
    """
    Null model: randomly reassign mutations to branches, keeping every branch's
    mutation count fixed. Implemented by shuffling the branch labels.

    strata : optional array (e.g. substitution type). If given, labels are only
             shuffled WITHIN each stratum, so each branch keeps its mix of
             substitution types. This guards against clustering that is
             really driven by mutation spectrum (e.g. APOBEC C>T).
    """
    branch_ids = np.asarray(branch_ids)
    if strata is None:
        return random_generator.permutation(branch_ids)

    shuffled = branch_ids.copy()
    strata = np.asarray(strata)
    for stratum_value in np.unique(strata):
        index = np.where(strata == stratum_value)[0]
        shuffled[index] = random_generator.permutation(branch_ids[index])
    return shuffled


def excess_close_pairs(mutation_table, thresholds=(1, 2, 5, 10, 20, 50),
                       number_of_permutations=200, random_seed=2024, stratify_by=None):
    """
    Compare observed nearest-neighbor distances to the permutation null.

    Returns
        summary : DataFrame with, for each threshold d,
                  observed count of distances <= d, mean expected count under
                  the null, observed/expected ratio, and a one-sided
                  permutation p-value (with the +1 correction).
        observed_distances, null_distances_example : arrays for plotting
    """
    random_generator = np.random.default_rng(seed=random_seed)
    branch_ids = mutation_table["branch_id"].to_numpy()
    positions = mutation_table["position"].to_numpy()
    strata = None if stratify_by is None else mutation_table[stratify_by].to_numpy()

    observed = nearest_neighbor_distances(branch_ids=branch_ids, positions=positions)
    observed_counts = np.array([np.sum(observed <= threshold) for threshold in thresholds])

    null_counts = np.zeros(shape=(number_of_permutations, len(thresholds)))
    null_example = None
    for permutation_index in range(number_of_permutations):
        shuffled_branches = permute_branches(branch_ids=branch_ids,
                                             random_generator=random_generator, strata=strata)
        null_distances = nearest_neighbor_distances(branch_ids=shuffled_branches, positions=positions)
        null_counts[permutation_index] = [np.sum(null_distances <= threshold) for threshold in thresholds]
        if null_example is None:
            null_example = null_distances

    expected_counts = null_counts.mean(axis=0)
    # One-sided p-value: how often the null produces at least as many close pairs.
    p_values = (1 + np.sum(null_counts >= observed_counts, axis=0)) / (1 + number_of_permutations)

    summary = pd.DataFrame(data={
        "threshold_bp": thresholds,
        "observed": observed_counts,
        "expected": np.round(expected_counts, 1),
        "obs_to_exp_ratio": np.round(observed_counts / np.maximum(expected_counts, 1e-9), 2),
        "excess_pairs": np.round(observed_counts - expected_counts, 1),
        "permutation_p": p_values,
    })
    return summary, observed, null_example


def ks_test(observed_distances, null_distances):
    """Two-sample Kolmogorov-Smirnov test (what the original project reported)."""
    observed_clean = observed_distances[~np.isnan(observed_distances)]
    null_clean = null_distances[~np.isnan(null_distances)]
    result = stats.ks_2samp(data1=observed_clean, data2=null_clean)
    return result.statistic, result.pvalue
