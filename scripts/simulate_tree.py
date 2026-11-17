"""
Make a SIMULATED branch-mutation table with a known amount of MNMs, so the
pipeline can be tested (and its power checked) without the 1 GB real tree.

Each branch gets a Poisson number of independent point mutations placed at
random positions. With probability `mnm_rate`, a branch also gets one MNM:
a pair of substitutions 1-10 bp apart created in a single event.

Usage
    python scripts/simulate_tree.py --output data/processed/simulated_branch_mutations.tsv.gz
"""

import argparse

import numpy as np
import pandas as pd

GENOME_LENGTH = 29903
BASES = np.array(["A", "C", "G", "T"])


def random_substitution(random_generator, position):
    """Make a mutation string like 'C241T' with ref != alt."""
    reference, alternative = random_generator.choice(a=BASES, size=2, replace=False)
    return f"{reference}{position}{alternative}"


def simulate(number_of_branches, mean_mutations_per_branch, mnm_rate, random_seed):
    random_generator = np.random.default_rng(seed=random_seed)
    rows = []
    for branch_index in range(number_of_branches):
        branch_id = f"node_{branch_index}"
        number_of_point_mutations = random_generator.poisson(lam=mean_mutations_per_branch)
        for _ in range(number_of_point_mutations):
            position = int(random_generator.integers(low=1, high=GENOME_LENGTH + 1))
            rows.append((branch_id, random_substitution(random_generator=random_generator, position=position)))

        if random_generator.random() < mnm_rate:
            first_position = int(random_generator.integers(low=1, high=GENOME_LENGTH - 10))
            gap = int(random_generator.integers(low=1, high=11))
            for position in (first_position, first_position + gap):
                rows.append((branch_id, random_substitution(random_generator=random_generator, position=position)))

    table = pd.DataFrame(data=rows, columns=["branch_id", "mutation"])
    # Keep branches with >= 2 mutations, matching extract_branch_mutations.py.
    branch_sizes = table.groupby(by="branch_id")["mutation"].transform(func="size")
    return table.loc[branch_sizes >= 2].reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("--branches", type=int, default=20000)
    parser.add_argument("--mean-mutations", type=float, default=2.0)
    parser.add_argument("--mnm-rate", type=float, default=0.03)
    parser.add_argument("--seed", type=int, default=7)
    arguments = parser.parse_args()

    table = simulate(number_of_branches=arguments.branches,
                     mean_mutations_per_branch=arguments.mean_mutations,
                     mnm_rate=arguments.mnm_rate, random_seed=arguments.seed)
    table.to_csv(path_or_buf=arguments.output, sep="\t", index=False)
    print(f"Simulated {table['branch_id'].nunique():,} branches, {len(table):,} mutations "
          f"-> {arguments.output}")


if __name__ == "__main__":
    main()
