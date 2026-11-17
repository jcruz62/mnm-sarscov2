"""
Step 1 (run on your own machine): pull every branch's mutations out of the
public SARS-CoV-2 mutation-annotated tree (UShER) into a small TSV.

Requirements
    conda install -c bioconda -c conda-forge bte      # Big Tree Explorer
    Download a tree, e.g. public-latest.all.masked.pb.gz from the UCSC UShER
    downloads page (hgdownload.gi.ucsc.edu -> goldenPath/wuhCor1/UShER_SARS-CoV-2/).

Usage
    python scripts/extract_branch_mutations.py \
        --tree data/raw/public-latest.all.masked.pb.gz \
        --output data/processed/branch_mutations.tsv.gz

Output columns: branch_id, mutation (e.g. C241T)

Note: BTE's API can change between versions. If `node.mutations` is not
available in your version, check the BTE docs (jmcbroome.github.io/BTE) for
the attribute that lists a node's mutations.
"""

import argparse
import csv
import gzip


def main():
    parser = argparse.ArgumentParser(description="Extract per-branch mutations from an UShER tree")
    parser.add_argument("--tree", required=True, help="path to the .pb or .pb.gz tree")
    parser.add_argument("--output", required=True, help="output .tsv.gz path")
    parser.add_argument("--min-mutations", type=int, default=2,
                        help="only keep branches with at least this many mutations")
    arguments = parser.parse_args()

    import bte  # imported here so the rest of the repo works without BTE installed

    tree = bte.MATree(arguments.tree)

    rows_written = 0
    with gzip.open(filename=arguments.output, mode="wt", newline="") as output_file:
        writer = csv.writer(output_file, delimiter="\t")
        writer.writerow(["branch_id", "mutation"])
        # depth_first_expansion() visits every node once; each node's
        # mutations are the ones that happened on the branch leading to it.
        for node in tree.depth_first_expansion():
            mutations = list(node.mutations)
            if len(mutations) < arguments.min_mutations:
                continue
            for mutation in mutations:
                writer.writerow([node.id, mutation])
                rows_written += 1

    print(f"Wrote {rows_written:,} mutation rows to {arguments.output}")


if __name__ == "__main__":
    main()
