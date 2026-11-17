"""
Alternative step 1 (no Big Tree Explorer needed): place real mutations on a real
SARS-CoV-2 tree with parsimony and write the per-branch mutation table.

Input
    A Newick tree (tip names only; polytomies allowed) and a VCF with one
    genotype column per tip. The UShER project's own test data work here:

    curl -o data/raw/global_phylo.nh \
        https://raw.githubusercontent.com/yatisht/usher/master/test/global_phylo.nh
    curl -o data/raw/global_samples.vcf \
        https://raw.githubusercontent.com/yatisht/usher/master/test/global_samples.vcf

Usage
    python scripts/place_mutations_parsimony.py \
        --tree data/raw/global_phylo.nh \
        --vcf data/raw/global_samples.vcf \
        --output data/processed/usher_test_branch_mutations.tsv.gz
    Add --mask-ends to drop the low-quality genome ends, and --internal-only to
    keep only internal branches (shared by 2+ sequences).

How it works (the same idea UShER uses to build its mutation-annotated tree)
    For every variable site:
    1. Bottom-up pass (Fitch-Hartigan): each internal node gets the set of
       bases that most of its children could have. This works for nodes with
       any number of children, which matters because this tree has polytomies.
    2. Top-down pass: the root takes the reference base if possible. Each child
       keeps its parent's base when that base is in its set (no mutation);
       otherwise it takes a base from its own set and a mutation is recorded on
       the branch above it.
    The output has one row per (branch, mutation), e.g. node_17  C8782T.

Output columns: branch_id, mutation
"""

import argparse
import collections
import csv
import gzip


def parse_newick(newick_text):
    """
    Turn a Newick string into a parent -> children dictionary.

    Returns (children, tip_name_of_node, root_id). Every node gets an integer id.
    Branch lengths and internal labels, if present, are ignored.
    """
    children = collections.defaultdict(list)
    tip_name_of_node = {}
    node_stack = []          # open "(" nodes, innermost last
    next_node_id = 0
    root_id = None
    position = 0
    text = newick_text.strip().rstrip(";")

    while position < len(text):
        character = text[position]
        if character == "(":
            new_node = next_node_id
            next_node_id += 1
            if node_stack:
                children[node_stack[-1]].append(new_node)
            else:
                root_id = new_node
            node_stack.append(new_node)
            position += 1
        elif character == ")":
            node_stack.pop()
            position += 1
            # skip an internal label and/or branch length after ")"
            while position < len(text) and text[position] not in ",()":
                position += 1
        elif character == ",":
            position += 1
        else:
            # a tip name runs until the next , ( ) or :
            end = position
            while end < len(text) and text[end] not in ",():":
                end += 1
            tip_name = text[position:end]
            tip_node = next_node_id
            next_node_id += 1
            tip_name_of_node[tip_node] = tip_name
            children[node_stack[-1]].append(tip_node)
            position = end
            # skip a branch length after the tip name
            while position < len(text) and text[position] not in ",()":
                position += 1

    return children, tip_name_of_node, root_id


def postorder(children, root_id):
    """List node ids so every child comes before its parent (no recursion)."""
    order = []
    stack = [root_id]
    while stack:
        node = stack.pop()
        order.append(node)
        stack.extend(children.get(node, []))
    return order[::-1]


def read_vcf(vcf_path):
    """Yield (position, reference_base, {sample: base}) for each VCF line."""
    sample_names = None
    with open(file=vcf_path) as vcf_file:
        for line in vcf_file:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                sample_names = fields[9:]
                continue
            position = int(fields[1])
            reference_base = fields[3]
            alleles = [reference_base] + fields[4].split(",")
            base_of_sample = {}
            for sample_name, genotype_field in zip(sample_names, fields[9:]):
                genotype = genotype_field.split(":")[0]
                if genotype.isdigit():
                    base_of_sample[sample_name] = alleles[int(genotype)]
                # missing genotypes (".") are left out and treated as "any base"
            yield position, reference_base, base_of_sample


def place_site(children, tip_name_of_node, nodes_in_postorder, root_id,
               reference_base, base_of_sample):
    """Return a list of (child_node, parent_base, child_base) mutations for one site."""
    all_bases = {"A", "C", "G", "T"}
    candidate_bases = {}

    # 1. bottom-up: Fitch-Hartigan sets
    for node in nodes_in_postorder:
        if node in tip_name_of_node:
            observed_base = base_of_sample.get(tip_name_of_node[node])
            candidate_bases[node] = {observed_base} if observed_base in all_bases else set(all_bases)
        else:
            base_counts = collections.Counter()
            for child in children[node]:
                base_counts.update(candidate_bases[child])
            highest_count = max(base_counts.values())
            candidate_bases[node] = {base for base, count in base_counts.items() if count == highest_count}

    # 2. top-down: choose a base for every node and record changes
    def pick(options, preferred):
        if preferred in options:
            return preferred
        if reference_base in options:
            return reference_base
        return sorted(options)[0]

    chosen_base = {root_id: pick(options=candidate_bases[root_id], preferred=reference_base)}
    mutations = []
    stack = [root_id]
    while stack:
        parent = stack.pop()
        for child in children.get(parent, []):
            chosen_base[child] = pick(options=candidate_bases[child], preferred=chosen_base[parent])
            if chosen_base[child] != chosen_base[parent]:
                mutations.append((child, chosen_base[parent], chosen_base[child]))
            stack.append(child)
    return mutations


def main():
    parser = argparse.ArgumentParser(description="Place VCF mutations on a Newick tree with parsimony")
    parser.add_argument("--tree", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--internal-only", action="store_true",
                        help="drop mutations on tip branches (where most sequencing errors land)")
    parser.add_argument("--mask-ends", action="store_true",
                        help="drop sites in the low-quality genome ends (positions < 56 or > 29,803)")
    arguments = parser.parse_args()

    children, tip_name_of_node, root_id = parse_newick(newick_text=open(arguments.tree).read())
    nodes_in_postorder = postorder(children=children, root_id=root_id)

    rows = []
    for position, reference_base, base_of_sample in read_vcf(vcf_path=arguments.vcf):
        if arguments.mask_ends and (position < 56 or position > 29803):
            continue
        for child, parent_base, child_base in place_site(
                children=children, tip_name_of_node=tip_name_of_node,
                nodes_in_postorder=nodes_in_postorder, root_id=root_id,
                reference_base=reference_base, base_of_sample=base_of_sample):
            if arguments.internal_only and child in tip_name_of_node:
                continue
            branch_id = tip_name_of_node.get(child, f"node_{child}")
            rows.append((branch_id, f"{parent_base}{position}{child_base}"))

    with gzip.open(filename=arguments.output, mode="wt", newline="") as output_file:
        writer = csv.writer(output_file, delimiter="\t")
        writer.writerow(["branch_id", "mutation"])
        writer.writerows(rows)

    branch_counts = collections.Counter(branch for branch, _ in rows)
    print(f"Tips: {len(tip_name_of_node):,}")
    print(f"Branches with >= 1 mutation: {len(branch_counts):,}")
    print(f"Branches with >= 2 mutations: {sum(1 for c in branch_counts.values() if c >= 2):,}")
    print(f"Mutations placed: {len(rows):,}")


if __name__ == "__main__":
    main()
