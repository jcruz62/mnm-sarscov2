"""Small checks that the core functions do what they claim. Run: python -m pytest"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from mnm import analysis  # noqa: E402


def test_nearest_neighbor_distances_within_branch_only():
    branch_ids = np.array(["a", "a", "a", "b", "c", "c"])
    positions = np.array([100, 103, 200, 105, 50, 60])
    distances = analysis.nearest_neighbor_distances(branch_ids=branch_ids, positions=positions)
    # a: 100->103 (3), 103->100 (3), 200->103 (97); b alone -> NaN; c: 10, 10
    expected = np.array([3, 3, 97, np.nan, 10, 10])
    assert np.allclose(distances, expected, equal_nan=True)


def test_permutation_keeps_branch_sizes():
    random_generator = np.random.default_rng(seed=1)
    branch_ids = np.array(["a"] * 5 + ["b"] * 3 + ["c"] * 2)
    shuffled = analysis.permute_branches(branch_ids=branch_ids, random_generator=random_generator)
    assert pd.Series(shuffled).value_counts().to_dict() == pd.Series(branch_ids).value_counts().to_dict()


def test_stratified_permutation_keeps_types_per_branch():
    random_generator = np.random.default_rng(seed=2)
    branch_ids = np.array(["a", "a", "b", "b", "c", "c"])
    strata = np.array(["C>T", "G>A", "C>T", "G>A", "C>T", "G>A"])
    shuffled = analysis.permute_branches(branch_ids=branch_ids, random_generator=random_generator, strata=strata)
    for branch in ["a", "b", "c"]:
        assert sorted(strata[shuffled == branch]) == ["C>T", "G>A"]


def test_parse_mutation_strings():
    table = pd.DataFrame(data={"branch_id": ["x", "x"], "mutation": ["C241T", "A23403G"]})
    parsed = analysis.parse_mutation_strings(branch_table=table)
    assert parsed["position"].tolist() == [241, 23403]
    assert parsed["substitution"].tolist() == ["C>T", "A>G"]


def test_parsimony_puts_shared_mutation_on_internal_branch():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import place_mutations_parsimony as placement

    # Tips A and B share a T at this site; C keeps the reference C.
    children, tip_name_of_node, root_id = placement.parse_newick(newick_text="((A,B),C);")
    mutations = placement.place_site(
        children=children, tip_name_of_node=tip_name_of_node,
        nodes_in_postorder=placement.postorder(children=children, root_id=root_id),
        root_id=root_id, reference_base="C",
        base_of_sample={"A": "T", "B": "T", "C": "C"})
    # One mutation, C>T, on the branch above the (A,B) clade (not on A and B separately).
    assert len(mutations) == 1
    child_node, parent_base, child_base = mutations[0]
    assert (parent_base, child_base) == ("C", "T")
    assert child_node not in tip_name_of_node
