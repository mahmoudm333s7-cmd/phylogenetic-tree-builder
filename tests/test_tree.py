"""Tests for distances and tree building."""

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from phylo.align import star_alignment
from phylo.tree import (
    build_tree,
    closest_and_farthest_pairs,
    distance_matrix,
    maximum_parsimony,
    neighbour_joining,
    p_distance,
)


def record(name, sequence):
    return SeqRecord(Seq(sequence), id=name, description=name)


def cherries(tree):
    """Pairs of tips that are each other's closest neighbour in the tree."""
    pairs = set()
    for clade in tree.get_nonterminals():
        if len(clade.clades) == 2 and all(child.is_terminal() for child in clade.clades):
            pairs.add(tuple(sorted(child.name for child in clade.clades)))
    return pairs


def test_p_distance_ignores_gap_columns():
    assert p_distance("ACGT", "A-GT") == 0.0


def test_p_distance_counts_substitutions():
    assert p_distance("ACGT", "ACGA") == pytest.approx(0.25)


def test_distance_matrix_is_symmetric_and_zero_on_the_diagonal():
    alignment = star_alignment([record("a", "ACGTACGT"), record("b", "ACGTTCGT")])
    matrix = distance_matrix(alignment)
    assert matrix["a", "a"] == 0.0
    assert matrix["a", "b"] == matrix["b", "a"]
    assert matrix["a", "b"] == pytest.approx(0.125)


def test_neighbour_joining_groups_the_two_close_pairs():
    alignment = star_alignment(
        [
            record("a1", "ACGTACGTACGTACGTACGT"),
            record("a2", "ACGTACGTACGTACGTACGA"),
            record("b1", "TTGCTTGCTTGCTTGCTTGC"),
            record("b2", "TTGCTTGCTTGCTTGCTAGG"),
        ]
    )
    tree = neighbour_joining(alignment)
    assert len(tree.get_terminals()) == 4
    assert ("a1", "a2") in cherries(tree)
    # and the two groups really are further apart than the pairs inside them
    assert tree.distance("a1", "a2") < tree.distance("a1", "b1")
    assert tree.distance("b1", "b2") < tree.distance("b1", "a1")


def test_maximum_parsimony_returns_a_tree_with_every_tip():
    alignment = star_alignment(
        [
            record("a1", "ACGTACGTACGT"),
            record("a2", "ACGTACGTACGA"),
            record("b1", "TTGCTTGCTTGC"),
            record("b2", "TTGCTTGCTTGG"),
        ]
    )
    tree = maximum_parsimony(alignment)
    assert sorted(tip.name for tip in tree.get_terminals()) == ["a1", "a2", "b1", "b2"]


def test_unknown_method_is_rejected():
    alignment = star_alignment([record("a", "ACGT"), record("b", "ACGA")])
    with pytest.raises(ValueError):
        build_tree(alignment, "maximum-likelihood")


def test_closest_and_farthest_pairs():
    alignment = star_alignment(
        [
            record("a", "ACGTACGT"),
            record("b", "ACGTACGA"),
            record("c", "TTTTTTTT"),
        ]
    )
    closest, farthest = closest_and_farthest_pairs(distance_matrix(alignment))
    assert closest[1:] == ("a", "b")
    assert "c" in farthest[1:]
    assert farthest[0] > closest[0]
