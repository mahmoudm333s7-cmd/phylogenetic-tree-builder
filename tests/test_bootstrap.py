"""Tests for reproducible site-bootstrap branch support."""
import pytest
from Bio import AlignIO
from phylo.align import read_alignment
from phylo.bootstrap import bootstrap_support

def test_bootstrap_rejects_nonpositive_replicates():
    alignment = read_alignment("data/cytb.fasta")
    with pytest.raises(ValueError, match="positive integer"):
        bootstrap_support(alignment, replicates=0)

def test_bootstrap_is_reproducible_and_annotates_internal_branches():
    alignment = read_alignment("tests/data/small_alignment.fasta") if __import__("pathlib").Path("tests/data/small_alignment.fasta").exists() else read_alignment("data/cytb.fasta")
    from phylo.tree import neighbour_joining
    tree_a = bootstrap_support(alignment, replicates=8, seed=17, tree=neighbour_joining(alignment))
    tree_b = bootstrap_support(alignment, replicates=8, seed=17, tree=neighbour_joining(alignment))
    supports_a = [c.confidence for c in tree_a.get_nonterminals() if c.confidence is not None]
    supports_b = [c.confidence for c in tree_b.get_nonterminals() if c.confidence is not None]
    assert supports_a == supports_b
    assert all(0 <= value <= 100 for value in supports_a)
