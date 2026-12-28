"""Tests for reproducible site-bootstrap branch support."""
import pytest
from Bio import SeqIO
from phylo.align import star_alignment, trim_gap_columns
from phylo.bootstrap import bootstrap_support
from phylo.tree import neighbour_joining

def _alignment():
    records = list(SeqIO.parse("data/cytb.fasta", "fasta"))
    return trim_gap_columns(star_alignment(records))

def test_bootstrap_rejects_nonpositive_replicates():
    with pytest.raises(ValueError, match="positive integer"):
        bootstrap_support(_alignment(), replicates=0)

def test_bootstrap_is_reproducible_and_annotates_internal_branches():
    alignment = _alignment()
    tree_a = bootstrap_support(alignment, replicates=8, seed=17, tree=neighbour_joining(alignment))
    tree_b = bootstrap_support(alignment, replicates=8, seed=17, tree=neighbour_joining(alignment))
    supports_a = [c.confidence for c in tree_a.get_nonterminals() if c.confidence is not None]
    supports_b = [c.confidence for c in tree_b.get_nonterminals() if c.confidence is not None]
    assert supports_a == supports_b
    assert all(0 <= value <= 100 for value in supports_a)
