"""Tests for the alignment step. None of these need the internet."""

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from phylo.align import align_pairwise, star_alignment, trim_gap_columns


def record(name, sequence):
    return SeqRecord(Seq(sequence), id=name, description=name)


def test_identical_sequences_align_without_gaps():
    alignment = star_alignment([record("a", "ACGTACGTAC"), record("b", "ACGTACGTAC")])
    assert alignment.get_alignment_length() == 10
    assert "-" not in str(alignment[0].seq)
    assert "-" not in str(alignment[1].seq)


def test_rows_of_different_length_come_back_the_same_length():
    alignment = star_alignment(
        [
            record("long", "ACGTACGTACGTACGT"),
            record("short", "ACGTACGTACGT"),
            record("middle", "ACGTACGTACGTAC"),
        ]
    )
    lengths = {len(record.seq) for record in alignment}
    assert len(lengths) == 1
    assert lengths.pop() == 16


def test_pairwise_alignment_puts_a_deletion_where_a_base_is_missing():
    reference, other = align_pairwise("ACGTACGT", "ACGACGT")
    assert len(reference) == len(other)
    assert "-" in other
    assert reference.replace("-", "") == "ACGTACGT"


def test_trim_gap_columns_drops_mostly_empty_columns():
    alignment = star_alignment(
        [
            record("a", "ACGTACGT"),
            record("b", "ACGTACGT"),
            record("c", "ACGTACGT"),
            record("d", "ACGTACGTTTTT"),
        ]
    )
    trimmed = trim_gap_columns(alignment, max_gap_fraction=0.5)
    assert trimmed.get_alignment_length() < alignment.get_alignment_length()
    for index in range(trimmed.get_alignment_length()):
        column = trimmed[:, index]
        assert column.count("-") / len(column) <= 0.5


def test_one_sequence_is_not_enough():
    with pytest.raises(ValueError):
        star_alignment([record("only", "ACGT")])
