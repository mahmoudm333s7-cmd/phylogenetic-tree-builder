"""Build a multiple sequence alignment without installing an aligner program.

Real multiple aligners (MUSCLE, MAFFT, Clustal) are separate programs you have
to install. So this tool does a "star" alignment instead: every sequence is
aligned once against one reference sequence with Biopython's pairwise aligner,
and those pairwise alignments are merged into a single table of columns.

Limitation worth knowing: the column layout follows the reference, so a base
that another sequence has but the reference does not (an insertion relative to
the reference) is dropped. For a set of similar sequences of similar length
that costs little. For very divergent sequences, align them with MAFFT and
pass the finished alignment in with `--alignment`.
"""

from Bio import Align
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def choose_reference(records):
    """The longest sequence becomes the reference, so it defines the columns."""
    return max(records, key=lambda record: len(record.seq))


def align_pairwise(reference, sequence):
    """Align two sequences end to end. Returns the two strings, gaps included."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -6.0
    aligner.extend_gap_score = -1.0
    best = aligner.align(reference, sequence)[0]
    return str(best[0]), str(best[1])


def star_alignment(records):
    """Align every record against the reference and merge into one alignment.

    Returns a Bio.Align.MultipleSeqAlignment, the object Biopython's distance
    and tree code expects.
    """
    if len(records) < 2:
        raise ValueError("need at least two sequences to build a tree")

    reference_record = choose_reference(records)
    reference = str(reference_record.seq).upper()

    columns = []
    for record in records:
        sequence = str(record.seq).upper()
        if record is reference_record:
            columns.append(list(reference))
            continue

        reference_gapped, sequence_gapped = align_pairwise(reference, sequence)
        column = []
        for ref_base, base in zip(reference_gapped, sequence_gapped):
            if ref_base == "-":
                continue  # insertion relative to the reference: dropped
            column.append(base)
        columns.append(column)

    for column in columns:
        if len(column) != len(reference):
            raise RuntimeError("internal error: alignment columns out of step")

    aligned_records = [
        SeqRecord(Seq("".join(column)), id=record.id, description=record.description)
        for record, column in zip(records, columns)
    ]
    return MultipleSeqAlignment(aligned_records)


def trim_gap_columns(alignment, max_gap_fraction=0.5):
    """Drop columns that are mostly gaps.

    Sequences of slightly different length leave ragged ends in the alignment.
    Those columns say nothing about relatedness, so they are removed before
    distances are measured.
    """
    keep = []
    for index in range(alignment.get_alignment_length()):
        column = alignment[:, index]
        gaps = column.count("-")
        if gaps / len(column) <= max_gap_fraction:
            keep.append(index)
    if not keep:
        raise ValueError("every column is mostly gaps: are these really homologous sequences?")
    trimmed = alignment[:, keep[0]:keep[0] + 1]
    for index in keep[1:]:
        trimmed = trimmed + alignment[:, index:index + 1]
    return trimmed


def read_alignment(path):
    """Read a FASTA alignment (all rows the same length) and check it is one."""
    from Bio import AlignIO

    alignment = AlignIO.read(path, "fasta")
    lengths = {len(record.seq) for record in alignment}
    if len(lengths) != 1:
        raise ValueError(f"{path} is not an alignment: rows differ in length {sorted(lengths)}")
    return alignment
