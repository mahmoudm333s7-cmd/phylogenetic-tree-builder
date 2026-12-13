"""Turn an alignment into a phylogenetic tree.

Two methods are built in, both from Biopython:

* neighbour joining (NJ): fast, distance based, a good first look.
* maximum parsimony (MP): searches for the tree that needs the fewest
  mutations, starting from the NJ tree and rearranging branches (NNI).

Maximum likelihood is not here because Biopython has no ML implementation.
If you want ML, install IQ-TREE or FastTree and run it on the alignment this
tool writes out with `--write-alignment`.
"""

from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor,
    NNITreeSearcher,
    ParsimonyScorer,
    ParsimonyTreeConstructor,
)

METHODS = ("nj", "parsimony")


def p_distance(sequence_a, sequence_b):
    """Fraction of differing bases, counting only columns where both have a base.

    Columns where either sequence has a gap are skipped ("pairwise deletion").
    That is the usual simple distance for closely related sequences, and it
    stops one badly aligned stretch from dominating the result.
    """
    compared = 0
    differences = 0
    for base_a, base_b in zip(sequence_a, sequence_b):
        if base_a == "-" or base_b == "-":
            continue
        compared += 1
        if base_a != base_b:
            differences += 1
    if compared == 0:
        return 0.0
    return differences / compared


def distance_matrix(alignment):
    """Build a Biopython DistanceMatrix from pairwise p-distances."""
    names = [record.id for record in alignment]
    sequences = [str(record.seq) for record in alignment]
    rows = []
    for i, sequence in enumerate(sequences):
        row = []
        for j in range(i):
            row.append(p_distance(sequence, sequences[j]))
        row.append(0.0)
        rows.append(row)
    return DistanceMatrix(names, rows)


def neighbour_joining(alignment):
    """Classic NJ tree from the distance matrix."""
    return DistanceTreeConstructor().nj(distance_matrix(alignment))


def maximum_parsimony(alignment, starting_tree=None):
    """Search for a parsimonious tree, starting from the NJ tree by default."""
    if starting_tree is None:
        starting_tree = neighbour_joining(alignment)
    searcher = NNITreeSearcher(ParsimonyScorer())
    return ParsimonyTreeConstructor(searcher, starting_tree).build_tree(alignment)


def build_tree(alignment, method="nj"):
    """Build a tree with the named method."""
    method = method.lower()
    if method == "nj":
        return neighbour_joining(alignment)
    if method == "parsimony":
        return maximum_parsimony(alignment)
    raise ValueError(f"unknown method {method!r}; choose from {', '.join(METHODS)}")


def closest_and_farthest_pairs(distance_matrix_object):
    """Read the two most interesting pairs out of a Biopython distance matrix."""
    names = distance_matrix_object.names
    pairs = []
    for i, first in enumerate(names):
        for j in range(i + 1, len(names)):
            pairs.append((distance_matrix_object[first, names[j]], first, names[j]))
    pairs.sort()
    if not pairs:
        return None, None
    return pairs[0], pairs[-1]
