"""Non-parametric site bootstrap support for phylogenetic trees."""
import random
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .tree import neighbour_joining

def _canonical_split(clade, all_names):
    side = frozenset(t.name for t in clade.get_terminals())
    other = frozenset(all_names) - side
    if not side or not other:
        return None
    # A split is unrooted: choose a deterministic representation independent
    # of which side Biopython places below the root.
    a, b = tuple(sorted(side)), tuple(sorted(other))
    return min((a, b), key=lambda part: (len(part), part))

def _internal_splits(tree):
    all_names = [tip.name for tip in tree.get_terminals()]
    splits = set()
    for clade in tree.get_nonterminals():
        split = _canonical_split(clade, all_names)
        if split is not None and len(split[0]) > 1:
            splits.add(split)
    return splits

def bootstrap_support(alignment, replicates=100, seed=1, tree=None):
    """Annotate NJ internal branches with site-bootstrap percentages.

    Sites are sampled with replacement. This is a non-parametric alignment
    bootstrap, not a posterior probability or a guarantee of correctness.
    """
    if not isinstance(replicates, int) or replicates < 1:
        raise ValueError("bootstrap replicates must be a positive integer")
    length = alignment.get_alignment_length()
    if length < 1:
        raise ValueError("cannot bootstrap an empty alignment")
    if tree is None:
        tree = neighbour_joining(alignment)
    target_splits = {}
    for clade in tree.get_nonterminals():
        split = _canonical_split(clade, [tip.name for tip in tree.get_terminals()])
        if split is not None and len(split[0]) > 1:
            target_splits[split] = clade
    counts = {split: 0 for split in target_splits}
    rng = random.Random(seed)
    for _ in range(replicates):
        columns = [rng.randrange(length) for _ in range(length)]
        records = []
        for record in alignment:
            sequence = "".join(str(record.seq)[i] for i in columns)
            records.append(SeqRecord(Seq(sequence), id=record.id, description=record.description))
        sampled = MultipleSeqAlignment(records)
        replicate_tree = neighbour_joining(sampled)
        observed = _internal_splits(replicate_tree)
        for split in counts:
            counts[split] += split in observed
    for split, clade in target_splits.items():
        clade.confidence = 100.0 * counts[split] / replicates
    return tree
