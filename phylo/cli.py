"""Command line interface.

Examples
--------
Offline, on the bundled data:

    python -m phylo --input data/cytb.fasta --method nj --out-prefix out/cytb

Fetch fresh sequences from NCBI first:

    python -m phylo --gene "cytochrome b" --taxon Mammalia --max-records 8 \
        --email you@example.org --method nj --out-prefix out/cytb
"""

import argparse
import os
import sys

from Bio import Phylo, SeqIO

from .align import read_alignment, star_alignment, trim_gap_columns
from .fetch import fetch_accessions, fetch_homologs
from .render import draw_tree
from .tree import build_tree, closest_and_farthest_pairs, distance_matrix
from .bootstrap import bootstrap_support


def build_parser():
    parser = argparse.ArgumentParser(
        prog="phylo",
        description="Fetch homologous sequences, align them, and build a tree.",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", help="FASTA file of unaligned sequences")
    source.add_argument("--alignment", help="FASTA file that is already aligned")
    source.add_argument("--gene", help="gene name to search for at NCBI, e.g. 'cytochrome b'")
    source.add_argument("--accessions", help="comma separated accessions to download")
    parser.add_argument("--taxon", default="Mammalia", help="taxon for --gene searches")
    parser.add_argument("--max-records", type=int, default=10, help="how many sequences to fetch")
    parser.add_argument("--email", help="contact email, required by NCBI for downloads")
    parser.add_argument("--method", default="nj", choices=("nj", "parsimony"), help="tree building method")
    parser.add_argument("--bootstrap", type=int, default=0, help="site-bootstrap replicates for branch support (NJ only; 0 disables)")
    parser.add_argument("--seed", type=int, default=1, help="random seed for reproducible bootstrap resampling")
    parser.add_argument("--out-prefix", default="out/tree", help="prefix for the output files")
    parser.add_argument("--title", help="title drawn on the image")
    parser.add_argument("--write-alignment", action="store_true", help="also save the alignment as FASTA")
    return parser


def load_records(args):
    if args.input:
        return list(SeqIO.parse(args.input, "fasta"))
    if args.alignment:
        return None  # handled by the caller
    if args.gene:
        return fetch_homologs(args.gene, args.taxon, args.max_records, args.email)
    if args.accessions:
        return fetch_accessions([a.strip() for a in args.accessions.split(",")], args.email)
    raise SystemExit("no sequence source given")


def main(argv=None):
    args = build_parser().parse_args(argv)

    if args.alignment:
        alignment = read_alignment(args.alignment)
    else:
        records = load_records(args)
        if len(records) < 2:
            raise SystemExit("need at least two sequences")
        print(f"loaded {len(records)} sequences, aligning against the longest one")
        alignment = star_alignment(records)

    before = alignment.get_alignment_length()
    alignment = trim_gap_columns(alignment)
    after = alignment.get_alignment_length()
    print(f"alignment: {len(alignment)} sequences x {after} columns kept ({before - after} gap columns trimmed)")

    if args.bootstrap < 0:
        raise SystemExit("--bootstrap cannot be negative")
    if args.bootstrap and args.method != "nj":
        raise SystemExit("--bootstrap currently supports --method nj only")
    tree = build_tree(alignment, args.method)
    tree.root_at_midpoint()
    if args.bootstrap:
        tree = bootstrap_support(alignment, replicates=args.bootstrap, seed=args.seed, tree=tree)

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    tree_path = args.out_prefix + ".nwk"
    image_path = args.out_prefix + ".png"
    Phylo.write(tree, tree_path, "newick")
    draw_tree(tree, image_path, title=args.title or f"{len(alignment)} sequences, {args.method}")

    if args.write_alignment:
        from Bio import AlignIO

        AlignIO.write(alignment, args.out_prefix + ".aln.fasta", "fasta")

    distances = distance_matrix(alignment)
    closest, farthest = closest_and_farthest_pairs(distances)
    tips = len(tree.get_terminals())
    print(f"tree: {tips} tips, total branch length {sum(t.branch_length or 0 for t in tree.find_clades()):.4f}")
    if args.bootstrap:
        supports = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
        print(f"bootstrap: {args.bootstrap} replicates; annotated {len(supports)} internal branches (support is not posterior probability)")
    print(f"closest pair:    {closest[1]} / {closest[2]}  distance {closest[0]:.4f}")
    print(f"farthest pair:   {farthest[1]} / {farthest[2]}  distance {farthest[0]:.4f}")
    print(f"wrote {tree_path}")
    print(f"wrote {image_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
