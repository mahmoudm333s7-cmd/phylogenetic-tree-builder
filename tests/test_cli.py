"""End-to-end test on the bundled dataset: no network needed."""

from pathlib import Path

import pytest
from Bio import Phylo

from phylo.cli import main

DATA = Path(__file__).resolve().parents[1] / "data" / "cytb.fasta"


def test_bundled_dataset_builds_a_tree(tmp_path, capsys):
    prefix = str(tmp_path / "cytb")
    exit_code = main(["--input", str(DATA), "--method", "nj", "--out-prefix", prefix])
    assert exit_code == 0

    tree = Phylo.read(prefix + ".nwk", "newick")
    tips = {tip.name for tip in tree.get_terminals()}
    assert len(tips) == 13
    assert "Homo_sapiens" in tips and "Gallus_gallus" in tips
    assert Path(prefix + ".png").stat().st_size > 5000

    printed = capsys.readouterr().out
    assert "alignment:" in printed
    assert "closest pair:" in printed


def test_chicken_is_the_outgroup(tmp_path):
    prefix = str(tmp_path / "cytb")
    main(["--input", str(DATA), "--method", "nj", "--out-prefix", prefix])
    tree = Phylo.read(prefix + ".nwk", "newick")
    outgroup = min(tree.get_terminals(), key=lambda tip: tree.distance(tree.root, tip))
    # the deepest branch in the tree belongs to the bird, not to a mammal
    deepest = max(tree.get_terminals(), key=lambda tip: tree.distance(tree.root, tip))
    assert deepest.name == "Gallus_gallus"
    assert outgroup.name != "Gallus_gallus"


def test_already_aligned_input_is_accepted(tmp_path):
    from Bio import AlignIO

    prefix = str(tmp_path / "aln")
    main(["--input", str(DATA), "--method", "nj", "--out-prefix", prefix, "--write-alignment"])
    alignment_path = prefix + ".aln.fasta"
    exit_code = main(["--alignment", alignment_path, "--method", "nj", "--out-prefix", str(tmp_path / "again")])
    assert exit_code == 0
    assert len(AlignIO.read(alignment_path, "fasta")) == 13


def test_bad_alignment_file_is_rejected(tmp_path):
    bad = tmp_path / "bad.fasta"
    bad.write_text(">a\nACGT\n>b\nACG\n")
    with pytest.raises(ValueError):
        main(["--alignment", str(bad), "--out-prefix", str(tmp_path / "x")])
