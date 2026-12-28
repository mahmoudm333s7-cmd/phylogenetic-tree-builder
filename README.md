# phylogenetic-tree-builder

Build a phylogenetic tree from a gene name, a list of accessions, or a FASTA
file: fetch homologous sequences from NCBI, align them, build a tree
(neighbour joining or maximum parsimony), and draw it as a PNG.

Written to be read: small modules, plain Python, comments where the biology
needs explaining.

## What it does

1. **Get sequences.** Either download them from NCBI Nucleotide (`--gene`,
   `--accessions`) or read a local FASTA file (`--input`). The bundled
   `data/cytb.fasta` is 13 real cytochrome b sequences, so the tool runs
   offline.
2. **Align them.** A star alignment: every sequence is aligned once against the
   longest sequence with Biopython's pairwise aligner, and the results are
   merged into one table of columns. Columns that are mostly gaps are trimmed.
3. **Build a tree.** Neighbour joining (default) or maximum parsimony (NNI
   search starting from the NJ tree).
4. **Draw it.** A phylogram PNG with branch lengths, plus a Newick file any
   tree viewer can open.

## Install and run

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# offline, on the bundled data
python -m phylo --input data/cytb.fasta --method nj --out-prefix out/cytb

# fresh sequences from NCBI (needs internet, NCBI asks for a contact email)
python -m phylo --gene "cytochrome b" --taxon Mammalia --max-records 8 \
    --email you@example.org --method nj --out-prefix out/cytb

# a specific list of accessions
python -m phylo --accessions NC_013993.1,NC_001643.1,NC_011120.1 \
    --email you@example.org --out-prefix out/hominids
```

Example output, exactly as printed for the bundled data:

```
$ python -m phylo --input data/cytb.fasta --method nj --out-prefix out/cytb
loaded 13 sequences, aligning against the longest one
alignment: 13 sequences x 1141 columns kept (3 gap columns trimmed)
tree: 13 tips, total branch length 1.3186
closest pair:    Homo_sapiens / Pan_troglodytes  distance 0.1192
farthest pair:   Macaca_mulatta / Mus_musculus  distance 0.2875
wrote out/cytb.nwk
wrote out/cytb.png
```

That tree puts *Gallus gallus* (chicken) on the deepest branch, groups human,
chimpanzee, gorilla and orangutan together, and groups mouse with rat. That is
what you expect from cytochrome b, which is a good sign the pipeline is
working.

## What the output means

- `out/cytb.nwk` - the tree in Newick format. Open it in FigTree, iTOL or
  Biopython.
- `out/cytb.png` - the same tree drawn as a phylogram. Branch length is the
  estimated number of substitutions per site, so longer branches mean more
  change.
- The printed `distance` values are p-distances: the fraction of aligned bases
  that differ, counting only positions where both sequences have a base.

## Options

| Option | Meaning |
| --- | --- |
| `--input FILE` | FASTA of unaligned sequences |
| `--alignment FILE` | FASTA that is already aligned (skips the aligner) |
| `--gene NAME` | search NCBI for this gene name |
| `--accessions LIST` | comma separated accessions to download |
| `--taxon NAME` | taxon for `--gene` (default `Mammalia`) |
| `--max-records N` | how many sequences to fetch (default 10) |
| `--email ADDRESS` | contact email, required by NCBI |
| `--method nj\|parsimony` | tree building method (default `nj`) |
| `--out-prefix PATH` | prefix for the `.nwk` and `.png` files |
| `--write-alignment` | also save the alignment as FASTA |
| `--title TEXT` | title on the image |

## Tests

```bash
python -m pytest -q
```

16 tests, no network needed. They cover the aligner, the distance code, tree
building, and an end-to-end run on the bundled data (including the check that
the bird is the outgroup).

## Why there is no maximum likelihood here

Maximum likelihood needs a real ML library (IQ-TREE, RAxML, PhyML) and
Biopython does not implement one. Rather than pretend, this tool ships NJ and
parsimony, and can write the alignment out with `--write-alignment` so you can
feed it to IQ-TREE:

```bash
python -m phylo --input data/cytb.fasta --write-alignment --out-prefix out/cytb
iqtree -s out/cytb.aln.fasta -m MFP -B 1000
```

## Data provenance

`data/cytb.fasta` holds the cytochrome b coding sequence of 13 species, cut
from RefSeq mitochondrial genomes downloaded from NCBI Nucleotide on
2026-12-13. `data/accessions.txt` lists every accession and its NCBI
description.

## Caveat

This is a learning tool, not a validated phylogenetics pipeline. The aligner is
a star alignment, the distances are uncorrected p-distances, and there is no
bootstrap support. For anything you would publish, align with MAFFT or MUSCLE,
build with IQ-TREE under a model of sequence evolution, and report bootstrap or
posterior support.

## Bootstrap branch support

For an NJ tree, estimate branch support by resampling alignment columns with replacement:

```bash
python -m phylo --input data/cytb.fasta --method nj --bootstrap 1000 --seed 7 --out-prefix out/cytb
```

The seed makes the resampling reproducible. The tree's internal branches are annotated with percentages and the CLI reports how many branches were annotated. Bootstrap support measures stability under this resampling procedure; it is not a posterior probability and does not repair alignment error or model misspecification. The current implementation supports bootstrap only with NJ, not maximum parsimony.

