"""Fetch homologous sequences from NCBI Nucleotide.

This is the only part of the tool that needs the internet. Everything else
runs happily on a FASTA file, which is why the bundled data/cytb.fasta exists:
the tests and the example command never touch the network.
"""

from Bio import Entrez, SeqIO


def _entrez_setup(email):
    if not email:
        raise ValueError("NCBI asks for a contact email: pass --email you@example.org")
    Entrez.email = email


def fetch_homologs(gene, taxon, max_records=10, email=None, min_length=700, max_length=2000):
    """Search NCBI Nucleotide for `gene` in `taxon` and return FASTA records."""
    _entrez_setup(email)
    term = f"{gene}[Title] AND {taxon}[Organism] AND {min_length}:{max_length}[SLEN]"
    handle = Entrez.esearch(db="nuccore", term=term, retmax=max_records, sort="relevance")
    ids = Entrez.read(handle)["IdList"]
    handle.close()
    if not ids:
        raise LookupError(f"no sequences found for {gene!r} in {taxon!r}")
    handle = Entrez.efetch(db="nuccore", id=",".join(ids), rettype="fasta", retmode="text")
    records = list(SeqIO.parse(handle, "fasta"))
    handle.close()
    return records


def fetch_accessions(accessions, email=None):
    """Download specific accessions (for example ['U09500.1', 'X56295.1'])."""
    _entrez_setup(email)
    handle = Entrez.efetch(db="nuccore", id=",".join(accessions), rettype="fasta", retmode="text")
    records = list(SeqIO.parse(handle, "fasta"))
    handle.close()
    if not records:
        raise LookupError(f"nothing came back for {', '.join(accessions)}")
    return records
