"""Parse and normalize the protein identifiers used by the reconstruction."""

from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqRecord import SeqRecord


def proteins(path):
    """Yield unique gene IDs and proteins; detect collisions before mapping."""
    seen = set()
    residues = set()
    with Path(path).open(encoding="utf-8-sig") as stream:
        for title, sequence in SimpleFastaParser(stream):
            if not title.strip():
                raise ValueError(f"Missing protein ID in {path}")
            identifier = title.split()[0]
            if "SerialNumber" in identifier:
                identifier = identifier.split("SerialNumber")[1]
            if "|" in identifier:
                identifier = identifier.split("|")[1]
            if not identifier or identifier.lower() in {"and", "or"}:
                raise ValueError(f"Invalid normalized protein ID: {title!r}")
            if identifier in seen:
                raise ValueError(f"Duplicate normalized protein ID: {identifier}")
            seen.add(identifier)
            sequence = sequence.upper().removesuffix("*")
            if not sequence.isascii() or not sequence.isalpha():
                raise ValueError(f"Invalid protein sequence for {identifier}")
            residues.update(sequence)
            yield identifier, sequence
    if not seen or residues <= set("ACGTUN"):
        raise ValueError(f"Expected protein FASTA: {path}")


def rename_genes_in_fasta(input_fasta, output_fasta):
    # Materialize before writing: historical --name runs may read their own path.
    records = [
        SeqRecord(Seq(seq), id=f"sp|{gene}|{gene}", name="", description="")
        for gene, seq in proteins(input_fasta)
    ]
    SeqIO.write(records, output_fasta, "fasta")


def handle(fasta, name):
    rename_genes_in_fasta(fasta, f"working/{name}/{name}.fasta")
