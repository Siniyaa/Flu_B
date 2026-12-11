#!/usr/bin/env python3
"""Shared sequence helpers: FASTA parsing, translation and alignment-column access.

The analysis scripts in this repository all operate on aligned FASTA files. The
helpers here are deliberately dependency-free so that the software checks can run
without the phylogenetic toolchain installed.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterator, Tuple

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def read_fasta(path: str | Path) -> Dict[str, str]:
    """Read a FASTA file into an ordered {identifier: sequence} mapping."""
    records: Dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        records[name] = "".join(chunks).upper()
    return records


def write_fasta(records: Dict[str, str], path: str | Path, width: int = 60) -> None:
    with Path(path).open("w", encoding="utf-8", newline="\n") as handle:
        for name, seq in records.items():
            handle.write(f">{name}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i : i + width] + "\n")


def translate(sequence: str) -> str:
    """Translate a nucleotide sequence. Ambiguous or gapped codons give 'X'."""
    protein = []
    for i in range(0, len(sequence) - len(sequence) % 3, 3):
        protein.append(CODON_TABLE.get(sequence[i : i + 3], "X"))
    return "".join(protein)


def iter_pairs(records: Dict[str, str], reference: str) -> Iterator[Tuple[str, str, str]]:
    """Yield (identifier, sequence, reference sequence) for every non-reference record."""
    ref = records[reference]
    for name, seq in records.items():
        if name == reference:
            continue
        yield name, seq, ref


def nucleotide_distance(query: str, subject: str) -> int:
    """Count positions at which two aligned sequences differ.

    Positions where either sequence carries a gap or an ambiguity code are not
    counted, so the distance is computed over co-determined positions only.
    """
    valid = set("ACGT")
    return sum(
        1
        for a, b in zip(query, subject)
        if a in valid and b in valid and a != b
    )


def codetermined_length(query: str, subject: str) -> int:
    valid = set("ACGT")
    return sum(1 for a, b in zip(query, subject) if a in valid and b in valid)
