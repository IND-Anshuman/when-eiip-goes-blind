"""Sequence utilities: reverse complement, genetic code, codon phase, window extraction."""

from __future__ import annotations

from dataclasses import dataclass

from eiipblind.errors import EiipBlindError

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
GENETIC_CODE: dict[str, str] = {
    a + b + c: _AAS[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}
"""Standard genetic code (NCBI table 1); ``*`` = stop."""


class InvalidSequenceError(EiipBlindError, ValueError):
    """Characters outside ACGTN in a sequence."""


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def complement(base: str) -> str:
    return base.translate(_COMP)


def translate_codon(codon: str) -> str:
    return GENETIC_CODE.get(codon.upper(), "X")


def is_synonymous(ref_codon: str, alt_codon: str) -> bool:
    a, b = translate_codon(ref_codon), translate_codon(alt_codon)
    return a != "X" and a == b


@dataclass(frozen=True)
class Window:
    """Coding-strand ref/alt windows with the variant at index ``(W - 1) // 2``."""

    ref: str
    alt: str
    n_count: int
    edge_padded: bool


def make_window(genomic: str, start_pad: int, end_pad: int, strand: str, alt_coding: str) -> Window:
    """Build coding-strand windows from a genomic slice already centred on the variant.

    ``genomic`` covers [pos - h, pos + h] clipped to the chromosome; ``start_pad``/``end_pad`` are the
    numbers of ``N`` to add on each side for positions beyond the chromosome ends.
    """
    seq = ("N" * start_pad + genomic + "N" * end_pad).upper()
    bad = set(seq) - set("ACGTN")
    if bad:
        seq = "".join(b if b in "ACGTN" else "N" for b in seq)
    if strand == "-":
        seq = revcomp(seq)
    h = (len(seq) - 1) // 2
    alt = seq[:h] + alt_coding + seq[h + 1 :]
    return Window(seq, alt, seq.count("N"), bool(start_pad or end_pad))
