"""Numeric DNA encodings (EIIP, Voss, non-cumulative Z-curve), scalar and vectorised batch forms.

Every encoding maps a sequence of length W to a ``(C, W)`` float64 array; ``N`` encodes to zeros.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from eiipblind.constants import EIIP, VOSS_ORDER, ZCURVE
from eiipblind.sequence import InvalidSequenceError

ENCODINGS: tuple[str, ...] = ("eiip", "voss", "zcurve")
CHANNELS: dict[str, tuple[str, ...]] = {"eiip": ("eiip",), "voss": VOSS_ORDER, "zcurve": ("x", "y", "z")}

# Lookup tables indexed by ASCII code: (256, C). Unknown bytes map to row -1 sentinel handled below.
_ALPHABET = "ACGTN"


def _lut(name: str) -> np.ndarray:
    table = np.zeros((256, len(CHANNELS[name])), dtype=np.float64)
    for b in "ACGT":
        if name == "eiip":
            vals: tuple[float, ...] = (EIIP[b],)
        elif name == "voss":
            vals = tuple(1.0 if b == o else 0.0 for o in VOSS_ORDER)
        else:
            vals = tuple(float(v) for v in ZCURVE[b])
        table[ord(b)] = vals
    return table


_LUTS: dict[str, np.ndarray] = {n: _lut(n) for n in ENCODINGS}
_VALID = np.zeros(256, dtype=bool)
_VALID[[ord(c) for c in _ALPHABET]] = True


def _to_codes(seqs: Sequence[str]) -> np.ndarray:
    if not seqs:
        return np.zeros((0, 0), dtype=np.uint8)
    w = len(seqs[0])
    if any(len(s) != w for s in seqs):
        raise InvalidSequenceError("all sequences in a batch must have the same length")
    codes = np.frombuffer("".join(seqs).upper().encode("ascii", "replace"), dtype=np.uint8).reshape(len(seqs), w)
    if not _VALID[codes].all():
        bad = sorted({chr(c) for c in np.unique(codes[~_VALID[codes]])})
        raise InvalidSequenceError(f"invalid characters: {bad}")
    return codes


def encode_batch(seqs: Sequence[str], name: str) -> np.ndarray:
    """Encode equal-length sequences to an ``(n, C, W)`` float64 array."""
    if name not in _LUTS:
        raise KeyError(name)
    codes = _to_codes(seqs)
    return np.ascontiguousarray(_LUTS[name][codes].transpose(0, 2, 1))


def encode(seq: str, name: str) -> np.ndarray:
    """Encode one sequence to a ``(C, W)`` float64 array."""
    return encode_batch([seq], name)[0]


def delta_v(ref_base: str, alt_base: str, name: str) -> np.ndarray:
    """Signed encoding difference ``v(alt) - v(ref)`` (length C)."""
    return encode(alt_base, name)[:, 0] - encode(ref_base, name)[:, 0]


def delta_v_batch(ref_bases: Sequence[str], alt_bases: Sequence[str], name: str) -> np.ndarray:
    """``(n, C)`` signed encoding differences."""
    return encode_batch(list(alt_bases), name)[:, :, 0] - encode_batch(list(ref_bases), name)[:, :, 0]
