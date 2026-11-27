"""Locked scientific constants: encoding tables, windows, mutation classes, seeds and data pins.

Values follow Section 2 of the locked protocol and must not be edited after pre-registration.
"""

from __future__ import annotations

EIIP: dict[str, float] = {"A": 0.1260, "C": 0.1340, "G": 0.0806, "T": 0.1335}
"""Electron-ion interaction potential per nucleotide (Nair & Sreenadhan 2006); N encodes to 0."""

VOSS_ORDER: tuple[str, ...] = ("A", "C", "G", "T")
"""Channel order of the Voss binary indicator encoding."""

ZCURVE: dict[str, tuple[int, int, int]] = {
    "A": (1, 1, 1),
    "C": (-1, 1, -1),
    "G": (1, -1, -1),
    "T": (-1, -1, 1),
}
"""Non-cumulative Z-curve axes (x purine/pyrimidine, y amino/keto, z weak/strong)."""

NUCLEOTIDES: tuple[str, ...] = ("A", "C", "G", "T")

WINDOWS: tuple[int, ...] = (51, 101, 201)
PRIMARY_W: int = 101

SBS6: tuple[str, ...] = ("C>T", "C>A", "C>G", "T>A", "T>C", "T>G")
"""Pyrimidine-collapsed single-base substitution classes."""

SBS96: tuple[str, ...] = tuple(
    f"{left}[{sub}]{right}" for sub in SBS6 for left in NUCLEOTIDES for right in NUCLEOTIDES
)
"""96 trinucleotide contexts in COSMIC order: for sub in SBS6, for left, for right."""

ENCODED12: tuple[str, ...] = tuple(f"{r}>{a}" for r in NUCLEOTIDES for a in NUCLEOTIDES if r != a)
"""The 12 encoded (coding-strand) substitutions."""

EIIP_BLIND_ENCODED: frozenset[str] = frozenset({"C>T", "T>C"})
"""Encoded substitutions for which |delta EIIP| = 0.0005 (EIIP is nearly blind)."""

GLOBAL_SEED: int = 20261007
BOOTSTRAP_B: int = 2000
SNR_EPS: float = 1e-12
MIN_SLICE_N: int = 30

GENOME_BUILD: str = "GRCh37"
HG19_CHR1_LENGTH: int = 249_250_621

EPEL_REPO: str = "https://github.com/maxcine-cloud/EPEL"
EPEL_COMMIT: str = "3a5305a6b2847e97fc75e376ab0b38f75e8a292d"
EPEL_TRAIN_SHA256: str = "a4f7d00a089b4f5467e040cbcbdb08acd3c75c5a94ef81fa7709bd9b3e882112"
EPEL_TEST_SHA256: str = "32fcae7b1f786338cd1cb9b6d08e885dd5944014860da51a962deefccd560dea"
EPEL_N_TRAIN: int = 3826
EPEL_N_TEST: int = 998

PROFILES: tuple[str, ...] = ("synthetic", "epel")
TEAM_NAME: str = "When EIIP Goes Blind project team"
