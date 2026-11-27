"""Period-3 spectral features: power at k*, SNR and ref/alt deltas (locked rules, Section 2.7).

No zero padding, no taper, no mean removal, no normalisation: ``P(k) = |sum_n u[n] e^{-2 pi i k n / W}|^2``.
k* = floor(W/3 + 1/2). SNR = P(k*) / max(median{P(k): k = 1..floor(W/2), k != k*}, 1e-12).
Voss aggregates by summing the four channel spectra; Z-curve is kept per axis.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from eiipblind.constants import SNR_EPS
from eiipblind.encodings import CHANNELS, encode_batch


def k_star(w: int) -> int:
    return int(np.floor(w / 3 + 0.5))


def power_spectrum(u: np.ndarray) -> np.ndarray:
    """``|FFT|^2`` along the last axis."""
    return np.abs(np.fft.fft(u, axis=-1)) ** 2


def snr_from_spectrum(p: np.ndarray, k: int) -> np.ndarray:
    """SNR at bin ``k`` for spectra of shape ``(..., W)``."""
    w = p.shape[-1]
    idx = [j for j in range(1, w // 2 + 1) if j != k]
    noise = np.median(p[..., idx], axis=-1)
    return p[..., k] / np.maximum(noise, SNR_EPS)


def spectral_channels(name: str) -> tuple[str, ...]:
    """Channel labels of the spectral result: Voss adds the summed channel ``sum``."""
    return (*CHANNELS[name], "sum") if name == "voss" else CHANNELS[name]


@dataclass
class SpectralResult:
    """Per-variant spectral values, each array of shape ``(n, channels)``."""

    channels: tuple[str, ...]
    p_ref: np.ndarray
    p_alt: np.ndarray
    snr_ref: np.ndarray
    snr_alt: np.ndarray

    @property
    def delta_p(self) -> np.ndarray:
        return self.p_alt - self.p_ref

    @property
    def delta_snr(self) -> np.ndarray:
        return self.snr_alt - self.snr_ref


def _spectra(seqs: Sequence[str], name: str) -> np.ndarray:
    p = power_spectrum(encode_batch(seqs, name))  # (n, C, W)
    if name == "voss":
        p = np.concatenate([p, p.sum(axis=1, keepdims=True)], axis=1)
    return p


def spectral_deltas_batch(
    ref_windows: Sequence[str], alt_windows: Sequence[str], name: str, chunk: int = 4096
) -> SpectralResult:
    """Spectral values for many equal-length ref/alt window pairs (chunked to bound memory)."""
    w = len(ref_windows[0])
    k = k_star(w)
    parts: list[tuple[np.ndarray, ...]] = []
    for s in range(0, len(ref_windows), chunk):
        pr = _spectra(ref_windows[s : s + chunk], name)
        pa = _spectra(alt_windows[s : s + chunk], name)
        parts.append((pr[..., k], pa[..., k], snr_from_spectrum(pr, k), snr_from_spectrum(pa, k)))
    cat = [np.concatenate([p[i] for p in parts]) for i in range(4)]
    return SpectralResult(spectral_channels(name), *cat)


def spectral_deltas(ref_window: str, alt_window: str, name: str) -> SpectralResult:
    """Single-pair convenience wrapper (arrays of shape ``(1, channels)``)."""
    return spectral_deltas_batch([ref_window], [alt_window], name)
