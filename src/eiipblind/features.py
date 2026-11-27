"""Feature table per window length and the arm registry (Phase 5 column names and dimensions).

``build_feature_table`` computes every base column once per W; an arm is a list of those columns.
Residualised arms ``R_<enc>`` carry a :class:`ResidualSpec` that the model pipeline applies inside each
training fold.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from eiipblind.constants import SBS96, VOSS_ORDER
from eiipblind.encodings import CHANNELS, delta_v_batch, encode_batch
from eiipblind.errors import ConfigError
from eiipblind.spectral import spectral_deltas_batch

ENC3 = ("eiip", "voss", "zcurve")
_Z = ("x", "y", "z")
TRI64 = tuple(a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT")


def _dv_cols(enc: str) -> list[str]:
    return {"eiip": ["dv_eiip"], "voss": [f"dv_voss_{b}" for b in VOSS_ORDER], "zcurve": [f"dv_z_{c}" for c in _Z]}[enc]


def _pref_cols(enc: str) -> list[str]:
    return {"eiip": ["pref_eiip"], "voss": ["pref_voss_sum"], "zcurve": [f"pref_z_{c}" for c in _Z]}[enc]


def _snrref_cols(enc: str) -> list[str]:
    return {"eiip": ["snrref_eiip"], "voss": ["snrref_voss_sum"], "zcurve": [f"snrref_z_{c}" for c in _Z]}[enc]


def _s_cols(enc: str) -> list[str]:
    if enc == "eiip":
        return ["dP_eiip", "dSNR_eiip"]
    if enc == "voss":
        return ["dP_voss_sum", "dSNR_voss_sum"]
    return [f"dP_z_{c}" for c in _Z] + [f"dSNR_z_{c}" for c in _Z]


def _dp_cols(enc: str) -> list[str]:
    return [c for c in _s_cols(enc) if c.startswith("dP_")]


PHASE = ["phase_0", "phase_1", "phase_2"]


def _b_cols(enc: str) -> list[str]:
    if enc == "combined":
        return [c for e in ENC3 for c in _dv_cols(e)] + PHASE + [c for e in ENC3 for c in _pref_cols(e)]
    return _dv_cols(enc) + PHASE + _pref_cols(enc)


def _encs(enc: str) -> tuple[str, ...]:
    return ENC3 if enc == "combined" else (enc,)


@dataclass(frozen=True)
class ResidualSpec:
    """Columns used to residualise ΔP on ``[B, Δv², Δv ⊗ phase, √P_ref ⊗ Δv]`` (train-fold OLS)."""

    dp: tuple[str, ...]
    b: tuple[str, ...]
    dv: tuple[str, ...]
    pref: tuple[str, ...]


@dataclass(frozen=True)
class Arm:
    name: str
    columns: tuple[str, ...]
    residual: ResidualSpec | None = None


def arm_spec(name: str, w: int) -> Arm:
    """Resolve an arm name to its columns for window length ``w``."""
    pos_eiip = [f"eiip_alt_w{i}" for i in range(w)] + ["eiip_delta_site"]
    pos = {
        "eiip": pos_eiip,
        "voss": [f"voss_{b}_w{i}" for b in VOSS_ORDER for i in range(w)] + _dv_cols("voss"),
        "zcurve": [f"zcurve_{c}_w{i}" for c in _Z for i in range(w)] + _dv_cols("zcurve"),
    }
    fixed: dict[str, list[str]] = {
        "A_site": ["eiip_ref_site", "eiip_alt_site", "eiip_delta_site", "eiip_absdelta_site"],
        "A_window": pos_eiip,
        "C_sbs96": [f"sbs96_{s}" for s in SBS96],
        "C_tri64": [f"tri_{t}" for t in TRI64],
        "D_onehot": [f"oh_w{i}_{b}" for i in range(w) for b in VOSS_ORDER] + [f"alt_{b}" for b in VOSS_ORDER],
        "D_kmer3": [f"k3{s}_{t}" for s in ("ref", "alt", "diff") for t in TRI64],
        "S_voss_perchannel": [f"dP_voss_{b}" for b in VOSS_ORDER] + [f"dSNR_voss_{b}" for b in VOSS_ORDER],
        "A_epelfile": [f"epel_f{i:03d}" for i in range(139)],
    }
    if name in fixed:
        return Arm(name, tuple(fixed[name]))
    kind, _, enc = name.partition("_")
    if enc not in (*ENC3, "combined"):
        if name.startswith("B_snr_") and name[6:] in ENC3:
            e = name[6:]
            return Arm(name, tuple(_b_cols(e) + _snrref_cols(e)))
        raise ConfigError(f"unknown arm {name!r}")
    s_cols = [c for e in _encs(enc) for c in _s_cols(e)]
    b_cols = _b_cols(enc)
    if kind == "pos":
        return Arm(name, tuple(c for e in _encs(enc) for c in pos[e]))
    if kind == "S":
        return Arm(name, tuple(s_cols))
    if kind == "B":
        return Arm(name, tuple(b_cols))
    if kind == "SB":
        return Arm(name, tuple(s_cols + b_cols))
    if kind == "R":
        dp = [c for e in _encs(enc) for c in _dp_cols(e)]
        spec = ResidualSpec(
            dp=tuple(dp),
            b=tuple(b_cols),
            dv=tuple(c for e in _encs(enc) for c in _dv_cols(e)),
            pref=tuple(c for e in _encs(enc) for c in _pref_cols(e)),
        )
        return Arm(name, tuple(b_cols + dp), spec)
    raise ConfigError(f"unknown arm {name!r}")


def _kmer3_counts(seqs: list[str]) -> np.ndarray:
    lut = np.full(256, -1, dtype=np.int64)
    for i, b in enumerate("ACGT"):
        lut[ord(b)] = i
    codes = lut[np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)]
    idx = 16 * codes[:, :-2] + 4 * codes[:, 1:-1] + codes[:, 2:]
    valid = (codes[:, :-2] >= 0) & (codes[:, 1:-1] >= 0) & (codes[:, 2:] >= 0)
    out = np.zeros((len(seqs), 64))
    rows = np.repeat(np.arange(len(seqs)), idx.shape[1])
    np.add.at(out, (rows[valid.ravel()], idx.ravel()[valid.ravel()]), 1.0)
    return out


def build_feature_table(
    ann: pd.DataFrame, ref_windows: list[str], alt_windows: list[str], arms: list[str]
) -> pd.DataFrame:
    """Compute the base columns needed by ``arms`` for one window length; index = ``variant_key``."""
    n, w = len(ref_windows), len(ref_windows[0])
    h = (w - 1) // 2
    needed = {c for a in arms if a != "A_epelfile" for c in arm_spec(a, w).columns}
    cols: dict[str, np.ndarray] = {}
    ref_b = [s[h] for s in ref_windows]
    alt_b = [s[h] for s in alt_windows]

    phase = ann["codon_phase"].to_numpy(dtype=int)
    for i in range(3):
        cols[f"phase_{i}"] = (phase == i).astype(float)

    er = encode_batch(ref_b, "eiip")[:, 0, 0]
    ea = encode_batch(alt_b, "eiip")[:, 0, 0]
    cols.update(eiip_ref_site=er, eiip_alt_site=ea, eiip_delta_site=ea - er, eiip_absdelta_site=np.abs(ea - er))

    for enc in ENC3:
        dv = delta_v_batch(ref_b, alt_b, enc)
        for j, c in enumerate(_dv_cols(enc)):
            cols[c] = dv[:, j]
        if not any(c.startswith(("dP_", "dSNR_", "pref_", "snrref_")) for c in needed):
            continue
        r = spectral_deltas_batch(ref_windows, alt_windows, enc)
        names = {"eiip": ["eiip"], "voss": [*VOSS_ORDER, "sum"], "zcurve": [f"z_{c}" for c in _Z]}[enc]
        for j, ch in enumerate(names):
            tag = ch if enc == "eiip" else (f"voss_{ch}" if enc == "voss" else ch)
            cols[f"dP_{tag}"] = r.delta_p[:, j]
            cols[f"dSNR_{tag}"] = r.delta_snr[:, j]
            cols[f"pref_{tag}"] = r.p_ref[:, j]
            cols[f"snrref_{tag}"] = r.snr_ref[:, j]

    if any(c.startswith(("eiip_alt_w", "voss_", "zcurve_")) and "_w" in c for c in needed):
        for enc in ENC3:
            if not any(c.startswith(f"{enc}_") and "_w" in c for c in needed):
                continue
            u = encode_batch(alt_windows, enc)  # (n, C, W)
            for j, ch in enumerate(CHANNELS[enc]):
                for i in range(w):
                    key = f"eiip_alt_w{i}" if enc == "eiip" else f"{enc}_{ch}_w{i}"
                    cols[key] = u[:, j, i]

    if any(c.startswith("oh_w") for c in needed):
        oh = encode_batch(ref_windows, "voss").transpose(0, 2, 1)  # (n, W, 4)
        for i in range(w):
            for j, b in enumerate(VOSS_ORDER):
                cols[f"oh_w{i}_{b}"] = oh[:, i, j]
        a = encode_batch(alt_b, "voss")[:, :, 0]
        for j, b in enumerate(VOSS_ORDER):
            cols[f"alt_{b}"] = a[:, j]

    if any(c.startswith("sbs96_") for c in needed):
        lab = ann["sbs96"].to_numpy()
        for s in SBS96:
            cols[f"sbs96_{s}"] = (lab == s).astype(float)

    if any(c.startswith("tri_") for c in needed):
        tri = np.array([s[h - 1 : h + 2] for s in ref_windows])
        for t in TRI64:
            cols[f"tri_{t}"] = (tri == t).astype(float)

    if any(c.startswith("k3") for c in needed):
        kr, ka = _kmer3_counts(ref_windows), _kmer3_counts(alt_windows)
        for j, t in enumerate(TRI64):
            cols[f"k3ref_{t}"], cols[f"k3alt_{t}"], cols[f"k3diff_{t}"] = kr[:, j], ka[:, j], ka[:, j] - kr[:, j]

    missing = needed - cols.keys()
    if missing:
        raise ConfigError(f"internal: feature columns not built: {sorted(missing)[:5]}")
    table = pd.DataFrame({c: cols[c] for c in sorted(needed)}, index=ann["variant_key"].to_numpy())
    assert len(table) == n
    return table


def read_epel_features(path: Path) -> pd.DataFrame:
    """EPEL's 139-column selected feature vector (``A_epelfile``), indexed by variant key."""
    rows, keys = [], []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        vec, key = line.split("\t")
        vals = [float(t) if t != "" else np.nan for t in vec.split(" ")]
        if len(vals) != 139:
            raise ConfigError(f"{path}: expected 139 values, got {len(vals)} for {key}")
        rows.append(vals)
        keys.append(key.strip())
    return pd.DataFrame(rows, index=keys, columns=[f"epel_f{i:03d}" for i in range(139)])
