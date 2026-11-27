"""Export trained headline models and score new variants with them (used by the demo UI).

Exported bundles hold only model weights, feature column names and summary metadata — never the
training variant list.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd

from eiipblind import __version__
from eiipblind.annotate import annotate, extract_windows
from eiipblind.config import Experiment
from eiipblind.features import arm_spec, build_feature_table
from eiipblind.genome import Annotation, Reference
from eiipblind.models import fit_nested, model_seed, score

MAX_DEMO_VARIANTS = 1000


def export_models(ann: pd.DataFrame, windows: tuple[list[str], list[str]], exp: Experiment, out_dir: Path,
                  meta: dict[str, Any]) -> list[str]:
    """Refit the headline model per arm on all retained variants at the primary window and save it."""
    w = exp.primary_window
    arms = [a for a in exp.arms if a != "A_epelfile"]
    table = build_feature_table(ann, *windows, arms)
    y = ann["label"].to_numpy()
    groups = ann["gene_group"].astype(str).to_numpy()
    ct = (ann["sbs6"] == "C>T").to_numpy()
    m = exp.headline_model
    out_dir.mkdir(parents=True, exist_ok=True)
    saved = []
    for arm in arms:
        spec = arm_spec(arm, w)
        x = table[list(spec.columns)].to_numpy(dtype=float)
        fit = fit_nested(x, y, groups, ct, m, exp.models[m], model_seed(exp.seed, arm, m, str(w), "export"),
                         spec.columns, spec.residual, exp.inner_folds)
        card = {"arm": arm, "model": m, "w": w, "params": fit.params, "n_train": len(y), "pi": float(y.mean()),
                "columns": list(spec.columns), "package_version": __version__, **meta}
        joblib.dump({"model": fit.model, "card": card}, out_dir / f"{arm}.joblib")
        saved.append(arm)
    (out_dir / "model_card.json").write_text(
        json.dumps({"arms": saved, "model": m, "w": w, **meta}, indent=1, default=str), encoding="utf-8")
    return saved


def load_models(model_dir: Path) -> dict[str, dict[str, Any]]:
    return {p.stem: joblib.load(p) for p in sorted(model_dir.glob("*.joblib"))}


@dataclass
class Scored:
    ann: pd.DataFrame  # one row per input variant (excluded rows keep their reason)
    ref_windows: list[str]
    alt_windows: list[str]
    features: pd.DataFrame | None


def score_variants(variants: pd.DataFrame, ref_g: Reference, gtf: Annotation,
                   bundles: dict[str, dict[str, Any]], w: int = 101) -> Scored:
    """Annotate ``chrom, pos, ref, alt`` rows, build spectral features and add one score column per model."""
    df = variants.copy()
    if len(df) > MAX_DEMO_VARIANTS:
        raise ValueError(f"at most {MAX_DEMO_VARIANTS} variants per request")
    df["chrom"] = df["chrom"].astype(str).str.replace(r"^chr", "", regex=True)
    df["pos"] = df["pos"].astype(int)
    df["ref"], df["alt"] = df["ref"].str.upper(), df["alt"].str.upper()
    df["gene_symbol"] = df.get("gene_symbol", "")
    df["label"] = 0
    df["variant_key"] = df["chrom"] + "_" + df["pos"].astype(str) + "_" + df["ref"] + "_" + df["alt"]
    ann = annotate(df, ref_g, gtf)
    ok = (ann["exclude_reason"] == "").to_numpy()
    good = ann[ok].reset_index(drop=True)
    if good.empty:
        return Scored(ann, [], [], None)
    refs, alts, _ = extract_windows(good, ref_g, w)
    arms = sorted({a for a in bundles} | {"S_eiip", "S_voss", "S_zcurve", "B_eiip", "B_voss", "B_zcurve"})
    feats = build_feature_table(good, refs, alts, arms)
    for arm, b in bundles.items():
        cols = b["card"]["columns"]
        if b["card"]["w"] != w or any(c not in feats.columns for c in cols):
            continue
        ann.loc[ok, f"score_{arm}"] = score(b["model"], feats[cols].to_numpy(dtype=float))
    for c in ("dP_eiip", "dSNR_eiip", "dP_voss_sum", "dSNR_voss_sum", "dP_z_x", "dP_z_y", "dP_z_z"):
        ann.loc[ok, c] = feats[c].to_numpy()
    return Scored(ann, refs, alts, feats)


def read_vcf(text: str) -> pd.DataFrame:
    """Minimal VCF / ``chr pos ref alt`` reader: SNVs only, multi-allelic ALT split."""
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = line.split()
        if len(f) >= 5 and f[2].upper() not in {"A", "C", "G", "T"}:
            chrom, pos, ref, alts = f[0], f[1], f[3], f[4]  # VCF: CHROM POS ID REF ALT
        elif len(f) >= 4:
            chrom, pos, ref, alts = f[0], f[1], f[2], f[3]
        else:
            continue
        for alt in alts.split(","):
            if len(ref) == 1 and len(alt) == 1 and ref.upper() in "ACGT" and alt.upper() in "ACGT":
                rows.append({"chrom": chrom, "pos": int(pos), "ref": ref.upper(), "alt": alt.upper()})
    return pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt"]).drop_duplicates()


def window_spectra(ref_window: str, alt_window: str, name: str) -> tuple[np.ndarray, np.ndarray]:
    """Per-channel power spectra (C, W) of a ref/alt pair, for plotting."""
    from eiipblind.encodings import encode
    from eiipblind.spectral import power_spectrum

    return power_spectrum(encode(ref_window, name)), power_spectrum(encode(alt_window, name))
