"""Exploratory (NOT pre-registered) analysis of EIIP's C<->T blindness, added after the locked verdict.

Two analyses, written to ``results/<experiment>/<profile>/exploratory/``:

X1  Feature level, label-free: how much the period-3 power at k* changes (|ΔP|) for each encoding, split by
    the 12 encoded (coding-strand) substitutions. EIIP should collapse for C>T / T>C; Voss / Z-curve should not.
X2  Prediction level: encoding x blindness interaction,
    D = [AUPRC(A) - AUPRC(B)] on EIIP-blind variants  -  [AUPRC(A) - AUPRC(B)] on EIIP-visible variants,
    with a gene-block bootstrap CI, Holm-adjusted across the S3 contrasts; S2 is a sign check only.

Nothing here changes VERDICT.md. Per-variant predictions are read from the private ``runs/<run_id>/`` folder;
only aggregate tables and figures are written.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from eiipblind.config import Config, Experiment, current_git_commit, resolve, run_id
from eiipblind.constants import EIIP_BLIND_ENCODED, ENCODED12
from eiipblind.errors import ConfigError
from eiipblind.pipeline import log, prepare
from eiipblind.report import _plt, now_ist
from eiipblind.seeds import derive_seed
from eiipblind.spectral import spectral_deltas_batch

ENCS = ("eiip", "voss", "zcurve")
ENC_LABEL = {"eiip": "EIIP", "voss": "Voss (sum of 4 channels)", "zcurve": "Z-curve (L2 over x, y, z)"}
PRIMARY = (("S_voss", "S_eiip"), ("S_zcurve", "S_eiip"))
SECONDARY = (("SB_voss", "SB_eiip"), ("SB_zcurve", "SB_eiip"))
SINGLE_ARMS = ("S_eiip", "S_voss", "S_zcurve")
NEAR_ZERO = 0.01  # relative |ΔP| below 1% of the encoding's median counts as "no change"


# ------------------------------------------------------------------------------------------ bootstrap
def block_resamples(groups: np.ndarray, b: int, seed: int) -> Iterator[np.ndarray]:
    """Endless gene-block resamples (genes drawn with replacement), same scheme as the locked bootstrap."""
    rng = np.random.default_rng(seed)
    uniq, inv = np.unique(groups, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    bounds = np.concatenate([[0], np.cumsum(np.bincount(inv, minlength=len(uniq)))])
    while True:
        pick = rng.integers(0, len(uniq), size=len(uniq))
        yield np.concatenate([order[bounds[g] : bounds[g + 1]] for g in pick])


def _ci(arr: np.ndarray, level: float = 0.95) -> tuple[float, float]:
    a = (1 - level) / 2 * 100
    lo, hi = np.percentile(arr, [a, 100 - a])
    return float(lo), float(hi)


def _p_two_sided(arr: np.ndarray) -> float:
    b = len(arr)
    p = 2 * min(np.mean(arr <= 0), np.mean(arr >= 0))
    return float(min(1.0, max(p, 1 / (b + 1))))


def holm(p: list[float]) -> list[float]:
    order = np.argsort(p)
    m = len(p)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj.tolist()


# ------------------------------------------------------------------------------------------ X1
def delta_p_table(ann: pd.DataFrame, ref_w: list[str], alt_w: list[str]) -> pd.DataFrame:
    """Per-variant |ΔP| at k* for each encoding, raw and relative to the encoding's overall median."""
    out = pd.DataFrame({"encoded": ann["encoded"].to_numpy(), "eiip_blind": ann["eiip_blind"].to_numpy(bool),
                        "gene_group": ann["gene_group"].astype(str).to_numpy()})
    for enc in ENCS:
        r = spectral_deltas_batch(ref_w, alt_w, enc)
        dp = r.delta_p
        if enc == "eiip":
            mag = np.abs(dp[:, 0])
        elif enc == "voss":
            mag = np.abs(dp[:, list(r.channels).index("sum")])
        else:
            mag = np.sqrt((dp**2).sum(axis=1))
        out[f"abs_dP_{enc}"] = mag
        out[f"rel_dP_{enc}"] = mag / max(float(np.median(mag)), 1e-300)
    return out


def x1_summary(dpt: pd.DataFrame, b: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for enc in ENCS:
        rel = dpt[f"rel_dP_{enc}"]
        for cls in ENCODED12:
            m = dpt["encoded"] == cls
            if not m.any():
                continue
            v = rel[m]
            rows.append({"encoding": enc, "encoded": cls, "eiip_blind": cls in EIIP_BLIND_ENCODED, "n": int(m.sum()),
                         "median_rel_dP": float(v.median()), "q25": float(v.quantile(0.25)),
                         "q75": float(v.quantile(0.75)), "frac_near_zero": float((v < NEAR_ZERO).mean())})
    by_class = pd.DataFrame(rows)

    blind = dpt["eiip_blind"].to_numpy()
    groups = dpt["gene_group"].to_numpy()
    ratio_rows = []
    for enc in ENCS:
        x = dpt[f"rel_dP_{enc}"].to_numpy()
        point = float(np.median(x[blind]) / np.median(x[~blind]))
        reps = []
        it = block_resamples(groups, b, derive_seed(seed, "explore", "x1", enc))
        while len(reps) < b:
            idx = next(it)
            bl = blind[idx]
            if bl.all() or not bl.any():
                continue
            xi = x[idx]
            reps.append(np.median(xi[bl]) / np.median(xi[~bl]))
        lo, hi = _ci(np.asarray(reps))
        ratio_rows.append({"encoding": enc, "median_ratio_blind_over_visible": point, "ci_low": lo, "ci_high": hi,
                           "n_blind": int(blind.sum()), "n_visible": int((~blind).sum()), "b": b})
    return by_class, pd.DataFrame(ratio_rows)


def x1_figure(dpt: pd.DataFrame, out: Path) -> None:
    plt = _plt()
    classes = [c for c in ENCODED12 if (dpt["encoded"] == c).any()]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
    for ax, enc in zip(axes, ENCS, strict=True):
        data = [np.maximum(dpt.loc[dpt["encoded"] == c, f"rel_dP_{enc}"].to_numpy(), 1e-6) for c in classes]
        bp = ax.boxplot(data, showfliers=False, patch_artist=True, widths=0.6)
        for patch, c in zip(bp["boxes"], classes, strict=True):
            patch.set_facecolor("#c0504d" if c in EIIP_BLIND_ENCODED else "#9db8d9")
        ax.set_yscale("log")
        ax.set_xticks(range(1, len(classes) + 1), classes, rotation=60, fontsize=8)
        ax.axhline(1.0, color="0.5", lw=0.8, ls="--")
        ax.set_title(ENC_LABEL[enc], fontsize=10)
    axes[0].set_ylabel("|ΔP(k*)| / median over all variants (log)")
    fig.suptitle("X1 (exploratory): period-3 power change by encoded substitution, W = 101 — red = EIIP-blind "
                 "(C>T, T>C)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "X1_delta_p_by_substitution.png", dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------------------------------ X2
def _scores(pred: pd.DataFrame, arm: str, model: str, w: int, split: str) -> pd.Series:
    g = pred[(pred["arm"] == arm) & (pred["model"] == model) & (pred["w"] == w) & (pred["split"] == split)]
    if g.empty:
        raise ConfigError(f"no predictions for {arm}/{model}/W={w}/{split}")
    return g.set_index("variant_key")["score"]


def interaction(y: np.ndarray, sa: np.ndarray, sb: np.ndarray, blind: np.ndarray, groups: np.ndarray, b: int,
                seed: int, metric=average_precision_score) -> dict[str, float]:  # type: ignore[no-untyped-def]
    def parts(idx: np.ndarray) -> tuple[float, float] | None:
        yi, bl = y[idx], blind[idx]
        res = []
        for m in (bl, ~bl):
            yy = yi[m]
            if len(yy) == 0 or yy.min() == yy.max():
                return None
            res.append(metric(yy, sa[idx][m]) - metric(yy, sb[idx][m]))
        return res[0], res[1]

    point = parts(np.arange(len(y)))
    if point is None:
        raise ConfigError("a slice is single-class; interaction undefined")
    reps = []
    it = block_resamples(groups, b, seed)
    while len(reps) < b:
        r = parts(next(it))
        if r is not None:
            reps.append(r)
    arr = np.asarray(reps)
    d = arr[:, 0] - arr[:, 1]
    lo, hi = _ci(d)
    blo, bhi = _ci(arr[:, 0])
    vlo, vhi = _ci(arr[:, 1])
    return {"delta_blind": point[0], "blind_ci_low": blo, "blind_ci_high": bhi,
            "delta_visible": point[1], "visible_ci_low": vlo, "visible_ci_high": vhi,
            "interaction": point[0] - point[1], "ci_low": lo, "ci_high": hi, "p_boot": _p_two_sided(d)}


def x2_tables(ann: pd.DataFrame, pred: pd.DataFrame, exp: Experiment, b: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    model, w = exp.headline_model, exp.primary_window
    key = ann.set_index("variant_key")
    rows = []
    for split in [s for s in ("S3", "S2") if s in exp.splits]:
        for tier, pairs in (("primary", PRIMARY), ("secondary", SECONDARY)):
            for a, bb in pairs:
                if a not in exp.arms or bb not in exp.arms:
                    continue
                sa, sb = _scores(pred, a, model, w, split), _scores(pred, bb, model, w, split)
                keys = sa.index.intersection(sb.index)
                sub = key.loc[keys]
                y = sub["label"].to_numpy()
                blind = sub["eiip_blind"].to_numpy(bool)
                groups = sub["gene_group"].astype(str).to_numpy()
                for mname, metric in (("auprc", average_precision_score), ("auroc", roc_auc_score)):
                    res = interaction(y, sa.loc[keys].to_numpy(), sb.loc[keys].to_numpy(), blind, groups, b,
                                      derive_seed(exp.seed, "explore", "x2", split, a, bb, mname), metric)
                    rows.append({"split": split, "tier": tier, "metric": mname, "a": a, "b": bb, "model": model,
                                 "w": w, "n_blind": int(blind.sum()), "n_visible": int((~blind).sum()),
                                 "pi_blind": float(y[blind].mean()), "pi_visible": float(y[~blind].mean()),
                                 **res, "b_reps": b})
    x2 = pd.DataFrame(rows)
    x2["p_holm"] = np.nan
    fam = (x2["split"] == "S3") & (x2["metric"] == "auprc")
    if fam.any():
        x2.loc[fam, "p_holm"] = holm(x2.loc[fam, "p_boot"].tolist())
    x2["significant_holm"] = x2["p_holm"] < 0.05

    srows = []
    for arm in [a for a in SINGLE_ARMS if a in exp.arms]:
        s = _scores(pred, arm, model, w, exp.primary_split)
        sub = key.loc[s.index]
        y, blind = sub["label"].to_numpy(), sub["eiip_blind"].to_numpy(bool)
        groups = sub["gene_group"].astype(str).to_numpy()
        sc = s.to_numpy()
        for sl, m in (("eiip_blind", blind), ("eiip_visible", ~blind)):
            reps = []
            it = block_resamples(groups[m], b, derive_seed(exp.seed, "explore", "single", arm, sl))
            ym, sm = y[m], sc[m]
            while len(reps) < b:
                idx = next(it)
                if ym[idx].min() != ym[idx].max():
                    reps.append(average_precision_score(ym[idx], sm[idx]))
            lo, hi = _ci(np.asarray(reps))
            srows.append({"arm": arm, "slice": sl, "split": exp.primary_split, "n": int(m.sum()),
                          "pi": float(ym.mean()), "auprc": float(average_precision_score(ym, sm)),
                          "ci_low": lo, "ci_high": hi})
    return x2, pd.DataFrame(srows)


def x2_figure(x2: pd.DataFrame, single: pd.DataFrame, out: Path) -> None:
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), gridspec_kw={"width_ratios": [5, 6]})
    ax = axes[0]
    colors = {"S_eiip": "#c0504d", "S_voss": "#4f81bd", "S_zcurve": "#9bbb59"}
    for k, arm in enumerate(single["arm"].unique()):
        d = single[single["arm"] == arm].set_index("slice").reindex(["eiip_blind", "eiip_visible"])
        x = np.arange(2) + (k - 1) * 0.22
        ax.errorbar(x, d["auprc"], yerr=[d["auprc"] - d["ci_low"], d["ci_high"] - d["auprc"]], fmt="o",
                    color=colors.get(arm, "k"), label=arm, capsize=3)
    pis = single.drop_duplicates("slice").set_index("slice").reindex(["eiip_blind", "eiip_visible"])["pi"]
    for i, p in enumerate(pis):
        ax.hlines(p, i - 0.4, i + 0.4, color="0.4", ls=":", lw=1)
    ax.set_xticks([0, 1], ["EIIP-blind\n(C>T, T>C)", "EIIP-visible\n(other 10)"])
    ax.set_ylabel("AUPRC (dotted = base rate)")
    ax.set_title("Spectral-only arms, LR, S3", fontsize=10)
    ax.legend(fontsize=8)

    ax = axes[1]
    d = x2[(x2["metric"] == "auprc")].reset_index(drop=True)
    labels = [f"{r.a} − {r.b}\n{r.split}" for r in d.itertuples()]
    y = np.arange(len(d))[::-1]
    ax.errorbar(d["interaction"], y, xerr=[d["interaction"] - d["ci_low"], d["ci_high"] - d["interaction"]],
                fmt="o", color="k", capsize=3)
    ax.axvline(0, color="0.5", lw=0.8)
    ax.set_yticks(y, labels, fontsize=8)
    ax.set_xlabel("interaction: ΔAUPRC(blind) − ΔAUPRC(visible), 95% gene-bootstrap CI")
    ax.set_title("Encoding × EIIP-blindness interaction", fontsize=10)
    fig.suptitle("X2 (exploratory, not pre-registered)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "X2_interaction.png", dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------------------------------ report
def _fmt(v: float) -> str:
    return f"{v:+.4f}"


def write_report(path: Path, header: dict[str, str], by_class: pd.DataFrame, ratio: pd.DataFrame,
                 x2: pd.DataFrame, single: pd.DataFrame) -> None:
    L = ["# EXPLORATORY — EIIP blindness (not pre-registered)", ""]
    L += [f"- {k}: {v}" for k, v in header.items()]
    L += ["", "> These analyses were designed **after** the locked verdict was seen. They do not change "
          "VERDICT.md and must be reported as exploratory.", ""]
    L += ["## X1 — feature level (label-free)", "",
          "Relative |ΔP(k*)| = |ΔP| divided by that encoding's median over all retained variants. "
          f"'near zero' = below {NEAR_ZERO:g} of the median.", "",
          "| encoding | median |ΔP| blind ÷ visible | 95% CI |", "|---|---|---|"]
    for r in ratio.itertuples():
        L.append(f"| {r.encoding} | {r.median_ratio_blind_over_visible:.4f} | "
                 f"[{r.ci_low:.4f}, {r.ci_high:.4f}] |")
    L += ["", "| encoding | encoded | blind | n | median rel |ΔP| | IQR | near zero |", "|---|---|---|---|---|---|---|"]
    for r in by_class.itertuples():
        L.append(f"| {r.encoding} | {r.encoded} | {'yes' if r.eiip_blind else ''} | {r.n} | {r.median_rel_dP:.4f} | "
                 f"{r.q25:.4f}–{r.q75:.4f} | {r.frac_near_zero:.1%} |")
    L += ["", "## X2 — prediction level: encoding × blindness interaction", "",
          "Interaction = [AUPRC(A) − AUPRC(B)] on EIIP-blind − [AUPRC(A) − AUPRC(B)] on EIIP-visible "
          "(headline model, primary window). Holm adjustment over the S3 AUPRC contrasts; S2 is a sign check.", "",
          "| split | tier | metric | A − B | Δ blind [CI] | Δ visible [CI] | interaction [CI] | p (boot) | p (Holm) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in x2.itertuples():
        ph = "" if pd.isna(r.p_holm) else f"{r.p_holm:.4f}"
        L.append(f"| {r.split} | {r.tier} | {r.metric} | {r.a} − {r.b} | {_fmt(r.delta_blind)} "
                 f"[{_fmt(r.blind_ci_low)}, {_fmt(r.blind_ci_high)}] | {_fmt(r.delta_visible)} "
                 f"[{_fmt(r.visible_ci_low)}, {_fmt(r.visible_ci_high)}] | **{_fmt(r.interaction)}** "
                 f"[{_fmt(r.ci_low)}, {_fmt(r.ci_high)}] | {r.p_boot:.4f} | {ph} |")
    L += ["", "**Single-arm AUPRC by slice (primary split)**", "",
          "| arm | slice | n | π | AUPRC | 95% CI |", "|---|---|---|---|---|---|"]
    for r in single.itertuples():
        L.append(f"| {r.arm} | {r.slice} | {r.n} | {r.pi:.3f} | {r.auprc:.4f} | [{r.ci_low:.4f}, {r.ci_high:.4f}] |")
    L += ["", "## Reading", "",
          "- X1 is a deterministic property of the encodings applied to real windows; it needs no labels.",
          "- X2 asks whether Voss / Z-curve gain more over EIIP exactly where EIIP is blind. A positive "
          "interaction whose CI excludes 0 supports the mechanism; it does **not** show that spectral features "
          "beat the trivial baseline (the pre-registered verdict covers that).",
          "- Labels are COSMIC recurrence proxies, not experimental driver status.", ""]
    path.write_text("\n".join(L), encoding="utf-8")


def run_explore(cfg: Config, exp: Experiment, root: Path, predictions: Path | None = None,
                bootstrap_b: int | None = None) -> Path:
    b = bootstrap_b or exp.bootstrap.B
    commit = current_git_commit(root)
    rid = run_id(cfg, exp, commit)
    pred_path = predictions or resolve(root, cfg.paths.runs_dir) / rid / "predictions.csv"  # type: ignore[operator]
    if not pred_path.is_file():
        raise ConfigError(f"predictions not found: {pred_path} (run `eiipblind run` with the same settings first, "
                          "or pass --predictions)")
    out = resolve(root, cfg.paths.results_dir) / exp.experiment / cfg.profile / "exploratory"  # type: ignore[operator]
    out.mkdir(parents=True, exist_ok=True)
    log(f"explore: run {rid}, predictions {pred_path}, B={b}")

    prep = prepare(cfg, exp, root)
    ann = prep.ann
    ref_w, alt_w = prep.windows[exp.primary_window]

    dpt = delta_p_table(ann, ref_w, alt_w)
    by_class, ratio = x1_summary(dpt, b, exp.seed)
    by_class.to_csv(out / "X1_delta_p_by_substitution.csv", index=False)
    ratio.to_csv(out / "X1_blind_visible_ratio.csv", index=False)
    x1_figure(dpt, out)
    for r in ratio.itertuples():
        log(f"X1 {r.encoding}: median |dP| blind/visible = {r.median_ratio_blind_over_visible:.4f} "
            f"[{r.ci_low:.4f}, {r.ci_high:.4f}]")

    pred = pd.read_csv(pred_path, usecols=["arm", "w", "model", "split", "score", "variant_key"])
    missing = set(pred["variant_key"]) - set(ann["variant_key"])
    if missing:
        raise ConfigError(f"{len(missing)} prediction keys not in the prepared variants; settings differ from the run")
    x2, single = x2_tables(ann, pred, exp, b)
    x2.to_csv(out / "X2_interaction.csv", index=False)
    single.to_csv(out / "X2_single_arm_by_slice.csv", index=False)
    x2_figure(x2, single, out)
    for r in x2[x2["metric"] == "auprc"].itertuples():
        log(f"X2 {r.split} {r.a}-{r.b}: interaction={r.interaction:+.4f} CI=[{r.ci_low:+.4f}, {r.ci_high:+.4f}]")

    header = {"Date (IST)": now_ist(), "Git commit": commit, "Run ID": rid, "Profile": cfg.profile,
              "Experiment": exp.experiment, "Model / W": f"{exp.headline_model} / {exp.primary_window}",
              "Bootstrap B": str(b), "n": str(len(ann))}
    write_report(out / "EXPLORATORY.md", header, by_class, ratio, x2, single)
    log(f"exploratory results in {out}")
    return out
