"""Public aggregate outputs: T1 ablation table, VERDICT.md and figures F1-F3."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from eiipblind.constants import SBS6
from eiipblind.encodings import delta_v

IST = timezone(timedelta(hours=5, minutes=30))

PREREGISTERED_BLOCKS = """### SUCCESS (claim spectral encodings help)

Any **one** of:

1. Spectral features **significantly** beat Trivial Baseline B **and** beat or match narrow EPEL reproduction (Baseline A) on **overall** gene-grouped AUPRC; **or**
2. Spectral **Voss** and/or **Z-curve** significantly beat **EIIP** spectral (or EIIP positional) on the **C>T** slice (gene-bootstrap 95% CI for ΔAUPRC excludes 0), with n_C>T adequate.

### PARTIAL SUCCESS (mechanistic claim holds; overall AUC similar)

- Encodings differ **by class as predicted**: EIIP collapses on C>T (AUPRC near chance or ≪ Voss); Voss/Z-curve retain signal on C>T; overall AUPRC may be statistically indistinguishable.
- Report as support for the *encoding inductive bias* hypothesis even without overall SOTA gains.

### HONEST NEGATIVE (still a valid course project)

- Spectral features ≈ Trivial Baseline B (CIs for ΔAUPRC cover 0; point estimates within ~0.01–0.02).
- **Report verbatim:** “Period-3 / SNR deltas for single-nucleotide synonymous variants carry no detectable extra information beyond {Δv, codon phase, local ref P(1/3)} under gene-grouped evaluation.”
- Still publish Baseline C/D comparisons and the encoding |Δv| heatmap—the negative result *tests a claim*.
"""

HONEST_CLAIMS = """- **Novelty is NARROW but SAFE:** this is the first classical DSP spectral-Δ ranking of silent cancer drivers under Voss / Z-curve / EIIP encodings, with a per-class analysis of EIIP's C≈T blindness.
- **Recurrence labels are PROXY labels, not wet-lab truth.** Positives = COSMIC recurrence r ≥ 7; negatives = r = 1.
- **An honest negative (spectral ≈ trivial baseline) is a valid success for the project.** It falsifies a common DSP-for-SNV intuition and is reported with the same care as a positive result.
"""

NON_CLAIMS = """- We do NOT claim the first use of EIIP for synonymous drivers (EPEL already used positional EIIP).
- We do NOT claim the first spectral SNP analysis (Bergach 2026 uses spectral residuals to *detect* SNPs).
- We do NOT claim that spectral Δ is a biological driver mechanism.
- No diagnostic or clinical claims.
"""

INTERPRETATION = {
    "SUCCESS": (
        "A pre-registered success rule fired under gene-grouped evaluation, and the confirmatory S2 split "
        "agrees in sign. The gain is measured against proxy recurrence labels, so it shows that spectral "
        "deltas rank recurrent synonymous variants better than the stated baselines, not that they reflect "
        "a driver mechanism."
    ),
    "PARTIAL SUCCESS": (
        "EIIP spectral features lose their signal on the C>T slice while Voss or Z-curve retain it, as the "
        "encoding argument predicts. Overall ranking is not shown to improve, so the result supports the "
        "encoding inductive-bias hypothesis only."
    ),
    "HONEST NEGATIVE": (
        "Period-3 / SNR deltas for single-nucleotide synonymous variants carry no detectable extra "
        "information beyond {Δv, codon phase, local ref P(1/3)} under gene-grouped evaluation. This tests "
        "and falsifies a common DSP-for-SNV intuition."
    ),
    "INCONCLUSIVE": (
        "No pre-registered pattern was met. Confidence intervals and point estimates do not support either a "
        "positive or a clean negative reading, so no claim is made."
    ),
    "NOT EVALUABLE": (
        "The experiment did not produce every comparison the pre-registered rules need (see the notes), so "
        "no verdict is issued. Run an experiment that includes the S2 and S3 splits and the arms A_site, "
        "B_voss, S_eiip, S_voss, S_zcurve and SB_voss at the primary window."
    ),
}


def _fmt(x: float) -> str:
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.4f}"


def t1_ablation(metrics: pd.DataFrame, comps: pd.DataFrame) -> pd.DataFrame:
    """Rows = arm × window × model × split; AUPRC/AUROC overall, C>T and nonC>T, n, ΔAUPRC vs B."""
    piv = metrics.pivot_table(index=["arm", "w", "model", "split"], columns="slice", values="auprc")
    base = metrics[metrics["slice"] == "overall"].set_index(["arm", "w", "model", "split"])
    t1 = pd.DataFrame({
        "AUPRC": base["auprc"],
        "AUROC": base["auroc"],
        "AUPRC_C>T": piv.get("C>T"),
        "AUPRC_nonC>T": piv.get("nonC>T"),
        "n": base["n"],
        "pi": base["pi"],
    }).reset_index()
    t1["encoding"] = t1["arm"].str.split("_").str[-1]
    t1["feature_type"] = t1["arm"].str.split("_").str[0]
    vs_b = comps[comps["b"].str.startswith("B_") & (comps["slice"] == "overall")]
    vs_b = vs_b.rename(columns={"a": "arm", "delta": "dAUPRC_vs_B", "ci_low": "ci_low_vs_B",
                                "ci_high": "ci_high_vs_B"})
    t1 = t1.merge(vs_b[["arm", "w", "model", "split", "dAUPRC_vs_B", "ci_low_vs_B", "ci_high_vs_B"]]
                  .drop_duplicates(["arm", "w", "model", "split"]),
                  on=["arm", "w", "model", "split"], how="left")
    cols = ["arm", "encoding", "feature_type", "w", "model", "split", "AUPRC", "AUROC", "AUPRC_C>T",
            "AUPRC_nonC>T", "n", "pi", "dAUPRC_vs_B", "ci_low_vs_B", "ci_high_vs_B"]
    return t1[cols].sort_values(["split", "w", "model", "arm"]).reset_index(drop=True)


def write_verdict(
    path: Path,
    outcome: str,
    rule: str,
    comps: pd.DataFrame,
    per_class: pd.DataFrame,
    header: dict[str, str],
    deviations: list[str],
) -> None:
    lines = ["# VERDICT — When EIIP Goes Blind", ""]
    lines += [f"- {k}: {v}" for k, v in header.items()]
    lines += ["", "## Outcome", "", f"**{outcome}** — {rule}", "", "## Pre-registered rules", "", PREREGISTERED_BLOCKS,
              "## Evidence table", "",
              "| ID | A | B | slice | split | ΔAUPRC | 95% CI | B | redraws | n | π | significant | pre-registered |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in comps.itertuples(index=False):
        sig = "yes" if r.ci_low > 0 or r.ci_high < 0 else "no"
        lines.append(
            f"| {r.id} | {r.a} | {r.b} | {r.slice} | {r.split} | {r.delta:+.4f} | "
            f"[{r.ci_low:+.4f}, {r.ci_high:+.4f}] | {r.b_reps} | {r.redraws} | {r.n} | {r.pi:.3f} | {sig} | "
            f"{'yes' if r.preregistered else 'no'} |"
        )
    if len(per_class):
        lines += ["", "**Per-class AUPRC (F2 arms; primary split, headline model, primary window)**", "",
                  "| arm | slice | AUPRC | 95% CI | n_c | π_c |", "|---|---|---|---|---|---|"]
        for r in per_class.itertuples(index=False):
            lines.append(f"| {r.arm} | {r.slice} | {_fmt(r.auprc)} | [{_fmt(r.ci_low)}, {_fmt(r.ci_high)}] | "
                         f"{r.n} | {_fmt(r.pi)} |")
    lines += ["", "## Deviations", ""] + ([f"- {d}" for d in deviations] or ["None"])
    lines += ["", "## Honest claims", "", HONEST_CLAIMS, "## Non-claims", "", NON_CLAIMS,
              "## Interpretation", "", INTERPRETATION[outcome], ""]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def now_ist() -> str:
    return datetime.now(IST).isoformat(timespec="seconds")


# ------------------------------------------------------------------------------------------ figures
def _plt():  # type: ignore[no-untyped-def]
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def f1_delta_v(out: Path) -> pd.DataFrame:
    """|Δv| heatmap by SBS-6 class (coding-strand pyrimidine form) from the constants."""
    rows: dict[str, list[float]] = {}
    labels = [*(f"Voss {b}" for b in "ACGT"), *(f"Z {a}" for a in "xyz"), "EIIP", "|Δv| Voss", "|Δv| Z"]
    for lab in labels:
        rows[lab] = []
    for cls in SBS6:
        r, a = cls.split(">")
        v, z, e = delta_v(r, a, "voss"), delta_v(r, a, "zcurve"), delta_v(r, a, "eiip")
        vals = [*np.abs(v), *np.abs(z), abs(e[0]), float(np.linalg.norm(v)), float(np.linalg.norm(z))]
        for lab, x in zip(labels, vals, strict=True):
            rows[lab].append(float(x))
    df = pd.DataFrame(rows, index=list(SBS6)).T
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [7, 6]})
    top = df.drop(index="EIIP")
    axes[0].imshow(top.to_numpy(), cmap="viridis", aspect="auto")
    axes[0].set_xticks(range(6), SBS6)
    axes[0].set_yticks(range(len(top)), top.index)
    axes[0].set_title("|Δv| — Voss / Z-curve")
    for i in range(len(top)):
        for j in range(6):
            axes[0].text(j, i, f"{top.iat[i, j]:.2f}", ha="center", va="center", color="w", fontsize=7)
    axes[1].bar(SBS6, df.loc["EIIP"], color="#c0504d")
    axes[1].set_title("|ΔEIIP| (C>T and T>C ≈ 0.0005)")
    axes[1].set_yscale("log")
    fig.tight_layout()
    fig.savefig(out / "F1_delta_v.png", dpi=150)
    plt.close(fig)
    return df


def f2_per_class(per_class: pd.DataFrame, out: Path) -> None:
    plt = _plt()
    slices = ["overall", *SBS6]
    arms = list(dict.fromkeys(per_class["arm"]))
    fig, ax = plt.subplots(figsize=(11, 4.5))
    width = 0.8 / max(len(arms), 1)
    for k, arm in enumerate(arms):
        d = per_class[per_class["arm"] == arm].set_index("slice").reindex(slices)
        x = np.arange(len(slices)) + (k - (len(arms) - 1) / 2) * width
        err = np.vstack([d["auprc"] - d["ci_low"], d["ci_high"] - d["auprc"]])
        ax.bar(x, d["auprc"], width, yerr=np.nan_to_num(err), capsize=2, label=arm)
    pis = per_class.drop_duplicates("slice").set_index("slice").reindex(slices)["pi"]
    for i, p in enumerate(pis):
        ax.hlines(p, i - 0.45, i + 0.45, colors="k", linestyles="dashed", linewidth=1)
    ax.set_xticks(range(len(slices)), slices)
    ax.set_ylabel("AUPRC (gene-bootstrap 95% CI); dashed = π_c")
    ax.set_ylim(0, 1)
    ax.legend(ncol=len(arms), fontsize=8, loc="upper center")
    fig.tight_layout()
    fig.savefig(out / "F2_per_class_auprc.png", dpi=150)
    plt.close(fig)


def f3_roc_pr(curves: dict[str, tuple[np.ndarray, np.ndarray]], out: Path) -> None:
    from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

    plt = _plt()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.5))
    pi = None
    for arm, (y, s) in curves.items():
        fpr, tpr, _ = roc_curve(y, s)
        pr, rc, _ = precision_recall_curve(y, s)
        a1.plot(fpr, tpr, label=f"{arm} (AUROC {roc_auc_score(y, s):.3f})")
        a2.plot(rc, pr, label=f"{arm} (AUPRC {average_precision_score(y, s):.3f})")
        pi = y.mean()
    a1.plot([0, 1], [0, 1], "k:", linewidth=1)
    if pi is not None:
        a2.axhline(pi, color="k", linestyle=":", linewidth=1, label=f"π = {pi:.3f}")
    a1.set(xlabel="FPR", ylabel="TPR", title="ROC (overall)")
    a2.set(xlabel="Recall", ylabel="Precision", title="PR (overall)", ylim=(0, 1))
    a1.legend(fontsize=7)
    a2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "F3_roc_pr.png", dpi=150)
    plt.close(fig)


def f4_workflow(out: Path) -> None:
    """Workflow schematic (protocol box order)."""
    plt = _plt()
    steps = ["EPEL IDs / COSMIC", "Label lock", "Annotate\n(hg19, GENCODE lift37)", "Windows\n(W = 51/101/201)",
             "Encodings\n(EIIP, Voss, Z-curve)", "Spectral + baseline\nfeatures", "Gene-grouped splits\n(S1-S4)",
             "Models\n(LR, RF)", "Metrics, bootstrap,\nablations", "VERDICT, figures"]
    fig, ax = plt.subplots(figsize=(12, 3.2))
    ax.set_xlim(0, 5 * 2.4)
    ax.set_ylim(0, 2.6)
    ax.axis("off")
    for i, s in enumerate(steps):
        row, col = divmod(i, 5)
        col = col if row == 0 else 4 - col  # snake layout
        x, yv = 0.15 + col * 2.4, 1.5 - row * 1.25
        ax.add_patch(plt.Rectangle((x, yv), 2.0, 0.85, facecolor="#e8eef7", edgecolor="#2f5597", lw=1.2))
        ax.text(x + 1.0, yv + 0.42, s, ha="center", va="center", fontsize=8)
        if i < len(steps) - 1:
            nrow, ncol = divmod(i + 1, 5)
            ncol = ncol if nrow == 0 else 4 - ncol
            if nrow == row:
                dx = 0.35 if ncol > col else -0.35
                sx = x + (2.0 if ncol > col else 0.0)
                ax.annotate("", xy=(sx + dx, yv + 0.42), xytext=(sx, yv + 0.42),
                            arrowprops={"arrowstyle": "->", "color": "#2f5597"})
            else:
                ax.annotate("", xy=(x + 1.0, yv - 0.4), xytext=(x + 1.0, yv),
                            arrowprops={"arrowstyle": "->", "color": "#2f5597"})
    fig.tight_layout()
    fig.savefig(out / "F4_workflow.png", dpi=150)
    plt.close(fig)


def f5_reliability(y: np.ndarray, p: np.ndarray, label: str, out: Path, bins: int = 10) -> None:
    """Reliability diagram with equal-frequency bins (uncalibrated model probabilities)."""
    plt = _plt()
    order = np.argsort(p, kind="stable")
    chunks = np.array_split(order, bins)
    mp = [p[c].mean() for c in chunks if len(c)]
    fy = [y[c].mean() for c in chunks if len(c)]
    fig, ax = plt.subplots(figsize=(4.8, 4.5))
    ax.plot([0, 1], [0, 1], "k:", linewidth=1)
    ax.plot(mp, fy, "o-", color="#2f5597")
    ax.set(xlabel="mean predicted probability", ylabel="observed positive fraction",
           title=f"F5 reliability - {label}", xlim=(0, 1), ylim=(0, 1))
    fig.tight_layout()
    fig.savefig(out / "F5_reliability.png", dpi=150)
    plt.close(fig)


EXTERNAL_TOOLS = ("E_epel_full", "E_silva", "E_trap", "E_synvep", "E_preddsmc", "E_epsmic")


def read_epel_scores(path: Path) -> pd.Series:
    """EPEL final test scores (``chr pos ref alt score``), indexed by variant key."""
    df = pd.read_csv(path, sep=r"\s+", header=0, dtype=str)
    df.columns = ["chr", "pos", "ref", "alt", "score", *df.columns[5:]]
    key = df["chr"].str.replace(r"^chr", "", regex=True) + "_" + df["pos"] + "_" + df["ref"] + "_" + df["alt"]
    return pd.Series(df["score"].astype(float).to_numpy(), index=key)


def t2_external(ann: pd.DataFrame, folds_by_scheme: dict, external: dict[str, pd.Series]) -> pd.DataFrame:
    """External scores as single-score rankers on S1/S2 test sets; tools without scores print 'not run'."""
    from sklearn.metrics import average_precision_score, roc_auc_score

    rows = []
    y = ann["label"].to_numpy()
    keys = ann["variant_key"].to_numpy()
    for tool in EXTERNAL_TOOLS:
        for scheme in ("S1", "S2"):
            if scheme not in folds_by_scheme:
                continue
            test = folds_by_scheme[scheme][0].test
            s = external.get(tool)
            if s is None:
                rows.append({"tool": tool, "split": scheme, "status": "not run", "n_overlap": 0,
                             "AUPRC": "not run", "AUROC": "not run"})
                continue
            sc = s.reindex(keys[test]).to_numpy()
            ok = ~np.isnan(sc)
            yy = y[test][ok]
            good = ok.sum() > 0 and 0 < yy.sum() < len(yy)
            rows.append({"tool": tool, "split": scheme, "status": "ok" if good else "missing",
                         "n_overlap": int(ok.sum()),
                         "AUPRC": f"{average_precision_score(yy, sc[ok]):.4f}" if good else "",
                         "AUROC": f"{roc_auc_score(yy, sc[ok]):.4f}" if good else ""})
    df = pd.DataFrame(rows)
    df["note"] = np.where(df["tool"] == "E_epel_full", "full multi-feature stack (upper-bound reference); "
                          "S1 shares genes between train and test", "")
    return df


def class_counts(ann: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for part, mask in (("train", ann["epel_split"] == "train"), ("test", ann["epel_split"] == "test"),
                       ("pooled", pd.Series(True, index=ann.index))):
        d = ann[mask]
        for cls in [*SBS6, "eiip_blind"]:
            m = d["eiip_blind"] if cls == "eiip_blind" else d["sbs6"] == cls
            rows.append({"set": part, "class": cls, "n": int(m.sum()), "n_pos": int(d.loc[m, "label"].sum()),
                         "pi": float(d.loc[m, "label"].mean()) if m.any() else float("nan")})
    return pd.DataFrame(rows)


def write_label_lock(path: Path, ann: pd.DataFrame, exclusions: dict[str, int], label_source: str,
                     ids_sha: dict[str, str]) -> None:
    y = ann["label"]
    tr, te = ann["epel_split"] == "train", ann["epel_split"] == "test"
    blind = ann["eiip_blind"].astype(bool)
    cls = ", ".join(f"{c}: {int((ann['sbs6'] == c).sum())}" for c in SBS6)
    phase = ", ".join(f"p={p}: {int((ann['codon_phase'] == p).sum())}" for p in range(3))
    lines = [
        "# LABEL_LOCK",
        "- Lock version: 1",
        f"- Locked at (IST): {now_ist()}",
        f"- Label path: {label_source}",
        "- Genome build: GRCh37 / hg19",
        "- Positive rule: COSMIC recurrence r >= 7 (proxy driver); negative rule: r = 1 (proxy passenger)",
        f"- Exclusions applied here: ref mismatch = {exclusions.get('ref_mismatch', 0)}; not in CDS = "
        f"{exclusions.get('not_in_cds', 0)}; > 10% N in window = {exclusions.get('n_frac_gt_10pct', 0)}",
        f"- Counts: N = {len(ann)}, N+ = {int(y.sum())}, N- = {int((1 - y).sum())}, pi = {y.mean():.4f} "
        f"(train {y[tr].mean():.4f}, test {y[te].mean():.4f})",
        f"- Mutation classes (SBS-6): {cls}",
        f"- Encoded EIIP-blind subset (encoded C>T or T>C): n = {int(blind.sum())}, "
        f"pi = {y[blind].mean() if blind.any() else float('nan'):.4f}",
        f"- Codon phase: {phase}",
        f"- Synonymous check: synonymous in selected transcript = "
        f"{int((ann['synonymous_any'].astype(bool) & ~ann['transcript_fallback'].astype(bool)).sum())}; "
        f"fallback transcript = {exclusions.get('transcript_fallback_kept', 0)}; not synonymous in any = "
        f"{exclusions.get('not_synonymous_any_kept', 0)}",
        f"- ID list SHA256: train {ids_sha.get('train', '')[:8]}…, test {ids_sha.get('test', '')[:8]}…",
        "- Statement: labels are recurrence proxies, not experimental driver status.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")
