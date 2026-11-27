"""End-to-end experiment: variants -> annotation -> windows -> features -> splits -> models -> verdict."""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from eiipblind.annotate import MAX_N_FRAC, annotate, extract_windows, load_variants
from eiipblind.config import Comparison, Config, Experiment, current_git_commit, resolve, resolved_yaml, run_id
from eiipblind.constants import SBS6
from eiipblind.errors import ConfigError
from eiipblind.evaluation import Cmp, Evidence, decide_verdict, gene_block_bootstrap, slice_masks, slice_metrics
from eiipblind.features import arm_spec, build_feature_table, read_epel_features
from eiipblind.genome import Annotation, Reference
from eiipblind.models import fit_nested, model_seed, score
from eiipblind.report import f1_delta_v, f2_per_class, f3_roc_pr, now_ist, t1_ablation, write_verdict
from eiipblind.seeds import derive_seed, set_global_seed
from eiipblind.hashing import sha256_file
from eiipblind.report import (
    class_counts,
    f4_workflow,
    f5_reliability,
    read_epel_scores,
    t2_external,
    write_label_lock,
)
from eiipblind.scoring import export_models
from eiipblind.splits import S3_DEVIATION, leakage_audit, make_folds

VERDICT_PCS = ("PC1", "PC1A", "PC2", "PC3", "PC4V", "PC4Z", "PC7")
S2_CONFIRM = {"PC1": "PC8_1", "PC2": "PC8_2", "PC3": "PC8_3"}
F2_ARMS = ("B_voss", "S_eiip", "S_voss", "S_zcurve", "D_onehot")


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@dataclass
class Prepared:
    ann: pd.DataFrame  # retained variants, row order = feature row order
    windows: dict[int, tuple[list[str], list[str]]]
    exclusions: dict[str, int]


def prepare(cfg: Config, exp: Experiment, root: Path) -> Prepared:
    """Load, annotate and window the variants; drop excluded rows identically for every arm."""
    p = cfg.paths
    df = load_variants(resolve(root, p.ids_train), resolve(root, p.ids_test), cfg.verify_epel_checksums)  # type: ignore[arg-type]
    log(f"loaded {len(df)} variants ({int(df['label'].sum())} positive)")
    ref_g = Reference(resolve(root, p.genome_fasta))  # type: ignore[arg-type]
    if cfg.build_guard:
        ref_g.build_guard()
    cache = resolve(root, p.data_dir) / "interim"  # type: ignore[operator]
    gtf = Annotation.from_gtf(resolve(root, p.annotation_gtf), cache_dir=cache)  # type: ignore[arg-type]
    log(f"annotation: {len(gtf.transcripts)} protein-coding transcripts")
    ann = annotate(df, ref_g, gtf)
    exclusions = {k: int(v) for k, v in ann["exclude_reason"].value_counts().items() if k}
    ann = ann[ann["exclude_reason"] == ""].reset_index(drop=True)

    windows: dict[int, tuple[list[str], list[str]]] = {}
    too_many_n = np.zeros(len(ann), dtype=bool)
    for w in sorted(set(exp.windows)):
        r, a, n = extract_windows(ann, ref_g, w)
        windows[w] = (r, a)
        too_many_n |= n > MAX_N_FRAC * w
    if too_many_n.any():
        exclusions["n_frac_gt_10pct"] = int(too_many_n.sum())
        keep = ~too_many_n
        ann = ann[keep].reset_index(drop=True)
        windows = {w: ([s for s, k in zip(r, keep, strict=True) if k], [s for s, k in zip(a, keep, strict=True) if k])
                   for w, (r, a) in windows.items()}
    exclusions["not_synonymous_any_kept"] = int((~ann["synonymous_any"].astype(bool)).sum())
    exclusions["transcript_fallback_kept"] = int(ann["transcript_fallback"].astype(bool).sum())
    log(f"retained {len(ann)} variants; exclusions/flags: {exclusions}")
    return Prepared(ann, windows, exclusions)


def _verdict_comparisons(exp: Experiment) -> list[Comparison]:
    """Experiment comparisons plus S2 confirmation (PC8_*) and single-model C>T rows when absent."""
    comps = {c.id: c for c in exp.all_comparisons()}
    if "S2" in exp.splits:
        for pc, s2id in S2_CONFIRM.items():
            if pc in comps and s2id not in comps:
                c = comps[pc]
                comps[s2id] = c.model_copy(update={"id": s2id, "split": "S2"})
    return list(comps.values())


def run_experiment(
    cfg: Config,
    exp: Experiment,
    root: Path,
    models: list[str] | None = None,
    bootstrap_b: int | None = None,
    export: bool = True,
) -> Path:
    """Run every arm × window × model × split on identical splits; write results and the verdict."""
    t0 = time.time()
    set_global_seed(exp.seed)
    commit = current_git_commit(root)
    rid = run_id(cfg, exp, commit)
    run_dir = resolve(root, cfg.paths.runs_dir) / rid  # type: ignore[operator]
    out = resolve(root, cfg.paths.results_dir) / exp.experiment / cfg.profile  # type: ignore[operator]
    run_dir.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    (run_dir / "resolved_config.yaml").write_text(resolved_yaml(cfg, exp), encoding="utf-8")
    model_names = [m for m in exp.models if models is None or m in models]
    if not model_names:
        raise ConfigError("no models selected")
    b_reps = bootstrap_b or exp.bootstrap.B
    log(f"run {rid}: experiment={exp.experiment} profile={cfg.profile} models={model_names} B={b_reps}")

    prep = prepare(cfg, exp, root)
    ann = prep.ann
    y = ann["label"].to_numpy()
    groups = ann["gene_group"].astype(str).to_numpy()
    ct = (ann["sbs6"] == "C>T").to_numpy()

    split_info: dict[str, dict] = {}
    folds_by_scheme = {}
    for s in exp.splits:
        folds_by_scheme[s], split_info[s] = make_folds(ann, s, exp.seed, exp.outer_folds)
        log(f"split {s}: {[(len(f.train), len(f.test)) for f in folds_by_scheme[s]]}")
    (run_dir / "split_lock.json").write_text(json.dumps(split_info, indent=1, sort_keys=True), encoding="utf-8")
    w_audit = 101 if 101 in prep.windows else exp.primary_window
    audit = leakage_audit(ann, folds_by_scheme, prep.windows[w_audit][0])
    audit.to_csv(out / "leakage_audit.csv", index=False)
    leaky = audit[(audit["scheme"] != "S1") & ((audit["test_window_overlap_201"] > 0)
                                               | (audit["test_duplicate_window_101"] > 0))]

    epel_feats = None
    if "A_epelfile" in exp.arms:
        if not cfg.paths.epel_features:
            raise ConfigError("arm A_epelfile needs paths.epel_features")
        epel_feats = read_epel_features(resolve(root, cfg.paths.epel_features))  # type: ignore[arg-type]

    # ------------------------------------------------------------------ train and predict
    preds: list[pd.DataFrame] = []
    for w in exp.windows:
        table = build_feature_table(ann, *prep.windows[w], [a for a in exp.arms if a != "A_epelfile"] or ["A_site"])
        if epel_feats is not None:
            table = table.join(epel_feats, how="left")
        for arm in exp.arms:
            spec = arm_spec(arm, w)
            x = table[list(spec.columns)].to_numpy(dtype=float)
            for m in model_names:
                for scheme, folds in folds_by_scheme.items():
                    for f in folds:
                        seed = model_seed(exp.seed, arm, m, str(w), scheme, str(f.fold))
                        fit = fit_nested(x[f.train], y[f.train], groups[f.train], ct[f.train], m, exp.models[m],
                                         seed, spec.columns, spec.residual, exp.inner_folds)
                        preds.append(pd.DataFrame({
                            "row": f.test, "arm": arm, "w": w, "model": m, "split": scheme, "fold": f.fold,
                            "score": score(fit.model, x[f.test]), "params": json.dumps(fit.params, default=str),
                        }))
                log(f"W={w} {arm:<18} {m}: done ({time.time() - t0:.0f}s)")
    pred = pd.concat(preds, ignore_index=True)
    pred["variant_key"] = ann["variant_key"].to_numpy()[pred["row"]]
    pred["label"] = y[pred["row"]]
    pred.to_csv(run_dir / "predictions.csv", index=False)  # private (runs/ is git-ignored)

    # ------------------------------------------------------------------ metrics per slice
    masks = slice_masks(ann)
    mrows = []
    for (arm, w, m, s), g in pred.groupby(["arm", "w", "model", "split"], sort=True):
        rows = g["row"].to_numpy()
        for sl in exp.slices:
            mk = masks[sl][rows]
            mrows.append({"arm": arm, "w": w, "model": m, "split": s, "slice": sl,
                          **slice_metrics(y[rows][mk], g["score"].to_numpy()[mk], exp.min_slice_n)})
    metrics = pd.DataFrame(mrows)

    # ------------------------------------------------------------------ comparisons (gene-block bootstrap)
    def scores_for(arm: str, w: int, m: str, s: str) -> pd.Series | None:
        g = pred[(pred["arm"] == arm) & (pred["w"] == w) & (pred["model"] == m) & (pred["split"] == s)]
        return None if g.empty else g.set_index("row")["score"].sort_index()

    crow = []
    for c in _verdict_comparisons(exp):
        sa, sb = scores_for(c.a, c.w, c.model, c.split), scores_for(c.b, c.w, c.model, c.split)
        if sa is None or sb is None:
            continue
        rows = sa.index.to_numpy()
        mk = masks[c.slice][rows]
        r = rows[mk]
        if len(r) == 0 or y[r].min() == y[r].max():
            continue
        res = gene_block_bootstrap(y[r], sa.to_numpy()[mk], sb.reindex(rows).to_numpy()[mk], groups[r],
                                   b=b_reps, seed=derive_seed(exp.seed, "boot", c.id),
                                   max_redraw_frac=exp.bootstrap.max_redraw_frac, level=exp.bootstrap.level)
        stats = {k: v for k, v in res.items() if k != "b"}
        crow.append({**c.model_dump(), **stats, "b_reps": res["b"], "n": len(r), "pi": float(y[r].mean())})
        log(f"{c.id}: {c.a} vs {c.b} [{c.slice}, {c.split}] delta={res['delta']:+.4f} "
            f"CI=[{res['ci_low']:+.4f}, {res['ci_high']:+.4f}]")
    comps = pd.DataFrame(crow)
    if comps.empty:
        comps = pd.DataFrame(columns=[*Comparison.model_fields, "delta", "ci_low", "ci_high", "b_reps",
                                      "redraws", "n", "pi", "frac_le_zero"])

    # ------------------------------------------------------------------ per-class single-model CIs (F2 + verdict)
    pw, ps, hm = exp.primary_window, exp.primary_split, exp.headline_model
    pc_rows = []
    for arm in [a for a in F2_ARMS if a in exp.arms]:
        sa = scores_for(arm, pw, hm, ps)
        if sa is None:
            continue
        rows = sa.index.to_numpy()
        for sl in ["overall", *SBS6]:
            mk = masks[sl][rows]
            r = rows[mk]
            rec = {"arm": arm, "slice": sl, "n": len(r), "pi": float(y[r].mean()) if len(r) else np.nan,
                   "auprc": np.nan, "ci_low": np.nan, "ci_high": np.nan}
            if len(r) and y[r].min() != y[r].max():
                try:
                    res = gene_block_bootstrap(y[r], sa.to_numpy()[mk], None, groups[r], b=b_reps,
                                               seed=derive_seed(exp.seed, "boot", "single", arm, sl),
                                               max_redraw_frac=exp.bootstrap.max_redraw_frac)
                    rec.update(auprc=res["delta"], ci_low=res["ci_low"], ci_high=res["ci_high"])
                except Exception:  # noqa: BLE001 - tiny slices: report the point estimate only
                    rec["auprc"] = float(slice_metrics(y[r], sa.to_numpy()[mk], 1)["auprc"])
            pc_rows.append(rec)
    per_class = pd.DataFrame(pc_rows, columns=["arm", "slice", "n", "pi", "auprc", "ci_low", "ci_high"])

    # ------------------------------------------------------------------ verdict
    outcome, rule, deviations = _verdict(comps, per_class, ann, exp)
    metrics.to_csv(out / "metrics.csv", index=False)
    comps.to_csv(out / "comparisons.csv", index=False)
    per_class.to_csv(out / "per_class_auprc.csv", index=False)
    t1_ablation(metrics, comps).to_csv(out / "T1_ablation.csv", index=False)
    pd.Series(prep.exclusions, name="count").to_csv(out / "exclusions.csv")
    header = {
        "Date (IST)": now_ist(),
        "Git commit": commit,
        "Run ID": rid,
        "Profile": cfg.profile,
        "Label source": exp.label_source,
        "Experiment": exp.experiment,
        "n / n+ / π": f"{len(y)} / {int(y.sum())} / {y.mean():.4f}",
        "Primary": f"split {ps}, model {hm}, W = {pw}, bootstrap B = {b_reps}",
    }
    if "S3" in exp.splits:
        deviations.append(S3_DEVIATION)
    if b_reps != exp.bootstrap.B:
        deviations.append(f"bootstrap B = {b_reps} instead of the pre-registered {exp.bootstrap.B}")
    if len(leaky):
        deviations.append(
            "leakage audit: in gene-disjoint schemes, "
            f"{int(leaky['test_window_overlap_201'].sum())} test variants have a W=201 window overlapping a "
            f"training variant and {int(leaky['test_duplicate_window_101'].sum())} have a duplicate 101-bp window "
            "(different gene groups); kept and reported in leakage_audit.csv")
    if cfg.profile == "synthetic":
        deviations.append("synthetic profile: planted-signal fixture data, not real variants; verdict is a "
                          "pipeline check only")
    write_verdict(out / "VERDICT.md", outcome, rule, comps, per_class, header, deviations)

    # ------------------------------------------------------------------ figures
    f1_delta_v(out)
    if len(per_class):
        f2_per_class(per_class, out)
    curves = {}
    for arm in [a for a in F2_ARMS if a in exp.arms]:
        sa = scores_for(arm, pw, hm, ps)
        if sa is not None:
            curves[arm] = (y[sa.index.to_numpy()], sa.to_numpy())
    if curves:
        f3_roc_pr(curves, out)
    f4_workflow(out)
    best = metrics[(metrics["slice"] == "overall") & (metrics["split"] == ps) & (metrics["w"] == pw)]
    best = best[best["model"].isin(["lr", "rf", "lgbm"])].sort_values("auprc", ascending=False).head(1)
    if len(best):
        b0 = best.iloc[0]
        sa = scores_for(b0["arm"], pw, b0["model"], ps)
        if sa is not None:
            f5_reliability(y[sa.index.to_numpy()], sa.to_numpy(), f"{b0['arm']} ({b0['model']})", out)

    # ------------------------------------------------------------------ T2, class counts, label lock
    external = {}
    if cfg.paths.epel_scores:
        sp = resolve(root, cfg.paths.epel_scores)
        if sp is not None and sp.is_file():
            external["E_epel_full"] = read_epel_scores(sp)
    t2_external(ann, folds_by_scheme, external).to_csv(out / "T2_external.csv", index=False)
    class_counts(ann).to_csv(out / "class_counts.csv", index=False)
    ids_sha = {k: sha256_file(resolve(root, getattr(cfg.paths, f"ids_{k}"))) for k in ("train", "test")}  # type: ignore[arg-type]
    write_label_lock(out / "LABEL_LOCK.md", ann, prep.exclusions, exp.label_source, ids_sha)

    # ------------------------------------------------------------------ export headline models for the demo
    if export:
        mdir = resolve(root, cfg.paths.models_dir) / f"{exp.experiment}_{cfg.profile}"  # type: ignore[operator]
        saved = export_models(ann, prep.windows[pw], exp, mdir,
                              {"run_id": rid, "profile": cfg.profile, "experiment": exp.experiment,
                               "label_source": exp.label_source, "git_commit": commit})
        log(f"exported {len(saved)} {hm} models to {mdir}")
    log(f"VERDICT: {outcome} - {rule}")
    log(f"results in {out} ({time.time() - t0:.0f}s)")
    return out


def _verdict(comps: pd.DataFrame, per_class: pd.DataFrame, ann: pd.DataFrame,
             exp: Experiment) -> tuple[str, str, list[str]]:
    deviations: list[str] = []
    by_id = {r.id: Cmp(r.delta, r.ci_low, r.ci_high) for r in comps.itertuples(index=False)}
    missing = [k for k in VERDICT_PCS if k not in by_id] + [v for v in S2_CONFIRM.values() if v not in by_id]
    ct_rows = per_class[per_class["slice"] == "C>T"].set_index("arm")
    missing += [a for a in ("S_eiip", "S_voss", "S_zcurve") if a not in ct_rows.index]
    if missing:
        return "NOT EVALUABLE", f"missing comparisons: {', '.join(sorted(set(missing)))}", deviations
    ct = (ann["sbs6"] == "C>T").to_numpy()
    y = ann["label"].to_numpy()
    vs_b = {r.a: Cmp(r.delta, r.ci_low, r.ci_high) for r in comps.itertuples(index=False)
            if r.id.startswith("PC5_") and r.split == exp.primary_split}
    ev = Evidence(
        pc={k: by_id[k] for k in VERDICT_PCS},
        pc_s2={k: by_id[v] for k, v in S2_CONFIRM.items()},
        n_ct=int(ct.sum()),
        pi_ct=float(y[ct].mean()) if ct.any() else float("nan"),
        auprc_ct={a: (float(ct_rows.at[a, "auprc"]), float(ct_rows.at[a, "ci_low"]), float(ct_rows.at[a, "ci_high"]))
                  for a in ("S_eiip", "S_voss", "S_zcurve")},
        vs_b=vs_b,
    )
    outcome, rule = decide_verdict(ev)
    return outcome, rule, deviations
