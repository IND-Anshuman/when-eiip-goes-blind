# When EIIP Goes Blind

On the same synonymous somatic SNV train/test labels as EPEL, do FFT period-3 spectral *deltas* under
Voss / Z-curve / EIIP encodings discriminate proxy drivers better than EPEL-style positional EIIP features —
especially for C→T, where EIIP is nearly blind?

## Run

```bash
uv sync
uv run eiipblind synthetic                       # offline fixture pack in data/synthetic
uv run eiipblind run --profile synthetic         # MVP experiment on synthetic data
```

Real data (GRCh37 only):

```bash
uv run eiipblind download --what all             # hg19 + GENCODE v50lift37 into data/raw
uv run eiipblind run --profile epel \
  --set paths.ids_train=<EPEL>/data/id_train_close7.txt \
  --set paths.ids_test=<EPEL>/data/id_test_close7.txt
```

Outputs go to `results/<experiment>/<profile>/`: `VERDICT.md`, `LABEL_LOCK.md`, `T1_ablation.csv`,
`T2_external.csv`, `metrics.csv`, `comparisons.csv`, `per_class_auprc.csv`, `class_counts.csv`,
`leakage_audit.csv` and figures F1–F5. Per-variant predictions stay in the git-ignored `runs/<run_id>/`;
headline LR models (weights only) are saved to `models/<experiment>_<profile>/` for the demo.

## Demo UI

```bash
uv sync --extra demo
uv run eiipblind demo                            # http://localhost:8501
```

Score `chr pos ref alt` lines or a small VCF, inspect ref/alt spectra per encoding with the EIIP-blind
warning, and browse VERDICT, comparisons, figures and tables of every finished experiment.

Useful options: `--models lr` (skip the slower random forest), `--bootstrap 500` (fewer replicates; recorded
as a deviation), `--experiment configs/experiments/full_ablation.yaml`.

## Honest claims and non-claims

- **Novelty is NARROW but SAFE:** this is the first classical DSP spectral-Δ ranking of silent cancer drivers
  under Voss / Z-curve / EIIP encodings, with a per-class analysis of EIIP's C≈T blindness.
- We do NOT claim the first use of EIIP for synonymous drivers (EPEL already used positional EIIP), the first
  spectral SNP analysis, or that spectral Δ is a biological driver mechanism. No diagnostic or clinical claims.
- **Recurrence labels are PROXY labels, not wet-lab truth.** Positives = COSMIC recurrence r ≥ 7; negatives = r = 1.
- **An honest negative (spectral ≈ trivial baseline) is a valid success for the project.**
