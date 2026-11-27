# VERDICT — When EIIP Goes Blind

- Date (IST): 2026-11-20T03:16:04+05:30
- Git commit: uncommitted
- Run ID: 7ed47d783e53
- Profile: synthetic
- Label source: epel_A
- Experiment: mvp
- n / n+ / π: 1800 / 900 / 0.5000
- Primary: split S3, model lr, W = 101, bootstrap B = 100

## Outcome

**SUCCESS** — SUCCESS-1 (PC1 significant, not worse than A_site; S2 agrees)

## Pre-registered rules

### SUCCESS (claim spectral encodings help)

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

## Evidence table

| ID | A | B | slice | split | ΔAUPRC | 95% CI | B | redraws | n | π | significant | pre-registered |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PC1 | SB_voss | B_voss | overall | S3 | +0.1547 | [+0.1312, +0.1807] | 100 | 0 | 1800 | 0.500 | yes | yes |
| PC1A | SB_voss | A_site | overall | S3 | +0.2379 | [+0.2027, +0.2700] | 100 | 0 | 1800 | 0.500 | yes | yes |
| PC2 | S_voss | S_eiip | C>T | S3 | +0.2252 | [+0.1675, +0.2919] | 100 | 0 | 541 | 0.355 | yes | yes |
| PC3 | S_zcurve | S_eiip | C>T | S3 | +0.2240 | [+0.1598, +0.2723] | 100 | 0 | 541 | 0.355 | yes | yes |
| PC4V | S_voss | A_site | C>T | S3 | +0.3640 | [+0.2942, +0.4162] | 100 | 0 | 541 | 0.355 | yes | yes |
| PC4Z | S_zcurve | A_site | C>T | S3 | +0.3629 | [+0.3018, +0.4284] | 100 | 0 | 541 | 0.355 | yes | yes |
| PC7 | S_voss | S_eiip | eiip_blind | S3 | +0.4104 | [+0.3232, +0.4743] | 100 | 0 | 325 | 0.440 | yes | yes |
| PC5_S_eiip | S_eiip | B_eiip | overall | S3 | +0.0894 | [+0.0683, +0.1094] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC5_SB_eiip | SB_eiip | B_eiip | overall | S3 | +0.0909 | [+0.0642, +0.1169] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC5_S_voss | S_voss | B_voss | overall | S3 | +0.1568 | [+0.1309, +0.1837] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC5_SB_voss | SB_voss | B_voss | overall | S3 | +0.1547 | [+0.1317, +0.1752] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC5_S_zcurve | S_zcurve | B_zcurve | overall | S3 | +0.1637 | [+0.1342, +0.1916] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC5_SB_zcurve | SB_zcurve | B_zcurve | overall | S3 | +0.1621 | [+0.1299, +0.1942] | 100 | 0 | 1800 | 0.500 | yes | no |
| PC8_1 | SB_voss | B_voss | overall | S2 | +0.1143 | [+0.0690, +0.1641] | 100 | 0 | 270 | 0.548 | yes | yes |
| PC8_2 | S_voss | S_eiip | C>T | S2 | +0.2153 | [+0.0496, +0.3504] | 100 | 0 | 78 | 0.372 | yes | yes |
| PC8_3 | S_zcurve | S_eiip | C>T | S2 | +0.2194 | [+0.0687, +0.3473] | 100 | 0 | 78 | 0.372 | yes | yes |

**Per-class AUPRC (F2 arms; primary split, headline model, primary window)**

| arm | slice | AUPRC | 95% CI | n_c | π_c |
|---|---|---|---|---|---|
| B_voss | overall | 0.6979 | [0.6640, 0.7304] | 1800 | 0.5000 |
| B_voss | C>T | 0.4543 | [0.3829, 0.5081] | 541 | 0.3549 |
| B_voss | C>A | 0.4761 | [0.3781, 0.6057] | 308 | 0.3149 |
| B_voss | C>G | 0.6243 | [0.5563, 0.7013] | 326 | 0.5828 |
| B_voss | T>A | 0.6134 | [0.5236, 0.7250] | 196 | 0.4847 |
| B_voss | T>C | 0.7714 | [0.7060, 0.8482] | 208 | 0.7933 |
| B_voss | T>G | 0.7604 | [0.6973, 0.8396] | 221 | 0.7285 |
| S_eiip | overall | 0.7077 | [0.6796, 0.7359] | 1800 | 0.5000 |
| S_eiip | C>T | 0.4699 | [0.4143, 0.5301] | 541 | 0.3549 |
| S_eiip | C>A | 0.4790 | [0.4067, 0.5657] | 308 | 0.3149 |
| S_eiip | C>G | 0.8328 | [0.7822, 0.8856] | 326 | 0.5828 |
| S_eiip | T>A | 0.5796 | [0.4958, 0.6820] | 196 | 0.4847 |
| S_eiip | T>C | 0.8843 | [0.8409, 0.9303] | 208 | 0.7933 |
| S_eiip | T>G | 0.8104 | [0.7585, 0.8586] | 221 | 0.7285 |
| S_voss | overall | 0.8547 | [0.8307, 0.8736] | 1800 | 0.5000 |
| S_voss | C>T | 0.6951 | [0.6399, 0.7563] | 541 | 0.3549 |
| S_voss | C>A | 0.6954 | [0.5853, 0.7902] | 308 | 0.3149 |
| S_voss | C>G | 0.8850 | [0.8364, 0.9256] | 326 | 0.5828 |
| S_voss | T>A | 0.8037 | [0.7107, 0.8797] | 196 | 0.4847 |
| S_voss | T>C | 0.9412 | [0.9072, 0.9691] | 208 | 0.7933 |
| S_voss | T>G | 0.9304 | [0.8922, 0.9537] | 221 | 0.7285 |
| S_zcurve | overall | 0.8527 | [0.8297, 0.8729] | 1800 | 0.5000 |
| S_zcurve | C>T | 0.6940 | [0.6353, 0.7533] | 541 | 0.3549 |
| S_zcurve | C>A | 0.6801 | [0.5881, 0.7706] | 308 | 0.3149 |
| S_zcurve | C>G | 0.8837 | [0.8523, 0.9167] | 326 | 0.5828 |
| S_zcurve | T>A | 0.8059 | [0.7339, 0.8738] | 196 | 0.4847 |
| S_zcurve | T>C | 0.9387 | [0.9043, 0.9624] | 208 | 0.7933 |
| S_zcurve | T>G | 0.9296 | [0.8998, 0.9494] | 221 | 0.7285 |
| D_onehot | overall | 0.6337 | [0.5928, 0.6664] | 1800 | 0.5000 |
| D_onehot | C>T | 0.4366 | [0.3844, 0.5090] | 541 | 0.3549 |
| D_onehot | C>A | 0.3597 | [0.3008, 0.4578] | 308 | 0.3149 |
| D_onehot | C>G | 0.6083 | [0.5459, 0.6949] | 326 | 0.5828 |
| D_onehot | T>A | 0.5628 | [0.4601, 0.6875] | 196 | 0.4847 |
| D_onehot | T>C | 0.7438 | [0.6723, 0.8342] | 208 | 0.7933 |
| D_onehot | T>G | 0.7484 | [0.6854, 0.8073] | 221 | 0.7285 |

## Deviations

- S3 greedy fold assignment: each gene goes to the fold with the smallest *increase* in that fold's deviation, and the pi and C>T proportion terms are weighted by the squared fold fill (n_fold / (N/K))^2. The literal locked cost scores a fold's absolute deviation, which overfills early folds and leaves others empty, so no assignment passes. Weights 1/2/1, gene ordering, tie-break seeds and the ±20% acceptance check are unchanged.
- bootstrap B = 100 instead of the pre-registered 2000
- synthetic profile: planted-signal fixture data, not real variants; verdict is a pipeline check only

## Honest claims

- **Novelty is NARROW but SAFE:** this is the first classical DSP spectral-Δ ranking of silent cancer drivers under Voss / Z-curve / EIIP encodings, with a per-class analysis of EIIP's C≈T blindness.
- **Recurrence labels are PROXY labels, not wet-lab truth.** Positives = COSMIC recurrence r ≥ 7; negatives = r = 1.
- **An honest negative (spectral ≈ trivial baseline) is a valid success for the project.** It falsifies a common DSP-for-SNV intuition and is reported with the same care as a positive result.

## Non-claims

- We do NOT claim the first use of EIIP for synonymous drivers (EPEL already used positional EIIP).
- We do NOT claim the first spectral SNP analysis (Bergach 2026 uses spectral residuals to *detect* SNPs).
- We do NOT claim that spectral Δ is a biological driver mechanism.
- No diagnostic or clinical claims.

## Interpretation

A pre-registered success rule fired under gene-grouped evaluation, and the confirmatory S2 split agrees in sign. The gain is measured against proxy recurrence labels, so it shows that spectral deltas rank recurrent synonymous variants better than the stated baselines, not that they reflect a driver mechanism.
