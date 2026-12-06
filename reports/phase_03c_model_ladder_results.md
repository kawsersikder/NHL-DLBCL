# Phase 3C: Survival Model Ladder Results (E-009 Repaired & Post-Hoc S8)

**Run date:** 2026-09-01 (initial); **2026-11-29 (zero-trust audit, pipeline fixes, and post-hoc S8)**
**Protocol:** Phase 3B v1.1, signed 2026-09-01 by Kawser Sikder, lock hash `94c9a6ef3a3a75ef2dfde58b7fa8e64ace8d664d5938313921d3a178465c2221` (`protocol_unchanged_since_splits: true` across all runs)
**Cohort:** A (`n = 170`, `58` OS events measured from start of treatment `sRx`, reverse-KM median follow-up `8.8 years`, max `13.9 years`) unless stated
**Status:** Complete; E-009 (Cohorts A, B, C, `S3`–`S7`, `S6` RSF) and Post-Hoc `S8` diagnostics verified end-to-end (`audit_manuscript_numbers.py`: 222/222 values matched). See also `reports/phase_03c_post_audit_erratum_and_amendment.md`.

> **Scope.** These are **internal exploratory** results. They are not external
> validation, not clinical validation, and independent haematopathology assessment
> (`R-003`) remains a pre-publication gate.

---

## 1. Headline

**The image features do not add prognostic value beyond the clinical model.**

> Primary estimand (§3.2): paired difference in observed pooled out-of-fold
> Harrell C between **M5** (clinical + image) and **M1** (clinical alone), Cohort A.
>
> **Observed ΔC = −0.0282 (bootstrap mean −0.0275), 95% CI [−0.0707, +0.0134], p = 0.216. The interval includes zero.**
>
> Paired **ΔIBS = −0.0034, 95% CI [−0.0110, +0.0017]** (also spans zero).

Adding 56 image features to a 5-covariate clinical model degraded discrimination slightly and yielded no real calibration or overall accuracy benefit. At ~46 training events per fold against up to 61 candidate covariates (`EPV ≈ 0.8`), this is consistent with null signal under high dimensionality. This is a pre-registered null result on a single primary test (no multiplicity adjustment required).

---

## 2. The Full Model Ladder (Repaired E-009)

Cohort A (`n = 170`, `58` events), penalised Cox (`CoxnetSurvivalAnalysis`), pooled unstandardised out-of-fold risk scores, 1,000-resample patient-level paired bootstrap.

| Model | Role | k | kept (median) | Harrell C [95% CI] | Uno C | IBS | Raw-LP Slope | Calib. OK |
|---|---|---:|---:|---|---:|---:|---:|:--:|
| **M1** | **Clinical Cox (primary)** | 5 | 5 | **0.700 [0.619, 0.769]** | 0.733 | 0.092 | 1.61 | No |
| **M5** | **Clinical + image** | 61 | 27 | **0.671 [0.587, 0.749]** | 0.690 | **0.089** | 1.10 | Yes |
| M0a | IPI score | 1 | 1 | 0.649 [0.575, 0.718] | 0.708 | 0.095 | 0.93 | Yes |
| M0b | R-IPI group | 1 | 1 | 0.611 [0.544, 0.673] | 0.647 | 0.099 | 0.90 | Yes |
| M4c | Image (primary) | 56 | 22 | 0.593 [0.511, 0.678] | 0.582 | 0.097 | 0.51 | No |
| M4b | Packing only | 16 | 8 | 0.575 [0.489, 0.655] | 0.571 | 0.100 | 0.66 | No |
| M2 | Released geometry | 44 | 17 | 0.512 [0.426, 0.600] | 0.530 | 0.102 | −0.52 | No |
| M4a | Morphology only | 40 | 14 | 0.480 [0.403, 0.560] | 0.508 | 0.102 | −0.46 | No |
| M3 | Global entropy | 5 | 4 | 0.469 [0.387, 0.553] | 0.452 | 0.106 | −0.17 | No |

All three clinical models (`M1`, `M0a`, `M0b`) rank above every image-only model (`0.611–0.700` vs `0.469–0.593`). Notice also `M3` (`4` zero-coef folds), `M4b` (`3` zero-coef folds), `M4a` (`2` zero-coef folds), and `M2` (`1` zero-coef fold) suffered inner-CV alpha collapse to all-zero coefficients in some outer folds.

### Paired differences vs M1 (Exact Holm–Bonferroni family, §8)

| Comparison | Family | Obs ΔC | 95% CI | `p_raw` | `p_holm` | ΔIBS [95% CI] |
|---|---|---:|---|---:|---:|---|
| **M5 − M1** | Primary | **−0.028** | [−0.071, +0.013] | 0.216 | N/A | −0.0034 [−0.0110, +0.0017] |
| M0a − M1 | Secondary | −0.051 | [−0.114, +0.004] | 0.078 | 0.152 | +0.0024 [−0.0016, +0.0069] |
| M0b − M1 | Secondary | −0.089 | [−0.155, −0.030] | 0.006 | **0.030** | +0.0066 [+0.0027, +0.0109] |
| M4c − M1 | Secondary | −0.107 | [−0.220, +0.010] | 0.076 | 0.152 | +0.0045 [−0.0091, +0.0168] |
| M4b − M1 | Secondary | −0.125 | [−0.235, −0.009] | 0.036 | 0.108 | +0.0074 [−0.0016, +0.0161] |
| M2 − M1 | Secondary | −0.187 | [−0.305, −0.061] | 0.008 | **0.032** | +0.0094 [+0.0032, +0.0161] |
| M4a − M1 | Secondary | −0.220 | [−0.314, −0.124] | 0.002 | **0.014** | +0.0098 [+0.0040, +0.0163] |
| M3 − M1 | Secondary | −0.231 | [−0.344, −0.119] | 0.002 | **0.014** | +0.0138 [+0.0061, +0.0236] |

Under exact Holm–Bonferroni adjustment across the 7 secondary comparisons vs `M1`, `M0b`, `M2`, `M4a`, and `M3` remain significantly inferior to `M1` (`p_holm ≤ 0.032`), whereas `M0a` (`p_holm = 0.152`), `M4c` (`p_holm = 0.152`), and `M4b` (`p_holm = 0.108`) do not cross `0.05` after multiplicity correction (though all image-only models fail calibration).

### Time-dependent cumulative/dynamic AUC

| Model | 1y* | 2y | 3y | 5y |
|---|---:|---:|---:|---:|
| M1 | 0.825 | 0.687 | 0.770 | 0.755 |
| M5 | 0.832 | 0.655 | 0.746 | 0.703 |
| M4c | 0.646 | 0.590 | 0.611 | 0.585 |
| M3 | 0.539 | 0.440 | 0.470 | 0.446 |

\*1-year AUC was pre-specified as exploratory due to sparse early events and is not interpreted.

---

## 3. Calibration & Post-Hoc Deviance Diagnostics (S8)

Evaluated on unstandardised raw Cox linear predictors (`target = 1.0`), `M5` (`1.10`), `M0a` (`0.93`), and `M0b` (`0.90`) fell inside `[0.7, 1.3]`. Every image-only model failed calibration (`slope = -0.52` to `0.66`).

Harrell-C-tuned `Coxnet` `M1` had raw-LP slope `1.61` (FAIL) because inner-CV C-index is scale-invariant and over-shrunk the 5 clinical coefficients. Notice `M5`'s slightly lower point IBS (`0.089` vs `0.092`) is **not** statistically real (`ΔIBS = −0.0034 [−0.0110, +0.0017]`, spans zero).

### Post-Hoc Diagnostic Amendment `S8` (Not Pre-Specified in Protocol v1.1)

To confirm that `M1`'s Harrell-C over-shrinkage or shared penalisation across clinical and image features did not artificially induce a null, `src/analysis/run_s8_posthoc_diagnostics.py` fitted Verweij–van Houwelingen CV partial-likelihood deviance-tuned and clinical-unpenalised Cox formulations on Cohort A (`262.4 s`):

| Model | Harrell C [95% CI] | Uno C | IBS | Raw-LP Slope | Calib. OK |
|---|---|---:|---:|---:|:--:|
| `S8_M1_unpen` (unpenalised clinical Cox) | `0.690 [0.612, 0.760]` | 0.715 | 0.0889 | 0.82 | Yes |
| `S8_M1_dev` (deviance-tuned M1) | `0.693 [0.612, 0.765]` | 0.721 | 0.0897 | 1.06 | Yes |
| `S8_M4c_dev` (deviance-tuned M4c; 17/50 zero folds) | `0.515 [0.423, 0.604]` | 0.505 | 0.1022 | 0.47 | No |
| `S8_M5_dev` (deviance-tuned M5, shared penalty) | `0.689 [0.608, 0.759]` | 0.718 | 0.0862 | 1.07 | Yes |
| `S8_M5_pf0_dev` (deviance M5, clinical `penalty_factor=0`) | `0.688 [0.606, 0.755]` | 0.714 | 0.0865 | 0.80 | Yes |
| `S8_M5_late_fusion` (fold-internal clinical + dev M4c stack) | `0.685 [0.606, 0.756]` | 0.708 | 0.0901 | 1.08 | Yes |

Paired `S8` contrasts confirm zero signal on BOTH C-index and IBS:
- `S8_M5_dev − S8_M1_dev`: ΔC = **`−0.0035`** `[−0.0327, +0.0268]`, `p = 0.797`; ΔIBS = `−0.0035 [−0.0098, +0.0009]`
- `S8_M5_pf0_dev − S8_M1_unpen`: ΔC = **`−0.0022`** `[−0.0204, +0.0149]`, `p = 0.849`; ΔIBS = `−0.0024 [−0.0064, +0.0002]`
- `S8_M5_pf0_dev − S8_M1_dev`: ΔC = **`−0.0045`** `[−0.0258, +0.0157]`, `p = 0.713`; ΔIBS = `−0.0032 [−0.0078, +0.0005]`
- `S8_M5_late_fusion − S8_M1_unpen`: ΔC = **`−0.0059`** `[−0.0188, +0.0062]`, `p = 0.396`; ΔIBS = `+0.0012 [−0.0019, +0.0045]`

### Figures & Kaplan–Meier Stratification

- Calibration plot (`reports/phase_03c_figures/calibration_cohortA.png`): Uniform `[0.3, 1.0]` axes across all quintile means at 2, 3, and 5 years (`M1` shows steeper-than-diagonal over-shrinkage at 5 years; `M5` tracks diagonal; `M4c` is flat/poorly separated).
- Kaplan–Meier tertiles (`reports/phase_03c_figures/kaplan_meier_tertiles_cohortA.png`): Cut-points derived inside training folds only (modal assignment across 10 repeats). Descriptive log-rank `p`: `M1` = `1.275 × 10⁻⁷` (high-risk tertile clearly separated at `~0.585` at 5 years; low and intermediate overlap through year 3); `M5` = `4.72 × 10⁻⁵`; `M4c` = `0.0855` (does not separate).

---

## 4. Pre-Specified Sensitivity Analyses (§9)

### S1 / S2: QC-outlier cohorts

| Cohort | n (events) | Obs ΔC (M5 − M1) | 95% CI | `p_raw` | M3 Harrell C |
|---|---:|---:|---|---:|---:|
| A (primary) | 170 (58) | **−0.0282** | [−0.0707, +0.0134] | 0.216 | 0.469 |
| B (drops 26807) | 169 (58) | **−0.0130** | [−0.0638, +0.0403] | 0.609 | 0.508 |
| C (drops 26807, 13957) | 168 (57) | **−0.0102** | [−0.0384, +0.0223] | 0.541 | 0.499 |

Removing the QC outliers moves `ΔC` toward zero and moves `M3` (global grayscale entropy) from `0.469` in A to `0.508` in B and `0.499` in C. Global entropy carries no prognostic signal in this cohort. `M4c − M1` spans zero in all three cohorts (`A: −0.107 [−0.220, +0.010]`, `B: −0.100 [−0.209, +0.013]`, `C: −0.100 [−0.202, +0.017]`).

### S3–S7: Model variants (Cohort A)

| ID | Variant | Harrell C [95% CI] | Reference | Reading |
|---|---|---|---|---|
| S3 | M5 + F0 exposure covariates | `0.675 [0.597, 0.748]` | M5 0.671 | Sampling exposure explains nothing; F0 exclusion was sound |
| S4 | M4c without stain (F1b) | `0.562 [0.487, 0.642]` | M4c 0.593 | Stain carried part of M4c's weak variance |
| S5 | M2 without positional columns | `0.523 [0.435, 0.610]` | M2 0.512 | Positional descriptors were not driving M2's collapse |
| S7 (central) | Central tendency only | `0.527 [0.444, 0.606]` | - | Medians alone are uninformative |
| S7 (spread) | Spread / heterogeneity only | `0.555 [0.471, 0.643]` | - | Spread > central directionally, but CI includes 0.5 (noise) |

### S6: Nonlinear learner (Random Survival Forest, 500 trees)

| Model | Harrell C [95% CI] | Uno C | IBS | Cox LP Slope | ΔC vs Coxnet-M1 [95% CI] | `p_raw` |
|---|---|---:|---:|:--:|---|---:|
| `S6_M1_rsf` | `0.670 [0.588, 0.739]` | 0.727 | 0.091 | N/A | −0.030 [−0.067, +0.003] | 0.074 |
| `S6_M4c_rsf` | `0.548 [0.464, 0.630]` | 0.536 | 0.101 | N/A | −0.152 [−0.252, −0.042] | 0.012 |
| `S6_M5_rsf` | `0.641 [0.554, 0.723]` | 0.657 | 0.095 | N/A | −0.058 [−0.135, +0.013] | 0.134 |

- **Within-RSF incremental contrast (`S6_M5_rsf − S6_M1_rsf`):** obs ΔC = **`−0.0285`** `[−0.0988, +0.0369]`, `p = 0.410`; ΔIBS = `+0.0035` `[−0.0015, +0.0087]`.
- Cox linear-predictor calibration slope is not mathematically defined for summed cumulative-hazard RSF outputs. Nonlinearity does not alter the null conclusion.

---

## 5. Reproducibility Findings & Audit Corrections

1. **Geometric baseline (`M2`) does not survive fold-safe refitting:** Reproducing the published in-sample pipeline gave `0.6358` (geometric) and `0.6738` (clinical) on the identical 170-patient set (`E-002`). Under nested CV without dataset-wide `QuantileTransformer` leakage and with fold-internal redundancy pruning + penalised Cox, `M2` fell to **`C = 0.512 [0.426, 0.600]`** (`S5` excludes positional columns as the cause).
2. **Retraction of prior HoLy-Net (`models/he.tar`) failure claim:** The earlier `0.2819` claim tested `n = 1` corrupted LyNSeC tile (`0_l2.npy`). Independent zero-trust audit verified `models/he.tar` achieves `mean Dice = 0.8987` on valid LyNSeC 2 tiles (`100_l2`–`103_l2`). See `reports/phase_03c_post_audit_erratum_and_amendment.md`.
3. **Time-origin verification (`sRx` vs `eRx`):** `clinical_data.xlsx` confirms `OS == (Follow-up Date or DOD - sRx) / 365` for 209/209 patients (`max diff = 0.0049 yr`); upstream `column_description.csv` erroneously stated end of treatment. Accrual (`sRx`) spanned July 2000–June 2011 with follow-up through August 2015.

---

## 6. Verification & Environment

- **Verified environment:** Windows 10, Python 3.13.9, `numpy 2.3.5`, `pandas 2.3.3`, `scikit-learn 1.9.0`, `scikit-survival 0.28.0`. Seed `20260830`. Protocol lock hash verified `94c9a6ef3a3a75ef2dfde58b7fa8e64ace8d664d5938313921d3a178465c2221`.
- **Automated checks:** `python -m unittest discover -s tests -v` (unit tests covering raw-LP calibration, discrete tie preservation, exact Holm adjustment, partial-NaN tuning, categorical mode imputation, exact KM/O-E), `python src/analysis/audit_manuscript_numbers.py` (222/222 values matched).
