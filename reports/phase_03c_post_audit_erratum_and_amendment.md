# Phase 3C Post-Audit Erratum & Methodological Amendment (Study 1)

**Audit & erratum date:** 2026-11-29  
**Audited scope:** All Study 1 raw files, preprocessing pipelines, segmentation checkpoints, survival scripts, result CSVs, figures, tables, and preprint draft (`reports/preprint/main.tex`).  
**Chain of custody:** Signed Phase 3B Protocol v1.1 (`reports/phase_03b_statistical_analysis_protocol.md` and `configs/phase_03b_analysis_protocol.yaml`) and frozen patient-level splits (`data/manifests/split_ids.csv`, SHA-256 `ff22e982...`) remain **unmodified**. All E-009 runs continue to record `protocol_unchanged_since_splits: true` under lock hash `94c9a6ef3a3a75ef2dfde58b7fa8e64ace8d664d5938313921d3a178465c2221`.

This document records **zero-trust ground-truth corrections** established directly against raw source files and live recomputation, plus **Post-Hoc Diagnostic Sensitivity `S8`**.

---

## 1. Critical Retraction: "Reproducibility Finding 1" (HoLy-Net `he.tar` Checkpoint)

**What was previously claimed:** `main.tex` (Title, Abstract, Contributions, §3.7, Conclusion), `PROJECT_STATUS.md` (E-003 / R-006), `reports/phase_02_recovery_plan.md`, and `reports/phase_02_segmentation_qc.md` stated that the released HoLy-Net H&E weights (`models/he.tar`, Zenodo `10.5281/zenodo.8065174`, MD5 `ab487b656117e7eb23f005691ace5276`) loaded with 798/798 tensors yet failed functionally on their source dataset (`Dice = 0.282`).

**Audit finding (retracted: false negative from `n = 1` corrupted source tile):**
- Live inspection of `models/he.tar` in the identical TIAToolbox `HoVerNet(num_types=3, mode="fast")` architecture (`input / 255.0`, `164×164` central valid output from `256×256` input) shows normal BatchNorm feature statistics throughout encoder and decoder (`conv0` RGB `[0,1]` mean correlation `+0.9713`, variance ratio `0.9937`; decoder up to `r = +0.9996`).
- On valid LyNSeC 2 source tiles (`100_l2`–`103_l2`), `models/he.tar` achieves **mean Dice = `0.8987`** (`0.9193`, `0.9049`, `0.8729`, `0.8976`), matching or outperforming our own E-001 `SmallUNet` (`0.9199`, `0.9039`, `0.9017`, `0.8730`). On LyNSeC 3 (`11_l3`, `13_l3`) and 10 DLBCL-Morph patches, `he.tar` agrees strongly with E-001 `SmallUNet` (Dice `0.9669` / `0.9646` on LyNSeC 3; mean Dice `0.7691`, up to `0.8754` on DLBCL-Morph).
- Root cause of `0.2819`: `phase_02_holynet_qc_probe.py` ran in `SMOKE_TEST = True` (`n = 1` tile) on alphabetically first `0_l2.npy`, whose upstream LyNSeC ground-truth mask is corrupted/unrelated (`0_l2` GT gives Dice `0.2770` for HoLy-Net **and Dice `0.2736` for our own E-001 U-Net**, whereas HoLy-Net and E-001 U-Net agree with each other at **Dice `0.9119`**). Moreover, `phase_02_holynet_qc_probe.py` never implemented the threshold-sweep or BGR checks described in prose and left no saved JSON output in the repo.
- **Resolution:** "Reproducibility Finding 1" is **completely retracted** from the title, abstract, contributions, §3.7, and conclusion. E-001 U-Net + watershed (`output_e007_full_extraction/`) remains accurately described as an engineering segmentation branch chosen after that earlier probe.

---

## 2. Clinical Source-Data Corrections (`clinical_data.xlsx` vs `column_description.csv`)

1. **`OS` time origin is START of treatment (`sRx`), NOT end of treatment (`eRx`).**
   - Upstream TCIA `data/raw/dlbcl_morph/column_description.csv` line 20 erroneously defines `OS` as years *"from the end of treatment"*.
   - Direct arithmetic reconciliation against `data/raw/dlbcl_morph/clinical_data.xlsx` proves `OS == (Follow-up Date or DOD - sRx) / 365.0` for **209 / 209 (100.0%)** patients (`max diff = 0.00493 yr` due to 2-decimal CSV rounding), whereas time from `eRx` differs by median `0.29 yr` (max `3.29 yr`).
2. **Accrual and follow-up window ARE recorded in `clinical_data.xlsx`.**
   - Earlier documents claimed no accrual period or end-of-follow-up date existed in the release. In `clinical_data.xlsx` (cohort-level bounds only; no individual calendar dates redistributed): `sRx` (treatment start) spans **July 2000 – June 2011**, `eRx` (treatment end) **November 2000 – October 2011**, and `Follow-up Date or DOD` **February 2002 – August 2015** (observed OS up to `13.88 yr`).
3. **Upstream `IPI Score` / `RIPI Risk Group` anomalies in `clinical_data_cleaned.csv`.**
   - Patient `26851` (in Cohort A) has `Age=29, ECOG=0, Stage=2, EN=1, LDH=missing, IPI Score=1` (`IPI Risk Group = missing`), yet upstream `RIPI Risk Group = 2` (Poor), giving 208/209 concordance between `IPI Score` and `RIPI Risk Group`.
   - Among 203 complete-component patients, 11 show upstream `IPI Score` differing from canonical `(Age>60)+(ECOG>=2)+(LDH==1)+(EN>=2)+(Stage>=3)` (including 5 patients with `Age == 60` scored `+1` and 6 other patients). Released clinical columns are kept verbatim without post-hoc re-coding so comparisons stay strictly reproducible against TCIA files.

---

## 3. E-009 Survival Pipeline Implementation Fixes (Preserving Signed Protocol v1.1)

The following code defects in `src/analysis/run_e009_ladder.py` were corrected while keeping the Protocol v1.1 ladder, frozen splits, and inner-CV criterion (`mean Harrell C` for E-009; see §4 for deviance tuning) intact:

1. **Raw-LP calibration slope (Bug 1):** `fit_fold()` previously z-scored test LPs per fold, causing `evaluate()` to measure prognostic separation per SD ($\sigma_{\eta} \cdot \gamma$) rather than calibration ($\gamma$, target `1.0`). Pooling **unstandardised raw Cox LPs** reverses 3 of 9 calibration verdicts on Cohort A: `M0a` (`0.46 -> 0.93`, PASS) and `M0b` (`0.41 -> 0.90`, PASS) are actually well-calibrated, while Harrell-C-tuned `Coxnet` `M1` is severely over-shrunk (`0.82 -> 1.61`, FAIL). For `RSF` (`S6`), Cox LP slope is not mathematically applicable (`None` / `N/A`), because RSF predicts summed cumulative hazard rather than a Cox log-hazard LP.
2. **Discrete clinical index tie preservation (Bug 3):** Per-fold Cox slope jitter degraded discrete `M0b` (R-IPI `0.6108 -> 0.5725`) and `M0a` (`0.6486 -> 0.6366`). `M0a` and `M0b` now retain raw clinical score ordering for pooled discrimination while fold-internal Cox fits continue to supply survival curves and raw-LP calibration slopes.
3. **Exact Holm-Bonferroni multiplicity adjustment (Bug 4):** Implemented continuity-corrected two-sided paired bootstrap $p_{\mathrm{raw}}$ and exact Holm step-down $p_{\mathrm{holm}}$ across the 7-comparison secondary family vs `M1`. Under exact Holm adjustment on repaired Cohort A, `M0a - M1` (`p_holm = 0.152`), `M4c - M1` (`p_holm = 0.152`), and `M4b - M1` (`p_holm = 0.108`) are **not** statistically different from `M1`.
4. **Partial-NaN inner-CV collapse bias (`tune_coxnet`, Bug B1):** Constant all-zero shrunk predictions now score `C = 0.50` rather than `NaN`, and complete inner-fold sets are required before averaging. `zero_coef_folds` and `successful_folds` are persisted to CSV; collapsed null folds yield `NaN` tertiles rather than dumping all patients into tertile 2.
5. **Additional fixes:** Categorical mode vs continuous median imputation (Protocol §6.1); observed `delta_c_observed` reported alongside bootstrap means and 95% CIs; exact right-continuous KM step evaluation and event-incidence O/E `(1 - S_KM)/(1 - S_pred)` at exact integer `[1, 2, 3, 5]` year horizons; `S3_M5_plus_F0` pruning order changed so clinical+M4c precede F0 adjustment covariates; paired ΔIBS bootstrap CI; 50-point `[0.25, 5.0]` year IBS grid boundary fix (`ibs_grid_mask` retaining `t = 5.0`); within-RSF contrast `S6_M5_rsf - S6_M1_rsf`; abort on protocol lock-hash mismatch; fixed `make_phase3c_figures.py` uniform calibration axes and KM 0–10 yr x-axis with `"descriptive log-rank"`; full `S8` OOF, survival, and hyperparameter artifact persistence.

---

## 4. Repaired E-009 & Post-Hoc Diagnostic `S8` Summary (Cohort A, `n = 170`, `58` events)

### E-009 Primary & Cohort Sensitivity Estimands (Observed ΔC [95% CI])
- **Cohort A (`n = 170`, `58` events):** `M5 - M1` obs ΔC = **`−0.0282`** (boot mean `−0.0275`), 95% CI **[−0.0707, +0.0134]**, $p = 0.216$; ΔIBS = `−0.0034` **[−0.0110, +0.0017]** (spans zero; no IBS benefit).
- **Cohort B (`n = 169`, `58` events):** `M5 - M1` obs ΔC = **`−0.0130`**, 95% CI **[−0.0638, +0.0403]**, $p = 0.609$.
- **Cohort C (`n = 168`, `57` events):** `M5 - M1` obs ΔC = **`−0.0102`**, 95% CI **[−0.0384, +0.0223]**, $p = 0.541$.

### Post-Hoc Diagnostic Amendment `S8` (`src/analysis/run_s8_posthoc_diagnostics.py`)
E-009 used Harrell-C inner-CV tuning, which over-shrunk `M1` to calibration slope `1.61`. Cohort A was also evaluated post-hoc using Verweij-van Houwelingen CV partial-likelihood deviance tuning and clinical-unpenalised formulations:

| Model | Harrell C [95% CI] | Uno C | IBS | Raw-LP Slope | Calib. OK |
|---|---|---:|---:|---:|:--:|
| `S8_M1_unpen` (unpenalised clinical Cox) | `0.690 [0.612, 0.760]` | `0.715` | `0.0889` | `0.82` | PASS |
| `S8_M1_dev` (deviance-tuned M1) | `0.693 [0.612, 0.765]` | `0.721` | `0.0897` | `1.06` | PASS |
| `S8_M4c_dev` (deviance-tuned M4c; 17/50 zero folds) | `0.515 [0.423, 0.604]` | `0.505` | `0.1022` | `0.47` | FAIL |
| `S8_M5_dev` (deviance-tuned M5, shared penalty) | `0.689 [0.608, 0.759]` | `0.718` | `0.0862` | `1.07` | PASS |
| `S8_M5_pf0_dev` (deviance M5, clinical `penalty_factor=0`) | `0.688 [0.606, 0.755]` | `0.714` | `0.0865` | `0.80` | PASS |
| `S8_M5_late_fusion` (fold-internal clinical + M4c stack) | `0.685 [0.606, 0.756]` | `0.708` | `0.0901` | `1.08` | PASS |

Paired `S8` contrasts confirm zero signal in both C-index and IBS:
- `S8_M5_dev - S8_M1_dev`: ΔC = `−0.0035` `[−0.0327, +0.0268]`, $p = 0.797$; ΔIBS = `−0.0035` `[−0.0098, +0.0009]`
- `S8_M5_pf0_dev - S8_M1_unpen`: ΔC = `−0.0022` `[−0.0204, +0.0149]`, $p = 0.849$; ΔIBS = `−0.0024` `[−0.0064, +0.0002]`
- `S8_M5_late_fusion - S8_M1_unpen`: ΔC = `−0.0059` `[−0.0188, +0.0062]`, $p = 0.396$; ΔIBS = `+0.0012` `[−0.0019, +0.0045]`

---

## 5. Additional Segmentation & Pipeline Caveats Recorded

- **Recorded Phase 2 PQ metric:** `output_final/run_summary.json` records `PQ = 0.7183`, `DQ = 0.8590`, `SQ = 0.8357` across the 50 LyNSeC validation tiles (`Dice = 0.8879`, `F1 = 0.8923`, median abs count error `9.69%`).
- **LyNSeC validation split caveat:** `train_unet.py` pooled `lynsec2_he` (`280` tiles) and `lynsec3_he_expert` (`40` expert-refined tiles derived from overlapping images) into a random tile-level split with no patient IDs (`seed = 20260821`).
- **E-004 vs E-007 watershed discrepancy:** `phase_02_unet_recovery_qc.py` used `peak_local_max(..., threshold_abs=1.0)`, whereas `phase_03a_e007_full_extraction.py` omitted `threshold_abs` (`+0.08%` object count shift across 20 sampled DLBCL-Morph patches). Furthermore, post-watershed area filtering was not re-applied after watershed, leaving `12,268 / 1,959,950` (`0.626%`) fragments `< 20 px` and discrete Crofton `circularity > 1.0` on `12.3%` of small nuclei.
- **E-009 `S3`–`S7` Pre-Specified Model Variants (`model_ladder_cohortA_sens.csv`):**
  - `S3_M5_plus_F0`: Harrell C = `0.675 [0.597, 0.748]`, Uno C = `0.698`, IBS = `0.087`, raw-LP slope = `1.01` (PASS), `k_kept = 33.0` (`ΔC vs M1 = −0.0245 [−0.0650, +0.0181]`, `p = 0.314`)
  - `S4_M4c_no_stain`: Harrell C = `0.562 [0.487, 0.642]`, Uno C = `0.545`, IBS = `0.101`, raw-LP slope = `0.45` (FAIL)
  - `S5_M2_no_position`: Harrell C = `0.523 [0.435, 0.610]`, Uno C = `0.547`, IBS = `0.101`, raw-LP slope = `−0.48` (FAIL)
  - `S7_central`: Harrell C = `0.527 [0.444, 0.606]`, Uno C = `0.542`, IBS = `0.103`, raw-LP slope = `−0.17` (FAIL)
  - `S7_spread`: Harrell C = `0.555 [0.471, 0.643]`, Uno C = `0.546`, IBS = `0.100`, raw-LP slope = `0.49` (FAIL)
- **E-009 `S6` Nonlinear Learner: Random Survival Forest (`model_ladder_cohortA_rsf.csv`, `paired_differences_cohortA_rsf.csv`):**
  - `S6_M1_rsf`: Harrell C = `0.670 [0.588, 0.739]`, Uno C = `0.727`, IBS = `0.091` (`ΔC vs M1 = −0.030 [−0.067, +0.003]`, `p = 0.074`)
  - `S6_M4c_rsf`: Harrell C = `0.548 [0.464, 0.630]`, Uno C = `0.536`, IBS = `0.101` (`ΔC vs M1 = −0.152 [−0.252, −0.042]`, `p = 0.012`)
  - `S6_M5_rsf`: Harrell C = `0.641 [0.554, 0.723]`, Uno C = `0.657`, IBS = `0.095` (`ΔC vs M1 = −0.058 [−0.135, +0.013]`, `p = 0.134`)
  - **Within-RSF incremental contrast (`S6_M5_rsf - S6_M1_rsf`):** obs ΔC = **`−0.0285`** `[−0.0988, +0.0369]`, $p = 0.410$; ΔIBS = `+0.0035` `[−0.0015, +0.0087]`. Cox linear-predictor calibration slope is **N/A (`None` / `NaN`)** because RSF predicts summed cumulative hazard rather than a Cox log-hazard linear predictor.
