# NHL-DLBCL: Leakage-Safe Prognostic Modelling in Diffuse Large B-Cell Lymphoma

[![DOI](https://zenodo.org/badge/github/1396430909.svg)](https://doi.org/10.5281/zenodo.24997662)

Code, protocols and results for two studies on evaluation rigour in diffuse large B-cell lymphoma (DLBCL) research.

- **Study 1** asks whether nuclear morphology from H&E slides adds prognostic value beyond clinical factors.
- **Study 2** audits hidden sample overlap between public DLBCL gene-expression cohorts and measures how often the literature treats overlapping cohorts as independent.

**Status:** Study 1 manuscript and analyses are complete (sole-author preprint prepared; `452/452` manuscript checks verified). Study 2 is in progress.

## Key findings

### Study 1: H&E morphology and overall survival

| Branch / Model | Cohort A (`n=170`, 58 events) | Paired ΔC vs matched clinical baseline [95% CI] |
|---|---|---|
| **Primary Clinical (`M1`)** | C = `0.700` [0.619, 0.769], slope `1.61` | Reference |
| **Primary Clinical + Image (`M5`)** | C = `0.671` [0.587, 0.749], slope `1.10` | `−0.0282` [−0.0707, +0.0134], `p = 0.216` |
| **Handcrafted Image-Only (`M4c`, `M4b`, `M4a`, `M2`, `M3`)** | C = `0.469`–`0.593` (all fail calibration) | `−0.107` to `−0.231` vs `M1` |
| **Post-hoc Deviance `S8` (`S8_M5_pf0_dev` vs `S8_M1_unpen`)** | `S8_M1_unpen` C = `0.690` (`0.82`); `S8_M1_dev` C = `0.693` (`1.06`) | `−0.0022` [−0.0204, +0.0149], `p = 0.849` |
| **Post-hoc FMs `S9` SVD-Ridge (`Phikon-v2`, `Virchow2`, `UNI2-h`)** | Image-only C = `0.435`–`0.515` (all fail calibration) | `−0.0010` / `+0.0013` / `−0.0015` vs `S8_M1_unpen` (`p >= 0.511`) |
| **Post-hoc FMs `S9` ABMIL Late Fusion (`S8_M1_unpen` ref)** | Image-only C = `0.488`–`0.519` (all fail calibration) | `−0.0060` (`p=0.126`) / `−0.0059` (`p=0.046`) / `−0.0060` (`p=0.032`) |
| **Published Geometry `M2` Decomposition** | `0.6358` → `0.5108` → `0.4845` → `0.5312` → `0.5124` | Efron optimism at 1.32 EPV (`−0.1250`) + QT step (`−0.0263`) |

- **Cohort.** DLBCL-Morph is a public single-centre US cohort (treatment start July 2000 to June 2011; follow-up through August 2015). 170 of 209 patients have H&E tissue-microarray patches (`30,007` patches; `29,464` quality-filtered), with 58 overall-survival events measured from start of treatment (`sRx`, up to 13.9 years follow-up).
- **Pipeline & Post-Unblinding Repairs.** U-Net and watershed segmentation of 30,007 patches yielded 1,959,950 nuclei and 65 patient-level features. The primary Protocol v1.1 plan was SHA-256 hash-locked before reading any outcomes. Seven post-unblinding code bug fixes (`2026-11-29` audit; pre-repair primary `M5 − M1` bootstrap mean `ΔC = −0.0231 [−0.0499, +0.0008]` vs post-repair observed `−0.0282 [−0.0707, +0.0134]`) and post-hoc sensitivity analyses (`S8`, `S9`, MDE, and M2 decomposition) are documented in `reports/phase_03c_post_audit_erratum_and_amendment.md`.
- **Primary Result.** Handcrafted H&E features added no prognostic value over clinical covariates (`ΔC = −0.0282`, 95% CI `−0.0707` to `+0.0134`, `p = 0.216`; `ΔIBS = −0.0034`, 95% CI `−0.0110` to `+0.0017`). All five image-only models scored between `0.469` and `0.593` and failed calibration.
- **Post-hoc Foundation Models (`S9`) & Deviance Diagnostics (`S8`).** Partial-likelihood deviance tuning (`S8`) restored clinical calibration (slope `1.06`, `C = 0.693`) while confirming zero incremental gain (`ΔC = −0.0022`). Across `Phikon-v2` (1024-d), `Virchow2` (2560-d, 40×-native), and `UNI2-h` (1536-d), image-only SVD-ridge and gated ABMIL predictors remained near or below chance (`C = 0.435`–`0.519`), and SVD-ridge clinical-plus-embedding models yielded `ΔC = −0.0010` (`p = 0.651`), `+0.0013` (`p = 0.783`), and `−0.0015` (`p = 0.511`) against matched unpenalised `S8_M1_unpen` (`0.690`); ABMIL late fusion yielded `ΔC = −0.0059` to `−0.0060` (`p = 0.032` to `0.126`).
- **Post-hoc Simulated Power & Empirical Precision (`MDE`).** In a post-hoc Cohort-A-calibrated Monte Carlo power curve (`1,000` cohorts per point, baseline `C = 0.7000`, event rate `34.1%`), 58 events provide 80% two-sided simulated power (`alpha = 0.05`) only for true gains `ΔC >= +0.0755` (`oracle_1df`) or `>= +0.0917` (`ridge_10df`). Conditional on regularised fitting (inner-CV tuning heavily shrank the FM block, with linear-predictor correlation `r = 0.9961–0.9998` vs `S8_M1_unpen`), 95% upper confidence limits were `+0.0134` (`M5` vs `M1`), `+0.0100` (`S9` SVD-ridge FM fusion vs `S8_M1_unpen`), and `+0.0112` across all FM fusion heads; larger gains are incompatible with these data under these pipelines. The completed TRIPOD+AI checklist is published at `reports/tripod_ai_checklist.md`.
- **Reproducibility & HoLy-Net Erratum.** Stepwise decomposition of the published Stanford geometric baseline shows how `0.6358` drops to `0.5108` (`−0.1250`) when replacing Efron's in-sample bootstrap optimism (at `58/44 = 1.32` EPV) with frozen 5×10 CV, and reaches `0.5124` under locked `M2` Coxnet (`0.533` per-fold mean). Separately, an earlier `0.282` smoke-test note on HoLy-Net `he.tar` was retracted after verifying it stemmed from one corrupted upstream LyNSeC mask (`0_l2.npy`); on valid LyNSeC tiles, `he.tar` achieves mean Dice `0.899`.

### Study 2: Hidden overlap between public expression cohorts

- **GSE53786 is 96% GSE10846.** 114 of its 119 samples are the same GEO sample records.
- **GSE11318 is 80% GSE10846.** 163 of its 203 expression samples are the same records.
- **The overlap is undocumented.** None of the affected GEO series summaries mentions it.
- **The literature rarely checks.** 66 open-access papers used an overlapping pair as analysis cohorts. 39 trained on one member and validated on the other. Only 1 removed the shared samples.
- **Outcome-blind design.** No outcome field was used to detect overlap.

## Repository structure

```
NHL-DLBCL/
├── configs/              Protocol and feature-extraction configs (YAML)
├── data/
│   ├── manifests/        Patient manifest and frozen patient-level splits
│   └── raw/              PROVENANCE.md files only: download steps and checksums
├── kaggle/               Kaggle-ready code for each pipeline phase
├── models/               PROVENANCE.md for third-party model weights
├── reports/              Phase reports, protocols and result tables
├── cohort_audit/         Study 2: cohort-overlap and gene-signature audit
│   ├── configs/          Gene-set representation rules
│   ├── manifests/        Cohort, overlap and paper-classification tables
│   ├── reports/          Plans, findings and decision log
│   ├── src/              Scripts, numbered in run order
│   └── tests/            Synthetic-data checks
└── src/
    ├── analysis/         Survival models, statistics, tables and figures
    ├── data/             Manifest builders
    └── validation/       Output and QC audits
```

## Reproducing the analysis

1. **Install dependencies.** Tested on Python 3.12+ (verified locally on Python 3.13.9; see `requirements.txt` for pinned versions).

   ```bash
   python -m venv .venv
   source .venv/bin/activate      # Windows: .venv\Scripts\activate
   pip install -r requirements.txt
   ```

2. **Download the data.** Follow `data/raw/dlbcl_morph/PROVENANCE.md` for DLBCL-Morph and `models/PROVENANCE.md` for the segmentation weights. Each file lists its source, licence and checksums.
3. **Run the pipeline.** Heavy compute runs on Kaggle with a T4 GPU. `kaggle/README.md` lists the phases in order, and each phase folder has its own runbook.
4. **Run the survival analysis and post-hoc extensions.** The signed protocol is `reports/phase_03b_statistical_analysis_protocol.md`. The frozen splits are in `data/manifests/split_ids.csv`. The run order is in `kaggle/phase_03b_survival_analysis/README.md` (for `S9` FM embedding extraction, see `kaggle/phase_03_morphology_survival/README_S9_FM.md`). Post-hoc analyses run via:
   ```bash
   python src/analysis/run_s8_posthoc_diagnostics.py
   python src/analysis/run_s9_fm_comparator.py
   python src/analysis/run_mde_precision_analysis.py
   python src/analysis/run_m2_leakage_decomposition.py
   ```
5. **Run automated checks.**
   ```bash
   python -m pytest tests/test_study1_pipeline.py tests/test_s9_fm_comparator.py tests/test_mde_and_m2_decomp.py -v
   python src/analysis/verify_protocol_partition.py
   python src/analysis/audit_manuscript_numbers.py
   python cohort_audit/tests/smoke_test_synthetic.py
   ```
6. **Run the cohort audit.** The scripts in `cohort_audit/src/` are numbered in run order; `cohort_audit/README.md` gives the order and inputs. Raw GEO and PMC downloads are not included. Download hashes are recorded in the scan and pilot manifests.

## Pre-specification

The Study 1 protocol was written, signed and SHA-256 hash-locked on 1 September 2026, before any outcome data was accessed. The split generator aborts if the protocol changes after signing. The protocol was not deposited in a public clinical-trials registry. The earliest commit in the released history is dated 2026-09-30; the repository was private before public release and its history was rewritten, so commit dates are not independent timestamps. Here, "pre-specified, hash-locked" means frozen prior to outcome access rather than publicly pre-registered.

## Acknowledgements

AI tools were used for help with coding and documentation. The segmentation QC review and the Study 2 paper classifications were AI-assisted and are labelled as such where they appear; neither is a substitute for expert review.

## Data and licence

- **Code:** MIT licence. See `LICENSE`.
- **Source datasets are not redistributed.** DLBCL-Morph is released under CC BY-NC 4.0. Download it from the original source using the provenance files.
- **Derived tables** from DLBCL-Morph follow the source licence, CC BY-NC 4.0.
- **No dates finer than year** are included for any patient. Row-level extracts with calendar dates are excluded and can be regenerated from the hashed source files.

## Citation

If you use this code or these results, please cite the archived release (`v1.0.0`, DOI [`10.5281/zenodo.24997663`](https://doi.org/10.5281/zenodo.24997663); all-versions concept DOI [`10.5281/zenodo.24997662`](https://doi.org/10.5281/zenodo.24997662)). Machine-readable citation metadata is in `CITATION.cff`. A manuscript reference will be added once the preprint is posted.

## Author

**Kawser Sikder**
Department of Electrical and Computer Engineering, North South University, Dhaka, Bangladesh
Email: `kawser.sikder@northsouth.edu` · [ORCID `0009-0000-7775-372X`](https://orcid.org/0009-0000-7775-372X) · [GitHub](https://github.com/kawsersikder) · [LinkedIn](https://www.linkedin.com/in/kawsersikder)
