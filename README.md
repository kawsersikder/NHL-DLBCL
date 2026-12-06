# NHL-DLBCL: Leakage-Safe Prognostic Modelling in Diffuse Large B-Cell Lymphoma

Code, protocols and results for two studies on evaluation rigour in diffuse large B-cell lymphoma (DLBCL) research.

- **Study 1** asks whether nuclear morphology from H&E slides adds prognostic value beyond clinical factors.
- **Study 2** audits hidden sample overlap between public DLBCL gene-expression cohorts and measures how often the literature treats overlapping cohorts as independent.

**Status:** The Study 1 manuscript is complete and will be shared once the preprint is posted. Study 2 is in progress.

## Key findings

### Study 1: H&E morphology and overall survival

- **Cohort.** DLBCL-Morph is a public single-centre US cohort (treatment start July 2000 to June 2011; follow-up through August 2015). 170 patients have H&E tissue-microarray images, with 58 overall-survival events measured from start of treatment (up to 13.9 years follow-up).
- **Pipeline.** U-Net and watershed segmentation of 30,007 patches gave about 1.96 million nuclei and 65 patient-level features.
- **Protocol.** The analysis plan was hash-locked before any outcome data was read. Post-audit implementation fixes and post-hoc diagnostic sensitivity (`S8`) are documented in `reports/phase_03c_post_audit_erratum_and_amendment.md`.
- **Primary result.** Image features did not improve on the clinical model. The paired difference in out-of-fold C-index was ΔC = −0.028 (95% CI −0.071 to +0.013, p = 0.216). Paired ΔIBS also spanned zero (−0.0034, 95% CI −0.0110 to +0.0017).
- **Clinical baseline.** The Harrell-C-tuned clinical model reached C = 0.700 with over-shrunk predictions (raw-LP slope 1.61). Every image-only model scored between 0.469 and 0.593. All image-only models failed calibration. Post-hoc partial-likelihood deviance tuning (`S8`) restored clinical calibration (slope 1.06, C = 0.693). It confirmed no added value from image features (clinical-unpenalised M5 vs unpenalised M1: ΔC = −0.0022, 95% CI −0.0204 to +0.0149).
- **Reproducibility.** A published geometric baseline fell from C = 0.635 to 0.512 under fold-safe refitting. An earlier 0.282 smoke-test note on HoLy-Net `he.tar` was retracted after checking the source files. That single tile had a corrupted upstream mask. On valid LyNSeC tiles, `he.tar` reaches mean Dice 0.899.
- **Power.** With 58 events, the study could detect a large improvement only. It cannot rule out a small one.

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
4. **Run the survival analysis and post-hoc diagnostic.** The signed protocol is `reports/phase_03b_statistical_analysis_protocol.md`. The frozen splits are in `data/manifests/split_ids.csv`. The run order is in `kaggle/phase_03b_survival_analysis/README.md`. Post-hoc deviance-tuned diagnostics run via `python src/analysis/run_s8_posthoc_diagnostics.py`.
5. **Run automated checks.**
   ```bash
   python -m unittest discover -s tests -v
   python src/analysis/verify_protocol_partition.py
   python cohort_audit/tests/smoke_test_synthetic.py
   ```
6. **Run the cohort audit.** The scripts in `cohort_audit/src/` are numbered in run order; `cohort_audit/README.md` gives the order and inputs. Raw GEO and PMC downloads are not included. Download hashes are recorded in the scan and pilot manifests.

## Pre-registration

The Study 1 protocol was written, signed and SHA-256 hash-locked on 1 September 2026, before any outcome data was accessed. The split generator aborts if the protocol changes after signing. The protocol was not deposited in a public registry. Here, "pre-registered" means frozen before outcome access.

## Acknowledgements

AI tools were used for help with coding and documentation. The segmentation QC review and the Study 2 paper classifications were AI-assisted and are labelled as such where they appear; neither is a substitute for expert review.

## Data and licence

- **Code:** MIT licence. See `LICENSE`.
- **Source datasets are not redistributed.** DLBCL-Morph is released under CC BY-NC 4.0. Download it from the original source using the provenance files.
- **Derived tables** from DLBCL-Morph follow the source licence, CC BY-NC 4.0.
- **No dates finer than year** are included for any patient. Row-level extracts with calendar dates are excluded and can be regenerated from the hashed source files.

## Citation

If you use this code or these results, please cite the repository. Citation metadata is in `CITATION.cff`. A manuscript reference will be added once the preprint is posted.

## Author

**Kawser Sikder**
Department of Electrical and Computer Engineering, North South University, Dhaka, Bangladesh
[GitHub](https://github.com/kawsersikder) · [LinkedIn](https://www.linkedin.com/in/kawsersikder)
