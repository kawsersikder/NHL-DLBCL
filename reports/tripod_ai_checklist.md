# TRIPOD+AI reporting checklist — Study 1 manuscript

**Manuscript:** Nuclear morphology from H&E does not add prognostic value for overall
survival beyond clinical factors in diffuse large B-cell lymphoma: a pre-specified
evaluation and reproducibility audit in a single-centre tissue-microarray cohort.
**Checklist source:** Collins GS, Moons KGM, Dhiman P, et al. *BMJ* 2024;385:e078378
(doi:10.1136/bmj-2023-078378). Expanded checklist version 7-February-2024, retrieved
from tripod-statement.org on 2026-09-04.
**Mapped against:** Compiled Study 1 manuscript (`main.pdf`, 16 pages) and Supporting Information (`supplement.pdf`, 4 pages, Tables S1–S11) as of 2026-12-10 (`audit_manuscript_numbers.py`: 452/452 checks matched, 0 em-dashes).
**Prepared by:** Antigravity (623262), updated 2026-12-10 by Antigravity (58273c).

Item text below is **paraphrased**, not reproduced; consult the source document for the
official wording. `D` = applies to model development, `E` = to model evaluation. This
study is **development with internal validation only**, so all `E`-only items are marked
N/A with a reason. All `Where` references cite exact sections and rendered page numbers in `main.pdf` (and `supplement.pdf` for Supporting Information).

**Status key:** ✅ addressed · ⚠️ structural data limitation (explicitly disclosed) · N/A not applicable

---

## Summary — status for medRxiv preprint and journal submission

**Updated 2026-12-10** following integration of the post-hoc 3-FM comparator (`Phikon-v2`, `Virchow2`, `UNI2-h`), Cohort-A MDE precision/power simulation, 5-step M2 leakage decomposition, standalone Supporting Information (`supplement.pdf`, Tables S1–S11), sole-author Declarations (ethics statement, non-registration/hash-lock disclosure, named AI-tool disclosure, TCIA/Figshare DOIs, public GitHub URL `https://github.com/kawsersikder/NHL-DLBCL`, Zenodo v1.0.0 DOI `10.5281/zenodo.24997663` and concept DOI `10.5281/zenodo.24997662`), sign-off audit revisions, and `audit_manuscript_numbers.py` (`452/452` values matched, zero em-dashes). Published in the public repository at `reports/tripod_ai_checklist.md`.

### Still open

- **medRxiv preprint blockers:** **None.** All placeholders are filled and repository/DOI pointers are live.
- **Post-preprint journal-stage item (`R-003`):** Targeted 50-panel independent haematopathologist visual QC remains open and is transparently disclosed in §5 Limitations (p. 13). Notice also the demographic fairness gap (Item 14 / 23a: sex, ethnicity, socioeconomic status, treatment regimen, and progression-free survival are absent from the public DLBCL-Morph release).

### Key post-audit updates (2026-11-29 through 2026-12-10)

| Item | Update |
|---|---|
| **1, 4** | Title and §1.1 Contributions framed accurately as a pre-specified, hash-locked evaluation and reproducibility audit in a single-centre tissue-microarray cohort; retracts the earlier false `0.282` HoLy-Net checkpoint defect claim (`0_l2.npy` GT corruption documented transparently in §2.3, p. 3). |
| **2** | Abstract reports repaired E-009 (`ΔC = -0.0282 [-0.0707, +0.0134]`), S8, post-hoc S9 3-FM comparator vs matched unpenalised `M1` (`0.690`; SVD-ridge `ΔC` `-0.0015` to `+0.0013`, upper 95% CI `<= +0.0100`; ABMIL late fusion `-0.0059` to `-0.0060`), MDE/precision (`80%` simulated power only for `ΔC >= +0.0755`, empirical upper 95% CI `+0.0134` handcrafted / `+0.0100` SVD-ridge FM fusion), and M2 refit (`0.635` to `0.512`). Measured at **282 alphabetic words** (**308 PDF-extracted tokens**; **357 LaTeX-stripped whitespace tokens** including numeric intervals); medRxiv imposes no 300-word limit, and the abstract can be trimmed to `<= 300` tokens for journal submission. |
| **5b** | Reconciled directly against `clinical_data.xlsx`: cohort-level treatment start (`sRx`) **July 2000 – June 2011**, completion (`eRx`) **November 2000 – October 2011**, follow-up/death through **August 2015** (maximum observed OS `13.88` years; no individual calendar dates redistributed). |
| **6c, 8a** | `OS` time origin corrected from "end of treatment" (erroneous upstream dictionary) to **start of treatment (`sRx`)**, verified 209/209 (`max diff = 0.0049 yr`). Treatment regimen and line counts remain unrecorded in the release. |
| **7, 11** | Documented Panoptic Quality (`0.718`), LyNSeC tile-level L2/L3 overlap caveat, watershed `threshold_abs=1.0` omission (`+0.08%` count shift), categorical mode vs continuous median fold-internal imputation, Bug B1–G3 + S3 repairs (changing selected hyperparameters in 9/50 M1 and 8/50 M5 outer folds), and verbatim clinical anomalies (`patient 26851`, 11 complete-component IPI discrepancies). |
| **12e, 23a** | Updated all discrimination, raw-LP Cox calibration slopes (RSF inapplicable), paired `ΔC` / `ΔIBS` intervals, exact Holm-adjusted p-values, post-hoc S8 deviance diagnostics (Tables 4–5, p. 9; Table S9), post-hoc S9 3-FM benchmark + shrinkage diagnostics (Table 9, p. 11; Table S10), Cohort-A MDE/precision simulation (p. 11; Table S11), and 5-step M2 leakage decomposition (Table 10, p. 12); `452/452` manuscript/SI values verified against source artifacts. |
| **17, 18c–18f** | Finalised Declarations (p. 14): non-required ethical approval statement for de-identified secondary public data, non-registration/hash-lock statement (with private-repo and rewritten-history disclosure), public GitHub URL, TCIA/Figshare data DOIs, Zenodo v1.0.0 (`10.5281/zenodo.24997663`) & concept DOI (`10.5281/zenodo.24997662`), and named AI-tool disclosure. |

---

## Title and abstract

| Item | | Requirement (paraphrased) | Where | Status |
|---|---|---|---|---|
| 1 | D;E | Identify as developing/evaluating a multivariable prediction model; name target population and predicted outcome | Title (p. 1) | ✅ Names DLBCL, overall survival, pre-specified evaluation, reproducibility audit, and single-centre TMA cohort. |
| 2 | D;E | Abstract addressing the TRIPOD+AI **for Abstracts** checklist | Abstract (p. 1) | ✅ All 13 abstract items mapped below (282 alphabetic words / 308 PDF tokens / 357 LaTeX-stripped whitespace tokens). |

## Introduction

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 3a | D;E | Healthcare context (diagnostic or prognostic), rationale, references to existing models | §1 Introduction (p. 2) | ✅ |
| 3b | D;E | Target population, intended purpose in the care pathway, intended users | §4 Discussion (pp. 12–13) | ✅ Explicitly states `"No clinical use is proposed here."` |
| 3c | D;E | Known health inequalities between sociodemographic groups in the target population | §1 Introduction, Health inequalities (p. 2) | ✅ Cites Chen et al. 2016 on IPI calibration in African-American patients and notes missing sex/ethnicity in DLBCL-Morph. |
| 4 | D;E | Objectives; whether development, validation, or both | §1.1 Contributions (p. 2) | ✅ Summarises internal nested-CV evaluation, seven sensitivities (S1–S7), post-hoc S8/S9, and M2 leakage decomposition. |

## Methods

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 5a | D;E | Data sources, rationale, representativeness | §2.1 Data source (p. 2) | ✅ Public TCIA/Figshare cohort, CC BY-NC 4.0 licence, DOIs, and MD5 given. |
| 5b | D;E | Dates of participant accrual; end of follow-up | §2.1 Data source (p. 2) | ✅ `sRx` July 2000 – June 2011; `eRx` Nov 2000 – Oct 2011; follow-up/death through Aug 2015 (observed OS to 13.88 y). |
| 6a | D;E | Study setting, number and location of centres | §2.1 Data source (p. 2) | ✅ Single tertiary centre, Stanford Hospital, California, USA; 42 TMAs, duplicate cores, 40× scanning (0.25 µm/px reported; spatial units kept in pixels). |
| 6b | D;E | Eligibility criteria | §2.1 Data source (p. 2), §2.2 (p. 3) | ✅ 170 of 209 patients with >= 1 released H&E patch (30,007 total patches; 29,464 after >= 50% tissue filter and single visual exclusion). |
| 6c | D;E | Treatments received and how handled | §2.1 (p. 2), §2.2 (p. 3) | ✅ Release carries no treatment regimen variable; `OS` runs from start of treatment (`sRx`), and `eRx` spans Nov 2000 – Oct 2011, so systemic therapy started, while regimens/lines remain unrecorded. |
| 7 | D;E | Data pre-processing and quality checking | §2.2 (p. 3), §2.3 (pp. 3–4), Fig. 1 (p. 4), §2.5 (p. 5) | ✅ Documents PQ = 0.718, LyNSeC tile-level L2/L3 overlap caveat, watershed parameters & `threshold_abs=1.0` omission, HoLy-Net `0_l2.npy` retraction disclosure, and verbatim clinical anomalies (§2.2). |
| 8a | D;E | Outcome definition, time horizon, rationale, consistency | §2.2 Endpoint and cohorts (p. 3) | ✅ OS from start of treatment (`sRx`, verified 209/209 vs `clinical_data.xlsx`, max rounding diff 0.0049 y); PFS excluded because `clinical_data_cleaned.csv` lacks a progression indicator. |
| 8b | D;E | Qualifications of outcome assessors if subjective | — | N/A Registry/cohort-recorded vital status (`Follow-up Status`); no subjective outcome adjudication. |
| 8c | D;E | Blinding of outcome assessment | §2.2 (p. 3), §2.6 (p. 6), Declarations (p. 14) | ✅ Outcome-blind feature extraction, QC freezes, and protocol hash lock (SHA-256 `94c9a6ef...`) enforced mechanically before outcome access. |
| 9a | D | Choice of initial predictors and any pre-selection | §2.4 Feature families and model ladder (p. 5) | ✅ Frozen exhaustive 65-feature partition; F0 (9 features) excluded by design with rationale; 4 positional descriptors = 8 mean/SD columns in M2 ablated in S5. |
| 9b | D;E | Predictor definitions, how and when measured, blinding to outcome | §2.3–2.5 (pp. 3–5) | ✅ Nuclear descriptors, global BT.601 entropy, and post-hoc 224 px 40× FM embeddings extracted without outcome access. |
| 9c | D;E | Qualifications of predictor assessors if subjective | §2.2 (p. 3), §5 Limitations (p. 13), Declarations (p. 14) | ✅ Visual QC of 170 overlays was computational and AI-assisted, reviewed and finalised by the author; targeted 50-panel haematopathologist review (`R-003`) remains open. |
| 10 | D;E | Sample size justification | §2.5 (p. 5), §3.5 (p. 11), §5 Limitations (p. 13) | ✅ 58 full-data events (~46 training-fold events; training-fold EPV ≈ 0.75 for 61-feature M5; full-data EPV = 1.32 for 44-feature M2), declared before outcome access; post-hoc simulated power and empirical 95% upper confidence limits reported. |
| 11 | D;E | Missing data handling; reasons for omitting data | §2.5 (p. 5), §2.6 (p. 6), §3.1 (p. 6), Table 1 (p. 8) | ✅ Categorical mode vs continuous median imputation inside training folds; per-variable missingness counts and Cohort A vs excluded 39 patients reported in Table 1. |
| 12a | D | How data were used; partitioning; leakage checks | §2.5 (p. 5), §3.6 (p. 12) | ✅ Patient-level 5×10 nested CV (frozen splits `ff22e982...`); all preprocessing inside training folds; 5-step M2 leakage decomposition in Table 10. |
| 12b | D | Predictor handling (transformation, rescaling, standardisation) | §2.4–2.5 (p. 5) | ✅ Spearman redundancy pruning (`|rho| > 0.90`), fold-internal z-scaling; raw discrete score tie preservation for `M0a`/`M0b`; dataset-wide QuantileTransformer avoided in primary models. |
| 12c | D | Model type and rationale; all model-building steps; tuning; internal validation | §2.5 (p. 5), §2.6 (p. 6) | ✅ Penalised Coxnet + secondary RSF (500 trees, S6), hyperparameter grids, inner-fold Harrell-C tuning (primary), plus post-hoc S8 deviance tuning and post-hoc S9 FM SVD-ridge / gated ABMIL fusion. |
| 12d | D;E | Heterogeneity across clusters | §2.1 (p. 2), §2.5 (p. 5) | ✅ Single centre (Stanford Hospital), one aggregated patient-level feature vector per patient in survival models; no multi-centre cluster structure. |
| 12e | D;E | All performance measures and plots, with rationale | §2.5 (p. 5), §2.6 (p. 6) | ✅ Harrell C, 5-y Uno C, time-dependent AUC, IBS `[0.25, 5.0]` y, unstandardised raw-LP Cox calibration slope (RSF inapplicable), calibration & KM tertile plots, paired bootstrap `ΔC` / `ΔIBS` CIs, and exact Holm-Bonferroni adjustment. |
| 12f | E | Model updating from evaluation | — | N/A No external evaluation performed. |
| 12g | E | How predictions were calculated for evaluation | — | N/A No external evaluation performed. |
| 13 | D;E | Class imbalance methods, if used | §2.2 Endpoint and cohorts (p. 3) | ✅ Censored time-to-event data; no resampling or classification thresholding used. |
| 14 | D;E | Approaches to model fairness and rationale | §1 (p. 2), §3.1 (p. 6), §5 Limitations (p. 13) | ⚠️ Demographic fairness stratification impossible because DLBCL-Morph releases no sex, ethnicity, or socioeconomic variables; stated explicitly. |
| 15 | D | Model output; rationale for any classification thresholds | §2.2 (p. 3), §2.5 (p. 5), Fig. 3 (p. 10) | ✅ Continuous censored log-hazard / survival risk score; risk tertiles in Fig. 3 are derived from training folds only for visualisation, not decision thresholds. |
| 16 | D;E | Differences between development and evaluation data | §5 Limitations (p. 13) | N/A No external evaluation dataset; TCGA-DLBC feasibility analysis explains why public FFPE survival validation (44 patients, 8 deaths) is uninformative. |
| 17 | D;E | Ethics committee approval; consent or waiver | Declarations, Ethics approval and consent (p. 14) | ✅ Ethical approval was not required because only publicly available, fully de-identified data were analysed (DLBCL-Morph, CC BY-NC 4.0); primary Stanford collection received IRB approval with a waiver of informed consent. |

## Open science

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 18a | D;E | Funding source and role of funder | Declarations, Competing interests and funding (p. 14) | ✅ Received no specific funding. |
| 18b | D;E | Conflicts of interest for all authors | Declarations, Competing interests and funding (p. 14) | ✅ Author declares no competing interests. |
| 18c | D;E | Where the protocol can be accessed, or that none was prepared | §2.6 (p. 6), Declarations, Data and code availability (p. 14) | ✅ Protocol v1.1 (`reports/phase_03b_statistical_analysis_protocol.md`) live at `https://github.com/kawsersikder/NHL-DLBCL` and archived in Zenodo v1.0.0 (`10.5281/zenodo.24997663`; concept DOI `10.5281/zenodo.24997662`). |
| 18d | D;E | Registration details, **or an explicit statement that the study was not registered** | Abstract (p. 1), Declarations, Registration (p. 14) | ✅ Explicitly states the study was not registered on a public clinical-trials portal; analysis plan was pre-specified and SHA-256 hash-locked (`94c9a6ef...`) before outcome access, noting the repo was private before release with rewritten history so commit dates are not independent timestamps. |
| 18e | D;E | Data availability, including conditions and a data dictionary | §2.1 (p. 2), Declarations, Data and code availability (p. 14) | ✅ Source data at TCIA (`10.7937/NVA3-N783`) and Figshare (`10.6084/m9.figshare.12964772.v1`, CC BY-NC 4.0); derived result tables, frozen splits, and OOF predictions live at `https://github.com/kawsersikder/NHL-DLBCL` and Zenodo (`10.5281/zenodo.24997663` / `10.5281/zenodo.24997662`). |
| 18f | D;E | Code availability, including documentation, versions and environment | §3.6 (p. 12), Declarations, Data and code availability (p. 14) | ✅ Analysis code, configs, 17 regression unit tests, 452-check audit script, and pinned `requirements.txt` live at `https://github.com/kawsersikder/NHL-DLBCL` and Zenodo (`10.5281/zenodo.24997663` / `10.5281/zenodo.24997662`). |

## Patient and public involvement

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 19 | D;E | Details of PPI in design, conduct, reporting, or an explicit statement of none | Declarations, Patient and public involvement and model availability (p. 14) | ✅ Explicitly stated: no patients or public members were involved. |

## Results

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 20a | D;E | Flow of participants through the study, including follow-up time | §3.1 (p. 6), Table 1 (p. 8) | ✅ 209 -> 170 -> 58 deaths; median follow-up 8.8 y (reverse KM). |
| 20b | D;E | Characteristics table: demographics, predictors, treatments, sample size, events, follow-up, missingness | Table 1 (p. 8, generated from `table1_characteristics.tex`) | ✅ Cohort A (n = 170) vs 39 excluded patients, SMDs (IPI score SMD `-0.51`, risk-group SMD `0.58`), missingness counts; notes absence of sex/ethnicity/regimen. |
| 20c | E | Comparison of development vs evaluation distributions | — | N/A No external evaluation dataset. |
| 21 | D;E | Number of participants and events in each analysis | Cohort table (p. 3), Table 1 (p. 8), Tables 2–10 (pp. 9, 11–12), Tables S1–S11 | ✅ Reported for Cohorts A (`n=170`, 58 events), B (`n=169`), and C (`n=168`). |
| 22 | D | Full model specification sufficient to predict in new individuals | Declarations, Patient and public involvement and model availability (p. 14) | ✅ Explains nested-CV non-deployability and zero clinical gain; releases frozen splits, configs, fold hyperparameters (Table S8), and pooled OOF predictions. |
| 23a | D;E | Performance with confidence intervals, including key subgroups; plots | Tables 2–6 (p. 9), Figs 2–3 (p. 10), Tables 7–9 (p. 11), Table 10 (p. 12), Supporting Information Tables S1–S11 (`supplement.pdf`, pp. 1–4) | ⚠️ Overall performance and CIs verified 452/452 against source artifacts via `audit_manuscript_numbers.py`; demographic subgroup performance impossible (no sex/ethnicity). |
| 23b | D;E | Heterogeneity across clusters, if examined | — | N/A Single centre; no cluster structure. |
| 24 | E | Results of any model updating | — | N/A No model updating performed. |

## Discussion

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 25 | D;E | Overall interpretation, including fairness, in context of objectives and prior studies | §4 Discussion (pp. 12–13) | ✅ Discusses primary null, S8 calibration repair, post-hoc S9 FM shrinkage bounds, M2 Efron optimism leakage, qualitative ImmunoBench README context (withdrawn dead-link DLBCL numbers noted in §3.4), Cohort A range restriction, and fairness gap. |
| 26 | D;E | Limitations and their effect on bias, statistical uncertainty and generalisability | §5 Limitations (p. 13) | ✅ Five itemised limitations covering power/pipeline dependence, internal validation & TCGA-DLBC feasibility, pending `R-003` pathology review, segmentation/TMA constraints, and selection/outcome/fairness gaps. |
| 27a | D | How poor-quality or unavailable input data should be handled at implementation | §4 Discussion (p. 13) | ✅ States any future deployment would require automated artifact rejection and pathologist oversight for sparse cores and fibrous fragmentation (Fig. 1(c)). |
| 27b | D | User interaction with input data; expertise required | §4 Discussion (p. 13) | ✅ Specifies pathologist oversight alongside automated QC. |
| 27c | D;E | Next steps for future research, with a view to applicability and generalisability | §4–5 (pp. 12–13) | ✅ Targeted 50-panel haematopathologist QC (`R-003`), external multi-centre whole-slide validation cohorts with demographic and treatment covariates, and open hash-locked null reporting. |

---

## TRIPOD+AI for Abstracts — 13 items

| Item | Section | Requirement | Where in the abstract (p. 1) | Status |
|---|---|---|---|---|
| 1 | Title | Identify as developing/evaluating a prediction model; target population; predicted outcome | Title | ✅ |
| 2 | Background | Healthcare context and rationale | Background | ✅ |
| 3 | Objectives | Study objectives; development, evaluation, or both | Background + Methods | ✅ |
| 4 | Methods | Sources of data | Methods | ✅ Public DLBCL-Morph cohort. |
| 5 | Methods | Eligibility criteria and setting | Methods | ✅ Single-centre US cohort; 170 of 209 with H&E TMA images. |
| 6 | Methods | Outcome predicted, including time horizon | Methods | ✅ Overall survival from treatment start (follow-up to 13.9 y; calibration through 5 y). |
| 7 | Methods | Model type, model-building steps, internal validation method | Methods | ✅ Penalised Cox; nested 5×10 patient-level CV, fold-internal preprocessing; post-hoc simulated power and 3 frozen pathology FMs. |
| 8 | Methods | Performance measures | Methods & Results | ✅ Harrell C, IBS, calibration. |
| 9 | Results | Number of participants and outcome events | Methods | ✅ 209 / 170 / 58 events. |
| 10 | Results | Summarise predictors in the model | Methods | ✅ Five IPI clinical covariates named; 56 image features and 3 pathology FMs (Phikon-v2, Virchow2, UNI2-h) summarised. |
| 11 | Results | Performance estimates with confidence intervals | Results | ✅ Primary `ΔC = -0.0282 [-0.0707, +0.0134]` (`p=0.216`), `ΔIBS` CI, M1/M5/image-only CIs, S8 CI (`-0.0022 [-0.0204, +0.0149]`), S9 SVD-ridge and ABMIL contrasts vs matched unpenalised M1 (`0.690`), and M2 refit (`0.635` to `0.512`). |
| 12 | Discussion | Overall interpretation | Conclusions | ✅ Includes post-hoc simulated power (`+0.0755`), upper 95% CI bounds (`+0.0134` handcrafted; `+0.0100` SVD-ridge FM fusion), and conditional pipeline framing. |
| 13 | Registration | Registration status | Conclusions | ✅ States not publicly registered; protocol hash-locked before outcome access. |

### Abstract length — updated 2026-12-10

Measured directly from the compiled manuscript: **282 alphabetic words** (**308 PDF-extracted tokens**; **357 LaTeX-stripped whitespace tokens** including numeric confidence-interval tokens), retaining all 13 TRIPOD+AI for Abstracts items. medRxiv imposes no 300-word structured-abstract limit; for post-preprint journal submission, the Results numeric phrasing can be condensed by ~10 tokens to sit at `<= 300` total whitespace tokens.
