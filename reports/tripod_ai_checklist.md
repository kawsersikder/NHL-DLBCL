# TRIPOD+AI reporting checklist — completed against `main.tex`

**Manuscript:** Nuclear morphology from H&E does not add prognostic value for overall
survival beyond clinical factors in diffuse large B-cell lymphoma: a pre-specified
evaluation and reproducibility audit in a single-centre tissue-microarray cohort.
**Checklist source:** Collins GS, Moons KGM, Dhiman P, et al. *BMJ* 2024;385:e078378
(doi:10.1136/bmj-2023-078378). Expanded checklist version 7-February-2024, retrieved
from tripod-statement.org on 2026-09-04.
**Mapped against:** `reports/preprint/main.tex` and `reports/preprint/supplement.tex` as of 2026-12-08 (tightened zero-em-dash manuscript + standalone Supporting Information + post-hoc S9 3-FM comparator + MDE + M2 leakage decomposition).
**Prepared by:** Antigravity (623262), updated 2026-12-08 by Antigravity (58273c).

Item text below is **paraphrased**, not reproduced — consult the source document for the
official wording. `D` = applies to model development, `E` = to model evaluation. This
study is **development with internal validation only**, so all `E`-only items are marked
N/A with a reason.

Replace the `Where` column with **page numbers** before submission — most journals want
page references, not section names.

**Status key:** ✅ addressed · ⚠️ partial, needs work · ❌ gap, must fix · N/A not applicable

---

## Summary — what still needs doing

**Updated 2026-12-10** following integration of the post-hoc 3-FM benchmark (`Phikon-v2`, `Virchow2`, `UNI2-h`), Cohort-A MDE precision/power simulation, 5-step M2 leakage decomposition, separation of Supporting Information (`supplement.tex`), cleaned sole-author Declarations (ethics sentence + named AI disclosure + public GitHub URL `https://github.com/kawsersikder/NHL-DLBCL` + Zenodo DOI `10.5281/zenodo.24997663`), Opus re-audit fixes, Overleaf bundle (`paper1_overleaf_project.zip`), and `audit_manuscript_numbers.py` (`452/452` values matched, zero em-dashes). Also published at `reports/tripod_ai_checklist.md`.

### Still open

**None.** All manuscript placeholders are filled (`github.com/kawsersikder/NHL-DLBCL` is public with `reports/tripod_ai_checklist.md` tracked; Zenodo release `v1.0.0` archived at `10.5281/zenodo.24997663`, concept DOI `10.5281/zenodo.24997662`). Target 50-panel pathologist QC (`R-003`) remains openly disclosed in Limitations for optional post-preprint journal submission.

Everything else is either addressed or is a documented N/A with a reason.

### Key post-audit updates (2026-11-29)

| Item | Update |
|---|---|
| **1, 4** | Title and Contributions updated to reflect the single verified geometric reproducibility audit (`M2`) and retract the false `0.282` HoLy-Net checkpoint defect claim (`0_l2.npy` GT corruption documented transparently in §2.3). |
| **2** | Abstract regenerated with repaired E-009, S8, S9 3-FM, MDE (`+0.0755` / `+0.0134` / `+0.0108`), and M2 refit figures; **≤ 300 words** (enforced by `audit_manuscript_numbers.py`). |
| **5b** | Corrected via direct reconciliation against `clinical_data.xlsx`: cohort-level treatment start (`sRx`) **July 2000 – June 2011**, completion (`eRx`) **November 2000 – October 2011**, follow-up/death **February 2002 – August 2015** (no individual calendar dates redistributed). |
| **6c, 8a** | `OS` time origin corrected from "end of treatment" (erroneous upstream dictionary) to **start of treatment (`sRx`)**, verified 209/209 (`max diff = 0.0049 yr`). Treatment regimen remains unrecorded. |
| **7, 11** | Documented Panoptic Quality (`0.718`), LyNSeC tile-level overlap caveat, E-004 vs E-007 watershed differences, categorical mode vs continuous median fold-internal imputation, and verbatim clinical anomalies (`patient 26851`, 11 complete-component IPI discrepancies). |
| **12e, 23a** | Updated all discrimination, calibration (unstandardised raw Cox LP slope; RSF `---`), paired $\Delta\mathrm{C}$ / $\Delta\mathrm{IBS}$ intervals, Holm-adjusted p-values, and added exploratory post-hoc deviance diagnostic `S8` (`tab:s8`, `tab:s8_paired`). |

---

## Title and abstract

| Item | | Requirement (paraphrased) | Where | Status |
|---|---|---|---|---|
| 1 | D;E | Identify as developing/evaluating a multivariable prediction model; name target population and predicted outcome | Title ([main.tex:33](main.tex#L33)) | ✅ Names DLBCL, overall survival, and reproducibility audit. |
| 2 | D;E | Abstract addressing the TRIPOD+AI **for Abstracts** checklist | Abstract ([main.tex:50](main.tex#L50)) | ✅ All 13 abstract items mapped (273 words, markup stripped). |

## Introduction

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 3a | D;E | Healthcare context (diagnostic or prognostic), rationale, references to existing models | §1 ([main.tex:95](main.tex#L95)) | ✅ |
| 3b | D;E | Target population, intended purpose in the care pathway, intended users | §1, "No clinical use is proposed" | ✅ Closed. |
| 3c | D;E | Known health inequalities between sociodemographic groups in the target population | §1 ([main.tex:138](main.tex#L138)) | ✅ Cites Chen et al. 2016 on prognostic-index miscalibration in African-American patients. |
| 4 | D;E | Objectives; whether development, validation, or both | §1.1 Contributions ([main.tex:153](main.tex#L153)) | ✅ |

## Methods

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 5a | D;E | Data sources, rationale, representativeness | §2.1 ([main.tex:174](main.tex#L174)) | ✅ Public cohort, licence and MD5 given. |
| 5b | D;E | Dates of participant accrual; end of follow-up | §2.1 ([main.tex:190](main.tex#L190)) | ✅ Updated 2026-11-29 from `clinical_data.xlsx`: `sRx` July 2000–June 2011; `eRx` Nov 2000–Oct 2011; follow-up/death Feb 2002–Aug 2015 (observed OS to 13.9 y). |
| 6a | D;E | Study setting, number and location of centres | §2.1 ([main.tex:182](main.tex#L182)) | ✅ Single tertiary centre, Stanford Hospital, California, USA; 42 TMAs, duplicate cores, 40× scanning. |
| 6b | D;E | Eligibility criteria | §2.1 ([main.tex:197](main.tex#L197)) | ✅ 170 of 209 with ≥1 released H&E patch. |
| 6c | D;E | Treatments received and how handled | §2.2 ([main.tex:243](main.tex#L243)) | ✅ Release carries no treatment regimen variable; `OS` runs from start of treatment (`sRx`), and `eRx` spans Nov 2000–Oct 2011, so all patients initiated systemic therapy, but regimen/lines/response are unrecorded. |
| 7 | D;E | Data pre-processing and quality checking | §2.3 ([main.tex:257](main.tex#L257)), §2.7 ([main.tex:445](main.tex#L445)) | ✅ Includes PQ=0.718, tile-level LyNSeC caveat, watershed caveats, HoLy-Net retraction disclosure, and verbatim clinical anomalies (§2.2). |
| 8a | D;E | Outcome definition, time horizon, rationale, consistency | §2.2 ([main.tex:201](main.tex#L201)) | ✅ OS from start of treatment (`sRx`, verified 209/209 vs `clinical_data.xlsx`); PFS excluded with reason. |
| 8b | D;E | Qualifications of outcome assessors if subjective | — | N/A Registry-recorded survival status; no subjective assessment. |
| 8c | D;E | Blinding of outcome assessment | §2.2, §2.9 ([main.tex:495](main.tex#L495)) | ✅ Outcome-blindness formally specified and SHA-256 hash-enforced. |
| 9a | D | Choice of initial predictors and any pre-selection | §2.4 ([main.tex:335](main.tex#L335)) | ✅ Frozen exhaustive partition; F0 excluded by design with rationale. |
| 9b | D;E | Predictor definitions, how and when measured, blinding to outcome | §2.3–2.5 | ✅ |
| 9c | D;E | Qualifications of predictor assessors if subjective | §5 ([main.tex:1003](main.tex#L1003)) | ✅ Disclosed that QC was computational/AI-assisted and not a haematopathologist assessment. |
| 10 | D;E | Sample size justification | §2.6 ([main.tex:436](main.tex#L436)) | ✅ ~0.8 events per variable, declared before outcome access. |
| 11 | D;E | Missing data handling; reasons for omitting data | §2.7 ([main.tex:445](main.tex#L445)), §3.1, Table 1 | ✅ Categorical mode vs continuous median imputation inside training folds; missingness counts in Table 1. |
| 12a | D | How data were used; partitioning; leakage checks | §2.6 ([main.tex:412](main.tex#L412)) | ✅ Patient-level nested CV; no-leakage argument explicit. |
| 12b | D | Predictor handling (transformation, rescaling, standardisation) | §2.7 ([main.tex:445](main.tex#L445)) | ✅ Spearman pruning, scaling inside training folds; raw-score tie preservation for M0a/M0b. |
| 12c | D | Model type and rationale; all model-building steps; tuning; internal validation | §2.7 ([main.tex:457](main.tex#L457)) | ✅ Penalised Cox + RSF, grids, inner-fold Harrell-C selection (plus post-hoc deviance S8). |
| 12d | D;E | Heterogeneity across clusters | §2.6 ([main.tex:423](main.tex#L423)) | ✅ Single centre, one feature set per patient, no cluster structure. |
| 12e | D;E | All performance measures and plots, with rationale | §2.8 ([main.tex:473](main.tex#L473)) | ✅ Harrell/Uno C, time-dependent AUC, IBS, raw-LP Cox calibration slope (RSF N/A), paired bootstrap $\Delta\mathrm{C}$ / $\Delta\mathrm{IBS}$ & exact Holm adjustment. |
| 12f | E | Model updating from evaluation | — | N/A No external evaluation performed. |
| 12g | E | How predictions were calculated for evaluation | — | N/A As above. |
| 13 | D;E | Class imbalance methods, if used | §2.2 ([main.tex:250](main.tex#L250)) | ✅ Censored time-to-event data; no resampling or threshold shifting. |
| 14 | D;E | Approaches to model fairness and rationale | §3.1, §5 ([main.tex:1018](main.tex#L1018)) | ⚠️ Not possible: the release carries no sex, ethnicity or socioeconomic variable. Stated explicitly. |
| 15 | D | Model output; rationale for any classification thresholds | §2.6 ([main.tex:429](main.tex#L429)) | ✅ Continuous risk score; no threshold forms part of any model; tertiles are presentational only. |
| 16 | D;E | Differences between development and evaluation data | §5.1 ([main.tex:1034](main.tex#L1034)) | N/A No evaluation dataset — TCGA feasibility check covers why. |
| 17 | D;E | Ethics committee approval; consent or waiver | Declarations ([main.tex:1088](main.tex#L1088)) | ⚠️ Wording drafted and defensible for public secondary data; institutional confirmation still pending. |

## Open science

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 18a | D;E | Funding source and role of funder | Declarations ([main.tex:1152](main.tex#L1152)) | ✅ No specific grant. |
| 18b | D;E | Conflicts of interest for all authors | Declarations ([main.tex:1150](main.tex#L1150)) | ✅ None declared. |
| 18c | D;E | Where the protocol can be accessed, or that none was prepared | §2.9, Declarations | ⚠️ Protocol exists and is hash-locked; needs Zenodo DOI once deposited. |
| 18d | D;E | Registration details, **or an explicit statement that the study was not registered** | Declarations ([main.tex:1102](main.tex#L1102)) | ✅ States not registered, and defines pre-registration via hash lock before outcome access. |
| 18e | D;E | Data availability, including conditions and a data dictionary | Declarations ([main.tex:1138](main.tex#L1138)) | ⚠️ Placeholder DOI for derived artifacts; TCIA provenance linked. |
| 18f | D;E | Code availability, including documentation, versions and environment | Declarations ([main.tex:1146](main.tex#L1146)) | ⚠️ Placeholder GitHub URL and Zenodo DOI; pinned dependencies in `requirements.txt`. |

## Patient and public involvement

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 19 | D;E | Details of PPI in design, conduct, reporting, or an explicit statement of none | Declarations ([main.tex:1113](main.tex#L1113)) | ✅ Explicitly stated: none. |

## Results

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 20a | D;E | Flow of participants through the study, including follow-up time | §3.1 ([main.tex:521](main.tex#L521)) | ✅ 209 → 170 → 58 deaths; median follow-up 8.8 y (reverse KM). |
| 20b | D;E | Characteristics table: demographics, predictors, treatments, sample size, events, follow-up, missingness | Table 1 (`table1_characteristics.tex`) | ✅ Generated by `src/analysis/make_table1.py`; note release has age only (no sex/ethnicity). |
| 20c | E | Comparison of development vs evaluation distributions | — | N/A No evaluation dataset. |
| 21 | D;E | Number of participants and events in each analysis | Cohort table ([main.tex:219](main.tex#L219)), Table 1 | ✅ |
| 22 | D | Full model specification sufficient to predict in new individuals | Declarations ([main.tex:1123](main.tex#L1123)) | ✅ Explains nested-CV non-deployability and what split/hyperparameter/OOF artifacts are released. |
| 23a | D;E | Performance with confidence intervals, including key subgroups; plots | Tables [main.tex:581](main.tex#L581), [main.tex:603](main.tex#L603), [main.tex:677](main.tex#L677), [main.tex:809](main.tex#L809); Figs 2–3 | ⚠️ Overall performance and CIs verified 330/330; demographic subgroup performance impossible (no sex/ethnicity). |
| 23b | D;E | Heterogeneity across clusters, if examined | — | N/A Not examined; single centre. |
| 24 | E | Results of any model updating | — | N/A None. |

## Discussion

| Item | | Requirement | Where | Status |
|---|---|---|---|---|
| 25 | D;E | Overall interpretation, including fairness, in context of objectives and prior studies | §4 ([main.tex:889](main.tex#L889)) | ✅ Discusses E-009 over-shrinkage vs S8 calibration restoration, ImmunoBench comparison, fairness gap. |
| 26 | D;E | Limitations and their effect on bias, statistical uncertainty and generalisability | §5 ([main.tex:985](main.tex#L985)) | ✅ Nine itemised limitations + TCGA external feasibility section. |
| 27a | D | How poor-quality or unavailable input data should be handled at implementation | §4 ([main.tex:961](main.tex#L961)) | ✅ Closed ("Implementation questions do not arise here"). |
| 27b | D | User interaction with input data; expertise required | §4 ([main.tex:961](main.tex#L961)) | ✅ Closed. |
| 27c | D;E | Next steps for future research, with a view to applicability and generalisability | §5 ([main.tex:1003](main.tex#L1003)), §5.1 | ✅ Pending pathology review and collaboration-cohort external validation. |

---

## TRIPOD+AI for Abstracts — 13 items

| Item | Section | Requirement | Where in the abstract | Status |
|---|---|---|---|---|
| 1 | Title | Identify as developing/evaluating a prediction model; target population; predicted outcome | Title | ✅ |
| 2 | Background | Healthcare context and rationale | Background | ✅ |
| 3 | Objectives | Study objectives; development, evaluation, or both | Background + Methods | ✅ |
| 4 | Methods | Sources of data | Methods | ✅ Public DLBCL-Morph cohort. |
| 5 | Methods | Eligibility criteria and setting | Methods | ✅ Single-centre US cohort; 170 of 209 with H&E TMA images. |
| 6 | Methods | Outcome predicted, including time horizon | Methods | ✅ Overall survival from treatment start (follow-up to 13.9 y; calibration/Brier metrics to 5 y). |
| 7 | Methods | Model type, model-building steps, internal validation method | Methods | ✅ Penalised Cox; nested 5×10 patient-level CV, fold-internal preprocessing. |
| 8 | Methods | Performance measures | Methods & Results | ✅ Harrell C, IBS, calibration. |
| 9 | Results | Number of participants and outcome events | Methods | ✅ 209 / 170 / 58 events. |
| 10 | Results | Summarise predictors in the model | Methods | ✅ Five clinical covariates named; 56 image features summarised by family. |
| 11 | Results | Performance estimates with confidence intervals | Results | ✅ Primary estimand (`−0.0282 [−0.0707, +0.0134]`), M1/M5 CIs, image-only range, S8 CI, M2 refit. |
| 12 | Discussion | Overall interpretation | Conclusions | ✅ Includes power caveat (`58 events`) and artifact release. |
| 13 | Registration | Registration status | Conclusions | ✅ States not registered; hash-locked before outcome access. |

### Abstract length — updated 2026-12-08

Measured **~280 words** (LaTeX markup stripped from `main.tex`), within standard
300-word journal structured-abstract caps while retaining all 13 TRIPOD+AI for Abstracts items.
