# Study 2: Cohort overlap and gene-signature audit

This folder holds the second study. It asks whether public DLBCL gene-expression cohorts are as independent as the literature assumes, and prepares a pre-registered audit of published prognostic gene signatures.

It has four parts:

| Part | Scripts | Question |
|---|---|---|
| Cohort preparation | `src/cohort_01` to `cohort_07` | Which samples, patients and endpoints in each cohort can be used? |
| Identifier overlap | `src/overlap_01` to `overlap_05` | Do GEO series share sample records, and do papers treat them as independent? |
| Expression duplicate scan | `src/dup_01`, `dup_02` | Are the same tumours deposited under different accessions? |
| Signature audit pilot | `src/sig_pilot_01` to `sig_pilot_03` | Can published signatures be extracted and traced to their development cohorts? |

The main findings are summarised in the top-level README. Full results are in `reports/overlap_findings_2026-09-30.md`, `reports/dup_scan_report.md`, `reports/overlap_literature_newpairs_2026-09-30.md` and `reports/signature_pilot_report.md`.

## Layout

```
cohort_audit/
├── configs/      Gene-set representation rules (representation.yaml)
├── data/         GSE181063 sample metadata; raw downloads go in data/raw/ (not tracked)
├── manifests/    Cohort, patient, gene and literature tables produced by the scripts
├── reports/      Plans, results and the decision log
├── src/          Analysis scripts
└── tests/        Synthetic-data checks of the survival pipeline
```

## Running the scripts

Run from the repository root, for example `python cohort_audit/src/cohort_01_gse181063_eligibility.py`. Each part runs in numbered order. In the cohort-preparation part, `cohort_06` needs the output of `cohort_01`, and `cohort_07` needs `cohort_05` and `cohort_06`. `cohort_02` and `cohort_03` to `cohort_04` run on their own.

`dup_01_download.py` and `sig_pilot_01_search.py` fetch their own inputs. The other scripts expect these files in `cohort_audit/data/raw/`:

| File | Source | SHA-256 |
|---|---|---|
| `<GSE>_gsm_brief.txt` | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=<GSE>&targ=gsm&form=text&view=brief` | changes when GEO updates the record |
| `GPL14951_platform.txt`, `GPL570_platform.txt` | same address with `acc=<GPL>&targ=self&form=text&view=full` | `372432a3…`, `9ef4cf16…` |
| `GSE181063_RawData.txt.gz` | GEO FTP, series GSE181063, `suppl/` | `a76e6993…` |
| `GSE31312_clinical_supplement.pdf.gz` | GEO FTP, series GSE31312, `suppl/GSE31312_Microarray_and_clinical_data_DLBCL_475_cases_PMID_22437443.pdf.gz` | `f905c7ba…` |
| `msigdb/<SET>.json` | `https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/<SET>.json` | |

`cohort_01` reads GSE181063 metadata from `data/raw/gse181063/`, described in that folder's `PROVENANCE.md`.

Two kinds of output are not tracked: raw downloads, and the GSE31312 tables that contain per-case calendar dates. `cohort_03` and `cohort_04` regenerate the latter from the supplement PDF.

## Cohort facts established so far

**GSE181063** (HMRN, Illumina DASL, development cohort)

- 1,310 samples. 556 are eligible: DLBCL-NOS, expression QC passed, pretreatment biopsy, curative intent, first-line R-CHOP.
- A GEO accession is not a patient. 313 eligible samples carry a patient identifier and resolve to 301 patients with 142 deaths. The other 243 have no identifier and are excluded from model development.
- 265 of the 301 patients have an observed or reconstructable IPI (121 deaths).
- OS is in years. Maximum censored follow-up (14.32 years) matches the diagnosis window and follow-up cut-off in Lacy et al. 2020, which is consistent with OS measured from diagnosis. The GEO record does not state the time origin, so this is an inference. Reverse Kaplan-Meier median follow-up is 8.79 years.
- 145 samples are duplicated in GSE69051 or GSE117556.

**GSE31312** (R-CHOP Consortium, Affymetrix)

- The GEO sample records carry no clinical fields. The series supplementary PDF has clinical data and outcomes for 475 cases, and 470 link to GEO samples.
- OS derived from the diagnosis and death or last follow-up dates matches the released OS for all 475 cases within 0.10 months, so OS is measured from diagnosis.
- `OScensor` is 0 for death: all 172 cases with a death date have 0, and all 303 without one have 1.
- Linked cases: 470 with 170 deaths; 424 with an IPI score (155 deaths). Whether each case number is one patient is not documented.

**GSE87371** (LYSA, Affymetrix)

- The sample descriptions document OS in months and `CENS_OS` as 0 for an event.
- `ID` is documented as a sample ID, so patient identity is not established.
- Only the composite IPI score is released, not its components.
- All 223 samples are also listed under GSE136971.
- 103 samples treated with R-CHOP21 or R-CHOP14, excluding PMBL, with 36 deaths.

**GSE10846** (LLMPP, Affymetrix)

- Used to develop a cell-of-origin classifier (Care et al. 2013), and GSE53786 and GSE11318 share most of its sample records. It is not used as an evaluation cohort.
- GSM361239 to GSM361244 have no clinical data.

**Platforms.** GPL14951 measures 20,818 genes and GPL570 21,653. 15,647 are measured on both. After the detection filter, 14,637 genes form the ranking universe in the development cohort, and all eight Hallmark gene sets keep at least 86% of their genes.

`manifests/cohort_lineage.csv` and `manifests/comparator_provenance.csv` record where each cohort and molecular label comes from.

## Frozen plans

`reports/signature_pilot_plan.md` and `reports/dup_scan_plan.md` were committed before the searches and downloads they describe (commits `86d1b9b` and `3655628`). They have not been edited since. They refer to this folder by its earlier name, `route1/`, and `dup_scan_plan.md` cites `O-089`, which is `reports/overlap_findings_2026-09-30.md`.

## Open items

- The OS time origin for GSE181063 is not documented at field level.
- The classifier and version behind GSE181063's `pred_combine` subtype labels are not confirmed.
- Data-use terms for the GEO series have not been formally reviewed. See `reports/data_use_terms.md`.
