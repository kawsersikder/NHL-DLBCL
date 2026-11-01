# GSE31312 clinical supplement: extraction and endpoint check

**Date:** 2026-09-11
**Scripts:** `cohort_audit/src/cohort_03_gse31312_extract.py`, `cohort_audit/src/cohort_04_gse31312_reconcile.py`
**Source:** `GSE31312_Microarray_and_clinical_data_DLBCL_475_cases_PMID_22437443.pdf.gz`, a GEO series supplementary file (SHA-256 of the gzip file `f905c7ba4517df7dfc1d38f8cba91c3b89251487085194637a7bad6b62c34128`; of the PDF `ac7599977a55e57a51889add5914ca4f76c971565dc37335ddd9af319beb8857`)

## Summary

The GSE31312 sample records in GEO carry no clinical fields, but the series supplementary PDF does. It covers 475 cases, 470 of which link to GEO samples. OS derived from the diagnosis and death or last follow-up dates reproduces the released OS for all 475 cases within 0.10 months (median absolute difference 0.0003 months). The released OS is therefore measured from diagnosis.

No model was fitted and no expression data were used.

## 1. Extraction

The PDF holds two tables. Table 1 (pages 0 to 8) has demographics, IPI components, response and dates. Table 2 (pages 9 to 17) has the death date, censoring flags, PFS and OS, five IHC markers, subtype calls and the GEO sample ID. They are joined only on `Case #`.

| Check | Table 1 | Table 2 |
|---|---|---|
| Rows | 475 | 475 |
| Unique case numbers | 475 | 475 |
| Duplicates | 0 | 0 |
| Gaps in 1 to 475 | none | none |
| Rows per page | 55, then 56 on seven pages, then 28 | same |

The join is one-to-one, with no unmatched rows on either side.

**Two PDF engines agree.** pypdf and PyMuPDF were compared on the tokens of each page, since they split lines differently. They differ by 21 tokens in total, all in the two header rows.

**Flagged rows.** Cases 210 and 337 have an empty `Bulky code` cell in the PDF. The parser detected the resulting field shift, and the field is recorded as missing. 303 rows carry two dates rather than three; section 3 resolves them. Flagged rows are listed with page numbers in `gse31312_extraction_discrepancies.csv`, which is not tracked because it contains calendar dates.

## 2. Linkage to GEO

The supplement's `GEO Depository #` column has the form `DLBCL GEP data N####`, the same as the GEO sample titles.

| | Count |
|---|---:|
| Supplement case IDs | 475 |
| GEO sample IDs | 498 |
| Linked | 470 |
| Supplement only | 5 (N0053, N0109, N0172, N0241, N0268) |
| GEO only | 28 |

Each linked sample ID and GEO accession is unique. Unmatched records are listed, not matched approximately.

The supplement does not say whether each case number is one patient or whether any patient has more than one biopsy.

## 3. Endpoint

**Event coding.** A death date is present for 172 cases, and all 172 have `OScensor = 0`. None of the 303 cases without a death date has `OScensor = 0`. So `OScensor = 0` means death, and `death = 1 − OScensor`.

**Dates.** The tolerance was fixed at 0.10 months (about 3 days) before any comparison, from the precision of the source. In all 303 two-date rows, the second date reproduces the released OS within tolerance, so it is the last follow-up or death date.

**Time origin.** OS from diagnosis to death or last follow-up matches the released OS for 475 of 475 cases.

| Check | Count |
|---|---:|
| Negative OS | 0 |
| Same-day diagnosis and endpoint | 0 |
| Last follow-up after the recorded death date | 1 (kept, flagged) |
| Death date present but `OScensor = 1` | 0 |

## 4. Counts

| | Cases | Deaths |
|---|---:|---:|
| Linked to GEO | 470 | 170 |
| Linked, with an IPI score | 424 | 155 |

These are counts before treatment and disease eligibility rules are applied.

## 5. Not yet established

- Whether each case number is a distinct patient.
- Individual treatment and disease eligibility, which must come from the source publication rather than the consortium name.
- The reason the 5 supplement-only and 28 GEO-only records do not link.
