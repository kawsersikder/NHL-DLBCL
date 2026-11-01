# Decision log

Append-only, newest first. Each entry is dated before any run it affects.
Entries D-001 to D-007 concerned an earlier study design and are not
included here.

---

## 2026-09-30: D-009 · Run the expression-level duplicate scan locally, not on Kaggle

**Decision (Kawser Sikder, 2026-09-30):** run the outcome-blind duplicate scan
(`dup_scan_plan.md`) on the Windows workstation.

**This departs from the 2026-08-23 project rule** that all compute runs on
Kaggle. It is recorded rather than silent. Grounds:

- **The compute is light:** pairwise correlations over about 4,000 samples.
- **It avoids a data-governance problem.** The data-use terms for these GEO
  series are still unchecked (an open blocker for this study). Kaggle would require
  uploading the matrices first. Running locally needs no upload.
- **It is outcome-blind by construction.** Only the expression tables are
  parsed.

Provenance is kept by recording the SHA-256 of every downloaded matrix and the
local Python and numpy versions in the scan output.

**Scope of the exception:** this scan only. It sets no precedent for
outcome-reading analyses, whose compute location stays a separate decision.

---

## 2026-09-30: D-008 · Study 2 re-scoped to a pre-registered audit of published DLBCL prognostic signatures

**Decision (Kawser Sikder, 2026-09-30):** the primary question changes from
*"do eight fixed Hallmark program scores add prognostic information beyond
IPI?"* to:

> Across published DLBCL prognostic gene-expression signatures, how many add
> discrimination beyond IPI in independent, endpoint-verified cohorts, and how
> many beat size-matched random gene sets?

**Why:** the old question has prior art. Hong, Kahl & Gray, *Blood* 2013
(PMID 23160463) tested 3 published signatures in 2 cohorts and found "little
added value". The expected answer was on record, which made rigour the only
contribution. The random-gene-set control (Venet et al., *PLoS Comput Biol*
2011;7:e1002240) returned 0 PubMed records in lymphoma on 2026-09-30.

**Why this is legitimate now and would not be later.** State of outcome access
at the time of this entry, verified against the scripts:

- Outcome fields **have** been read, for endpoint and eligibility auditing only:
  - GSE181063 reverse-KM follow-up (`phase1_identity_endpoint.py`,
    `phase3R_population.py`);
  - GSE31312 date-vs-released-OS reconciliation and death counts (WP1);
  - one QC-variable check (`qc_fail` vs death, "no strong association observed").
- **No expression-derived score has been associated with any outcome.** No
  signature, program, or model has been fitted or evaluated against survival.
  The Hallmark programs were frozen but never scored against outcome.

The question is therefore changed without knowledge of how any candidate
predictor behaves.

**What carries over unchanged:**
- population and identity work (301 / 265 primary on GSE181063);
- the WP1 verified GSE31312 endpoint;
- cohort lineage tracing;
- the probe→gene transform order and allowed universe (14,637 genes);
- the R0 IPI baseline;
- the synthetic test harness, where S4 (ties) still needs a real Breslow-vs-Efron comparison;
- the session contract.

**What changes:**
- The eight Hallmark programs become **one arm** of the audit, not the primary
  question.
- New arms: R0 + each published signature; R0 + size-matched random gene sets.
- New primary estimand: the fraction of eligible signature × cohort pairs whose
  paired ΔC over R0 exceeds the size-matched random-set 95th percentile.
- New artifact: a signature registry with verbatim gene lists and a
  **lineage matrix**. A signature is never evaluated on a cohort that touched
  its development.
- The protocol v2 draft is **superseded**. It was never signed or
  frozen.

**What does not change:**
- GSE181063's OS time origin remains UNRESOLVED and blocks that cohort; the
  depositor request is still needed.
- Data-use terms are still unchecked.
- The GSE31312 vs GSE87371 final-test question now matters less, because in an
  audit every eligible cohort is an evaluation cohort. It still needs deciding
  in the protocol.

**First step:** a feasibility pilot on a deterministic sample of the literature
(signature extractability, lineage, surviving pairs) before a protocol is
drafted. The pilot reads papers only. It opens no expression or outcome data.

