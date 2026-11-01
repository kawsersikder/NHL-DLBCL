# Data use and redistribution

**Status:** the terms of use for the GEO series used here have not been formally reviewed. This note records what the records state and the rules followed in the meantime.

## What was downloaded

- GEO sample metadata (`targ=gsm&form=text&view=brief`) for the series listed in `manifests/cohort_lineage.csv` and the duplicate-scan inputs.
- GEO platform annotation for GPL14951 and GPL570.
- The GSE181063 expression file `GSE181063_RawData.txt.gz`.
- The GSE31312 supplementary clinical PDF.
- Series matrices for the expression duplicate scan (listed with hashes in `manifests/dup_scan_inputs.csv`).
- Open-access full texts and abstracts from PMC and PubMed, and MSigDB gene-set definitions.

None of these is redistributed in this repository. Raw files stay in the untracked `data/raw/` folder and are identified by source and SHA-256.

## What the records state

The GEO series and sample records contain no licence field, no data-use restriction and no controlled-access flag. GSE181063 links to BioProject PRJNA750740.

Sha et al. 2015 note that HMDS local cases and re-analysed clinical-trial data were covered by separate ethics approvals, so trial-derived series (such as GSE87371) may carry their own governance.

## Rules followed

1. Source expression data and platform files are not re-hosted.
2. Outputs cite the accession and its publications. For GSE181063 these are Painter et al. 2019 (PMID 30408148) and Lacy et al. 2020 (PMID 32187361).
3. Published files are derived tables: eligibility, identity and linkage manifests, gene-set definitions and coverage, and summary results. No expression matrix is published.
4. GSE31312 tables with per-case calendar dates are not published.
5. No attempt is made to re-identify patients or to link unidentified GSE181063 samples to outside records.

## Not yet checked

- NCBI's general GEO terms, and any series-specific terms.
- Whether republishing per-sample GEO metadata fields (`data/metadata/gse181063_samples.csv`, the `population_*.csv` manifests) is permitted. These fields are already public on GEO.
- Governance of the LYSA trial data in GSE87371.
- Terms attached to the GSE31312 supplementary PDF.
