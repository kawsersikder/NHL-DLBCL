"""Audit the external candidate cohorts and write the cohort catalog.

For GSE31312, GSE10846 and GSE87371 this records the patient key, outcome
fields, clinical predictors and treatment, and counts samples and events after
a treatment-matched, disease-scoped filter.

Facts the assertions protect:

1. GSE31312 has no outcome or clinical fields in its GEO sample records. Its
   clinical data are in the series supplementary PDF, which
   ``cohort_03_gse31312_extract.py`` parses and links to 470 GEO samples.
2. GSE10846's six accessions without clinical data are GSM361239 to
   GSM361244. The 420 deposited samples are 414 annotated plus these six.
3. GSE87371 codes overall survival as ``cens_os = 0`` for death and ``1``
   otherwise, as documented in its sample descriptions. This is the reverse of
   ``os_status`` in GSE181063. Its ``ID`` field is documented as a sample ID,
   and it reports the composite IPI score but not the five IPI components.

Time units differ (GSE10846 in years, GSE87371 in months) and are not
harmonised here.

Usage:
    python cohort_audit/src/cohort_02_external_cohorts.py
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "cohort_audit/data/raw"
OUT = ROOT / "cohort_audit/manifests/cohort_catalog.csv"


def parse(path: Path) -> pd.DataFrame:
    """One row per sample. ``Clinical info`` sub-keys are flattened to ci_*."""
    rows = []
    for block in path.read_text(encoding="utf-8", errors="replace").split(
            "^SAMPLE = ")[1:]:
        rec = {"gsm": block.split("\n", 1)[0].strip()}
        for key, val in re.findall(
                r"^!Sample_characteristics_ch1 = ([^:]+):\s*(.*)$", block, re.M):
            key = key.strip()
            if key == "Clinical info" and ":" in val:
                sub, sv = val.split(":", 1)
                rec[f"ci_{sub.strip()}"] = sv.strip()
            elif key != "Clinical info":
                rec[key] = val.strip()
        m = re.search(r"^!Sample_platform_id = (.*)$", block, re.M)
        if m:
            rec["platform"] = m.group(1).strip()
        rows.append(rec)
    return pd.DataFrame(rows)


def audit_31312() -> dict:
    df = parse(RAW / "GSE31312_gsm_brief.txt")
    fields = [c for c in df.columns if c not in ("gsm", "platform")]
    return {
        "accession": "GSE31312", "platform": df.platform.iloc[0],
        "deposited_samples": len(df),
        "patient_key_field": "", "unique_patients": "",
        "has_os_time": False, "has_os_event": False, "has_ipi_components": False,
        "treatment_field": "", "treatment_matched_n": 0, "events_in_matched": 0,
        "time_units": "",
        "usable_from_geo_alone": False,
        "note": ("GEO sample fields are only " + "; ".join(fields) + ". "
                 "Clinical data and outcomes are in the series supplementary "
                 "PDF; 470 of its 475 cases link to GEO samples "
                 "(cohort_03_gse31312_extract.py)"),
    }


def audit_10846() -> dict:
    df = parse(RAW / "GSE10846_gsm_brief.txt")
    orphans = sorted(df.loc[df["ci_Chemotherapy"] == "NA", "gsm"])
    assert orphans == ["GSM361239", "GSM361240", "GSM361241", "GSM361242",
                       "GSM361243", "GSM361244"], \
        f"the 6 unannotated accessions changed: {orphans}"
    r = df[df["ci_Chemotherapy"] == "R-CHOP-Like Regimen"]
    return {
        "accession": "GSE10846", "platform": df.platform.iloc[0],
        "deposited_samples": len(df),
        "patient_key_field": "Individual",
        "unique_patients": int(df.loc[df["Individual"] != "NA",
                                      "Individual"].nunique()),
        "has_os_time": True, "has_os_event": True, "has_ipi_components": True,
        "treatment_field": "Clinical info: Chemotherapy",
        "treatment_matched_n": len(r),
        "events_in_matched": int((r["ci_Follow up status"] == "DEAD").sum()),
        "time_units": "years",
        "usable_from_geo_alone": True,
        "note": ("R-CHOP-Like 233 / CHOP-Like 181 / NA 6 "
                 "(the NA 6 are GSM361239-GSM361244, no clinical data). "
                 "Used to develop a cell-of-origin classifier (Care et al. "
                 "2013, PMC3570548), so not independent for COO comparisons"),
    }


def audit_87371() -> dict:
    df = parse(RAW / "GSE87371_gsm_brief.txt")
    t = pd.to_numeric(df["os_time"], errors="coerce")
    # Documented coding: cens_os == "0" is an OS event. Check it against the
    # data as well: deaths should have shorter observed times.
    med0 = t[df.cens_os == "0"].median()
    med1 = t[df.cens_os == "1"].median()
    assert med0 < med1, (
        "GSE87371 cens_os coding assumption broken: expected cens_os=0 (deaths) "
        f"to have shorter median OS, got {med0:.1f} vs {med1:.1f}")
    sub = df[(df.treatment.isin(["R-CHOP21", "R-CHOP14"])) & (df.coo != "PMBL")]
    return {
        "accession": "GSE87371", "platform": df.platform.iloc[0],
        "deposited_samples": len(df),
        # ID is documented as a sample ID, so patient identity is not
        # established and no patient count is reported.
        "patient_key_field": "", "unique_patients": "",
        "has_os_time": True, "has_os_event": True, "has_ipi_components": False,
        "treatment_field": "treatment",
        "treatment_matched_n": len(sub),
        "events_in_matched": int((sub.cens_os == "0").sum()),
        "time_units": "months",
        "usable_from_geo_alone": True,
        "note": ("cens_os: 0 = death, 1 = censored (documented). ID is a "
                 "sample ID. Composite IPI only; ECOG, LDH and extranodal "
                 "count are not released. "
                 "Treatments R-CHOP21 76 / R-ACVBP+Conso 73 / R-CHOP14 33 / "
                 "ACVBP 17 / R-Mini-CHOP21 13 / R-ACVBP+ASCT 11; "
                 "coo includes 20 PMBL, which are excluded. IPI score has no "
                 "missing values"),
    }


def main() -> int:
    rows = [audit_31312(), audit_10846(), audit_87371()]
    cat = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    cat.to_csv(OUT, index=False)
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(cat.drop(columns=["note"]).to_string(index=False))
    print()
    for r in rows:
        print(f"{r['accession']}: {r['note']}")
    print()
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
