"""Characterise the expression platforms and measure gene-set coverage.

Compares Illumina WG-DASL HT v4 (GPL14951, GSE181063) with Affymetrix
HG-U133 Plus 2.0 (GPL570, the external cohorts). Only the two platform
annotation tables and the MSigDB gene sets are read, so the gene universe is
fixed before any expression matrix is opened.

Probe-to-gene rule, applied identically to both platforms:

* A probe maps to a gene only if its annotation names exactly one gene symbol.
  Probes naming several genes are excluded.
* A gene is measured on a platform if at least one such probe maps to it. How
  several probes collapse to one gene value is set in
  ``configs/representation.yaml``.
* Symbols are compared exactly, after upper-casing and trimming. No alias
  table is applied, so the reported overlap is a lower bound.

Usage:
    python cohort_audit/src/cohort_05_platform_coverage.py
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "cohort_audit/data/raw"
MSIG = RAW / "msigdb"
OUT_GENES = ROOT / "cohort_audit/manifests/gene_mapping.csv"
OUT_PROGRAMS = ROOT / "cohort_audit/manifests/program_gene_sets.csv"

PLATFORMS = {
    "GPL14951": RAW / "GPL14951_platform.txt",   # Illumina WG-DASL HT v4
    "GPL570": RAW / "GPL570_platform.txt",       # Affymetrix HG-U133 Plus 2.0
}

# Candidate gene-symbol columns, most specific first. The column used for each
# platform is printed.
SYMBOL_COLUMNS = ["Gene Symbol", "Symbol", "GENE_SYMBOL", "ILMN_Gene",
                  "Gene symbol", "gene_symbol"]

# Gene set name -> MSigDB Hallmark set. Hallmark sets are curated across many
# tissues and none was derived from a DLBCL cohort used here. DLBCL signatures
# such as Rosenwald 2002 and Lenz 2008 were derived on LLMPP data, which
# overlaps GSE10846, so they are not used as gene sets.
PROGRAMS = {
    "hallmark_e2f_targets": "HALLMARK_E2F_TARGETS",
    "hallmark_myc_targets_v1": "HALLMARK_MYC_TARGETS_V1",
    "hallmark_tnfa_signaling_via_nfkb": "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "hallmark_ifng_response": "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "hallmark_emt": "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "hallmark_angiogenesis": "HALLMARK_ANGIOGENESIS",
    "hallmark_inflammatory_response": "HALLMARK_INFLAMMATORY_RESPONSE",
    "hallmark_oxphos": "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
}

MULTI_SPLIT = re.compile(r"\s*(?:///|//|;|,)\s*")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_platform_table(path: Path) -> tuple[pd.DataFrame, dict[str, str]]:
    """Extract the SOFT platform table and the header fields around it."""
    header: dict[str, str] = {}
    rows: list[list[str]] = []
    cols: list[str] | None = None
    in_table = False
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not in_table:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                    continue
                m = re.match(r"^!(Platform_\w+) = (.*)$", line)
                if m and m.group(1) != "Platform_sample_id":
                    header.setdefault(m.group(1), m.group(2))
                continue
            if line.startswith("!platform_table_end"):
                break
            parts = line.split("\t")
            if cols is None:
                cols = parts
                continue
            # Ragged rows are common in GEO annotation dumps; pad rather than drop.
            if len(parts) < len(cols):
                parts += [""] * (len(cols) - len(parts))
            rows.append(parts[:len(cols)])
    if cols is None:
        raise ValueError(f"no platform table found in {path}")
    return pd.DataFrame(rows, columns=cols), header


def pick_symbol_column(df: pd.DataFrame) -> str:
    for c in SYMBOL_COLUMNS:
        if c in df.columns:
            return c
    raise KeyError(
        f"no gene-symbol column found; available columns: {list(df.columns)[:40]}")


def map_platform(name: str, path: Path) -> tuple[pd.DataFrame, dict]:
    """Return per-gene probe counts for one platform, plus a summary."""
    df, header = read_platform_table(path)
    sym_col = pick_symbol_column(df)
    id_col = df.columns[0]

    sym = df[sym_col].fillna("").astype(str).str.strip()
    n_total = len(df)
    n_blank = int((sym == "").sum())

    split = sym.map(lambda s: [p for p in MULTI_SPLIT.split(s) if p] if s else [])
    n_multi = int(split.map(len).gt(1).sum())

    single = split.map(lambda parts: parts[0].upper() if len(parts) == 1 else None)
    ok = single.notna()
    genes = (pd.DataFrame({"gene": single[ok], "probe": df.loc[ok, id_col]})
             .groupby("gene", as_index=False)
             .agg(n_probes=("probe", "size")))

    summary = {
        "platform": name,
        "title": header.get("Platform_title", ""),
        "technology": header.get("Platform_technology", ""),
        "last_update": header.get("Platform_last_update_date", ""),
        "symbol_column": sym_col,
        "probes_total": n_total,
        "probes_blank_symbol": n_blank,
        "probes_multi_mapping_excluded": n_multi,
        "probes_usable": int(ok.sum()),
        "genes_measured": len(genes),
        "sha256": sha256(path),
    }
    return genes, summary


def load_programs() -> pd.DataFrame:
    rows = []
    for prog, setname in PROGRAMS.items():
        path = MSIG / f"{setname}.json"
        payload = json.loads(path.read_text(encoding="utf-8"))
        meta = payload[setname]
        for g in meta["geneSymbols"]:
            rows.append({
                "program": prog,
                "gene_set": setname,
                "systematic_name": meta.get("systematicName", ""),
                "collection": meta.get("collection", ""),
                "pmid": meta.get("pmid", ""),
                "source_sha256": sha256(path)[:16],
                "gene": g.strip().upper(),
            })
    return pd.DataFrame(rows)


def main() -> int:
    missing = [n for n, p in PLATFORMS.items() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"platform annotation not downloaded: {missing}")

    per_platform, summaries = {}, []
    for name, path in PLATFORMS.items():
        genes, summary = map_platform(name, path)
        per_platform[name] = genes
        summaries.append(summary)

    bar = "=" * 78
    print(bar); print("PLATFORM ANNOTATION"); print(bar)
    for s in summaries:
        print(f"\n{s['platform']} — {s['title']}")
        print(f"  technology       {s['technology']}")
        print(f"  annotation dated {s['last_update']}")
        print(f"  symbol column    {s['symbol_column']!r}")
        print(f"  probes total     {s['probes_total']:,}")
        print(f"    blank symbol   {s['probes_blank_symbol']:,}")
        print(f"    multi-mapping  {s['probes_multi_mapping_excluded']:,}  (excluded)")
        print(f"    usable         {s['probes_usable']:,}")
        print(f"  GENES MEASURED   {s['genes_measured']:,}")

    a, b = per_platform["GPL14951"], per_platform["GPL570"]
    sa, sb = set(a.gene), set(b.gene)
    shared = sa & sb
    print()
    print(bar); print("CROSS-PLATFORM GENE OVERLAP  (lower bound: no alias resolution)")
    print(bar)
    print(f"  GPL14951 only   {len(sa - sb):,}")
    print(f"  GPL570 only     {len(sb - sa):,}")
    print(f"  SHARED          {len(shared):,}")
    print(f"  shared / GPL14951 = {len(shared) / len(sa):.1%}")

    # Per-gene manifest across both platforms.
    gm = (a.rename(columns={"n_probes": "n_probes_GPL14951"})
          .merge(b.rename(columns={"n_probes": "n_probes_GPL570"}),
                 on="gene", how="outer")
          .fillna({"n_probes_GPL14951": 0, "n_probes_GPL570": 0}))
    gm["on_GPL14951"] = gm.n_probes_GPL14951 > 0
    gm["on_GPL570"] = gm.n_probes_GPL570 > 0
    gm["shared"] = gm.on_GPL14951 & gm.on_GPL570

    progs = load_programs()
    progs["on_GPL14951"] = progs.gene.isin(sa)
    progs["on_GPL570"] = progs.gene.isin(sb)
    progs["shared"] = progs.on_GPL14951 & progs.on_GPL570
    gm["in_any_program"] = gm.gene.isin(set(progs.gene))

    print()
    print(bar); print("PROGRAM COVERAGE — this is the platform-robustness premise")
    print(bar)
    cov = (progs.groupby(["program", "gene_set", "systematic_name"])
           .agg(genes=("gene", "size"),
                on_dev=("on_GPL14951", "sum"),
                on_ext=("on_GPL570", "sum"),
                shared=("shared", "sum"))
           .reset_index())
    cov["dev_pct"] = (cov.on_dev / cov.genes * 100).round(1)
    cov["shared_pct"] = (cov.shared / cov.genes * 100).round(1)
    # Program genes measured on the development platform but not on GPL570.
    cov["lost_moving_to_ext"] = cov.on_dev - cov.shared
    print(cov[["program", "genes", "on_dev", "dev_pct", "shared", "shared_pct",
               "lost_moving_to_ext"]].to_string(index=False))

    OUT_GENES.parent.mkdir(parents=True, exist_ok=True)
    gm.to_csv(OUT_GENES, index=False)
    progs.to_csv(OUT_PROGRAMS, index=False)
    pd.DataFrame(summaries).to_csv(
        ROOT / "cohort_audit/manifests/platform_summary.csv", index=False)
    print()
    print(f"wrote {OUT_GENES.relative_to(ROOT)}  ({len(gm):,} genes)")
    print(f"wrote {OUT_PROGRAMS.relative_to(ROOT)}  ({len(progs):,} program-gene rows)")
    print(f"wrote cohort_audit/manifests/platform_summary.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
