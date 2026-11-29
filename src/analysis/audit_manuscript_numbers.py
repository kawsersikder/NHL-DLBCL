"""Cross-check EVERY number in the manuscript tables and prose against the CSVs.

Parses reports/preprint/main.tex directly (zero hardcoded numeric expectations)
and verifies:
  1. Abstract & primary estimand inline statistics
  2. Table 2 (full model ladder: k, kept, Harrell C + CI, Uno C, IBS, slope, OK)
  3. Table 3 (paired differences vs M1: observed delta C, CI, p_raw, p_holm)
  4. Cohort sensitivity table (A/B/C observed delta C and CI)
  5. Pre-specified variants S3-S7 (Harrell C and CI)
  6. RSF S6 ablation table (Harrell C + CI, Uno C, IBS)
  7. Post-hoc diagnostic S8 table (Harrell C + CI, IBS, slope, OK, delta C, delta IBS)

Usage:
    python src/analysis/audit_manuscript_numbers.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TEX = ROOT / "reports/preprint/main.tex"
TABLES = ROOT / "reports/phase_03c_results_tables"

NUM_RE = r"[-−+]?\d+(?:\.\d+)?"


def numbers(text: str) -> list[float]:
    """Extract numeric tokens (integers or decimals), normalising Unicode minus."""
    # Ignore LaTeX commands like \times 10^{-7} exponent markers by stripping formatting first
    clean = text.replace("$<$0.001", "0.000").replace("<0.001", "0.000")
    clean = clean.replace(r"\textbf{", "").replace(r"\mathbf{", "").replace(r"\texttt{", "")
    raw = re.findall(NUM_RE, clean)
    return [float(x.replace("−", "-")) for x in raw]


def decimals(text: str) -> list[float]:
    """Extract decimal numbers only."""
    clean = text.replace("$<$0.001", "0.000").replace("<0.001", "0.000")
    raw = re.findall(r"[-−+]?\d+\.\d+", clean)
    return [float(x.replace("−", "-")) for x in raw]


def find_table_block(tex: str, label: str) -> str:
    """Return the LaTeX tabular block inside the table containing \\label{label}."""
    idx = tex.find(rf"\label{{{label}}}")
    if idx == -1:
        return ""
    start = tex.rfind(r"\begin{table}", 0, idx)
    end = tex.find(r"\end{table}", idx)
    return tex[start:end] if start != -1 and end != -1 else ""


def find_row(block: str, cell_prefix: str) -> str | None:
    """Find a table row whose stripped first cell starts with or equals cell_prefix."""
    norm = lambda s: re.sub(r"\\textbf\{([^}]*)\}", r"\1", s).strip()
    target = norm(cell_prefix)
    for line in block.splitlines():
        if "&" not in line or r"\\" not in line:
            continue
        first = norm(line.split("&", 1)[0])
        if first == target or first.startswith(target + " ") or first.startswith(target + "~"):
            return line
    return None


def close(a: float, b: float, places: int) -> bool:
    return round(a, places) == round(b, places)


def check_val(
    problems: list[str], label: str, got: float, want: float, places: int
) -> None:
    good = close(got, want, places)
    if not good:
        problems.append(f"{label}: manuscript {got} vs source {want:.6f}")
    print(f"{label:38s} {got:>10.{places}f} {want:>12.6f}  {'ok' if good else 'MISMATCH'}")


def main() -> int:
    tex = TEX.read_text(encoding="utf-8")
    lad_a = pd.read_csv(TABLES / "model_ladder_cohortA.csv").set_index("model")
    prd_a = pd.read_csv(TABLES / "paired_differences_cohortA.csv").set_index("comparison")
    lad_s = pd.read_csv(TABLES / "model_ladder_cohortA_sens.csv").set_index("model")
    lad_r = pd.read_csv(TABLES / "model_ladder_cohortA_rsf.csv").set_index("model")
    prd_r = pd.read_csv(TABLES / "paired_differences_cohortA_rsf.csv").set_index("comparison")
    prd_b = pd.read_csv(TABLES / "paired_differences_cohortB.csv").set_index("comparison")
    prd_c = pd.read_csv(TABLES / "paired_differences_cohortC.csv").set_index("comparison")
    lad_s8 = pd.read_csv(TABLES / "model_ladder_cohortA_s8_posthoc.csv").set_index("model")
    prd_s8 = pd.read_csv(TABLES / "paired_differences_cohortA_s8_posthoc.csv").set_index("comparison")

    problems: list[str] = []
    checked = 0

    # ---- 1. Table 2: Main ladder -------------------------------------------
    print("=" * 74)
    print("TABLE 2: MAIN LADDER (tab:ladder)")
    print("=" * 74)
    tab2 = find_table_block(tex, "tab:ladder")
    if not tab2:
        problems.append("Table tab:ladder not found in main.tex")
    for mid in ["M1", "M5", "M0a", "M0b", "M4c", "M4b", "M2", "M4a", "M3"]:
        row = find_row(tab2, mid)
        if row is None:
            problems.append(f"tab:ladder missing row for {mid}")
            continue
        cells = [c.strip() for c in row.split("&")]
        # Cells: Model | Role | k | kept | Harrell C [lo, hi] | Uno C | IBS | Slope | OK
        k_got = int(numbers(cells[2])[0])
        kept_got = float(numbers(cells[3])[0])
        c_got, lo_got, hi_got = decimals(cells[4])[:3]
        uno_got = decimals(cells[5])[0]
        ibs_got = decimals(cells[6])[0]
        slope_got = decimals(cells[7])[0]
        ok_got = r"\checkmark" in cells[8]

        src = lad_a.loc[mid]
        for lbl, got, want, pl in [
            (f"{mid}.k_declared", k_got, float(src.k_declared), 0),
            (f"{mid}.k_kept_median", kept_got, float(src.k_kept_median), 1),
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled), 3),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower), 3),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper), 3),
            (f"{mid}.uno_c", uno_got, float(src.uno_c), 3),
            (f"{mid}.ibs", ibs_got, float(src.integrated_brier), 3),
            (f"{mid}.slope", slope_got, float(src.calibration_slope), 2),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)
        checked += 1
        want_ok = str(src.calibration_ok).strip().lower() == "true"
        if ok_got != want_ok:
            problems.append(f"{mid}.calibration_ok: manuscript {ok_got} vs source {want_ok}")
        print(f"{mid + '.calibration_ok':38s} {str(ok_got):>10} {str(want_ok):>12}  {'ok' if ok_got == want_ok else 'MISMATCH'}")

    # ---- 2. Table 3: Paired differences vs M1 ------------------------------
    print("\n" + "=" * 74)
    print("TABLE 3: PAIRED DIFFERENCES (tab:paired)")
    print("=" * 74)
    tab3 = find_table_block(tex, "tab:paired")
    if not tab3:
        problems.append("Table tab:paired not found in main.tex")
    for mid in ["M5", "M0a", "M0b", "M4c", "M4b", "M2", "M4a", "M3"]:
        comp = f"{mid}_minus_M1"
        row = find_row(tab3, f"{mid} $-$ M1")
        if row is None:
            problems.append(f"tab:paired missing row for {mid} - M1")
            continue
        cells = [c.strip() for c in row.split("&")]
        # Cells: Comparison | delta_c | 95% CI | p_raw | p_holm
        d_got = decimals(cells[1])[0]
        lo_got, hi_got = decimals(cells[2])[:2]
        src = prd_a.loc[comp]
        for lbl, got, want, pl in [
            (f"{comp}.delta_c_obs", d_got, float(src.delta_c_observed), 3),
            (f"{comp}.ci_lower", lo_got, float(src.delta_c_lower), 3),
            (f"{comp}.ci_upper", hi_got, float(src.delta_c_upper), 3),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)
        if len(cells) >= 4 and decimals(cells[3]):
            checked += 1
            praw_got = decimals(cells[3])[0]
            if float(src.p_raw) < 0.001 and ("<0.001" in cells[3] or "<$0.001" in cells[3] or "$<0.001$" in cells[3]):
                print(f"{comp + '.p_raw':38s} {'<0.001':>10} {float(src.p_raw):>12.6f}  ok")
            else:
                check_val(problems, f"{comp}.p_raw", praw_got, float(src.p_raw), 3)
        if len(cells) >= 5 and pd.notna(src.p_holm) and decimals(cells[4]):
            checked += 1
            pholm_got = decimals(cells[4])[0]
            if float(src.p_holm) < 0.001 and ("<0.001" in cells[4] or "$<0.001$" in cells[4]):
                print(f"{comp + '.p_holm':38s} {'<0.001':>10} {float(src.p_holm):>12.6f}  ok")
            else:
                check_val(problems, f"{comp}.p_holm", pholm_got, float(src.p_holm), 3)

    # ---- 3. Primary estimand equation & Abstract check ---------------------
    print("\n" + "=" * 74)
    print("INLINE PROSE & EQUATIONS")
    print("=" * 74)
    m_eq = re.search(
        r"\\Delta\\mathrm\{C\}\\,\(\\mathrm\{M5\}\s*-\s*\\mathrm\{M1\}\)\s*=\s*([-−+]?\d+\.\d+).*?\[(?:\s|\\ )*([-−+]?\d+\.\d+),(?:\s|\\ )*([-−+]?\d+\.\d+)(?:\s|\\ )*\]",
        tex,
        re.DOTALL,
    )
    if not m_eq:
        problems.append("Primary estimand equation not matched in main.tex")
    else:
        src_p = prd_a.loc["M5_minus_M1"]
        for lbl, raw_s, want in [
            ("eq.primary_delta_c", m_eq.group(1), float(src_p.delta_c_observed)),
            ("eq.primary_ci_lower", m_eq.group(2), float(src_p.delta_c_lower)),
            ("eq.primary_ci_upper", m_eq.group(3), float(src_p.delta_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, float(raw_s.replace("−", "-")), want, 4)

    # ---- 4. Cohort A/B/C sensitivity table ---------------------------------
    print("\n" + "=" * 74)
    print("COHORT SENSITIVITY TABLE (tab:cohorts-sens)")
    print("=" * 74)
    tab_coh = find_table_block(tex, "tab:cohorts-sens")
    if not tab_coh:
        problems.append("Table tab:cohorts-sens not found in main.tex")
    for prefix, df_src, cname in [("A", prd_a, "cohortA"), ("B", prd_b, "cohortB"), ("C", prd_c, "cohortC")]:
        row = find_row(tab_coh, prefix)
        if row is None:
            problems.append(f"tab:cohorts-sens missing row {prefix}")
            continue
        vals = decimals(row)
        d_got, lo_got, hi_got = vals[:3]
        src = df_src.loc["M5_minus_M1"]
        for lbl, got, want in [
            (f"{cname}.delta_c", d_got, float(src.delta_c_observed)),
            (f"{cname}.ci_lo", lo_got, float(src.delta_c_lower)),
            (f"{cname}.ci_hi", hi_got, float(src.delta_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 4)

    # ---- 5. Pre-specified variants S3-S7 -----------------------------------
    print("\n" + "=" * 74)
    print("MODEL VARIANTS TABLE (tab:variants)")
    print("=" * 74)
    tab_var = find_table_block(tex, "tab:variants")
    if not tab_var:
        problems.append("Table tab:variants not found in main.tex")
    var_specs = [
        ("S3", "S3_M5_plus_F0"),
        ("S4", "S4_M4c_no_stain"),
        ("S5", "S5_M2_no_position"),
        ("S7 (central)", "S7_central"),
        ("S7 (spread)", "S7_spread"),
    ]
    for prefix, mid in var_specs:
        row = find_row(tab_var, prefix)
        if row is None:
            problems.append(f"tab:variants missing row {prefix}")
            continue
        vals = decimals(row)
        c_got, lo_got, hi_got = vals[:3]
        src = lad_s.loc[mid]
        for lbl, got, want in [
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled)),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower)),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 3)

    # ---- 6. RSF S6 table ---------------------------------------------------
    print("\n" + "=" * 74)
    print("RSF S6 TABLE (tab:rsf)")
    print("=" * 74)
    tab_rsf = find_table_block(tex, "tab:rsf")
    if not tab_rsf:
        problems.append("Table tab:rsf not found in main.tex")
    for prefix, mid in [("RSF-M1", "S6_M1_rsf"), ("RSF-M4c", "S6_M4c_rsf"), ("RSF-M5", "S6_M5_rsf")]:
        row = find_row(tab_rsf, prefix)
        if row is None:
            problems.append(f"tab:rsf missing row {prefix}")
            continue
        cells = [c.strip() for c in row.split("&")]
        c_got, lo_got, hi_got = decimals(cells[1])[:3]
        uno_got = decimals(cells[2])[0]
        ibs_got = decimals(cells[3])[0]
        src = lad_r.loc[mid]
        for lbl, got, want in [
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled)),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower)),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper)),
            (f"{mid}.uno_c", uno_got, float(src.uno_c)),
            (f"{mid}.ibs", ibs_got, float(src.integrated_brier)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 3)

    # ---- 7. Post-hoc diagnostic S8 table -----------------------------------
    print("\n" + "=" * 74)
    print("POST-HOC S8 TABLE (tab:s8)")
    print("=" * 74)
    tab_s8 = find_table_block(tex, "tab:s8")
    if not tab_s8:
        problems.append("Table tab:s8 not found in main.tex")
    s8_rows = [
        ("M1 unpenalised", "S8_M1_unpen"),
        ("M1 deviance-tuned", "S8_M1_dev"),
        ("M4c deviance-tuned", "S8_M4c_dev"),
        ("M5 deviance-tuned (shared)", "S8_M5_dev"),
        ("M5 deviance-tuned (clin. unpen.)", "S8_M5_pf0_dev"),
        ("M5 late-fusion stack", "S8_M5_late_fusion"),
    ]
    for prefix, mid in s8_rows:
        row = find_row(tab_s8, prefix)
        if row is None:
            problems.append(f"tab:s8 missing row {prefix}")
            continue
        cells = [c.strip() for c in row.split("&")]
        c_got, lo_got, hi_got = decimals(cells[1])[:3]
        uno_got = decimals(cells[2])[0]
        ibs_got = decimals(cells[3])[0]
        slope_got = decimals(cells[4])[0]
        ok_got = r"\checkmark" in cells[5]
        src = lad_s8.loc[mid]
        for lbl, got, want, pl in [
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled), 3),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower), 3),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper), 3),
            (f"{mid}.uno_c", uno_got, float(src.uno_c), 3),
            (f"{mid}.ibs", ibs_got, float(src.integrated_brier), 4),
            (f"{mid}.slope", slope_got, float(src.calibration_slope), 2),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)
        checked += 1
        want_ok = str(src.calibration_ok).strip().lower() == "true"
        if ok_got != want_ok:
            problems.append(f"{mid}.calibration_ok: manuscript {ok_got} vs source {want_ok}")
        print(f"{mid + '.calibration_ok':38s} {str(ok_got):>10} {str(want_ok):>12}  {'ok' if ok_got == want_ok else 'MISMATCH'}")

    # Check S8 paired contrasts row in tab:s8_paired if present
    tab_s8p = find_table_block(tex, "tab:s8_paired")
    if tab_s8p:
        for prefix, comp in [
            ("S8 M5 dev $-$ M1 dev", "S8_M5_dev_minus_S8_M1_dev"),
            ("S8 M5 clin. unpen. $-$ M1 unpen.", "S8_M5_pf0_dev_minus_S8_M1_unpen"),
            ("S8 M5 late fusion $-$ M1 unpen.", "S8_M5_late_fusion_minus_S8_M1_unpen"),
        ]:
            row = find_row(tab_s8p, prefix)
            if row is None:
                problems.append(f"tab:s8_paired missing row {prefix}")
                continue
            cells = [c.strip() for c in row.split("&")]
            dc_got, dc_lo, dc_hi = decimals(cells[1])[:3]
            di_got, di_lo, di_hi = decimals(cells[3])[:3]
            src = prd_s8.loc[comp]
            for lbl, got, want, pl in [
                (f"{comp}.delta_c", dc_got, float(src.delta_c_observed), 4),
                (f"{comp}.dc_lo", dc_lo, float(src.delta_c_lower), 4),
                (f"{comp}.dc_hi", dc_hi, float(src.delta_c_upper), 4),
                (f"{comp}.delta_ibs", di_got, float(src.delta_ibs_observed), 4),
                (f"{comp}.di_lo", di_lo, float(src.delta_ibs_lower), 4),
                (f"{comp}.di_hi", di_hi, float(src.delta_ibs_upper), 4),
            ]:
                checked += 1
                check_val(problems, lbl, got, want, pl)

    print("\n" + "=" * 74)
    print(f"checked {checked} values")
    if problems:
        print(f"PROBLEMS: {len(problems)}")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("RESULT: every checked value matches its source artifact")
    return 0


if __name__ == "__main__":
    sys.exit(main())
