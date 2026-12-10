"""Cross-check EVERY number in the manuscript and supplement against CSV/JSON artifacts.

Parses reports/preprint/main.tex and reports/preprint/supplementary_tables.tex
directly (zero hardcoded numeric expectations) and verifies:
  1. Zero TeX (---) or Unicode em-dashes in main.tex & supplementary_tables.tex
  2. Table 2 (main ladder: k, kept, Harrell C + CI, Uno C, IBS, slope, OK)
  3. Table 3 (paired differences vs M1: observed delta C, CI, p_raw, p_holm)
  4. Abstract, primary equation, and key inline prose (AUC, S8, RSF, Cohorts B/C)
  5. Cohort sensitivity table (A/B/C), S3-S7 variants, RSF S6, post-hoc S8
  6. New Table 4 (S9 foundation models vs handcrafted vs M1) & MDE prose thresholds
  7. New Table 5 (5-step M2 leakage decomposition)
  8. Supporting Information tables (O/E, S8, S9 15-row, MDE empirical + Monte Carlo)

Usage:
    python src/analysis/audit_manuscript_numbers.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TEX = ROOT / "reports/preprint/main.tex"
TABLES = ROOT / "reports/phase_03c_results_tables"

NUM_RE = r"[-−+]?\d+(?:\.\d+)?"


def numbers(text: str) -> list[float]:
    clean = text.replace("$<$0.001", "0.000").replace("<0.001", "0.000")
    clean = clean.replace(r"\textbf{", "").replace(r"\mathbf{", "").replace(r"\texttt{", "")
    raw = re.findall(NUM_RE, clean)
    return [float(x.replace("−", "-")) for x in raw]


def decimals(text: str) -> list[float]:
    clean = text.replace("$<$0.001", "0.000").replace("<0.001", "0.000")
    raw = re.findall(r"[-−+]?\d+\.\d+", clean)
    return [float(x.replace("−", "-")) for x in raw]


def find_table_block(tex: str, label: str) -> str:
    idx = tex.find(rf"\label{{{label}}}")
    if idx == -1:
        return ""
    start = tex.rfind(r"\begin{table}", 0, idx)
    end = tex.find(r"\end{table}", idx)
    return tex[start:end] if start != -1 and end != -1 else ""


def find_row(block: str, cell_prefix: str) -> str | None:
    norm = lambda s: re.sub(r"\\textbf\{([^}]*)\}", r"\1", s).strip()
    target = norm(cell_prefix)
    for line in block.splitlines():
        if "&" not in line or r"\\" not in line:
            continue
        first = norm(line.split("&", 1)[0])
        if first == target or first.startswith(target + " ") or first.startswith(target + "~") or first.startswith(target + ":"):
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
    print(f"{label:42s} {got:>10.{places}f} {want:>12.6f}  {'ok' if good else 'MISMATCH'}")


def main() -> int:
    tex = TEX.read_text(encoding="utf-8")
    sup_path = ROOT / "reports/preprint/supplementary_tables.tex"
    sup_tex = sup_path.read_text(encoding="utf-8") if sup_path.exists() else ""

    lad_a = pd.read_csv(TABLES / "model_ladder_cohortA.csv").set_index("model")
    prd_a = pd.read_csv(TABLES / "paired_differences_cohortA.csv").set_index("comparison")
    lad_s = pd.read_csv(TABLES / "model_ladder_cohortA_sens.csv").set_index("model")
    lad_r = pd.read_csv(TABLES / "model_ladder_cohortA_rsf.csv").set_index("model")
    prd_r = pd.read_csv(TABLES / "paired_differences_cohortA_rsf.csv").set_index("comparison")
    prd_b = pd.read_csv(TABLES / "paired_differences_cohortB.csv").set_index("comparison")
    prd_c = pd.read_csv(TABLES / "paired_differences_cohortC.csv").set_index("comparison")
    lad_s8 = pd.read_csv(TABLES / "model_ladder_cohortA_s8_posthoc.csv").set_index("model")
    prd_s8 = pd.read_csv(TABLES / "paired_differences_cohortA_s8_posthoc.csv").set_index("comparison")

    lad_s9 = {
        fm: pd.read_csv(TABLES / f"model_ladder_cohortA_s9_{fm}.csv").set_index("model")
        for fm in ("phikon_v2", "virchow2", "uni2_h")
    }
    prd_s9 = {
        fm: pd.read_csv(TABLES / f"paired_differences_cohortA_s9_{fm}.csv").set_index("comparison")
        for fm in ("phikon_v2", "virchow2", "uni2_h")
    }
    mde_emp = pd.read_csv(TABLES / "mde_precision_empirical_cohortA.csv").set_index("contrast")
    mde_mc = pd.read_csv(TABLES / "mde_power_curve_cohortA.csv")
    mde_sum = json.loads((TABLES / "mde_precision_summary_cohortA.json").read_text(encoding="utf-8"))
    m2_decomp = pd.read_csv(TABLES / "m2_leakage_decomposition_cohortA.csv")

    problems: list[str] = []
    checked = 0

    # ---- 0. Zero-em-dash check ---------------------------------------------
    for fname, content in [("main.tex", tex), ("supplementary_tables.tex", sup_tex)]:
        if "---" in content or "\u2014" in content:
            problems.append(f"{fname} contains disallowed em-dashes (--- or \\u2014)")
        checked += 1

    # ---- 1. Table 2: Main ladder -------------------------------------------
    print("=" * 78)
    print("TABLE 2: MAIN LADDER (tab:ladder)")
    print("=" * 78)
    tab2 = find_table_block(tex, "tab:ladder")
    if not tab2:
        problems.append("Table tab:ladder not found in main.tex")
    for mid in ["M1", "M5", "M0a", "M0b", "M4c", "M4b", "M2", "M4a", "M3"]:
        row = find_row(tab2, mid)
        if row is None:
            problems.append(f"tab:ladder missing row for {mid}")
            continue
        cells = [c.strip() for c in row.split("&")]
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
        print(f"{mid + '.calibration_ok':42s} {str(ok_got):>10} {str(want_ok):>12}  {'ok' if ok_got == want_ok else 'MISMATCH'}")

    # ---- 2. Table 3: Paired differences vs M1 ------------------------------
    print("\n" + "=" * 78)
    print("TABLE 3: PAIRED DIFFERENCES (tab:paired)")
    print("=" * 78)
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
        if len(cells) < 4 or not decimals(cells[3]):
            problems.append(f"tab:paired missing parseable p_raw cell for {mid}")
        else:
            checked += 1
            praw_got = decimals(cells[3])[0]
            if float(src.p_raw) < 0.001 and "<0.001" in cells[3]:
                print(f"{comp + '.p_raw':42s} {'<0.001':>10} {float(src.p_raw):>12.6f}  ok")
            else:
                check_val(problems, f"{comp}.p_raw", praw_got, float(src.p_raw), 3)
        if pd.notna(src.p_holm):
            if len(cells) < 5 or not decimals(cells[4]):
                problems.append(f"tab:paired missing parseable p_holm cell for {mid}")
            else:
                checked += 1
                pholm_got = decimals(cells[4])[0]
                check_val(problems, f"{comp}.p_holm", pholm_got, float(src.p_holm), 3)

    # ---- 3. Abstract, inline prose & primary equation ----------------------
    print("\n" + "=" * 78)
    print("ABSTRACT, INLINE PROSE & EQUATIONS")
    print("=" * 78)
    abs_m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.DOTALL)
    if not abs_m:
        problems.append("Abstract block not found in main.tex")
    else:
        abs_txt = abs_m.group(1)
        src_p = prd_a.loc["M5_minus_M1"]
        src_s8p = prd_s8.loc["S8_M5_pf0_dev_minus_S8_M1_unpen"]
        s1 = re.search(r"Image features did not improve discrimination:.*?to\s*\$[-−+]?\d+\.\d+\$\)\.", abs_txt, re.DOTALL)
        s2 = re.search(r"The\s+clinical model reached.*?failed calibration\.", abs_txt, re.DOTALL)
        s3 = re.search(r"Post-hoc deviance diagnostics.*?fold-safe refitting\.", abs_txt, re.DOTALL)
        s4 = re.search(r"With\s+58\s+events,\s+post-hoc\s+simulated\s+power.*?pipeline\.", abs_txt, re.DOTALL)
        if not (s1 and s2 and s3 and s4):
            problems.append(f"Abstract numeric summary pattern failed to match ({bool(s1)}, {bool(s2)}, {bool(s3)}, {bool(s4)})")
        else:
            d1, d2, d3, d4 = decimals(s1.group(0)), decimals(s2.group(0)), decimals(s3.group(0)), decimals(s4.group(0))
            fm_unp_keys = [f"S9_{fm}_mean_pf0_minus_S8_M1_unpen" for fm in ("phikon_v2", "virchow2", "uni2_h")]
            abmil_unp_keys = [f"S9_{fm}_abmil_late_fusion_minus_S8_M1_unpen" for fm in ("phikon_v2", "virchow2", "uni2_h")]
            min_fm_dc = min(float(prd_s9[fm].loc[f"S9_{fm}_mean_pf0_minus_S8_M1_unpen", "delta_c_observed"]) for fm in ("phikon_v2", "virchow2", "uni2_h"))
            max_fm_dc = max(float(prd_s9[fm].loc[f"S9_{fm}_mean_pf0_minus_S8_M1_unpen", "delta_c_observed"]) for fm in ("phikon_v2", "virchow2", "uni2_h"))
            min_fm_p = min(float(prd_s9[fm].loc[f"S9_{fm}_mean_pf0_minus_S8_M1_unpen", "p_raw"]) for fm in ("phikon_v2", "virchow2", "uni2_h"))
            max_fm_ci_hi = max(float(prd_s9[fm].loc[f"S9_{fm}_mean_pf0_minus_S8_M1_unpen", "delta_c_upper"]) for fm in ("phikon_v2", "virchow2", "uni2_h"))
            ab_dc_vals = [float(prd_s9[fm].loc[f"S9_{fm}_abmil_late_fusion_minus_S8_M1_unpen", "delta_c_observed"]) for fm in ("phikon_v2", "virchow2", "uni2_h")]
            ab_p_vals = [float(prd_s9[fm].loc[f"S9_{fm}_abmil_late_fusion_minus_S8_M1_unpen", "p_raw"]) for fm in ("phikon_v2", "virchow2", "uni2_h")]
            checks_abs = [
                ("abs.primary_dc", d1[0], float(src_p.delta_c_observed), 4),
                ("abs.primary_dc_lo", d1[1], float(src_p.delta_c_lower), 4),
                ("abs.primary_dc_hi", d1[2], float(src_p.delta_c_upper), 4),
                ("abs.primary_p", d1[3], float(src_p.p_raw), 3),
                ("abs.primary_dibs_lo", d1[4], float(src_p.delta_ibs_lower), 4),
                ("abs.primary_dibs_hi", d1[5], float(src_p.delta_ibs_upper), 4),
                ("abs.M1_c", d2[0], float(lad_a.loc["M1", "harrell_c_pooled"]), 3),
                ("abs.M1_lo", d2[1], float(lad_a.loc["M1", "harrell_c_lower"]), 3),
                ("abs.M1_hi", d2[2], float(lad_a.loc["M1", "harrell_c_upper"]), 3),
                ("abs.M5_c", d2[3], float(lad_a.loc["M5", "harrell_c_pooled"]), 3),
                ("abs.M5_lo", d2[4], float(lad_a.loc["M5", "harrell_c_lower"]), 3),
                ("abs.M5_hi", d2[5], float(lad_a.loc["M5", "harrell_c_upper"]), 3),
                ("abs.img_min_c", d2[6], float(lad_a.loc["M3", "harrell_c_pooled"]), 3),
                ("abs.img_max_c", d2[7], float(lad_a.loc["M4c", "harrell_c_pooled"]), 3),
                ("abs.s8_dc", d3[0], float(src_s8p.delta_c_observed), 4),
                ("abs.s8_dc_lo", d3[1], float(src_s8p.delta_c_lower), 4),
                ("abs.s8_dc_hi", d3[2], float(src_s8p.delta_c_upper), 4),
                ("abs.s8_m1_unpen", d3[3], float(lad_s8.loc["S8_M1_unpen", "harrell_c_pooled"]), 3),
                ("abs.s9_min_dc", d3[4], min_fm_dc, 4),
                ("abs.s9_max_dc", d3[5], max_fm_dc, 4),
                ("abs.s9_min_p", d3[6], min_fm_p, 3),
                ("abs.s9_upper_ci", d3[7], max_fm_ci_hi, 4),
                ("abs.s9_abmil_max_dc", d3[8], max(ab_dc_vals), 4),
                ("abs.s9_abmil_min_dc", d3[9], min(ab_dc_vals), 4),
                ("abs.s9_abmil_min_p", d3[10], min(ab_p_vals), 3),
                ("abs.s9_abmil_max_p", d3[11], max(ab_p_vals), 3),
                ("abs.M2_c", d3[13], float(lad_a.loc["M2", "harrell_c_pooled"]), 3),
                ("abs.mde_oracle_80", d4[0], float(mde_sum["mde_power_thresholds"]["oracle_1df_mde80_twosided"]), 4),
                ("abs.m5_upper_ci", d4[1], float(mde_emp.loc["M5_minus_M1", "ci_upper_ruled_out"]), 4),
                ("abs.fm_upper_ci", d4[2], max_fm_ci_hi, 4),
            ]
            for lbl, got, want, pl in checks_abs:
                checked += 1
                check_val(problems, lbl, got, want, pl)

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

    m_prim_prose = re.search(
        r"The two-sided paired bootstrap \$p\$-value was.*?spanned zero\s*\([^)]+\)\.",
        tex,
        re.DOTALL,
    )
    if not m_prim_prose:
        problems.append("Primary prose p_raw / delta-IBS failed to match")
    else:
        dp = decimals(m_prim_prose.group(0))
        src_p = prd_a.loc["M5_minus_M1"]
        for lbl, got, want, pl in [
            ("prose.primary_p_raw", dp[0], float(src_p.p_raw), 3),
            ("prose.primary_dibs", dp[1], float(src_p.delta_ibs_observed), 4),
            ("prose.primary_dibs_lo", dp[2], float(src_p.delta_ibs_lower), 4),
            ("prose.primary_dibs_hi", dp[3], float(src_p.delta_ibs_upper), 4),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)

    m_auc = re.search(
        r"Time-dependent AUC follow(?:s|ed) the same\s+ordering \(M1: \$(\d+\.\d+) / (\d+\.\d+) / (\d+\.\d+)\$ at 2, 3, 5 years; M5: \$(\d+\.\d+) / (\d+\.\d+) /\s*(\d+\.\d+)\$; M4c: \$(\d+\.\d+) / (\d+\.\d+) / (\d+\.\d+)\$; M3: \$(\d+\.\d+) / (\d+\.\d+) / (\d+\.\d+)\$\)",
        tex,
        re.DOTALL,
    )
    if not m_auc:
        problems.append("Time-dependent AUC prose failed to match")
    else:
        gi = 1
        for mid in ["M1", "M5", "M4c", "M3"]:
            for h in ["2y", "3y", "5y"]:
                checked += 1
                check_val(problems, f"prose.auc.{mid}_{h}", float(m_auc.group(gi)), float(lad_a.loc[mid, f"auc_{h}"]), 3)
                gi += 1

    m_s8_zero = re.search(r"with\s+\$(\d+)/50\$\s+outer\s+folds\s+shrinking\s+all\s+image\s+coefficients\s+to\s+zero", tex, re.DOTALL)
    if not m_s8_zero:
        problems.append("S8_M4c_dev zero_coef_folds prose failed to match")
    else:
        checked += 1
        check_val(problems, "prose.S8_M4c_zero_folds", float(m_s8_zero.group(1)), float(lad_s8.loc["S8_M4c_dev", "zero_coef_folds"]), 0)

    m_rsf_within = re.search(
        r"within the random survival forest framework yielded.*?0\.0087\]\$\)\.",
        tex,
        re.DOTALL,
    )
    if not m_rsf_within:
        problems.append("Within-RSF prose contrast failed to match")
    else:
        dw = decimals(m_rsf_within.group(0))
        src_wr = prd_r.loc["S6_M5_rsf_minus_S6_M1_rsf"]
        for lbl, got, want, pl in [
            ("prose.rsf_within_dc", dw[0], float(src_wr.delta_c_observed), 4),
            ("prose.rsf_within_dc_lo", dw[1], float(src_wr.delta_c_lower), 4),
            ("prose.rsf_within_dc_hi", dw[2], float(src_wr.delta_c_upper), 4),
            ("prose.rsf_within_p", dw[3], float(src_wr.p_raw), 3),
            ("prose.rsf_within_dibs", dw[4], float(src_wr.delta_ibs_observed), 4),
            ("prose.rsf_within_dibs_lo", dw[5], float(src_wr.delta_ibs_lower), 4),
            ("prose.rsf_within_dibs_hi", dw[6], float(src_wr.delta_ibs_upper), 4),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)

    lad_b = pd.read_csv(TABLES / "model_ladder_cohortB.csv").set_index("model")
    lad_c = pd.read_csv(TABLES / "model_ladder_cohortC.csv").set_index("model")
    m_bc1 = re.search(r"Entropy's below-chance score in Cohort A.*?signal\.", tex, re.DOTALL)
    m_bc2 = re.search(r"M4c's interval against M1 included zero in all three cohorts.*?\)\.", tex, re.DOTALL)
    if not (m_bc1 and m_bc2):
        problems.append("Cohort B/C M3 & M4c prose failed to match")
    else:
        dbc1, dbc2 = decimals(m_bc1.group(0)), decimals(m_bc2.group(0))
        for lbl, got, want in [
            ("prose.M3_A", dbc1[0], float(lad_a.loc["M3", "harrell_c_pooled"])),
            ("prose.M3_B", dbc1[1], float(lad_b.loc["M3", "harrell_c_pooled"])),
            ("prose.M3_C", dbc1[2], float(lad_c.loc["M3", "harrell_c_pooled"])),
            ("prose.M4c_vs_M1_A", dbc2[0], float(prd_a.loc["M4c_minus_M1", "delta_c_observed"])),
            ("prose.M4c_vs_M1_A_lo", dbc2[1], float(prd_a.loc["M4c_minus_M1", "delta_c_lower"])),
            ("prose.M4c_vs_M1_A_hi", dbc2[2], float(prd_a.loc["M4c_minus_M1", "delta_c_upper"])),
            ("prose.M4c_vs_M1_C", dbc2[3], float(prd_c.loc["M4c_minus_M1", "delta_c_observed"])),
            ("prose.M4c_vs_M1_C_lo", dbc2[4], float(prd_c.loc["M4c_minus_M1", "delta_c_lower"])),
            ("prose.M4c_vs_M1_C_hi", dbc2[5], float(prd_c.loc["M4c_minus_M1", "delta_c_upper"])),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 3)

    # ---- 4. Cohort sensitivity, variants, RSF, S8 --------------------------
    print("\n" + "=" * 78)
    print("COHORT SENSITIVITY, VARIANTS, RSF & S8 TABLES")
    print("=" * 78)
    tab_coh = find_table_block(tex, "tab:cohorts-sens")
    for prefix, df_src, cname in [("A", prd_a, "cohortA"), ("B", prd_b, "cohortB"), ("C", prd_c, "cohortC")]:
        row = find_row(tab_coh, prefix)
        if row is None:
            problems.append(f"tab:cohorts-sens missing row {prefix}")
            continue
        d_got, lo_got, hi_got = decimals(row)[:3]
        src = df_src.loc["M5_minus_M1"]
        for lbl, got, want in [
            (f"{cname}.delta_c", d_got, float(src.delta_c_observed)),
            (f"{cname}.ci_lo", lo_got, float(src.delta_c_lower)),
            (f"{cname}.ci_hi", hi_got, float(src.delta_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 4)

    tab_var = find_table_block(tex, "tab:variants")
    for prefix, mid, ref_mid in [
        ("S3", "S3_M5_plus_F0", "M5"),
        ("S4", "S4_M4c_no_stain", "M4c"),
        ("S5", "S5_M2_no_position", "M2"),
        ("S7 (central)", "S7_central", None),
        ("S7 (spread)", "S7_spread", None),
    ]:
        row = find_row(tab_var, prefix)
        if row is None:
            problems.append(f"tab:variants missing row {prefix}")
            continue
        cells = [c.strip() for c in row.split("&")]
        c_got, lo_got, hi_got = decimals(cells[2])[:3]
        src = lad_s.loc[mid]
        for lbl, got, want in [
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled)),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower)),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 3)
        if ref_mid is not None:
            checked += 1
            check_val(problems, f"{mid}.ref_{ref_mid}", decimals(cells[3])[0], float(lad_a.loc[ref_mid, "harrell_c_pooled"]), 3)

    tab_rsf = find_table_block(tex, "tab:rsf")
    for prefix, mid in [("RSF-M1", "S6_M1_rsf"), ("RSF-M4c", "S6_M4c_rsf"), ("RSF-M5", "S6_M5_rsf")]:
        row = find_row(tab_rsf, prefix)
        if row is None:
            problems.append(f"tab:rsf missing row {prefix}")
            continue
        cells = [c.strip() for c in row.split("&")]
        c_got, lo_got, hi_got = decimals(cells[1])[:3]
        uno_got = decimals(cells[2])[0]
        ibs_got = decimals(cells[3])[0]
        dc_got, dc_lo, dc_hi = decimals(cells[5])[:3]
        src = lad_r.loc[mid]
        src_pr = prd_r.loc[f"{mid}_minus_M1"]
        for lbl, got, want in [
            (f"{mid}.harrell_c", c_got, float(src.harrell_c_pooled)),
            (f"{mid}.ci_lower", lo_got, float(src.harrell_c_lower)),
            (f"{mid}.ci_upper", hi_got, float(src.harrell_c_upper)),
            (f"{mid}.uno_c", uno_got, float(src.uno_c)),
            (f"{mid}.ibs", ibs_got, float(src.integrated_brier)),
            (f"{mid}.delta_c_vs_M1", dc_got, float(src_pr.delta_c_observed)),
            (f"{mid}.delta_c_vs_M1_lo", dc_lo, float(src_pr.delta_c_lower)),
            (f"{mid}.delta_c_vs_M1_hi", dc_hi, float(src_pr.delta_c_upper)),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, 3)

    tab_s8 = find_table_block(tex, "tab:s8")
    for prefix, mid in [
        ("M1 unpenalised", "S8_M1_unpen"),
        ("M1 deviance-tuned", "S8_M1_dev"),
        ("M4c deviance-tuned", "S8_M4c_dev"),
        ("M5 deviance-tuned (shared)", "S8_M5_dev"),
        ("M5 deviance-tuned (clin. unpen.)", "S8_M5_pf0_dev"),
        ("M5 late-fusion stack", "S8_M5_late_fusion"),
    ]:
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
        print(f"{mid + '.calibration_ok':42s} {str(ok_got):>10} {str(want_ok):>12}  {'ok' if ok_got == want_ok else 'MISMATCH'}")

    tab_s8p = find_table_block(tex, "tab:s8_paired")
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
        praw_s8 = decimals(cells[2])[0]
        di_got, di_lo, di_hi = decimals(cells[3])[:3]
        src = prd_s8.loc[comp]
        for lbl, got, want, pl in [
            (f"{comp}.delta_c", dc_got, float(src.delta_c_observed), 4),
            (f"{comp}.dc_lo", dc_lo, float(src.delta_c_lower), 4),
            (f"{comp}.dc_hi", dc_hi, float(src.delta_c_upper), 4),
            (f"{comp}.p_raw", praw_s8, float(src.p_raw), 3),
            (f"{comp}.delta_ibs", di_got, float(src.delta_ibs_observed), 4),
            (f"{comp}.di_lo", di_lo, float(src.delta_ibs_lower), 4),
            (f"{comp}.di_hi", di_hi, float(src.delta_ibs_upper), 4),
        ]:
            checked += 1
            check_val(problems, lbl, got, want, pl)

    # ---- 5. New Table 4 (S9 FMs) + MDE thresholds --------------------------
    print("\n" + "=" * 78)
    print("TABLE 4 (tab:s9_mde) & MDE PROSE THRESHOLDS")
    print("=" * 78)
    tab_s9 = find_table_block(tex, "tab:s9_mde")
    if not tab_s9:
        problems.append("Table tab:s9_mde not found in main.tex")
    else:
        s9_specs = [
            ("Phikon-v2 (1024-d) & SVD-ridge", "phikon_v2", "mean_ridge", "mean_pf0"),
            ("Phikon-v2 (1024-d) & ABMIL", "phikon_v2", "abmil", "abmil_late_fusion"),
            ("Virchow2 (2560-d) & SVD-ridge", "virchow2", "mean_ridge", "mean_pf0"),
            ("Virchow2 (2560-d) & ABMIL", "virchow2", "abmil", "abmil_late_fusion"),
            ("UNI2-h (1536-d) & SVD-ridge", "uni2_h", "mean_ridge", "mean_pf0"),
            ("UNI2-h (1536-d) & ABMIL", "uni2_h", "abmil", "abmil_late_fusion"),
        ]
        for row_prefix, fm, img_sfx, comb_sfx in s9_specs:
            # Match line starting with row_prefix
            line = next((ln for ln in tab_s9.splitlines() if ln.strip().startswith(row_prefix)), None)
            if line is None:
                problems.append(f"tab:s9_mde missing row starting with {row_prefix}")
                continue
            cells = [c.strip() for c in line.split("&")]
            img_c, img_lo, img_hi = decimals(cells[2])[:3]
            cmb_c, cmb_lo, cmb_hi = decimals(cells[3])[:3]
            dc_v, dc_lo, dc_hi = decimals(cells[4])[:3]
            upper_v = decimals(cells[5])[0]
            p_v = decimals(cells[6])[0]

            s_img = lad_s9[fm].loc[f"S9_{fm}_{img_sfx}"]
            s_cmb = lad_s9[fm].loc[f"S9_{fm}_{comb_sfx}"]
            comp_key = f"S9_{fm}_{comb_sfx}_minus_S8_M1_unpen"
            s_pr = prd_s9[fm].loc[comp_key]
            for lbl, got, want, pl in [
                (f"s9.{fm}.{img_sfx}.c", img_c, float(s_img.harrell_c_pooled), 3),
                (f"s9.{fm}.{img_sfx}.lo", img_lo, float(s_img.harrell_c_lower), 3),
                (f"s9.{fm}.{img_sfx}.hi", img_hi, float(s_img.harrell_c_upper), 3),
                (f"s9.{fm}.{comb_sfx}.c", cmb_c, float(s_cmb.harrell_c_pooled), 3),
                (f"s9.{fm}.{comb_sfx}.lo", cmb_lo, float(s_cmb.harrell_c_lower), 3),
                (f"s9.{fm}.{comb_sfx}.hi", cmb_hi, float(s_cmb.harrell_c_upper), 3),
                (f"s9.{fm}.{comb_sfx}.dc", dc_v, float(s_pr.delta_c_observed), 4),
                (f"s9.{fm}.{comb_sfx}.dc_lo", dc_lo, float(s_pr.delta_c_lower), 4),
                (f"s9.{fm}.{comb_sfx}.dc_hi", dc_hi, float(s_pr.delta_c_upper), 4),
                (f"s9.{fm}.{comb_sfx}.upper", upper_v, float(s_pr.delta_c_upper), 4),
                (f"s9.{fm}.{comb_sfx}.p", p_v, float(s_pr.p_raw), 3),
            ]:
                checked += 1
                check_val(problems, lbl, got, want, pl)

    m_mde = re.search(
        r"\\paragraph\{Post-hoc simulated power, shrinkage diagnostics, and precision bounds\.\}(.*?)(?=\\subsection)",
        tex,
        re.DOTALL,
    )
    if not m_mde:
        problems.append("MDE prose paragraph not found")
    else:
        mde_txt = m_mde.group(1)
        m_cal = re.search(r"baseline\s+clinical\s+\$\\mathrm\{C\}\s*=\s*(\d+\.\d+)\$", mde_txt)
        m_o80 = re.search(r"\\ge\s*([+−-]?\d+\.\d+)\$\s*under\s+an\s+oracle\s+1-df\s+biomarker\s*\(\$([+−-]?\d+\.\d+)\$\s*one-sided;\s*\$([+−-]?\d+\.\d+)\$\s*at\s+90\\%\s+power\)", mde_txt, re.DOTALL)
        m_r80 = re.search(r"\\ge\s*([+−-]?\d+\.\d+)\$\s*for\s+a\s+10-feature\s+ridge\s+block\s*\(\$([+−-]?\d+\.\d+)\$\s*one-sided\)", mde_txt, re.DOTALL)
        m_se = re.search(r"\(\$\\mathrm\{SE\}\s*=\s*(\d+\.\d+)\$\s*bootstrap\s*/\s*\$(\d+\.\d+)\$\s*U-stat\s+for\s+M5\s+vs\s+M1", mde_txt, re.DOTALL)
        m_ro = re.search(r"limits\s+were\s+\$([+−-]?\d+\.\d+)\$\s+for\s+primary\s+M5", mde_txt, re.DOTALL)
        if not (m_cal and m_o80 and m_r80 and m_se and m_ro):
            problems.append("MDE prose patterns did not match cleanly")
        else:
            thr = mde_sum["mde_power_thresholds"]
            checks_mde = [
                ("mde.c_base", float(m_cal.group(1)), float(mde_sum["dgp_calibrated_c_base"]), 4),
                ("mde.oracle_80_2s", float(m_o80.group(1)), float(thr["oracle_1df_mde80_twosided"]), 4),
                ("mde.oracle_80_1s", float(m_o80.group(2)), float(thr["oracle_1df_mde80_onesided"]), 4),
                ("mde.oracle_90_2s", float(m_o80.group(3)), float(thr["oracle_1df_mde90_twosided"]), 4),
                ("mde.ridge10_80_2s", float(m_r80.group(1)), float(thr["ridge_10df_mde80_twosided"]), 4),
                ("mde.ridge10_80_1s", float(m_r80.group(2)), float(thr["ridge_10df_mde80_onesided"]), 4),
                ("mde.emp_m5_boot_se", float(m_se.group(1)), float(mde_emp.loc["M5_minus_M1", "bootstrap_se"]), 4),
                ("mde.emp_m5_ustat_se", float(m_se.group(2)), float(mde_emp.loc["M5_minus_M1", "ustat_se"]), 4),
                ("mde.emp_m5_ruled_out", float(m_ro.group(1)), float(mde_emp.loc["M5_minus_M1", "ci_upper_ruled_out"]), 4),
            ]
            for lbl, got, want, pl in checks_mde:
                checked += 1
                check_val(problems, lbl, got, want, pl)

    # ---- 6. New Table 5 (M2 leakage decomposition) -------------------------
    print("\n" + "=" * 78)
    print("TABLE 5: M2 LEAKAGE DECOMPOSITION (tab:m2_decomp)")
    print("=" * 78)
    tab_m2 = find_table_block(tex, "tab:m2_decomp")
    if not tab_m2:
        problems.append("Table tab:m2_decomp not found in main.tex")
    else:
        for idx in range(5):
            row = find_row(tab_m2, str(idx + 1))
            if row is None:
                problems.append(f"tab:m2_decomp missing step {idx + 1}")
                continue
            cells = [c.strip() for c in row.split("&")]
            c_got = decimals(cells[2])[0]
            lo_got, hi_got = decimals(cells[3])[:2]
            src = m2_decomp.iloc[idx]
            for lbl, got, want, pl in [
                (f"m2_decomp.step{idx+1}.c", c_got, float(src.c_index), 4),
                (f"m2_decomp.step{idx+1}.lo", lo_got, float(src.ci_lower), 3),
                (f"m2_decomp.step{idx+1}.hi", hi_got, float(src.ci_upper), 3),
            ]:
                checked += 1
                check_val(problems, lbl, got, want, pl)
            if idx > 0:
                checked += 1
                check_val(problems, f"m2_decomp.step{idx+1}.dc", decimals(cells[4])[0], float(src.delta_from_prev), 4)

    # ---- 7. Supplementary tables verification ------------------------------
    print("\n" + "=" * 78)
    print("SUPPLEMENTARY TABLES (supplementary_tables.tex)")
    print("=" * 78)
    if not sup_tex:
        problems.append("supplementary_tables.tex missing")
    else:
        tab_sup_oe = find_table_block(sup_tex, "tab:sup-oe")
        for mid in ["M1", "M5", "M0a", "M0b", "M4c", "M4b", "M2", "M4a", "M3"]:
            row = find_row(tab_sup_oe, f"{mid}:")
            if row is None:
                problems.append(f"tab:sup-oe missing {mid}")
                continue
            cells = [c.strip() for c in row.split("&")]
            src = lad_a.loc[mid]
            for lbl, got, want, pl in [
                (f"sup_oe.{mid}.oe2y", decimals(cells[1])[0], float(src.oe_events_2y), 3),
                (f"sup_oe.{mid}.oe3y", decimals(cells[2])[0], float(src.oe_events_3y), 3),
                (f"sup_oe.{mid}.oe5y", decimals(cells[3])[0], float(src.oe_events_5y), 3),
                (f"sup_oe.{mid}.citl5y", decimals(cells[4])[0], float(src.citl_diff_5y), 4),
            ]:
                checked += 1
                check_val(problems, lbl, got, want, pl)

        tab_sup_s8 = find_table_block(sup_tex, "tab:sup-s8")
        for mid, prefix in [
            ("S8_M1_unpen", "S8: M1 unpenalised"),
            ("S8_M1_dev", "S8: M1 deviance-tuned"),
            ("S8_M4c_dev", "S8: M4c deviance-tuned"),
            ("S8_M5_dev", "S8: M5 deviance-tuned (shared)"),
            ("S8_M5_pf0_dev", "S8: M5 deviance-tuned (clinical"),
            ("S8_M5_late_fusion", "S8: M5 late-fusion"),
        ]:
            row = find_row(tab_sup_s8, prefix)
            if row is None:
                problems.append(f"tab:sup-s8 missing {mid}")
                continue
            cells = [c.strip() for c in row.split("&")]
            checked += 1
            check_val(problems, f"sup_s8.{mid}.ibs", decimals(cells[3])[0], float(lad_s8.loc[mid, "integrated_brier"]), 4)

        tab_sup_s9 = find_table_block(sup_tex, "tab:sup-s9")
        if not tab_sup_s9:
            problems.append("tab:sup-s9 not found in supplementary_tables.tex")
        else:
            fm_row_map = [
                ("Phikon-v2 (1024-d) & Mean-pool SVD-ridge", "phikon_v2", "mean_ridge"),
                ("Phikon-v2 (1024-d) & Clinical (pf=0) + mean SVD-ridge", "phikon_v2", "mean_pf0"),
                ("Virchow2 (2560-d) & Mean-pool SVD-ridge", "virchow2", "mean_ridge"),
                ("Virchow2 (2560-d) & Clinical (pf=0) + mean SVD-ridge", "virchow2", "mean_pf0"),
                ("UNI2-h (1536-d) & Mean-pool SVD-ridge", "uni2_h", "mean_ridge"),
                ("UNI2-h (1536-d) & Clinical (pf=0) + mean SVD-ridge", "uni2_h", "mean_pf0"),
            ]
            for row_prefix, fm, sfx in fm_row_map:
                line = next((ln for ln in tab_sup_s9.splitlines() if ln.strip().startswith(row_prefix)), None)
                if line is None:
                    problems.append(f"tab:sup-s9 missing {row_prefix}")
                    continue
                cells = [c.strip() for c in line.split("&")]
                src = lad_s9[fm].loc[f"S9_{fm}_{sfx}"]
                checked += 1
                check_val(problems, f"sup_s9.{fm}.{sfx}.c", decimals(cells[2])[0], float(src.harrell_c_pooled), 3)
                checked += 1
                check_val(problems, f"sup_s9.{fm}.{sfx}.ibs", decimals(cells[3])[0], float(src.integrated_brier), 4)

        tab_sup_mde = find_table_block(sup_tex, "tab:sup-mde")
        if not tab_sup_mde:
            problems.append("tab:sup-mde not found in supplementary_tables.tex")
        else:
            r_mc = find_row(tab_sup_mde, "0.08")
            if r_mc is None:
                problems.append("tab:sup-mde missing MC grid row 0.08")
            else:
                cells = [c.strip() for c in r_mc.split("&")]
                o_08 = mde_mc.loc[(mde_mc.regime == "oracle_1df") & (mde_mc.target_delta_c == 0.08)].iloc[0]
                r_08 = mde_mc.loc[(mde_mc.regime == "ridge_10df") & (mde_mc.target_delta_c == 0.08)].iloc[0]
                checked += 1
                check_val(problems, "sup_mde.oracle_008_pwr2s", decimals(cells[3])[0], float(o_08.power_twosided_alpha005), 3)
                checked += 1
                check_val(problems, "sup_mde.ridge10_008_pwr2s", decimals(cells[6])[0], float(r_08.power_twosided_alpha005), 3)

    print("\n" + "=" * 78)
    print(f"checked {checked} values")
    if problems:
        print(f"PROBLEMS: {len(problems)}")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("RESULT: every checked value matches its source artifact (0 em-dashes verified)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
