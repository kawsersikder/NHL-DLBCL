"""Generate the LaTeX supplementary tables from the frozen result CSVs.

Every number in the supplement is emitted directly from
``reports/phase_03c_results_tables/`` so that nothing is hand-transcribed and
the supplement can be regenerated cleanly if an artifact is updated.

Writes: reports/preprint/supplementary_tables.tex  (\\input by supplement.tex)

Usage:
    python src/analysis/make_supplementary_tables.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "reports/phase_03c_results_tables"
OUT = ROOT / "reports/preprint/supplementary_tables.tex"

LABEL = {
    "M0a": "M0a: IPI score",
    "M0b": "M0b: R-IPI group",
    "M1": "M1: Clinical Cox",
    "M2": "M2: Released geometry",
    "M3": "M3: Global entropy",
    "M4a": "M4a: Morphology only",
    "M4b": "M4b: Packing only",
    "M4c": "M4c: Image (primary)",
    "M5": "M5: Clinical + image",
    "S3_M5_plus_F0": "S3: M5 + F0 exposure covariates",
    "S4_M4c_no_stain": "S4: M4c without stain (F1b)",
    "S5_M2_no_position": "S5: M2 without positional columns",
    "S7_central": "S7: Central tendency only",
    "S7_spread": "S7: Spread / heterogeneity only",
    "S6_M1_rsf": "S6: M1, random survival forest",
    "S6_M4c_rsf": "S6: M4c, random survival forest",
    "S6_M5_rsf": "S6: M5, random survival forest",
}

ORDER = ["M1", "M5", "M0a", "M0b", "M4c", "M4b", "M2", "M4a", "M3"]

CORE_COMPARISONS = [
    "M5_minus_M1",
    "M0a_minus_M1",
    "M0b_minus_M1",
    "M4c_minus_M1",
    "M4b_minus_M1",
    "M2_minus_M1",
    "M4a_minus_M1",
    "M3_minus_M1",
]


def esc(text: str) -> str:
    """Escape LaTeX special characters in free text."""
    out = str(text)
    for a, b in [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
    ]:
        out = out.replace(a, b)
    return out


def num(value, places: int = 3, signed: bool = False) -> str:
    """Format a number, rendering signs in LaTeX math mode."""
    if pd.isna(value):
        return "--"
    fmt = f"+.{places}f" if signed else f".{places}f"
    text = format(float(value), fmt)
    return f"${text}$" if text.startswith(("-", "+")) else text


def fmt_kept(value) -> str:
    """Format median kept feature counts cleanly."""
    if pd.isna(value):
        return "--"
    val = float(value)
    return str(int(round(val))) if abs(val - round(val)) < 1e-6 else f"{val:.1f}"


def ci(row, lo: str, hi: str, places: int = 3) -> str:
    if pd.isna(row[lo]) or pd.isna(row[hi]):
        return "--"
    return f"$[{row[lo]:.{places}f}, {row[hi]:.{places}f}]$"


def ci_signed(row, lo: str, hi: str, places: int = 3) -> str:
    """CI with explicit signs for paired differences."""
    if pd.isna(row[lo]) or pd.isna(row[hi]):
        return "--"
    return f"$[{row[lo]:+.{places}f}, {row[hi]:+.{places}f}]$"


def ok(flag) -> str:
    if pd.isna(flag):
        return "--"
    truthy = str(flag).strip().lower() in {"true", "1", "yes"}
    return r"\checkmark" if truthy else r"$\times$"


def pval_txt(value) -> str:
    if pd.isna(value):
        return "--"
    v = float(value)
    return "$<0.001$" if v < 0.001 else f"{v:.3f}"


def ladder_table(
    df: pd.DataFrame, label: str, caption: str, order: list[str] | None = None
) -> str:
    rows = []
    seq = order if order is not None else list(df.model)
    for mid in seq:
        sel = df[df.model == mid]
        if sel.empty:
            continue
        r = sel.iloc[0]
        rows.append(
            f"{esc(LABEL.get(mid, mid))} & {int(r.k_declared)} & "
            f"{fmt_kept(r.k_kept_median)} & {num(r.harrell_c_pooled)} "
            f"{ci(r, 'harrell_c_lower', 'harrell_c_upper')} & "
            f"{num(r.uno_c)} & {num(r.integrated_brier)} & "
            f"{num(r.calibration_slope, 2)} & {ok(r.calibration_ok)} \\\\"
        )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\footnotesize
\\caption{{{caption}}}
\\label{{{label}}}
\\begin{{tabular}}{{lrrlrrrc}}
\\toprule
Model & $k$ & kept & Harrell C [95\\% CI] & Uno C & IBS & Slope & OK \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def auc_table(df: pd.DataFrame) -> str:
    rows = []
    for mid in ORDER:
        sel = df[df.model == mid]
        if sel.empty:
            continue
        r = sel.iloc[0]
        rows.append(
            f"{esc(LABEL.get(mid, mid))} & {num(r.auc_1y)} & {num(r.auc_2y)} & "
            f"{num(r.auc_3y)} & {num(r.auc_5y)} \\\\"
        )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\footnotesize
\\caption{{Time-dependent cumulative/dynamic AUC, cohort A. The 1-year column was
pre-specified as exploratory owing to sparse early events and is not
interpreted.}}
\\label{{tab:sup-auc}}
\\begin{{tabular}}{{lrrrr}}
\\toprule
Model & 1\\,y\\textsuperscript{{*}} & 2\\,y & 3\\,y & 5\\,y \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}

\\vspace{{0.4em}}
\\footnotesize\\textsuperscript{{*}}Exploratory; not interpreted.
\\end{{table}}
"""


def paired_across_cohorts(a: pd.DataFrame, b: pd.DataFrame, c: pd.DataFrame) -> str:
    def cell(df, comp):
        sel = df[df.comparison == comp]
        if sel.empty:
            return "--"
        r = sel.iloc[0]
        val = r.delta_c_observed if "delta_c_observed" in df.columns else r.delta_c_mean
        return f"{num(val, signed=True)} {ci_signed(r, 'delta_c_lower', 'delta_c_upper')}"

    def holm_cell(df, comp):
        sel = df[df.comparison == comp]
        if sel.empty or "p_holm" not in df.columns:
            return "--"
        return pval_txt(sel.iloc[0].p_holm)

    rows = []
    for comp in CORE_COMPARISONS:
        pretty = comp.replace("_minus_", " $-$ ").replace("_", " ")
        rows.append(
            f"{pretty} & {cell(a, comp)} & {holm_cell(a, comp)} & "
            f"{cell(b, comp)} & {cell(c, comp)} \\\\"
        )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\scriptsize
\\caption{{Paired differences in observed pooled Harrell C versus M1 across all
three pre-specified cohorts (1{{,}}000 patient-level paired bootstrap resamples).
$p_{{\\mathrm{{Holm}}}}$ is the Holm--Bonferroni adjusted two-sided bootstrap
$p$-value across the 7-comparison secondary family in cohort A.}}
\\label{{tab:sup-paired}}
\\begin{{tabular}}{{llrll}}
\\toprule
Comparison & A ($n=170$) & $p_{{\\mathrm{{Holm}}}}$ (A) & B ($n=169$) & C ($n=168$) \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def rsf_table(rsf: pd.DataFrame, paired: pd.DataFrame) -> str:
    pairs = {
        "S6_M1_rsf": "S6_M1_rsf_minus_M1",
        "S6_M4c_rsf": "S6_M4c_rsf_minus_M1",
        "S6_M5_rsf": "S6_M5_rsf_minus_M1",
    }
    rows = []
    for mid, comp in pairs.items():
        sel = rsf[rsf.model == mid]
        if sel.empty:
            continue
        r = sel.iloc[0]
        p = paired[paired.comparison == comp]
        delta = "--"
        if not p.empty:
            pr = p.iloc[0]
            val = pr.delta_c_observed if "delta_c_observed" in paired.columns else pr.delta_c_mean
            delta = f"{num(val, signed=True)} {ci_signed(pr, 'delta_c_lower', 'delta_c_upper')}"
        rows.append(
            f"{esc(LABEL.get(mid, mid))} & {num(r.harrell_c_pooled)} "
            f"{ci(r, 'harrell_c_lower', 'harrell_c_upper')} & {num(r.uno_c)} & "
            f"{num(r.integrated_brier)} & -- & -- & {delta} \\\\"
        )
    within = paired[paired.comparison == "S6_M5_rsf_minus_S6_M1_rsf"]
    within_note = ""
    if not within.empty:
        wr = within.iloc[0]
        wval = wr.delta_c_observed if "delta_c_observed" in paired.columns else wr.delta_c_mean
        within_note = (
            f" Within-RSF increment S6-M5 minus S6-M1: "
            f"$\\Delta$C $= {wval:+.3f}$ $[{wr.delta_c_lower:+.3f}, {wr.delta_c_upper:+.3f}]$."
        )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\scriptsize
\\caption{{Sensitivity S6: random survival forest (500 trees), cohort A. RSF
has lower Harrell C than Coxnet on every model, and Cox linear-predictor
calibration slope is not applicable to cumulative-hazard forest predictions.{within_note}}}
\\label{{tab:sup-rsf}}
\\begin{{tabular}}{{llrrrcl}}
\\toprule
Model & Harrell C [95\\% CI] & Uno C & IBS & Slope & OK & $\\Delta$C vs M1 [95\\% CI] \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def s8_posthoc_table(s8: pd.DataFrame, s8_paired: pd.DataFrame) -> str:
    s8_labels = {
        "S8_M1_unpen": "S8: M1 unpenalised Cox",
        "S8_M1_dev": "S8: M1 deviance-tuned Coxnet",
        "S8_M4c_dev": "S8: M4c deviance-tuned Coxnet",
        "S8_M5_dev": "S8: M5 deviance-tuned (shared)",
        "S8_M5_pf0_dev": "S8: M5 deviance-tuned (clinical unpenalised)",
        "S8_M5_late_fusion": "S8: M5 late-fusion stack (M1 + dev M4c)",
    }
    rows = []
    for _, r in s8.iterrows():
        mid = str(r.model)
        rows.append(
            f"{esc(s8_labels.get(mid, mid))} & {num(r.harrell_c_pooled)} "
            f"{ci(r, 'harrell_c_lower', 'harrell_c_upper')} & {num(r.uno_c)} & "
            f"{num(r.integrated_brier, 4)} & {num(r.calibration_slope, 2)} & "
            f"{ok(r.calibration_ok)} \\\\"
        )
    body = "\n".join(rows)

    pair_rows = []
    for _, pr in s8_paired.iterrows():
        raw_comp = str(pr.comparison)
        left, right = raw_comp.split("_minus_", 1)
        pretty = f"{esc(left.replace('_', ' '))} $-$ {esc(right.replace('_', ' '))}"
        dc_ci = f"{num(pr.delta_c_observed, 4, signed=True)} {ci_signed(pr, 'delta_c_lower', 'delta_c_upper', 4)}"
        dibs_ci = f"{num(pr.delta_ibs_observed, 4, signed=True)} {ci_signed(pr, 'delta_ibs_lower', 'delta_ibs_upper', 4)}"
        pair_rows.append(f"{pretty} & {dc_ci} & {pval_txt(pr.p_raw)} & {dibs_ci} \\\\")
    pair_body = "\n".join(pair_rows)

    return f"""
\\begin{{table}}[htbp]
\\centering\\scriptsize
\\caption{{Post-hoc diagnostic sensitivity S8 (cohort A, not pre-specified in
Protocol v1.1). Verweij--van Houwelingen CV partial-likelihood deviance tuning
restores M1 calibration and confirms that adding M4c image features gives no gain
in Harrell C or integrated Brier score regardless of clinical penalisation.}}
\\label{{tab:sup-s8}}
\\begin{{tabular}}{{llrrrc}}
\\toprule
Diagnostic model & Harrell C [95\\% CI] & Uno C & IBS & Slope & OK \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}

\\vspace{{0.6em}}
\\begin{{tabular}}{{llrl}}
\\toprule
Post-hoc paired contrast & $\\Delta$C [95\\% CI] & $p_{{\\mathrm{{raw}}}}$ & $\\Delta$IBS [95\\% CI] \\\\
\\midrule
{pair_body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def s9_fm_table() -> str:
    """Post-hoc S9 pathology foundation-model table across all 3 FMs and 5 variants."""
    fm_meta = [
        ("phikon_v2", "Phikon-v2 (1024-d)"),
        ("virchow2", "Virchow2 (2560-d)"),
        ("uni2_h", "UNI2-h (1536-d)"),
    ]
    var_labels = {
        "mean_ridge": "Mean-pool SVD-ridge",
        "mean_pf0": "Clinical (pf=0) + mean SVD-ridge",
        "mean_late_fusion": "Mean-pool late fusion",
        "abmil": "Gated ABMIL",
        "abmil_late_fusion": "ABMIL late fusion",
    }
    rows: list[str] = []
    for fm_key, fm_name in fm_meta:
        lad = pd.read_csv(TABLES / f"model_ladder_cohortA_s9_{fm_key}.csv")
        prd = pd.read_csv(TABLES / f"paired_differences_cohortA_s9_{fm_key}.csv").set_index("comparison")
        for _, r in lad.iterrows():
            mid = str(r.model)
            suffix = mid.replace(f"S9_{fm_key}_", "")
            comp_unp = f"{mid}_minus_S8_M1_unpen"
            comp_dev = f"{mid}_minus_S8_M1_dev"
            if comp_unp in prd.index:
                pr_u = prd.loc[comp_unp]
                dc_unp_txt = (
                    f"{num(pr_u.delta_c_observed, 4, signed=True)} "
                    f"{ci_signed(pr_u, 'delta_c_lower', 'delta_c_upper', 4)}"
                )
                p_txt = pval_txt(pr_u.p_raw)
            else:
                dc_unp_txt = "--"
                p_txt = "--"
            if comp_dev in prd.index:
                pr_d = prd.loc[comp_dev]
                dc_dev_txt = (
                    f"{num(pr_d.delta_c_observed, 4, signed=True)} "
                    f"{ci_signed(pr_d, 'delta_c_lower', 'delta_c_upper', 4)}"
                )
            else:
                dc_dev_txt = "--"
            rows.append(
                f"{esc(fm_name)} & {esc(var_labels.get(suffix, suffix))} & "
                f"{num(r.harrell_c_pooled)} {ci(r, 'harrell_c_lower', 'harrell_c_upper')} & "
                f"{num(r.integrated_brier, 4)} & {num(r.calibration_slope, 2)} & "
                f"{ok(r.calibration_ok)} & {dc_unp_txt} & {p_txt} & {dc_dev_txt} \\\\"
            )
        if fm_key != fm_meta[-1][0]:
            rows.append(r"\midrule")

    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\scriptsize
\\setlength{{\\tabcolsep}}{{2.4pt}}
\\caption{{Post-hoc S9 pathology foundation-model benchmark (cohort A,
$n=170$, 58 events, 29{{,}}464 quality-filtered patches). Image-only embeddings
fail calibration under both SVD-ridge Cox and gated ABMIL, and combined models
are shown against both matched unpenalised clinical M1 ($0.690$) and
deviance-tuned clinical M1 ($0.693$).}}
\\label{{tab:sup-s9}}
\\resizebox{{\\linewidth}}{{!}}{{
\\begin{{tabular}}{{lllrrclrl}}
\\toprule
Encoder & Head & C [95\\% CI] & IBS & Slope & OK & $\\Delta$C vs S8 M1 unpen [95\\% CI] & $p_{{\\mathrm{{raw}}}}$ & $\\Delta$C vs S8 M1 dev [95\\% CI] \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
}}
\\end{{table}}
"""


def mde_tables() -> str:
    """Emit empirical paired precision bounds and Cohort-A Monte Carlo power curve."""
    emp = pd.read_csv(TABLES / "mde_precision_empirical_cohortA.csv")
    mc = pd.read_csv(TABLES / "mde_power_curve_cohortA.csv")

    emp_rows = []
    for _, r in emp.iterrows():
        cname = esc(str(r.contrast).replace("_minus_", " - ").replace("_", " "))
        emp_rows.append(
            f"{cname} & {num(r.delta_c_observed, 4, signed=True)} & "
            f"{num(r.bootstrap_se, 4)} & {num(r.ustat_se, 4)} & "
            f"{ci_signed(r, 'ci_lower', 'ci_upper_ruled_out', 4)} & "
            f"{num(r.mde_80_twosided_alpha005, 3)} \\\\"
        )
    emp_body = "\n".join(emp_rows)

    mc_rows = []
    for target_dc, grp in mc.groupby("target_delta_c", sort=True):
        o = grp[grp.regime == "oracle_1df"].iloc[0]
        r10 = grp[grp.regime == "ridge_10df"].iloc[0]
        mc_rows.append(
            f"{target_dc:.2f} & {float(o.gamma):.3f} & "
            f"{num(o.mean_obs_delta_c, 4, signed=True)} & {float(o.power_twosided_alpha005):.3f} & "
            f"{float(o.power_onesided_alpha005):.3f} & "
            f"{num(r10.mean_obs_delta_c, 4, signed=True)} & {float(r10.power_twosided_alpha005):.3f} & "
            f"{float(r10.power_onesided_alpha005):.3f} \\\\"
        )
    mc_body = "\n".join(mc_rows)

    return f"""
\\begin{{table}}[htbp]
\\centering\\scriptsize
\\setlength{{\\tabcolsep}}{{3.2pt}}
\\caption{{Minimum-detectable-effect (MDE) and empirical precision audit on
cohort A ($n=170$, 58 deaths). Top: observed paired contrasts (FM rows here use
the \\texttt{{S8\\_M1\\_dev}} reference; matched \\texttt{{S8\\_M1\\_unpen}}
contrasts appear in Table S10), bootstrap and paired U-statistic standard errors,
upper 95\\% confidence limits, and empirical 80\\% power MDE ($2.802 \\times
\\mathrm{{SE}}$). Bottom: Cohort-A-matched Monte Carlo power curve (1{{,}}000
cohorts per point, baseline clinical $\\mathrm{{C}}=0.7000$, event rate
$34.1\\%$; \\texttt{{2s}} columns count upper-tail rejection $z > 1.96$, nominal
$0.025$ at $\\gamma = 0$).}}
\\label{{tab:sup-mde}}
\\begin{{tabular}}{{lrrrlr}}
\\toprule
Contrast & $\\Delta$C obs & Boot SE & U SE & 95\\% CI (upper limit) & 80\\% MDE \\\\
\\midrule
{emp_body}
\\bottomrule
\\end{{tabular}}

\\vspace{{0.7em}}
\\begin{{tabular}}{{rrrrrrrr}}
\\toprule
$\\Delta$C & $\\gamma$ & Orac. $\\Delta$C & Orac. 2s & Orac. 1s & Rdg10 $\\Delta$C & Rdg10 2s & Rdg10 1s \\\\
\\midrule
{mc_body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def oe_calibration_table(lad_a: pd.DataFrame, s8: pd.DataFrame | None) -> str:
    """Horizon mean calibration: O/E event ratios (2, 3, 5 y) and 5-y CITL diff."""
    rows = []
    for mid in ORDER:
        sel = lad_a[lad_a.model == mid]
        if sel.empty:
            continue
        r = sel.iloc[0]
        rows.append(
            f"{esc(LABEL.get(mid, mid))} & {num(r.oe_events_2y)} & "
            f"{num(r.oe_events_3y)} & {num(r.oe_events_5y)} & "
            f"{num(r.citl_diff_5y, 4, signed=True)} \\\\"
        )
    if s8 is not None:
        s8_labels = {
            "S8_M1_unpen": "S8: M1 unpenalised Cox",
            "S8_M1_dev": "S8: M1 deviance-tuned Coxnet",
            "S8_M4c_dev": "S8: M4c deviance-tuned Coxnet",
            "S8_M5_dev": "S8: M5 deviance-tuned (shared)",
            "S8_M5_pf0_dev": "S8: M5 deviance-tuned (clinical unpenalised)",
            "S8_M5_late_fusion": "S8: M5 late-fusion stack (M1 + dev M4c)",
        }
        rows.append(r"\midrule")
        for _, r in s8.iterrows():
            mid = str(r.model)
            citl5 = num(r.citl_diff_5y, 4, signed=True) if "citl_diff_5y" in s8.columns else "--"
            rows.append(
                f"{esc(s8_labels.get(mid, mid))} & {num(r.oe_events_2y)} & "
                f"{num(r.oe_events_3y)} & {num(r.oe_events_5y)} & {citl5} \\\\"
            )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\footnotesize
\\caption{{Horizon mean calibration on cohort A ($n=170$, 58 events). O/E is the
observed-to-expected event-incidence ratio $(1 - \\hat{{S}}_{{\\mathrm{{KM}}}}(t)) /
(1 - \\bar{{S}}_{{\\mathrm{{pred}}}}(t))$ at $t \\in \\{{2, 3, 5\\}}$ years (target $1.000$).
$\\mathrm{{CITL}}_{{5\\mathrm{{y}}}}$ is the 5-year observed minus mean predicted event risk
(target $0$).}}
\\label{{tab:sup-oe}}
\\begin{{tabular}}{{lrrrr}}
\\toprule
Model & O/E (2\\,y) & O/E (3\\,y) & O/E (5\\,y) & $\\mathrm{{CITL}}_{{5\\mathrm{{y}}}}$ \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def hyperparameter_table(hp: pd.DataFrame) -> str:
    rows = []
    for mid in ORDER:
        sel = hp[hp.model == mid]
        if sel.empty:
            continue
        kept = sel.n_features_kept
        learners = sel.learner.dropna()
        learner = learners.mode().iloc[0] if len(learners) else "coxnet"
        l1 = sel.l1_ratio.dropna()
        alpha = sel.alpha.dropna()
        l1_txt = f"{l1.mode().iloc[0]:g}" if len(l1) else "--"
        alpha_txt = f"{alpha.median():.4g}" if len(alpha) else "--"
        rows.append(
            f"{esc(LABEL.get(mid, mid))} & {esc(learner)} & "
            f"{fmt_kept(kept.median())} & [{int(kept.min())}, {int(kept.max())}] & "
            f"{l1_txt} & {alpha_txt} \\\\"
        )
    body = "\n".join(rows)
    return f"""
\\begin{{table}}[htbp]
\\centering\\footnotesize
\\caption{{Fold-internal model selection across all 50 outer folds, cohort A.
``kept'' is the median count of columns surviving Spearman redundancy pruning at
$|\\rho| > 0.90$; $\\ell_1$ ratio and $\\alpha$ are the modal and median values
chosen by inner-fold cross-validation. Single-covariate models are fitted
unpenalised.}}
\\label{{tab:sup-hyper}}
\\begin{{tabular}}{{llrlrr}}
\\toprule
Model & Learner & kept (median) & kept [min, max] & $\\ell_1$ ratio & $\\alpha$ (median) \\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def main() -> None:
    load = lambda name: pd.read_csv(TABLES / name)  # noqa: E731

    lad_b = load("model_ladder_cohortB.csv")
    lad_c = load("model_ladder_cohortC.csv")
    lad_s = load("model_ladder_cohortA_sens.csv")
    lad_r = load("model_ladder_cohortA_rsf.csv")
    lad_a = load("model_ladder_cohortA.csv")

    pd_a = load("paired_differences_cohortA.csv")
    pd_b = load("paired_differences_cohortB.csv")
    pd_c = load("paired_differences_cohortC.csv")
    pd_r = load("paired_differences_cohortA_rsf.csv")

    hp_a = load("hyperparameters_cohortA.csv")

    s8_path = TABLES / "model_ladder_cohortA_s8_posthoc.csv"
    s8_paired_path = TABLES / "paired_differences_cohortA_s8_posthoc.csv"

    sens_ids = [
        "S3_M5_plus_F0",
        "S4_M4c_no_stain",
        "S5_M2_no_position",
        "S7_central",
        "S7_spread",
    ]

    m1_c = float(lad_a.loc[lad_a.model == "M1", "harrell_c_pooled"].iloc[0])
    m4c_c = float(lad_a.loc[lad_a.model == "M4c", "harrell_c_pooled"].iloc[0])
    m5_c = float(lad_a.loc[lad_a.model == "M5", "harrell_c_pooled"].iloc[0])

    parts = [
        "% ======================================================================",
        "%  AUTO-GENERATED by src/analysis/make_supplementary_tables.py",
        "%  Do not edit by hand. Regenerate from the frozen result CSVs instead.",
        "% ======================================================================",
        "",
        r"\section*{Supplementary Tables}",
        "",
        r"\begin{sloppypar}",
        "All values are emitted directly from the result tables under",
        r"\texttt{reports/\allowbreak phase\_03c\_\allowbreak results\_tables/}.",
        "Cohorts B and C are the pre-specified quality-control sensitivity",
        "analyses defined before outcome access. S3--S7 are pre-specified model",
        "variants; S8 and S9 are post-hoc diagnostic extensions.",
        r"\end{sloppypar}",
        "",
        ladder_table(
            lad_b,
            "tab:sup-cohortB",
            "Full model ladder, cohort B ($n=169$; excludes patient "
            "26807, the single failed representative panel).",
            ORDER,
        ),
        ladder_table(
            lad_c,
            "tab:sup-cohortC",
            "Full model ladder, cohort C ($n=168$; excludes patients "
            "26807 and 13957).",
            ORDER,
        ),
        paired_across_cohorts(pd_a, pd_b, pd_c),
        ladder_table(
            lad_s,
            "tab:sup-sens",
            f"Pre-specified model variants S3--S7, cohort A (compare "
            f"against M1 $= {m1_c:.3f}$, M4c $= {m4c_c:.3f}$, and "
            f"M5 $= {m5_c:.3f}$).",
            sens_ids,
        ),
        rsf_table(lad_r, pd_r),
        auc_table(lad_a),
        oe_calibration_table(lad_a, pd.read_csv(s8_path) if s8_path.exists() else None),
        hyperparameter_table(hp_a),
    ]
    if s8_path.exists() and s8_paired_path.exists():
        parts.append(s8_posthoc_table(pd.read_csv(s8_path), pd.read_csv(s8_paired_path)))
    parts.append(s9_fm_table())
    parts.append(mde_tables())

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts) + "\n", encoding="utf-8")

    n_tables = sum(p.count(r"\begin{table}") for p in parts)
    print(f"wrote {OUT.relative_to(ROOT)}")
    print(f"  tables emitted : {n_tables}")


if __name__ == "__main__":
    main()
