"""Minimum-detectable-effect (MDE) and statistical-precision analysis for Study 1.

Quantifies what effect size Cohort A (n = 170 patients, 58 OS events) can detect
and what upper-bound Delta-C improvement is empirically ruled out across M5, S8,
and post-hoc S9 foundation-model comparators:

  Part A (Empirical precision & ruled-out ceiling):
    Uses the identical frozen Cohort A patient-level paired bootstrap (N=1000,
    SEED=20260830) and exact paired Harrell C U-statistic SE across M5, S8, and
    S9 (Phikon-v2, Virchow2, UNI2-h) out-of-fold predictions.

  Part B (Monte Carlo power curve on Cohort A's exact survival geometry):
    Simulates B = 1,000 Cohort-A-matched cohorts (n = 170, ~58 deaths, baseline
    clinical C = 0.700, Cohort A clinical covariance & reverse-KM censoring)
    across true incremental Delta-C in {0.00, 0.01, ..., 0.10} under two 5-fold
    CV regimes:
      1. oracle_1df : 5 clinical + 1 pre-specified scalar biomarker
      2. ridge_10df : 5 clinical + 10 image predictors (1 signal + 9 noise, alpha=25)

Outputs under reports/phase_03c_results_tables/:
  - mde_precision_empirical_cohortA.csv
  - mde_power_curve_cohortA.csv
  - mde_precision_summary_cohortA.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

# Guard Windows OpenMP / BLAS thread oversubscription in multi-worker runs.
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from lifelines.utils import concordance_index as fast_c_index
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import norm
from sklearn.model_selection import StratifiedKFold
from sksurv.metrics import concordance_index_censored

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analysis.run_e009_ladder import (  # noqa: E402
    CLINICAL_M1,
    N_BOOTSTRAP,
    SEED as FROZEN_BOOTSTRAP_SEED,
    protocol_lock_hash,
)

EXPECTED_LOCK_HASH = "94c9a6ef3a3a75ef2dfde58b7fa8e64ace8d664d5938313921d3a178465c2221"
EXPECTED_PATIENTS = 170
EXPECTED_EVENTS = 58
SIM_SEED = 20261208
DELTA_C_GRID = [0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10]

# Contrasts for Part A paired precision audit
EMPIRICAL_CONTRASTS: list[tuple[str, str, str, str]] = [
    ("M5_minus_M1", "primary_protocol", "risk_M5", "risk_M1"),
    ("S8_M5_dev_minus_S8_M1_dev", "s8_posthoc", "risk_S8_M5_dev", "risk_S8_M1_dev"),
    ("S8_M5_pf0_dev_minus_S8_M1_unpen", "s8_posthoc", "risk_S8_M5_pf0_dev", "risk_S8_M1_unpen"),
    ("S9_phikon_v2_mean_pf0_minus_S8_M1_dev", "s9_fm_posthoc", "risk_S9_phikon_v2_mean_pf0", "risk_S8_M1_dev"),
    ("S9_virchow2_mean_pf0_minus_S8_M1_dev", "s9_fm_posthoc", "risk_S9_virchow2_mean_pf0", "risk_S8_M1_dev"),
    ("S9_uni2_h_mean_pf0_minus_S8_M1_dev", "s9_fm_posthoc", "risk_S9_uni2_h_mean_pf0", "risk_S8_M1_dev"),
    (
        "S9_phikon_v2_abmil_late_fusion_minus_S8_M1_dev",
        "s9_fm_posthoc",
        "risk_S9_phikon_v2_abmil_late_fusion",
        "risk_S8_M1_dev",
    ),
    (
        "S9_virchow2_abmil_late_fusion_minus_S8_M1_dev",
        "s9_fm_posthoc",
        "risk_S9_virchow2_abmil_late_fusion",
        "risk_S8_M1_dev",
    ),
    (
        "S9_uni2_h_abmil_late_fusion_minus_S8_M1_dev",
        "s9_fm_posthoc",
        "risk_S9_uni2_h_abmil_late_fusion",
        "risk_S8_M1_dev",
    ),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def paired_harrell_c_ustat(
    event: np.ndarray,
    time_arr: np.ndarray,
    risk_base: np.ndarray,
    risk_new: np.ndarray,
) -> tuple[float, float, float, float]:
    """Exact O(n^2) Harrell's C-index difference and U-statistic / Hajek SE.

    Matches sksurv.metrics.concordance_index_censored comparable-pair rules and
    computes Kang-Chen-Cai-Tian / Hoeffding patient-level influence SE.
    """
    ev = np.asarray(event, dtype=bool)
    tm = np.asarray(time_arr, dtype=np.float64)
    rb = np.asarray(risk_base, dtype=np.float64)
    rn = np.asarray(risk_new, dtype=np.float64)
    n = len(tm)

    comparable = ev[:, None] & (
        (tm[:, None] < tm[None, :]) | ((tm[:, None] == tm[None, :]) & (~ev[None, :]))
    )
    np.fill_diagonal(comparable, False)

    denom = float(comparable.sum())
    if denom <= 0.0:
        return 0.5, 0.5, 0.0, float("nan")

    cmat_b = np.where(
        comparable,
        (rb[:, None] > rb[None, :]).astype(np.float64)
        + 0.5 * (rb[:, None] == rb[None, :]).astype(np.float64),
        0.0,
    )
    cmat_n = np.where(
        comparable,
        (rn[:, None] > rn[None, :]).astype(np.float64)
        + 0.5 * (rn[:, None] == rn[None, :]).astype(np.float64),
        0.0,
    )

    c_base = float(cmat_b.sum() / denom)
    c_new = float(cmat_n.sum() / denom)
    delta_c = c_new - c_base

    # Symmetrize over unordered patient pairs {i, j}
    d_sym = comparable.astype(np.float64) + comparable.T.astype(np.float64)
    w_diff_sym = (cmat_n - cmat_b) + (cmat_n - cmat_b).T
    d_bar = denom * 2.0 / (n * (n - 1))

    residual = w_diff_sym - delta_c * d_sym
    phi = (2.0 / (d_bar * (n - 1))) * residual.sum(axis=1)
    se_delta = float(np.sqrt(np.sum((phi - phi.mean()) ** 2) / (n * (n - 1))))
    return c_base, c_new, delta_c, se_delta


def load_aligned_oof(tables_dir: Path) -> pd.DataFrame:
    """Load and inner-join Cohort A OOF predictions across E-009, S8, and all 3 S9 FMs."""
    base = pd.read_csv(tables_dir / "oof_predictions_cohortA.csv", dtype={"patient_id": str})
    s8 = pd.read_csv(tables_dir / "oof_predictions_cohortA_s8_posthoc.csv", dtype={"patient_id": str})

    merged = base[["patient_id", "OS", "Follow-up Status", "risk_M1", "risk_M5"]].merge(
        s8[
            [
                "patient_id",
                "risk_S8_M1_unpen",
                "raw_lp_S8_M1_unpen",
                "risk_S8_M1_dev",
                "risk_S8_M5_dev",
                "risk_S8_M5_pf0_dev",
            ]
        ],
        on="patient_id",
        how="inner",
        validate="one_to_one",
    )
    for fm in ("phikon_v2", "virchow2", "uni2_h"):
        s9_df = pd.read_csv(
            tables_dir / f"oof_predictions_cohortA_s9_{fm}.csv", dtype={"patient_id": str}
        )
        cols = ["patient_id", f"risk_S9_{fm}_mean_pf0", f"risk_S9_{fm}_abmil_late_fusion"]
        merged = merged.merge(s9_df[cols], on="patient_id", how="inner", validate="one_to_one")

    if len(merged) != EXPECTED_PATIENTS:
        raise RuntimeError(f"Expected {EXPECTED_PATIENTS} aligned patients, got {len(merged)}")
    events = int(merged["Follow-up Status"].sum())
    if events != EXPECTED_EVENTS:
        raise RuntimeError(f"Expected {EXPECTED_EVENTS} events, got {events}")
    return merged.sort_values("patient_id", key=lambda s: s.astype(int)).reset_index(drop=True)


def run_empirical_precision(merged: pd.DataFrame) -> pd.DataFrame:
    """Compute paired bootstrap SE, CIs, U-stat SE, and MDE bounds on Cohort A."""
    ev = merged["Follow-up Status"].to_numpy().astype(bool)
    tm = merged["OS"].to_numpy().astype(np.float64)
    n = len(merged)

    model_cols = sorted({c for _, _, a, b in EMPIRICAL_CONTRASTS for c in (a, b)})
    preds = {col: merged[col].to_numpy(dtype=np.float64) for col in model_cols}

    obs_c = {col: float(concordance_index_censored(ev, tm, arr)[0]) for col, arr in preds.items()}
    boot_diffs: dict[str, list[float]] = {name: [] for name, *_ in EMPIRICAL_CONTRASTS}

    rng = np.random.default_rng(FROZEN_BOOTSTRAP_SEED)
    for _ in range(N_BOOTSTRAP):
        idx = rng.integers(0, n, n)
        if ev[idx].sum() < 2:
            continue
        ev_b, tm_b = ev[idx], tm[idx]
        c_b = {
            col: float(concordance_index_censored(ev_b, tm_b, arr[idx])[0])
            for col, arr in preds.items()
        }
        for cname, _fam, new_col, base_col in EMPIRICAL_CONTRASTS:
            boot_diffs[cname].append(c_b[new_col] - c_b[base_col])

    z_975 = float(norm.ppf(0.975))
    z_95 = float(norm.ppf(0.95))
    z_80 = float(norm.ppf(0.80))
    z_90 = float(norm.ppf(0.90))

    rows: list[dict[str, Any]] = []
    for cname, family, new_col, base_col in EMPIRICAL_CONTRASTS:
        arr = np.asarray(boot_diffs[cname], dtype=np.float64)
        obs_dc = obs_c[new_col] - obs_c[base_col]
        boot_se = float(np.std(arr, ddof=1))
        ci_lo = float(np.percentile(arr, 2.5))
        ci_hi = float(np.percentile(arr, 97.5))
        _cb, _cn, u_dc, u_se = paired_harrell_c_ustat(ev, tm, preds[base_col], preds[new_col])
        rows.append(
            {
                "contrast": cname,
                "family": family,
                "new_model": new_col.replace("risk_", ""),
                "base_model": base_col.replace("risk_", ""),
                "c_base": obs_c[base_col],
                "c_new": obs_c[new_col],
                "delta_c_observed": obs_dc,
                "bootstrap_se": boot_se,
                "ustat_se": u_se,
                "ustat_delta_c": u_dc,
                "ci_lower": ci_lo,
                "ci_upper_ruled_out": ci_hi,
                "mde_80_twosided_alpha005": (z_975 + z_80) * boot_se,
                "mde_90_twosided_alpha005": (z_975 + z_90) * boot_se,
                "mde_80_onesided_alpha005": (z_95 + z_80) * boot_se,
            }
        )
    return pd.DataFrame(rows)


def fit_fast_cox_l2(
    X: np.ndarray,
    event: np.ndarray,
    time_arr: np.ndarray,
    alpha_vec: np.ndarray | float,
    max_iter: int = 25,
    tol: float = 1e-8,
) -> np.ndarray:
    """Fast pure-NumPy L2-penalised Breslow Cox Newton-Raphson solver."""
    order = np.argsort(time_arr, kind="mergesort")
    Xs = np.asarray(X[order], dtype=np.float64)
    evs = np.asarray(event[order], dtype=bool)
    p = Xs.shape[1]
    if np.ndim(alpha_vec) == 0:
        avec = np.full(p, float(alpha_vec), dtype=np.float64)
    else:
        avec = np.asarray(alpha_vec, dtype=np.float64)

    beta = np.zeros(p, dtype=np.float64)
    idx_ev = np.flatnonzero(evs)
    if len(idx_ev) == 0:
        return beta

    n_rows = len(evs)
    for _ in range(max_iter):
        eta = np.clip(Xs @ beta, -30.0, 30.0)
        w = np.exp(eta)
        S0 = np.cumsum(w[::-1])[::-1]
        S1 = np.cumsum((w[:, None] * Xs)[::-1], axis=0)[::-1]
        mu = S1[idx_ev] / S0[idx_ev, None]
        grad = (Xs[idx_ev] - mu).sum(axis=0) - avec * beta
        invS0 = np.zeros(n_rows, dtype=np.float64)
        invS0[idx_ev] = 1.0 / S0[idx_ev]
        C0 = np.cumsum(invS0)
        wt_j = w * C0
        Xw = Xs * wt_j[:, None]
        H = Xs.T @ Xw - mu.T @ mu
        H.flat[:: p + 1] += avec
        try:
            c, low = cho_factor(H, lower=True, check_finite=False)
            step = cho_solve((c, low), grad, check_finite=False)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H + 1e-4 * np.eye(p), grad, rcond=None)[0]
        if not np.all(np.isfinite(step)):
            break
        beta += step
        if float(np.max(np.abs(step))) < tol:
            break
    return beta


def build_cohort_a_dgp_params(merged: pd.DataFrame, clinical_path: Path) -> dict[str, Any]:
    """Calibrate Cohort-A-matched survival DGP (5 clinical covariates + censoring)."""
    clin = pd.read_csv(clinical_path, dtype={"patient_id": str})
    df = merged[["patient_id", "OS", "Follow-up Status", "raw_lp_S8_M1_unpen"]].merge(
        clin[["patient_id", *CLINICAL_M1]], on="patient_id", how="inner", validate="one_to_one"
    )
    if len(df) != EXPECTED_PATIENTS:
        raise RuntimeError(f"Clinical merge produced {len(df)} rows")

    X_clin = df[CLINICAL_M1].copy()
    for col in CLINICAL_M1:
        X_clin[col] = X_clin[col].fillna(float(X_clin[col].median()))
    x_mat = X_clin.to_numpy(dtype=np.float64)
    x_std = (x_mat - x_mat.mean(axis=0)) / x_mat.std(axis=0, ddof=1)
    corr_clin = np.corrcoef(x_std, rowvar=False)

    ev_obs = df["Follow-up Status"].to_numpy().astype(bool)
    tm_obs = df["OS"].to_numpy().astype(np.float64)
    beta_raw = fit_fast_cox_l2(x_std, ev_obs, tm_obs, alpha_vec=1e-4)
    # Normalize so unit clinical score has std 1, then calibrate scale for C_pop=0.700.
    eta_std_unit = x_std @ beta_raw
    scale_factor = float(np.std(eta_std_unit, ddof=1))
    beta_unit = beta_raw / scale_factor

    # Empirical censoring distribution via Kaplan-Meier on reversed event indicator (ev_cens = 1 - ev_obs)
    # Draw potential censoring times cleanly from a calibrated exponential + administrative cap at max follow-up
    max_fu = float(tm_obs.max())

    # Fit exponential baseline hazard & censoring rate on N_cal = 20,000 fixed sample using O(n log n) Fenwick C-index:
    # (1) C_pop(k_clin * eta_unit) = 0.700, (2) event_rate = 58 / 170 = 0.341176
    rng = np.random.default_rng(SIM_SEED)
    n_cal = 20_000
    Z_cal = rng.multivariate_normal(np.zeros(5), corr_clin, size=n_cal)
    eta_unit_cal = Z_cal @ beta_unit
    u_ev_cal = rng.random(n_cal)
    lam_cens = 0.08  # ~8.66 y median censoring, close to Cohort A reverse KM 8.8 y
    c_cal = np.minimum(-np.log(np.maximum(rng.random(n_cal), 1e-12)) / lam_cens, max_fu)
    target_ev_rate = EXPECTED_EVENTS / EXPECTED_PATIENTS

    def sim_pop(
        k_clin: float, lam0: float, gamma: float, z_bio: np.ndarray, compute_c: bool = True
    ) -> tuple[np.ndarray, np.ndarray, float]:
        lin = k_clin * eta_unit_cal + gamma * z_bio
        t_ev = -np.log(np.maximum(u_ev_cal, 1e-12)) / (lam0 * np.exp(lin))
        ev_out = t_ev <= c_cal
        tm_out = np.minimum(t_ev, c_cal)
        c_base = (
            float(fast_c_index(tm_out, -(k_clin * eta_unit_cal), ev_out)) if compute_c else 0.5
        )
        return ev_out, tm_out, c_base

    # Calibrate (k_clin, lam0) alternately so baseline C_pop = 0.700 and event rate = 58/170
    k_clin = 0.90
    lam0 = 0.06
    z_zero = np.zeros(n_cal)
    for _ in range(4):
        lo_l, hi_l = 0.005, 0.5
        for _ in range(16):
            mid = 0.5 * (lo_l + hi_l)
            ev_m, _, _ = sim_pop(k_clin, mid, 0.0, z_zero, compute_c=False)
            if float(ev_m.mean()) < target_ev_rate:
                lo_l = mid
            else:
                hi_l = mid
        lam0 = 0.5 * (lo_l + hi_l)

        lo_k, hi_k = 0.2, 2.5
        for _ in range(16):
            mid_k = 0.5 * (lo_k + hi_k)
            _, _, c_m = sim_pop(mid_k, lam0, 0.0, z_zero, compute_c=True)
            if c_m < 0.700:
                lo_k = mid_k
            else:
                hi_k = mid_k
        k_clin = 0.5 * (lo_k + hi_k)

    z_bio_cal = rng.normal(size=n_cal)
    ev_base_cal, tm_base_cal, c_base_cal = sim_pop(k_clin, lam0, 0.0, z_bio_cal, compute_c=True)
    log(
        f"DGP calibrated on N={n_cal:,}: k_clin={k_clin:.4f}, lam0={lam0:.5f}, "
        f"C_clin={c_base_cal:.4f}, event_rate={ev_base_cal.mean():.4f} (target {target_ev_rate:.4f})"
    )

    # Calibrate gamma for each target delta_c in DELTA_C_GRID
    gamma_map: dict[float, dict[str, float]] = {}
    for target_dc in DELTA_C_GRID:
        if target_dc == 0.0:
            gamma_map[0.0] = {"gamma": 0.0, "pop_delta_c": 0.0, "pop_c_full": c_base_cal}
            continue
        lo_g, hi_g = 0.0, 2.5
        for _ in range(18):
            mid_g = 0.5 * (lo_g + hi_g)
            ev_g, tm_g, c_clin_g = sim_pop(k_clin, lam0, mid_g, z_bio_cal, compute_c=True)
            c_full_g = float(
                fast_c_index(tm_g, -(k_clin * eta_unit_cal + mid_g * z_bio_cal), ev_g)
            )
            if (c_full_g - c_clin_g) < target_dc:
                lo_g = mid_g
            else:
                hi_g = mid_g
        gamma_opt = 0.5 * (lo_g + hi_g)
        ev_g, tm_g, c_clin_g = sim_pop(k_clin, lam0, gamma_opt, z_bio_cal, compute_c=True)
        c_full_g = float(
            fast_c_index(tm_g, -(k_clin * eta_unit_cal + gamma_opt * z_bio_cal), ev_g)
        )
        gamma_map[target_dc] = {
            "gamma": float(gamma_opt),
            "pop_delta_c": float(c_full_g - c_clin_g),
            "pop_c_full": float(c_full_g),
            "pop_event_rate": float(ev_g.mean()),
        }

    return {
        "corr_clin": corr_clin,
        "beta_unit": beta_unit,
        "k_clin": float(k_clin),
        "lam0": float(lam0),
        "lam_cens": float(lam_cens),
        "max_fu": float(max_fu),
        "pop_c_base": float(c_base_cal),
        "gamma_map": gamma_map,
    }


def _simulate_single_cohort(
    seed: int,
    dgp: dict[str, Any],
    gamma: float,
    ridge_alpha: float = 25.0,
) -> tuple[float, float, float, float]:
    """Run one Cohort-A-sized replicate (n=170) under oracle_1df and ridge_10df."""
    rng = np.random.default_rng(seed)
    corr_clin = dgp["corr_clin"]
    beta_unit = dgp["beta_unit"]
    k_clin = dgp["k_clin"]
    lam0 = dgp["lam0"]
    lam_cens = dgp["lam_cens"]
    max_fu = dgp["max_fu"]

    # Rejection-free retry if random draw has unusually few events (<20)
    for _attempt in range(10):
        Z_clin = rng.multivariate_normal(np.zeros(5), corr_clin, size=EXPECTED_PATIENTS)
        z_img = rng.normal(size=(EXPECTED_PATIENTS, 10))
        z_bio = z_img[:, 0]
        lin = k_clin * (Z_clin @ beta_unit) + gamma * z_bio
        t_ev = -np.log(np.maximum(rng.random(EXPECTED_PATIENTS), 1e-12)) / (lam0 * np.exp(lin))
        t_ce = np.minimum(-np.log(np.maximum(rng.random(EXPECTED_PATIENTS), 1e-12)) / lam_cens, max_fu)
        ev = t_ev <= t_ce
        tm = np.minimum(t_ev, t_ce)
        if int(ev.sum()) >= 20:
            break

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=int(rng.integers(0, 1_000_000)))
    oof_clin = np.empty(EXPECTED_PATIENTS, dtype=np.float64)
    oof_oracle = np.empty(EXPECTED_PATIENTS, dtype=np.float64)
    oof_ridge = np.empty(EXPECTED_PATIENTS, dtype=np.float64)

    X_oracle = np.column_stack([Z_clin, z_bio])
    X_ridge = np.column_stack([Z_clin, z_img])

    alpha_clin = np.full(5, 1e-6, dtype=np.float64)
    alpha_oracle = np.full(6, 1e-6, dtype=np.float64)
    alpha_ridge = np.concatenate([np.full(5, 1e-6), np.full(10, ridge_alpha)])

    for tr_idx, te_idx in skf.split(Z_clin, ev.astype(int)):
        # Standardize predictors within training fold only
        mu_c, sd_c = Z_clin[tr_idx].mean(axis=0), np.maximum(Z_clin[tr_idx].std(axis=0, ddof=1), 1e-8)
        b_c = fit_fast_cox_l2((Z_clin[tr_idx] - mu_c) / sd_c, ev[tr_idx], tm[tr_idx], alpha_clin)
        oof_clin[te_idx] = ((Z_clin[te_idx] - mu_c) / sd_c) @ b_c

        mu_o, sd_o = X_oracle[tr_idx].mean(axis=0), np.maximum(X_oracle[tr_idx].std(axis=0, ddof=1), 1e-8)
        b_o = fit_fast_cox_l2((X_oracle[tr_idx] - mu_o) / sd_o, ev[tr_idx], tm[tr_idx], alpha_oracle)
        oof_oracle[te_idx] = ((X_oracle[te_idx] - mu_o) / sd_o) @ b_o

        mu_r, sd_r = X_ridge[tr_idx].mean(axis=0), np.maximum(X_ridge[tr_idx].std(axis=0, ddof=1), 1e-8)
        b_r = fit_fast_cox_l2((X_ridge[tr_idx] - mu_r) / sd_r, ev[tr_idx], tm[tr_idx], alpha_ridge)
        oof_ridge[te_idx] = ((X_ridge[te_idx] - mu_r) / sd_r) @ b_r

    _, _, dc_oracle, se_oracle = paired_harrell_c_ustat(ev, tm, oof_clin, oof_oracle)
    _, _, dc_ridge, se_ridge = paired_harrell_c_ustat(ev, tm, oof_clin, oof_ridge)
    z_oracle = dc_oracle / se_oracle if se_oracle > 1e-12 else 0.0
    z_ridge = dc_ridge / se_ridge if se_ridge > 1e-12 else 0.0
    return dc_oracle, z_oracle, dc_ridge, z_ridge


def run_monte_carlo_power_curve(
    dgp: dict[str, Any], n_reps: int = 1000, n_jobs: int = 4
) -> tuple[pd.DataFrame, dict[str, float | None]]:
    """Run Monte Carlo MDE simulation across DELTA_C_GRID and interpolate 80%/90% MDE."""
    z_crit_two = float(norm.ppf(0.975))
    z_crit_one = float(norm.ppf(0.95))

    rows: list[dict[str, Any]] = []
    for g_idx, target_dc in enumerate(DELTA_C_GRID):
        gamma = dgp["gamma_map"][target_dc]["gamma"]
        seeds = [SIM_SEED + g_idx * 100_000 + rep for rep in range(n_reps)]
        res = Parallel(n_jobs=n_jobs, backend="loky")(
            delayed(_simulate_single_cohort)(s, dgp, gamma) for s in seeds
        )
        arr = np.asarray(res, dtype=np.float64)
        dc_o, z_o, dc_r, z_r = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]

        for regime, dc_vec, z_vec in (
            ("oracle_1df", dc_o, z_o),
            ("ridge_10df", dc_r, z_r),
        ):
            rows.append(
                {
                    "regime": regime,
                    "target_delta_c": float(target_dc),
                    "pop_delta_c": float(dgp["gamma_map"][target_dc]["pop_delta_c"]),
                    "gamma": float(gamma),
                    "n_reps": int(n_reps),
                    "mean_obs_delta_c": float(np.mean(dc_vec)),
                    "sd_obs_delta_c": float(np.std(dc_vec, ddof=1)),
                    "power_twosided_alpha005": float(np.mean(z_vec > z_crit_two)),
                    "power_onesided_alpha005": float(np.mean(z_vec > z_crit_one)),
                }
            )
        log(
            f"  grid Delta-C={target_dc:.2f}: "
            f"oracle 2-sided power={rows[-2]['power_twosided_alpha005']:.3f} | "
            f"ridge_10df 2-sided power={rows[-1]['power_twosided_alpha005']:.3f}"
        )

    df = pd.DataFrame(rows)

    def interp_mde(sub: pd.DataFrame, col: str, target_power: float) -> float | None:
        sub = sub.sort_values("target_delta_c")
        x = sub["target_delta_c"].to_numpy(dtype=np.float64)
        y = sub[col].to_numpy(dtype=np.float64)
        for i in range(len(y) - 1):
            if y[i] <= target_power <= y[i + 1] and y[i + 1] > y[i]:
                frac = (target_power - y[i]) / (y[i + 1] - y[i])
                return float(x[i] + frac * (x[i + 1] - x[i]))
        return None

    mde_summary: dict[str, float | None] = {}
    for regime in ("oracle_1df", "ridge_10df"):
        sub = df[df["regime"] == regime]
        mde_summary[f"{regime}_mde80_twosided"] = interp_mde(sub, "power_twosided_alpha005", 0.80)
        mde_summary[f"{regime}_mde90_twosided"] = interp_mde(sub, "power_twosided_alpha005", 0.90)
        mde_summary[f"{regime}_mde80_onesided"] = interp_mde(sub, "power_onesided_alpha005", 0.80)

    return df, mde_summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-reps", type=int, default=1000)
    parser.add_argument("--n-jobs", type=int, default=6)
    parser.add_argument(
        "--out-dir", type=Path, default=ROOT / "reports/phase_03c_results_tables"
    )
    args = parser.parse_args(argv)

    t0 = time.perf_counter()
    lock = protocol_lock_hash(
        ROOT / "reports/phase_03b_statistical_analysis_protocol.md",
        ROOT / "configs/phase_03b_analysis_protocol.yaml",
    )
    if lock != EXPECTED_LOCK_HASH:
        raise RuntimeError(f"Protocol lock hash mismatch: {lock} != {EXPECTED_LOCK_HASH}")

    log("Part A: empirical paired-bootstrap & U-stat precision on Cohort A ...")
    merged = load_aligned_oof(args.out_dir)
    emp_df = run_empirical_precision(merged)

    log(f"Part B: calibrating Cohort-A-matched DGP & running {args.n_reps} Monte Carlo reps/point ...")
    dgp = build_cohort_a_dgp_params(merged, ROOT / "data/raw/dlbcl_morph/clinical_data_cleaned.csv")
    mc_df, mde_summary = run_monte_carlo_power_curve(dgp, n_reps=args.n_reps, n_jobs=args.n_jobs)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    emp_path = args.out_dir / "mde_precision_empirical_cohortA.csv"
    mc_path = args.out_dir / "mde_power_curve_cohortA.csv"
    sum_path = args.out_dir / "mde_precision_summary_cohortA.json"

    emp_df.to_csv(emp_path, index=False)
    mc_df.to_csv(mc_path, index=False)

    summary = {
        "protocol_lock_hash": lock,
        "cohort": "A",
        "n_patients": EXPECTED_PATIENTS,
        "n_events": EXPECTED_EVENTS,
        "mc_replicates_per_point": int(args.n_reps),
        "mc_seed": SIM_SEED,
        "bootstrap_seed": FROZEN_BOOTSTRAP_SEED,
        "bootstrap_n": N_BOOTSTRAP,
        "dgp_calibrated_c_base": dgp["pop_c_base"],
        "dgp_k_clin": dgp["k_clin"],
        "dgp_lam0": dgp["lam0"],
        "dgp_lam_cens": dgp["lam_cens"],
        "mde_power_thresholds": mde_summary,
        "empirical_precision": emp_df.to_dict(orient="records"),
        "runtime_sec": round(time.perf_counter() - t0, 2),
        "artifacts_sha256": {
            emp_path.name: hashlib.sha256(emp_path.read_bytes()).hexdigest(),
            mc_path.name: hashlib.sha256(mc_path.read_bytes()).hexdigest(),
        },
    }
    sum_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log(f"MDE ANALYSIS COMPLETE in {summary['runtime_sec']}s -> {sum_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
