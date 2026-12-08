"""S9: Post-hoc pathology foundation-model comparator on frozen Cohort A splits.

POST-HOC DIAGNOSTIC AMENDMENT (NOT part of signed Protocol v1.1):
Evaluates frozen pathology foundation model (FM) patch embeddings under the
identical Cohort A (n = 170, 58 events) repeated nested patient-level CV splits
(`data/manifests/split_ids.csv`) and fold-internal preprocessing rules used by
E-009 and S8.

For a given extracted FM embedding bundle (`patch_embeddings_fp16.npy` +
`patch_index.csv`), evaluates up to five pre-specified S9 formulations:
  1. `S9_<fm>_mean_ridge`        : FM-only L2-penalised Cox (exact thin-SVD ridge,
                                   inner-CV deviance-tuned)
  2. `S9_<fm>_mean_pf0`          : Clinical (M1, unpenalised pf=0) + FM mean
                                   embedding (SVD-ridge, inner-CV deviance-tuned)
  3. `S9_<fm>_mean_late_fusion`  : Fold-internal Cox stack of unpenalised clinical
                                   LP + inner-CV `S9_<fm>_mean_ridge` LP
  4. `S9_<fm>_abmil`             : Gated Attention-MIL over eligible patch bags
                                   (fold-internal Breslow PLL + early stopping)
  5. `S9_<fm>_abmil_late_fusion` : Fold-internal Cox stack of unpenalised clinical
                                   LP + inner-CV `S9_<fm>_abmil` risk score

All preprocessing, SVD projections, hyperparameter tuning, ABMIL training,
baseline hazard estimation, and stacking remain strictly inside outer training
folds. Outputs mirror the E-009 / S8 table, OOF, survival, hyperparameter, and
run-summary schema under `reports/phase_03c_results_tables/`.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
from pathlib import Path
from typing import Any

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
import sklearn
import sksurv
from sklearn.model_selection import StratifiedKFold
from sksurv.functions import StepFunction
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.nonparametric import kaplan_meier_estimator

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analysis.run_e009_ladder import (  # noqa: E402
    AUC_HORIZONS,
    CATEGORICAL_COLUMNS,
    CLINICAL_M1,
    EVENT_COLUMN,
    EXPECTED_EVENTS,
    EXPECTED_PATIENTS,
    HORIZON_TIMES,
    SEED,
    TIME_COLUMN,
    TIME_GRID,
    evaluate,
    paired_bootstrap,
    protocol_lock_hash,
    sha256,
    survival_array,
    survival_probabilities,
)
from src.analysis.run_s8_posthoc_diagnostics import (  # noqa: E402
    breslow_partial_loglik,
    preprocess_fold,
)

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

EXPECTED_TOTAL_PATCHES = 30_007
EXPECTED_ELIGIBLE_PATCHES = 29_464
SVD_ALPHA_GRID: np.ndarray | None = None
ABMIL_WEIGHT_DECAYS = (1e-2, 1e-1)
ABMIL_MAX_EPOCHS = 60
ABMIL_PATIENCE = 15
ABMIL_INNER_EPOCHS = 25
ABMIL_LR = 1e-3


def default_alpha_grid(embed_dim: int) -> np.ndarray:
    """Scale L2 ridge grid with embedding dimension so SVD Cox fits stay well-conditioned."""
    return max(1.0, float(embed_dim) / 100.0) * np.logspace(0.0, 4.0, 12)


# =============================================================================
# Embedding loading & alignment
# =============================================================================
def load_and_align_embeddings(
    embeddings_dir: Path,
    patch_qc_path: Path,
    cohort_patients: list[str],
    allow_subset: bool = False,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Join patch embeddings to frozen patch_qc.csv and aggregate eligible patches per patient."""
    emb_path = embeddings_dir / "patch_embeddings_fp16.npy"
    idx_path = embeddings_dir / "patch_index.csv"
    if not emb_path.is_file() or not idx_path.is_file():
        raise FileNotFoundError(
            f"Expected patch_embeddings_fp16.npy and patch_index.csv in {embeddings_dir}"
        )

    embeddings = np.load(emb_path, mmap_mode="r")
    index_df = pd.read_csv(idx_path, dtype={"patient_id": str, "patch_id": str})
    if len(embeddings) != len(index_df):
        raise RuntimeError(
            f"Embedding row count ({len(embeddings)}) != patch_index rows ({len(index_df)})"
        )

    qc = pd.read_csv(patch_qc_path, dtype={"patient_id": str, "patch_id": str})
    if not allow_subset and len(qc) != EXPECTED_TOTAL_PATCHES:
        raise RuntimeError(
            f"patch_qc has {len(qc)} rows, expected {EXPECTED_TOTAL_PATCHES}"
        )

    merged = index_df.merge(
        qc[["patient_id", "patch_id", "eligible_for_patch_summaries"]],
        on=["patient_id", "patch_id"],
        how="inner",
        validate="one_to_one",
    )
    if not allow_subset and len(merged) != EXPECTED_TOTAL_PATCHES:
        raise RuntimeError(
            f"Merged patch count ({len(merged)}) != expected {EXPECTED_TOTAL_PATCHES}"
        )

    eligible = merged[merged["eligible_for_patch_summaries"] == 1].copy()
    if not allow_subset and len(eligible) != EXPECTED_ELIGIBLE_PATCHES:
        raise RuntimeError(
            f"Eligible patch count ({len(eligible)}) != expected {EXPECTED_ELIGIBLE_PATCHES}"
        )

    patient_set = set(cohort_patients)
    eligible = eligible[eligible["patient_id"].isin(patient_set)].reset_index(drop=True)
    if eligible["patient_id"].nunique() != len(cohort_patients):
        missing = sorted(patient_set - set(eligible["patient_id"].unique()), key=int)
        raise RuntimeError(f"Missing eligible patches for patients: {missing[:5]}")

    dim = int(embeddings.shape[1])
    mean_embeddings = np.empty((len(cohort_patients), dim), dtype=np.float64)
    bags: dict[str, np.ndarray] = {}

    grouped = eligible.groupby("patient_id", sort=False)["row_idx"].apply(
        lambda s: s.to_numpy(dtype=np.int64)
    )
    for idx, pid in enumerate(cohort_patients):
        rows = grouped[pid]
        bag = np.asarray(embeddings[rows], dtype=np.float32)
        if not np.isfinite(bag).all():
            raise RuntimeError(f"Non-finite embeddings detected for patient {pid}")
        bags[pid] = bag
        mean_vec = bag.mean(axis=0, dtype=np.float64)
        norm = float(np.linalg.norm(mean_vec))
        mean_embeddings[idx] = (mean_vec / norm) if norm > 1e-12 else mean_vec

    return mean_embeddings, bags


# =============================================================================
# Fold-internal preprocessing & exact thin-SVD ridge Cox
# =============================================================================
def standardize_fit_transform(
    x_tr: np.ndarray, x_te: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mu = np.mean(x_tr, axis=0)
    sd = np.std(x_tr, axis=0, ddof=1)
    sd = np.where(sd > 1e-12, sd, 1.0)
    return (x_tr - mu) / sd, (x_te - mu) / sd, mu, sd


def fit_svd_projection(x_tr_std: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute thin SVD V matrix strictly on training data (X_tr = U S V^T)."""
    _u, s, vt = np.linalg.svd(x_tr_std, full_matrices=False)
    # Retain singular directions with non-negligible support; keeps exact ridge space.
    keep = s > 1e-10 * (s[0] if len(s) and s[0] > 0 else 1.0)
    if not np.any(keep):
        keep = np.ones(1, dtype=bool)
    v = vt[keep].T
    z_tr = x_tr_std @ v
    return z_tr, v


def _safe_cox_predict(model: CoxPHSurvivalAnalysis, x: np.ndarray) -> np.ndarray:
    return np.asarray(model.predict(x), dtype=float)


def fit_svd_ridge_cox(
    x_fm_tr: np.ndarray,
    y_tr: np.ndarray,
    x_fm_te: np.ndarray,
    alpha: float,
    x_clin_tr: np.ndarray | None = None,
    x_clin_te: np.ndarray | None = None,
) -> tuple[CoxPHSurvivalAnalysis, np.ndarray, np.ndarray]:
    """Fit exact L2-penalised Cox in thin-SVD space (with optional unpenalised clinical cols)."""
    x_fm_tr_s, x_fm_te_s, _mu, _sd = standardize_fit_transform(x_fm_tr, x_fm_te)
    z_tr, v = fit_svd_projection(x_fm_tr_s)
    z_te = x_fm_te_s @ v

    if x_clin_tr is not None and x_clin_te is not None:
        x_tr_comb = np.hstack([x_clin_tr, z_tr])
        x_te_comb = np.hstack([x_clin_te, z_te])
        alpha_vec = np.concatenate(
            [np.full(x_clin_tr.shape[1], 1e-6), np.full(z_tr.shape[1], float(alpha))]
        )
    else:
        x_tr_comb = z_tr
        x_te_comb = z_te
        alpha_vec = float(alpha)

    model = CoxPHSurvivalAnalysis(alpha=alpha_vec).fit(x_tr_comb, y_tr)
    return model, x_tr_comb, x_te_comb


def tune_svd_ridge_deviance(
    x_fm_tr: np.ndarray,
    y_tr: np.ndarray,
    seed: int,
    x_clin_tr: np.ndarray | None = None,
    alpha_grid: np.ndarray | None = None,
) -> dict[str, Any]:
    """Inner 5-fold CV over L2 alpha maximizing Verweij-van Houwelingen CV PLL."""
    if alpha_grid is None:
        alpha_grid = (
            SVD_ALPHA_GRID
            if SVD_ALPHA_GRID is not None
            else default_alpha_grid(x_fm_tr.shape[1])
        )
    events = np.array([row[0] for row in y_tr], dtype=bool)
    folds = list(
        StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(x_fm_tr, events)
    )
    evaluable = [i for i, (_, te) in enumerate(folds) if events[te].sum() >= 2]
    if not evaluable:
        return {"alpha": float(alpha_grid[len(alpha_grid) // 2]), "score": np.nan}

    scores = np.full((len(evaluable), len(alpha_grid)), np.nan)
    ev_outer = np.array([row[0] for row in y_tr], dtype=bool)
    tm_outer = np.array([row[1] for row in y_tr], dtype=float)

    for row_i, fi in enumerate(evaluable):
        itr, _ite = folds[fi]
        x_fm_itr_s, x_fm_full_s, _mu, _sd = standardize_fit_transform(
            x_fm_tr[itr], x_fm_tr
        )
        z_itr, v_inner = fit_svd_projection(x_fm_itr_s)
        z_full = x_fm_full_s @ v_inner

        if x_clin_tr is not None:
            x_itr_comb = np.hstack([x_clin_tr[itr], z_itr])
            x_full_comb = np.hstack([x_clin_tr, z_full])
            k_c = x_clin_tr.shape[1]
        else:
            x_itr_comb = z_itr
            x_full_comb = z_full
            k_c = 0

        for ai, alpha in enumerate(alpha_grid):
            try:
                alpha_arg: float | np.ndarray = (
                    np.concatenate([np.full(k_c, 1e-6), np.full(z_itr.shape[1], float(alpha))])
                    if k_c > 0
                    else float(alpha)
                )
                sub_model = CoxPHSurvivalAnalysis(alpha=alpha_arg).fit(x_itr_comb, y_tr[itr])
                lp_full = _safe_cox_predict(sub_model, x_full_comb)
                pll_full = breslow_partial_loglik(ev_outer, tm_outer, lp_full)
                pll_itr = breslow_partial_loglik(ev_outer[itr], tm_outer[itr], lp_full[itr])
                scores[row_i, ai] = pll_full - pll_itr
            except Exception:
                continue

    complete_cols = np.all(np.isfinite(scores), axis=0)
    if np.any(complete_cols):
        mean_scores = np.where(complete_cols, scores.mean(axis=0), np.nan)
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mean_scores = np.nanmean(scores, axis=0)

    if np.all(np.isnan(mean_scores)):
        return {"alpha": float(alpha_grid[len(alpha_grid) // 2]), "score": np.nan}

    best_idx = int(np.nanargmax(mean_scores))
    return {"alpha": float(alpha_grid[best_idx]), "score": float(mean_scores[best_idx])}


def _fold_tertile_cuts(lp_tr: np.ndarray) -> np.ndarray:
    if np.allclose(lp_tr, lp_tr[0]):
        return np.array([np.nan, np.nan])
    return np.percentile(lp_tr, [100 / 3, 200 / 3])


def fit_svd_ridge_fold(
    x_fm_tr: np.ndarray,
    y_tr: np.ndarray,
    x_fm_te: np.ndarray,
    seed: int,
    x_clin_tr: np.ndarray | None = None,
    x_clin_te: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    chosen = tune_svd_ridge_deviance(x_fm_tr, y_tr, seed, x_clin_tr=x_clin_tr)
    model, x_tr_comb, x_te_comb = fit_svd_ridge_cox(
        x_fm_tr,
        y_tr,
        x_fm_te,
        alpha=chosen["alpha"],
        x_clin_tr=x_clin_tr,
        x_clin_te=x_clin_te,
    )
    lp_tr = _safe_cox_predict(model, x_tr_comb)
    lp_te = _safe_cox_predict(model, x_te_comb)
    surv_te = survival_probabilities(model, x_te_comb, TIME_GRID)
    hor_te = survival_probabilities(model, x_te_comb, HORIZON_TIMES)
    meta = {
        "learner": "svd_ridge_pf0" if x_clin_tr is not None else "svd_ridge",
        "alpha": chosen["alpha"],
        "cv_pll": chosen["score"],
        "svd_rank": int(x_tr_comb.shape[1] - (x_clin_tr.shape[1] if x_clin_tr is not None else 0)),
        "is_zero_coef": bool(np.allclose(lp_tr, lp_tr[0])),
    }
    return lp_te, surv_te, hor_te, meta, _fold_tertile_cuts(lp_tr)


def fit_mean_late_fusion_fold(
    x_clin_tr: np.ndarray,
    x_clin_te: np.ndarray,
    x_fm_tr: np.ndarray,
    x_fm_te: np.ndarray,
    y_tr: np.ndarray,
    seed: int,
    outer_ridge_result: tuple[np.ndarray, dict[str, Any]] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    """Fold-internal 2-covariate Cox stack: unpenalised clinical LP + inner-CV SVD-ridge FM LP."""
    events_tr = np.array([row[0] for row in y_tr], dtype=bool)
    inner_folds = list(
        StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(x_clin_tr, events_tr)
    )
    oof_clin = np.zeros(len(y_tr), dtype=float)
    oof_img = np.zeros(len(y_tr), dtype=float)

    for fi, (itr, ite) in enumerate(inner_folds):
        c_mod = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr[itr], y_tr[itr])
        oof_clin[ite] = _safe_cox_predict(c_mod, x_clin_tr[ite])

        chosen_i = tune_svd_ridge_deviance(x_fm_tr[itr], y_tr[itr], seed + fi + 1)
        i_mod, _xtr_c, x_ite_c = fit_svd_ridge_cox(
            x_fm_tr[itr], y_tr[itr], x_fm_tr[ite], alpha=chosen_i["alpha"]
        )
        oof_img[ite] = _safe_cox_predict(i_mod, x_ite_c)

    clin_full = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr, y_tr)
    te_clin_lp = _safe_cox_predict(clin_full, x_clin_te)

    if outer_ridge_result is not None:
        te_img_lp, meta_ridge = outer_ridge_result
        chosen_alpha = meta_ridge["alpha"]
    else:
        chosen_img_full = tune_svd_ridge_deviance(x_fm_tr, y_tr, seed)
        img_full, _xtr_f, x_te_f = fit_svd_ridge_cox(
            x_fm_tr, y_tr, x_fm_te, alpha=chosen_img_full["alpha"]
        )
        te_img_lp = _safe_cox_predict(img_full, x_te_f)
        chosen_alpha = chosen_img_full["alpha"]

    return _fit_stack_from_lps(
        oof_clin, oof_img, te_clin_lp, te_img_lp, y_tr, chosen_alpha
    )


def _fit_stack_from_lps(
    oof_clin: np.ndarray,
    oof_img: np.ndarray,
    te_clin_lp: np.ndarray,
    te_img_lp: np.ndarray,
    y_tr: np.ndarray,
    img_hparam: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    if np.allclose(oof_img, oof_img[0]) or np.std(oof_img) <= 1e-12:
        meta_x_tr = oof_clin.reshape(-1, 1)
        meta_x_te = te_clin_lp.reshape(-1, 1)
        img_used = False
    else:
        meta_x_tr = np.column_stack([oof_clin, oof_img])
        meta_x_te = np.column_stack([te_clin_lp, te_img_lp])
        img_used = True

    meta_model = CoxPHSurvivalAnalysis(alpha=1e-6).fit(meta_x_tr, y_tr)
    lp_tr = _safe_cox_predict(meta_model, meta_x_tr)
    lp_te = _safe_cox_predict(meta_model, meta_x_te)
    surv_te = survival_probabilities(meta_model, meta_x_te, TIME_GRID)
    hor_te = survival_probabilities(meta_model, meta_x_te, HORIZON_TIMES)
    return (
        lp_te,
        surv_te,
        hor_te,
        {
            "learner": "late_fusion_cox",
            "img_used_in_stack": img_used,
            "stack_coef_clin": float(meta_model.coef_[0]),
            "stack_coef_img": float(meta_model.coef_[1]) if img_used else 0.0,
            "img_hparam": img_hparam,
            "is_zero_coef": bool(np.allclose(lp_tr, lp_tr[0])),
        },
        _fold_tertile_cuts(lp_tr),
    )


# =============================================================================
# Breslow survival estimation for arbitrary raw Cox risk scores
# =============================================================================
def fit_breslow_survival_curves(
    risk_tr: np.ndarray,
    y_tr: np.ndarray,
    risk_te: np.ndarray,
    eval_times: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit Breslow baseline cumulative hazard H0(t) on training fold and predict S_te(t)."""
    events = np.array([row[0] for row in y_tr], dtype=bool)
    times = np.array([row[1] for row in y_tr], dtype=float)

    risk_mean = float(np.mean(risk_tr))
    rel_tr = np.exp(np.clip(risk_tr - risk_mean, -30.0, 30.0))
    rel_te = np.exp(np.clip(risk_te - risk_mean, -30.0, 30.0))

    order = np.argsort(-times, kind="mergesort")
    t_sorted = times[order]
    e_sorted = events[order]
    r_sorted = rel_tr[order]

    cum_r = np.cumsum(r_sorted)
    # Unique times ascending for Breslow jumps
    unique_t, inv_desc = np.unique(-t_sorted, return_inverse=True)
    unique_t = -unique_t  # descending -> wait, -unique_t is ascending!
    # Recompute ascending cleanly:
    asc_order = np.argsort(times, kind="mergesort")
    t_asc = times[asc_order]
    e_asc = events[asc_order]
    r_asc = rel_tr[asc_order]
    uniq_asc, idx_start = np.unique(t_asc, return_index=True)

    event_times: list[float] = []
    jumps: list[float] = []
    n_tot = len(t_asc)
    suffix_risk = np.cumsum(r_asc[::-1])[::-1]
    for ui, start_i in enumerate(idx_start):
        end_i = idx_start[ui + 1] if ui + 1 < len(idx_start) else n_tot
        d_k = float(np.sum(e_asc[start_i:end_i]))
        if d_k > 0.0:
            at_risk = float(suffix_risk[start_i])
            if at_risk > 0.0:
                event_times.append(float(uniq_asc[ui]))
                jumps.append(d_k / at_risk)

    if not event_times:
        surv = np.ones((len(risk_te), len(eval_times)), dtype=float)
        return surv, np.zeros_like(risk_te, dtype=float)

    ev_t_arr = np.asarray(event_times, dtype=float)
    cum_h0 = np.cumsum(np.asarray(jumps, dtype=float))
    pos = np.searchsorted(ev_t_arr, eval_times, side="right") - 1
    h0_eval = np.where(pos >= 0, cum_h0[np.maximum(pos, 0)], 0.0)
    surv = np.clip(np.exp(-np.outer(rel_te, h0_eval)), 0.0, 1.0)
    centred_lp = risk_te - risk_mean
    return surv, centred_lp


# =============================================================================
# Compact Gated Attention-MIL (lazy torch import, vectorized across bags)
# =============================================================================
def _build_gated_abmil(embed_dim: int, hidden_dim: int = 128, attn_dim: int = 64):
    import torch
    from torch import nn

    class GatedABMIL(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.proj = nn.Sequential(
                nn.Linear(embed_dim, hidden_dim),
                nn.LayerNorm(hidden_dim),
                nn.ReLU(),
                nn.Dropout(0.25),
            )
            self.attn_v = nn.Sequential(nn.Linear(hidden_dim, attn_dim), nn.Tanh())
            self.attn_u = nn.Sequential(nn.Linear(hidden_dim, attn_dim), nn.Sigmoid())
            self.attn_w = nn.Linear(attn_dim, 1)
            self.head = nn.Linear(hidden_dim, 1)

        def forward(
            self, all_patches: torch.Tensor, bag_ids: torch.Tensor, n_bags: int
        ) -> torch.Tensor:
            h = self.proj(all_patches)
            a = self.attn_w(self.attn_v(h) * self.attn_u(h))

            a_max = torch.full((n_bags, 1), -1e9, dtype=a.dtype, device=a.device)
            a_max.scatter_reduce_(0, bag_ids.unsqueeze(1), a, reduce="amax", include_self=True)
            exp_a = torch.exp(a - a_max[bag_ids])

            denom = torch.zeros((n_bags, 1), dtype=a.dtype, device=a.device)
            denom.index_add_(0, bag_ids, exp_a)
            w = exp_a / denom[bag_ids].clamp_min(1e-12)

            z = torch.zeros((n_bags, h.shape[1]), dtype=h.dtype, device=h.device)
            z.index_add_(0, bag_ids, w * h)
            return self.head(z).squeeze(-1)

    return GatedABMIL()


def _pack_bags_to_device(bags_np: list[np.ndarray], device):
    import torch

    all_patches = torch.from_numpy(np.concatenate(bags_np, axis=0)).to(device)
    bag_ids = torch.repeat_interleave(
        torch.arange(len(bags_np), dtype=torch.long, device=device),
        torch.tensor([len(b) for b in bags_np], dtype=torch.long, device=device),
    )
    return all_patches, bag_ids, len(bags_np)


def _torch_breslow_nll(risks, events_t, times_t):
    """Exact differentiable Breslow negative partial log-likelihood."""
    import torch

    order = torch.argsort(times_t, descending=True)
    r_sorted = risks[order]
    e_sorted = events_t[order]
    t_sorted = times_t[order]

    n_events = torch.sum(e_sorted)
    if float(n_events.item()) <= 0.0:
        return torch.sum(r_sorted * 0.0)

    shift = torch.max(r_sorted).detach()
    exp_r = torch.exp(r_sorted - shift)
    cum_exp = torch.cumsum(exp_r, dim=0)

    # For ties in event/censoring times, all subjects with time >= t_i are at risk.
    # Since t_sorted is descending, the last index of each unique time gives the exact risk set.
    _, inv, counts = torch.unique_consecutive(t_sorted, return_inverse=True, return_counts=True)
    end_idx = torch.cumsum(counts, dim=0) - 1
    risk_sum = cum_exp[end_idx[inv]]

    log_lik = torch.sum(e_sorted * ((r_sorted - shift) - torch.log(risk_sum + 1e-12)))
    return -log_lik / n_events


def _compute_bag_scaler(
    train_pids: list[str], bags: dict[str, np.ndarray]
) -> tuple[np.ndarray, np.ndarray]:
    """Fold-internal patch-level mean/std computed strictly on training patients."""
    stacked = np.concatenate([bags[pid] for pid in train_pids], axis=0).astype(np.float64)
    mu = stacked.mean(axis=0)
    sd = stacked.std(axis=0, ddof=1)
    sd = np.where(sd > 1e-12, sd, 1.0)
    return mu.astype(np.float32), sd.astype(np.float32)


def _train_abmil_once(
    train_bags_np: list[np.ndarray],
    y_train: np.ndarray,
    val_bags_np: list[np.ndarray] | None,
    y_val: np.ndarray | None,
    weight_decay: float,
    max_epochs: int,
    patience: int,
    seed: int,
    fixed_epochs: int | None = None,
):
    import torch

    torch.manual_seed(seed)
    np.random.seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    target_threads = int(os.environ.get("S9_TORCH_THREADS", "2"))
    if device.type == "cpu" and torch.get_num_threads() > target_threads:
        torch.set_num_threads(target_threads)

    embed_dim = int(train_bags_np[0].shape[1])
    model = _build_gated_abmil(embed_dim).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=ABMIL_LR, weight_decay=weight_decay)

    tr_patches, tr_bag_ids, n_tr = _pack_bags_to_device(train_bags_np, device)
    ev_tr = torch.tensor([bool(r[0]) for r in y_train], dtype=torch.float32, device=device)
    tm_tr = torch.tensor([float(r[1]) for r in y_train], dtype=torch.float32, device=device)

    if val_bags_np is not None and y_val is not None:
        val_patches, val_bag_ids, n_val = _pack_bags_to_device(val_bags_np, device)
        ev_val_np = np.array([bool(r[0]) for r in y_val], dtype=bool)
        tm_val_np = np.array([float(r[1]) for r in y_val], dtype=float)
    else:
        val_patches, val_bag_ids, n_val = None, None, 0
        ev_val_np = None
        tm_val_np = None

    best_val_pll = -np.inf
    best_epoch = 1
    no_improve = 0
    epochs_to_run = fixed_epochs if fixed_epochs is not None else max_epochs

    for epoch in range(1, epochs_to_run + 1):
        model.train()
        optimizer.zero_grad()
        risks = model(tr_patches, tr_bag_ids, n_tr)
        loss = _torch_breslow_nll(risks, ev_tr, tm_tr)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        optimizer.step()

        if val_patches is not None and ev_val_np is not None and tm_val_np is not None:
            model.eval()
            with torch.inference_mode():
                val_risks = (
                    model(val_patches, val_bag_ids, n_val).detach().cpu().numpy().astype(float)
                )
            val_pll = breslow_partial_loglik(ev_val_np, tm_val_np, val_risks)
            if np.isfinite(val_pll) and val_pll > best_val_pll + 1e-6:
                best_val_pll = val_pll
                best_epoch = epoch
                no_improve = 0
            else:
                no_improve += 1
                if no_improve >= patience:
                    break

    return model, best_val_pll, best_epoch


def _predict_abmil(model, bags_np: list[np.ndarray]) -> np.ndarray:
    import torch

    device = next(model.parameters()).device
    model.eval()
    patches, bag_ids, n_bags = _pack_bags_to_device(bags_np, device)
    with torch.inference_mode():
        return model(patches, bag_ids, n_bags).detach().cpu().numpy().astype(float)


def fit_abmil_fold(
    tr_pids: list[str],
    te_pids: list[str],
    bags: dict[str, np.ndarray],
    y_tr: np.ndarray,
    seed: int,
    max_epochs: int = ABMIL_MAX_EPOCHS,
    tune_wd: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    """Train Gated ABMIL strictly inside outer training fold and fit Breslow H0(t)."""
    mu, sd = _compute_bag_scaler(tr_pids, bags)
    tr_scaled = [((bags[pid] - mu) / sd).astype(np.float32) for pid in tr_pids]
    te_scaled = [((bags[pid] - mu) / sd).astype(np.float32) for pid in te_pids]

    events_tr = np.array([row[0] for row in y_tr], dtype=bool)
    inner_split = list(
        StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(tr_pids, events_tr)
    )
    itr, ival = inner_split[0]

    best = {"val_pll": -np.inf, "weight_decay": ABMIL_WEIGHT_DECAYS[0], "epochs": 20}
    wds = ABMIL_WEIGHT_DECAYS if tune_wd else (ABMIL_WEIGHT_DECAYS[1],)
    for wi, wd in enumerate(wds):
        _m, val_pll, best_ep = _train_abmil_once(
            [tr_scaled[i] for i in itr],
            y_tr[itr],
            [tr_scaled[i] for i in ival],
            y_tr[ival],
            weight_decay=wd,
            max_epochs=max_epochs,
            patience=ABMIL_PATIENCE,
            seed=seed + wi * 17,
        )
        if val_pll > best["val_pll"]:
            best = {"val_pll": float(val_pll), "weight_decay": float(wd), "epochs": max(5, int(best_ep))}

    final_model, _pll, _ep = _train_abmil_once(
        tr_scaled,
        y_tr,
        None,
        None,
        weight_decay=best["weight_decay"],
        max_epochs=best["epochs"],
        patience=best["epochs"],
        seed=seed + 999,
        fixed_epochs=best["epochs"],
    )
    raw_tr = _predict_abmil(final_model, tr_scaled)
    raw_te = _predict_abmil(final_model, te_scaled)

    surv_te, lp_te = fit_breslow_survival_curves(raw_tr, y_tr, raw_te, TIME_GRID)
    hor_te, _ = fit_breslow_survival_curves(raw_tr, y_tr, raw_te, HORIZON_TIMES)
    lp_tr = raw_tr - float(np.mean(raw_tr))
    meta = {
        "learner": "gated_abmil",
        "weight_decay": best["weight_decay"],
        "epochs": best["epochs"],
        "val_pll": best["val_pll"],
        "is_zero_coef": bool(np.allclose(lp_tr, lp_tr[0])),
    }
    return lp_te, surv_te, hor_te, meta, _fold_tertile_cuts(lp_tr)


def fit_abmil_late_fusion_fold(
    x_clin_tr: np.ndarray,
    x_clin_te: np.ndarray,
    tr_pids: list[str],
    te_pids: list[str],
    bags: dict[str, np.ndarray],
    y_tr: np.ndarray,
    seed: int,
    outer_abmil_result: tuple[np.ndarray, dict[str, Any]] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    """Fold-internal 2-covariate Cox stack: unpenalised clinical LP + inner-CV ABMIL LP."""
    events_tr = np.array([row[0] for row in y_tr], dtype=bool)
    inner_folds = list(
        StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(x_clin_tr, events_tr)
    )
    oof_clin = np.zeros(len(y_tr), dtype=float)
    oof_img = np.zeros(len(y_tr), dtype=float)

    for fi, (itr, ite) in enumerate(inner_folds):
        c_mod = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr[itr], y_tr[itr])
        oof_clin[ite] = _safe_cox_predict(c_mod, x_clin_tr[ite])

        itr_pids = [tr_pids[i] for i in itr]
        ite_pids = [tr_pids[i] for i in ite]
        mu, sd = _compute_bag_scaler(itr_pids, bags)
        itr_scaled = [((bags[pid] - mu) / sd).astype(np.float32) for pid in itr_pids]
        ite_scaled = [((bags[pid] - mu) / sd).astype(np.float32) for pid in ite_pids]
        inner_model, _, _ = _train_abmil_once(
            itr_scaled,
            y_tr[itr],
            None,
            None,
            weight_decay=ABMIL_WEIGHT_DECAYS[1],
            max_epochs=ABMIL_INNER_EPOCHS,
            patience=ABMIL_INNER_EPOCHS,
            seed=seed + fi + 1,
            fixed_epochs=ABMIL_INNER_EPOCHS,
        )
        raw_itr = _predict_abmil(inner_model, itr_scaled)
        raw_ite = _predict_abmil(inner_model, ite_scaled)
        oof_img[ite] = raw_ite - float(np.mean(raw_itr))

    clin_full = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr, y_tr)
    te_clin_lp = _safe_cox_predict(clin_full, x_clin_te)

    if outer_abmil_result is not None:
        te_img_lp, meta_img = outer_abmil_result
    else:
        te_img_lp, _, _, meta_img, _ = fit_abmil_fold(
            tr_pids, te_pids, bags, y_tr, seed, max_epochs=ABMIL_MAX_EPOCHS, tune_wd=True
        )
    return _fit_stack_from_lps(
        oof_clin,
        oof_img,
        te_clin_lp,
        te_img_lp,
        y_tr,
        f"wd={meta_img['weight_decay']},ep={meta_img['epochs']}",
    )


def _run_outer_fold(
    ri: int,
    repeat: int,
    fold: int,
    te_ids: list[str],
    patients: list[str],
    position: dict[str, int],
    frame: pd.DataFrame,
    y_all: np.ndarray,
    mean_emb: np.ndarray,
    bags: dict[str, np.ndarray],
    fm: str,
    embed_dim: int,
    skip_abmil: bool,
    base_seed: int,
    n_jobs: int,
) -> tuple[
    int,
    list[int],
    int,
    int,
    np.ndarray,
    np.ndarray,
    list[tuple[str, tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray], int]],
]:
    """Execute all S9 models strictly inside one outer CV fold."""
    os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
    if n_jobs > 1:
        for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[var] = "1"
        os.environ["S9_TORCH_THREADS"] = "1"
        if not skip_abmil:
            import torch

            if torch.get_num_threads() > 1:
                torch.set_num_threads(1)

    te_pos = [position[p] for p in te_ids]
    tr_pos = [i for i in range(len(patients)) if i not in set(te_pos)]
    tr_pids = [patients[i] for i in tr_pos]
    tr_frame, te_frame = frame.iloc[tr_pos], frame.iloc[te_pos]
    y_tr, y_te = y_all[tr_pos], y_all[te_pos]
    ev_te = np.array([r[0] for r in y_te])
    tm_te = np.array([r[1] for r in y_te])
    seed = base_seed + int(repeat) * 100 + int(fold)

    clin_tr_df, clin_te_df, clin_kept = preprocess_fold(
        tr_frame, te_frame, CLINICAL_M1, CLINICAL_M1
    )
    X_clin_tr = clin_tr_df.to_numpy(float)
    X_clin_te = clin_te_df.to_numpy(float)
    X_fm_tr = mean_emb[tr_pos]
    X_fm_te = mean_emb[te_pos]

    mean_ridge_out = fit_svd_ridge_fold(X_fm_tr, y_tr, X_fm_te, seed)
    fold_outputs: list[tuple[str, tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray], int]] = [
        (
            f"S9_{fm}_mean_ridge",
            mean_ridge_out,
            embed_dim,
        ),
        (
            f"S9_{fm}_mean_pf0",
            fit_svd_ridge_fold(
                X_fm_tr, y_tr, X_fm_te, seed, x_clin_tr=X_clin_tr, x_clin_te=X_clin_te
            ),
            len(clin_kept) + embed_dim,
        ),
        (
            f"S9_{fm}_mean_late_fusion",
            fit_mean_late_fusion_fold(
                X_clin_tr,
                X_clin_te,
                X_fm_tr,
                X_fm_te,
                y_tr,
                seed,
                outer_ridge_result=(mean_ridge_out[0], mean_ridge_out[3]),
            ),
            len(clin_kept) + embed_dim,
        ),
    ]
    if not skip_abmil:
        abmil_out = fit_abmil_fold(tr_pids, te_ids, bags, y_tr, seed)
        fold_outputs.extend([
            (
                f"S9_{fm}_abmil",
                abmil_out,
                embed_dim,
            ),
            (
                f"S9_{fm}_abmil_late_fusion",
                fit_abmil_late_fusion_fold(
                    X_clin_tr,
                    X_clin_te,
                    tr_pids,
                    te_ids,
                    bags,
                    y_tr,
                    seed,
                    outer_abmil_result=(abmil_out[0], abmil_out[3]),
                ),
                len(clin_kept) + embed_dim,
            ),
        ])

    return ri, te_pos, int(repeat), int(fold), ev_te, tm_te, fold_outputs


# =============================================================================
# Main driver
# =============================================================================
def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embeddings-dir", type=Path, required=True)
    parser.add_argument("--model-key", type=str, required=True)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/phase_03c_results_tables",
    )
    parser.add_argument("--skip-abmil", action="store_true")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument(
        "--repeats",
        type=int,
        default=0,
        help="Optional cap on outer repeats (for smoke tests; 0 = all 10).",
    )
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument("--allow-subset", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    args = build_arg_parser().parse_args(argv)
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    fm = args.model_key

    protocol_md = ROOT / "reports/phase_03b_statistical_analysis_protocol.md"
    protocol_yaml = ROOT / "configs/phase_03b_analysis_protocol.yaml"
    split_summary_path = ROOT / "data/manifests/split_ids_summary.json"
    splits_path = ROOT / "data/manifests/split_ids.csv"
    features_path = ROOT / "kaggle/phase_03_morphology_survival/output_e007_full_extraction/patient_features.csv"
    patch_qc_path = ROOT / "kaggle/phase_03_morphology_survival/output_e007_full_extraction/patch_qc.csv"
    clinical_path = ROOT / "data/raw/dlbcl_morph/clinical_data_cleaned.csv"

    ref_dir = ROOT / "reports/phase_03c_results_tables"
    e009_oof_path = ref_dir / "oof_predictions_cohortA.csv"
    e009_surv_path = ref_dir / "pooled_survival_cohortA.npz"
    s8_oof_path = ref_dir / "oof_predictions_cohortA_s8_posthoc.csv"
    s8_surv_path = ref_dir / "pooled_survival_cohortA_s8_posthoc.npz"

    split_summary = json.loads(split_summary_path.read_text(encoding="utf-8"))
    lock_now = protocol_lock_hash(protocol_md, protocol_yaml)
    if split_summary["protocol_lock_hash"] != lock_now:
        sys.exit("ABORT: Protocol lock hash mismatch.")

    clinical = pd.read_csv(clinical_path, dtype={"patient_id": str})
    e007 = pd.read_csv(features_path, dtype={"patient_id": str})
    splits = pd.read_csv(splits_path, dtype={"patient_id": str})

    frame = (
        e007[["patient_id"]]
        .merge(clinical, on="patient_id")
        .sort_values("patient_id", key=lambda c: c.astype(int))
        .reset_index(drop=True)
    )
    if len(frame) != EXPECTED_PATIENTS:
        sys.exit(f"ABORT: expected {EXPECTED_PATIENTS}, got {len(frame)}")
    y_all = survival_array(frame)
    events = int(frame[EVENT_COLUMN].sum())
    if events != EXPECTED_EVENTS:
        sys.exit(f"ABORT: expected {EXPECTED_EVENTS} events, got {events}")

    patients = frame["patient_id"].tolist()
    position = {p: i for i, p in enumerate(patients)}

    mean_emb, bags = load_and_align_embeddings(
        args.embeddings_dir, patch_qc_path, patients, allow_subset=args.allow_subset
    )
    embed_dim = int(mean_emb.shape[1])

    repeats = sorted(splits["repeat"].unique())
    if args.repeats > 0:
        repeats = repeats[: args.repeats]

    specs: dict[str, tuple[str, int]] = {
        f"S9_{fm}_mean_ridge": (f"{fm} mean-pooled SVD-ridge (post-hoc)", embed_dim),
        f"S9_{fm}_mean_pf0": (f"Clinical (pf=0) + {fm} mean SVD-ridge (post-hoc)", len(CLINICAL_M1) + embed_dim),
        f"S9_{fm}_mean_late_fusion": (f"Late-fusion stack unpen M1 + {fm} mean (post-hoc)", len(CLINICAL_M1) + embed_dim),
    }
    if not args.skip_abmil:
        specs.update({
            f"S9_{fm}_abmil": (f"{fm} Gated ABMIL (post-hoc)", embed_dim),
            f"S9_{fm}_abmil_late_fusion": (f"Late-fusion stack unpen M1 + {fm} ABMIL (post-hoc)", len(CLINICAL_M1) + embed_dim),
        })

    accum = {
        name: {
            "lp": np.full((len(repeats), len(patients)), np.nan),
            "surv": np.full((len(repeats), len(patients), len(TIME_GRID)), np.nan),
            "hor": np.full((len(repeats), len(patients), len(HORIZON_TIMES)), np.nan),
            "tertile": np.full((len(repeats), len(patients)), np.nan),
            "fold_c": [],
            "kept": [],
            "zero": 0,
            "hyper": [],
        }
        for name in specs
    }

    tasks = []
    for ri, repeat in enumerate(repeats):
        rr = splits[splits["repeat"] == repeat]
        for fold in sorted(rr["outer_fold"].unique()):
            te_ids = rr.loc[rr["outer_fold"] == fold, "patient_id"].tolist()
            tasks.append((ri, int(repeat), int(fold), te_ids))

    if args.n_jobs > 1:
        os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"
        for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[var] = "1"
        fold_results = Parallel(n_jobs=args.n_jobs, backend="loky")(
            delayed(_run_outer_fold)(
                ri,
                repeat,
                fold,
                te_ids,
                patients,
                position,
                frame,
                y_all,
                mean_emb,
                bags,
                fm,
                embed_dim,
                args.skip_abmil,
                args.seed,
                args.n_jobs,
            )
            for ri, repeat, fold, te_ids in tasks
        )
    else:
        fold_results = [
            _run_outer_fold(
                ri,
                repeat,
                fold,
                te_ids,
                patients,
                position,
                frame,
                y_all,
                mean_emb,
                bags,
                fm,
                embed_dim,
                args.skip_abmil,
                args.seed,
                args.n_jobs,
            )
            for ri, repeat, fold, te_ids in tasks
        ]

    for ri, te_pos, repeat, fold, ev_te, tm_te, fold_outputs in fold_results:
        for mname, (lp, sv, hr, meta, cuts), n_decl in fold_outputs:
            accum[mname]["kept"].append(meta.get("svd_rank", n_decl))
            accum[mname]["lp"][ri, te_pos] = lp
            accum[mname]["surv"][ri, te_pos] = sv
            accum[mname]["hor"][ri, te_pos] = hr
            if np.isfinite(cuts).all():
                accum[mname]["tertile"][ri, te_pos] = np.digitize(lp, cuts)
            if meta["is_zero_coef"]:
                accum[mname]["zero"] += 1
            elif not np.allclose(lp, lp[0]):
                accum[mname]["fold_c"].append(
                    float(concordance_index_censored(ev_te, tm_te, lp)[0])
                )
            accum[mname]["hyper"].append(
                {"repeat": int(repeat), "fold": int(fold), **meta}
            )

    pooled_lp = {name: np.nanmean(d["lp"], axis=0) for name, d in accum.items()}
    pooled_surv = {name: np.nanmean(d["surv"], axis=0) for name, d in accum.items()}
    pooled_hor = {name: np.nanmean(d["hor"], axis=0) for name, d in accum.items()}
    pooled_tertile: dict[str, np.ndarray] = {}
    for name, d in accum.items():
        tert = np.full(len(patients), np.nan)
        for index in range(len(patients)):
            col = d["tertile"][:, index]
            col = col[np.isfinite(col)]
            if len(col):
                tert[index] = np.bincount(col.astype(int), minlength=3).argmax()
        pooled_tertile[name] = tert

    metrics = {
        name: evaluate(
            pooled_lp[name], pooled_lp[name], pooled_surv[name], pooled_hor[name], y_all, "cox"
        )
        for name in specs
    }

    # Load frozen Cohort A reference OOF & survival arrays for paired comparisons.
    e009_oof = pd.read_csv(e009_oof_path, dtype={"patient_id": str})
    s8_oof = pd.read_csv(s8_oof_path, dtype={"patient_id": str})
    if e009_oof["patient_id"].tolist() != patients or s8_oof["patient_id"].tolist() != patients:
        sys.exit("ABORT: Reference OOF patient_id order mismatch.")
    e009_surv = np.load(e009_surv_path)
    s8_surv = np.load(s8_surv_path)

    boot_preds = {
        **pooled_lp,
        "M1": e009_oof["risk_M1"].to_numpy(float),
        "M4c": e009_oof["risk_M4c"].to_numpy(float),
        "S8_M1_dev": s8_oof["risk_S8_M1_dev"].to_numpy(float),
        "S8_M1_unpen": s8_oof["risk_S8_M1_unpen"].to_numpy(float),
    }
    boot_surv = {
        **pooled_surv,
        "M1": e009_surv["M1"],
        "M4c": e009_surv["M4c"],
        "S8_M1_dev": s8_surv["S8_M1_dev"],
        "S8_M1_unpen": s8_surv["S8_M1_unpen"],
    }

    pairs: list[tuple[str, str]] = [
        (f"S9_{fm}_mean_pf0", "M1"),
        (f"S9_{fm}_mean_pf0", "S8_M1_dev"),
        (f"S9_{fm}_mean_pf0", "S8_M1_unpen"),
        (f"S9_{fm}_mean_late_fusion", "M1"),
        (f"S9_{fm}_mean_late_fusion", "S8_M1_dev"),
        (f"S9_{fm}_mean_late_fusion", "S8_M1_unpen"),
        (f"S9_{fm}_mean_ridge", "M1"),
        (f"S9_{fm}_mean_ridge", "S8_M1_dev"),
        (f"S9_{fm}_mean_ridge", "M4c"),
    ]
    if not args.skip_abmil:
        pairs.extend([
            (f"S9_{fm}_abmil_late_fusion", "M1"),
            (f"S9_{fm}_abmil_late_fusion", "S8_M1_dev"),
            (f"S9_{fm}_abmil_late_fusion", "S8_M1_unpen"),
            (f"S9_{fm}_abmil", "M1"),
            (f"S9_{fm}_abmil", "S8_M1_dev"),
            (f"S9_{fm}_abmil", "M4c"),
        ])

    # Temporarily patch module-level N_BOOTSTRAP in run_e009_ladder if overridden (e.g., smoke test)
    import src.analysis.run_e009_ladder as e009_mod

    orig_n_boot = e009_mod.N_BOOTSTRAP
    e009_mod.N_BOOTSTRAP = int(args.n_bootstrap)
    try:
        boot = paired_bootstrap(boot_preds, boot_surv, y_all, pairs, args.seed)
    finally:
        e009_mod.N_BOOTSTRAP = orig_n_boot

    ladder_df = pd.DataFrame([
        {
            "model": name,
            "role": specs[name][0],
            "k_declared": specs[name][1],
            "k_kept_median": float(np.median(accum[name]["kept"])),
            "successful_folds": len(accum[name]["fold_c"]),
            "zero_coef_folds": accum[name]["zero"],
            "harrell_c_pooled": metrics[name]["harrell_c"],
            "harrell_c_lower": boot["harrell_c"][name]["lower"],
            "harrell_c_upper": boot["harrell_c"][name]["upper"],
            "harrell_c_per_fold_mean": (
                float(np.mean(accum[name]["fold_c"])) if accum[name]["fold_c"] else None
            ),
            "uno_c": metrics[name]["uno_c"],
            **{f"auc_{h:g}y": metrics[name][f"auc_{h:g}y"] for h in AUC_HORIZONS},
            "integrated_brier": metrics[name]["integrated_brier"],
            "calibration_slope": metrics[name]["calibration_slope"],
            "calibration_ok": metrics[name]["calibration_ok"],
            **{f"oe_events_{h:g}y": metrics[name][f"oe_events_{h:g}y"] for h in AUC_HORIZONS},
            **{f"citl_diff_{h:g}y": metrics[name][f"citl_diff_{h:g}y"] for h in AUC_HORIZONS},
        }
        for name in specs
    ])
    ladder_df.to_csv(out_dir / f"model_ladder_cohortA_s9_{fm}.csv", index=False)

    oof = pd.DataFrame({
        "patient_id": patients,
        TIME_COLUMN: frame[TIME_COLUMN],
        EVENT_COLUMN: frame[EVENT_COLUMN],
    })
    for name in specs:
        oof[f"risk_{name}"] = pooled_lp[name]
        oof[f"raw_lp_{name}"] = pooled_lp[name]
        oof[f"tertile_{name}"] = pooled_tertile[name]
    oof.to_csv(out_dir / f"oof_predictions_cohortA_s9_{fm}.csv", index=False)

    np.savez_compressed(
        out_dir / f"pooled_survival_cohortA_s9_{fm}.npz",
        time_grid=TIME_GRID,
        horizon_times=HORIZON_TIMES,
        patient_id=np.array(patients),
        **{name: pooled_surv[name] for name in specs},
        **{f"{name}_horizons": pooled_hor[name] for name in specs},
    )

    hyper_df = pd.DataFrame([
        {"model": name, **record}
        for name in specs
        for record in accum[name]["hyper"]
    ])
    hyper_df.to_csv(out_dir / f"hyperparameters_cohortA_s9_{fm}.csv", index=False)

    paired_df = pd.DataFrame([
        {
            "comparison": k,
            "family": "posthoc_fm_comparator",
            "delta_c_observed": v["delta_c_observed"],
            "delta_c_mean": v["mean"],
            "delta_c_lower": v["lower"],
            "delta_c_upper": v["upper"],
            "p_raw": v["p_raw"],
            "excludes_zero": (
                bool(v["lower"] > 0 or v["upper"] < 0) if v["lower"] is not None else None
            ),
            "delta_ibs_observed": v["delta_ibs_observed"],
            "delta_ibs_lower": v["delta_ibs_lower"],
            "delta_ibs_upper": v["delta_ibs_upper"],
        }
        for k, v in boot["paired_delta_c"].items()
    ])
    paired_df.to_csv(out_dir / f"paired_differences_cohortA_s9_{fm}.csv", index=False)

    summary = {
        "experiment": f"S9_fm_comparator_{fm}",
        "post_hoc": True,
        "model_key": fm,
        "embed_dim": embed_dim,
        "skip_abmil": bool(args.skip_abmil),
        "cohort": "A",
        "patients": len(patients),
        "events": events,
        "repeats_run": len(repeats),
        "seed": int(args.seed),
        "n_bootstrap": int(args.n_bootstrap),
        "protocol_lock_hash": lock_now,
        "split_ids_sha256": sha256(splits_path),
        "embeddings_sha256": sha256(args.embeddings_dir / "patch_embeddings_fp16.npy"),
        "patch_index_sha256": sha256(args.embeddings_dir / "patch_index.csv"),
        "patch_qc_sha256": sha256(patch_qc_path),
        "runtime_seconds": round(time.time() - t0, 2),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__,
            "scikit_survival": sksurv.__version__,
        },
    }
    (out_dir / f"run_summary_cohortA_s9_{fm}.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    print("=" * 78)
    print(f"S9 FM COMPARATOR COMPLETE ({fm}, {summary['runtime_seconds']:.1f}s)")
    print("=" * 78)
    print(
        ladder_df[
            [
                "model",
                "harrell_c_pooled",
                "uno_c",
                "integrated_brier",
                "calibration_slope",
                "calibration_ok",
            ]
        ].to_string(index=False, float_format=lambda v: f"{v:.4f}")
    )
    print("\nPAIRED FM COMPARISONS:")
    print(
        paired_df[
            [
                "comparison",
                "delta_c_observed",
                "delta_c_lower",
                "delta_c_upper",
                "p_raw",
                "delta_ibs_observed",
            ]
        ].to_string(index=False, float_format=lambda v: f"{v:.4f}")
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
