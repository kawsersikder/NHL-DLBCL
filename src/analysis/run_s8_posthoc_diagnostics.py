"""S8: Post-hoc methodological sensitivity diagnostics (Cohort A).

POST-HOC DIAGNOSTIC AMENDMENT (dated 2026-11-29; NOT part of signed Protocol v1.1):
Triggered by zero-trust audit findings on E-009 (see
reports/phase_03c_post_audit_erratum_and_amendment.md). Tests whether E-009's
Harrell-C inner-CV tuning, Coxnet clinical shrinkage, or shared penalisation
distorted the null result:

  - S8_M1_unpen       : Unpenalised 5-covariate clinical Cox
  - S8_M1_dev         : Deviance-tuned (Verweij-van Houwelingen CV PLL) M1
  - S8_M4c_dev        : Deviance-tuned M4c (primary image model)
  - S8_M5_dev         : Deviance-tuned M5 (shared penalty)
  - S8_M5_pf0_dev     : Deviance-tuned M5 with clinical penalty_factor = 0.0
  - S8_M5_late_fusion : Fold-internal stacking of unpenalised M1 + S8_M4c_dev

All fitting and preprocessing remain strictly inside Cohort A outer training
folds using frozen data/manifests/split_ids.csv (seed 20260830).
"""

from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
import sksurv
from sklearn.model_selection import StratifiedKFold
from sksurv.functions import StepFunction
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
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
    F1A,
    F1B,
    F2,
    HORIZON_TIMES,
    L1_RATIOS,
    N_ALPHAS,
    N_BOOTSTRAP,
    SEED,
    TIME_COLUMN,
    TIME_GRID,
    evaluate,
    paired_bootstrap,
    protocol_lock_hash,
    prune_redundant,
    sha256,
    survival_array,
    survival_probabilities,
)

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)


def breslow_partial_loglik(events: np.ndarray, times: np.ndarray, lp: np.ndarray) -> float:
    """Compute Breslow Cox partial log-likelihood for censoring-aware deviance CV."""
    order = np.argsort(-times, kind="mergesort")
    ev_sorted = events[order].astype(float)
    tm_sorted = times[order].astype(float)
    lp_sorted = lp[order].astype(float)
    shift = float(np.max(lp_sorted))
    exp_lp = np.exp(lp_sorted - shift)
    cum_exp = np.cumsum(exp_lp)
    _, inv, counts = np.unique(-tm_sorted, return_inverse=True, return_counts=True)
    end_idx = np.cumsum(counts) - 1
    risk_sum = cum_exp[end_idx[inv]]
    return float(np.sum(ev_sorted * ((lp_sorted - shift) - np.log(risk_sum + 1e-15))))


def cv_partial_loglik(
    model: CoxnetSurvivalAnalysis,
    x_full: np.ndarray,
    y_full: np.ndarray,
    train_idx: np.ndarray,
    alpha: float,
) -> float:
    """Verweij & van Houwelingen (1993) CV partial log-likelihood contribution."""
    ev_full = np.array([row[0] for row in y_full], dtype=bool)
    tm_full = np.array([row[1] for row in y_full], dtype=float)
    lp_full = model.predict(x_full, alpha=alpha)
    pll_full = breslow_partial_loglik(ev_full, tm_full, lp_full)
    pll_train = breslow_partial_loglik(ev_full[train_idx], tm_full[train_idx], lp_full[train_idx])
    return pll_full - pll_train


def tune_coxnet_deviance(
    x_train: np.ndarray,
    y_train: np.ndarray,
    seed: int,
    penalty_factor: np.ndarray | None = None,
) -> dict:
    """Inner CV over l1_ratio x alpha maximizing CV partial log-likelihood."""
    events = np.array([row[0] for row in y_train], dtype=bool)
    folds = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(x_train, events))
    evaluable = [i for i, (_, te) in enumerate(folds) if events[te].sum() >= 2]
    kw_pf = {"penalty_factor": penalty_factor} if penalty_factor is not None else {}

    best = {"score": -np.inf, "l1_ratio": L1_RATIOS[0], "alpha": None, "alphas": None}
    for l1_ratio in L1_RATIOS:
        alphas = None
        for alpha_min_ratio in (0.01, 0.05, 0.1):
            try:
                path = CoxnetSurvivalAnalysis(
                    l1_ratio=l1_ratio,
                    n_alphas=N_ALPHAS,
                    alpha_min_ratio=alpha_min_ratio,
                    **kw_pf,
                ).fit(x_train, y_train)
                alphas = list(path.alphas_)
                break
            except (ArithmeticError, ValueError):
                continue
        if alphas is None or not evaluable:
            continue

        scores = np.full((len(folds), len(alphas)), np.nan)
        for fi, (itr, ite) in enumerate(folds):
            if events[ite].sum() < 2:
                continue
            try:
                sub_model = CoxnetSurvivalAnalysis(
                    l1_ratio=l1_ratio, alphas=alphas, **kw_pf
                ).fit(x_train[itr], y_train[itr])
            except Exception:
                continue
            for ai, alpha in enumerate(alphas):
                try:
                    scores[fi, ai] = cv_partial_loglik(sub_model, x_train, y_train, itr, alpha)
                except Exception:
                    continue

        eval_scores = scores[evaluable]
        complete_cols = np.all(np.isfinite(eval_scores), axis=0)
        if np.any(complete_cols):
            mean_scores = np.where(complete_cols, eval_scores.mean(axis=0), np.nan)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mean_scores = np.nanmean(eval_scores, axis=0)
        if np.all(np.isnan(mean_scores)):
            continue
        idx = int(np.nanargmax(mean_scores))
        if mean_scores[idx] > best["score"]:
            best = {
                "score": float(mean_scores[idx]),
                "l1_ratio": l1_ratio,
                "alpha": float(alphas[idx]),
                "alphas": alphas,
            }
    return best


def preprocess_fold(
    train_frame: pd.DataFrame,
    test_frame: pd.DataFrame,
    columns: list[str],
    order: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Fold-internal median/mode imputation, Spearman pruning, and standardisation."""
    tr = train_frame[columns].copy()
    te = test_frame[columns].copy()
    fill_values = {
        col: (
            float(tr[col].mode(dropna=True).iloc[0])
            if col in CATEGORICAL_COLUMNS
            else float(tr[col].median())
        )
        for col in columns
    }
    tr = tr.fillna(fill_values)
    te = te.fillna(fill_values)
    kept = prune_redundant(tr, order)
    tr, te = tr[kept], te[kept]
    mu, sd = tr.mean(), tr.std().replace(0, 1.0)
    return (tr - mu) / sd, (te - mu) / sd, kept


def _km_fallback_survival(y_tr: np.ndarray, n_test: int, times: np.ndarray) -> np.ndarray:
    """Training-fold Kaplan-Meier survival fallback when all inner CV alphas fail."""
    ev = np.array([row[0] for row in y_tr], dtype=bool)
    tm = np.array([row[1] for row in y_tr], dtype=float)
    uniq_t, km_s = kaplan_meier_estimator(ev, tm)
    fn = StepFunction(uniq_t, km_s)
    clipped = np.clip(times, fn.x[0], fn.x[-1])
    return np.tile(fn(clipped), (n_test, 1))


def _fold_tertile_cuts(lp_tr: np.ndarray, is_zero: bool) -> np.ndarray:
    if is_zero:
        return np.array([np.nan, np.nan])
    return np.percentile(lp_tr, [100 / 3, 200 / 3])


def fit_unpenalised_fold(
    x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray]:
    model = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_tr, y_tr)
    lp_tr = model.predict(x_tr)
    lp_te = model.predict(x_te)
    is_zero = bool(np.allclose(lp_tr, lp_tr[0]))
    return (
        lp_te,
        survival_probabilities(model, x_te, TIME_GRID),
        survival_probabilities(model, x_te, HORIZON_TIMES),
        {"learner": "unpenalised_cox", "is_zero_coef": is_zero},
        _fold_tertile_cuts(lp_tr, is_zero),
    )


def fit_deviance_fold(
    x_tr: np.ndarray,
    y_tr: np.ndarray,
    x_te: np.ndarray,
    seed: int,
    penalty_factor: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray]:
    chosen = tune_coxnet_deviance(x_tr, y_tr, seed, penalty_factor=penalty_factor)
    if chosen["alpha"] is None:
        meta = {
            "learner": "coxnet_deviance",
            "l1_ratio": chosen["l1_ratio"],
            "alpha": None,
            "score": chosen["score"],
            "is_zero_coef": True,
        }
        return (
            np.zeros(len(x_te), dtype=float),
            _km_fallback_survival(y_tr, len(x_te), TIME_GRID),
            _km_fallback_survival(y_tr, len(x_te), HORIZON_TIMES),
            meta,
            np.array([np.nan, np.nan]),
        )
    kw_pf = {"penalty_factor": penalty_factor} if penalty_factor is not None else {}
    model = CoxnetSurvivalAnalysis(
        l1_ratio=chosen["l1_ratio"],
        alphas=chosen["alphas"],
        fit_baseline_model=True,
        **kw_pf,
    ).fit(x_tr, y_tr)
    lp_te = model.predict(x_te, alpha=chosen["alpha"])
    lp_tr = model.predict(x_tr, alpha=chosen["alpha"])
    surv_te = survival_probabilities(model, x_te, TIME_GRID, alpha=chosen["alpha"])
    hor_te = survival_probabilities(model, x_te, HORIZON_TIMES, alpha=chosen["alpha"])
    is_zero = bool(np.allclose(lp_tr, lp_tr[0]))
    meta = {
        "learner": "coxnet_deviance",
        "l1_ratio": chosen["l1_ratio"],
        "alpha": chosen["alpha"],
        "score": chosen["score"],
        "is_zero_coef": is_zero,
    }
    return lp_te, surv_te, hor_te, meta, _fold_tertile_cuts(lp_tr, is_zero)


def fit_late_fusion_fold(
    x_clin_tr: np.ndarray,
    x_clin_te: np.ndarray,
    x_img_tr: np.ndarray,
    x_img_te: np.ndarray,
    y_tr: np.ndarray,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray]:
    """Stack fold-internal unpenalised clinical LP and inner-CV deviance M4c LP."""
    events_tr = np.array([row[0] for row in y_tr], dtype=bool)
    inner_folds = list(
        StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(x_clin_tr, events_tr)
    )

    oof_clin = np.zeros(len(y_tr), dtype=float)
    oof_img = np.zeros(len(y_tr), dtype=float)
    for fi, (itr, ite) in enumerate(inner_folds):
        c_mod = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr[itr], y_tr[itr])
        oof_clin[ite] = c_mod.predict(x_clin_tr[ite])

        chosen_i = tune_coxnet_deviance(x_img_tr[itr], y_tr[itr], seed + fi + 1)
        if chosen_i["alpha"] is not None:
            i_mod = CoxnetSurvivalAnalysis(
                l1_ratio=chosen_i["l1_ratio"], alphas=chosen_i["alphas"]
            ).fit(x_img_tr[itr], y_tr[itr])
            oof_img[ite] = i_mod.predict(x_img_tr[ite], alpha=chosen_i["alpha"])

    # Fit outer-train clinical & image models to score held-out outer fold.
    clin_full = CoxPHSurvivalAnalysis(alpha=1e-6).fit(x_clin_tr, y_tr)
    te_clin_lp = clin_full.predict(x_clin_te)

    chosen_img_full = tune_coxnet_deviance(x_img_tr, y_tr, seed)
    if chosen_img_full["alpha"] is not None:
        img_full = CoxnetSurvivalAnalysis(
            l1_ratio=chosen_img_full["l1_ratio"], alphas=chosen_img_full["alphas"]
        ).fit(x_img_tr, y_tr)
        te_img_lp = img_full.predict(x_img_te, alpha=chosen_img_full["alpha"])
    else:
        te_img_lp = np.zeros(len(x_img_te), dtype=float)

    if np.allclose(oof_img, oof_img[0]) or np.std(oof_img) <= 1e-12 or chosen_img_full["alpha"] is None:
        # Image features carried zero variance inside training CV; stack degenerates to clinical LP.
        meta_x_tr = oof_clin.reshape(-1, 1)
        meta_x_te = te_clin_lp.reshape(-1, 1)
        img_used = False
    else:
        meta_x_tr = np.column_stack([oof_clin, oof_img])
        meta_x_te = np.column_stack([te_clin_lp, te_img_lp])
        img_used = True

    meta_model = CoxPHSurvivalAnalysis(alpha=1e-6).fit(meta_x_tr, y_tr)
    lp_tr = meta_model.predict(meta_x_tr)
    lp_te = meta_model.predict(meta_x_te)
    surv_te = survival_probabilities(meta_model, meta_x_te, TIME_GRID)
    hor_te = survival_probabilities(meta_model, meta_x_te, HORIZON_TIMES)
    is_zero = bool(np.allclose(lp_tr, lp_tr[0]))
    return lp_te, surv_te, hor_te, {
        "learner": "late_fusion_cox",
        "img_used_in_stack": img_used,
        "stack_coef_clin": float(meta_model.coef_[0]),
        "stack_coef_img": float(meta_model.coef_[1]) if img_used else 0.0,
        "is_zero_coef": is_zero,
    }, _fold_tertile_cuts(lp_tr, is_zero)


def main() -> int:
    t0 = time.time()
    out_dir = ROOT / "reports/phase_03c_results_tables"
    out_dir.mkdir(parents=True, exist_ok=True)

    protocol_md = ROOT / "reports/phase_03b_statistical_analysis_protocol.md"
    protocol_yaml = ROOT / "configs/phase_03b_analysis_protocol.yaml"
    split_summary_path = ROOT / "data/manifests/split_ids_summary.json"
    splits_path = ROOT / "data/manifests/split_ids.csv"
    features_path = ROOT / "kaggle/phase_03_morphology_survival/output_e007_full_extraction/patient_features.csv"
    entropy_path = ROOT / "reports/phase_03b_entropy_features.csv"
    geometry_path = ROOT / "reports/phase_03b_geometry_features.csv"
    clinical_path = ROOT / "data/raw/dlbcl_morph/clinical_data_cleaned.csv"

    split_summary = json.loads(split_summary_path.read_text(encoding="utf-8"))
    lock_now = protocol_lock_hash(protocol_md, protocol_yaml)
    if split_summary["protocol_lock_hash"] != lock_now:
        sys.exit("ABORT: Protocol lock hash mismatch.")

    clinical = pd.read_csv(clinical_path, dtype={"patient_id": str})
    e007 = pd.read_csv(features_path, dtype={"patient_id": str})
    entropy = pd.read_csv(entropy_path, dtype={"patient_id": str}).drop(
        columns=["qc_patch_count_eligible", "qc_patch_count_total"], errors="ignore"
    )
    geometry = pd.read_csv(geometry_path, dtype={"patient_id": str})
    splits = pd.read_csv(splits_path, dtype={"patient_id": str})

    frame = (
        e007.merge(entropy, on="patient_id")
        .merge(geometry, on="patient_id")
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
    repeats = sorted(splits["repeat"].unique())
    m4c_cols = F1A + F1B + F2
    m5_cols = CLINICAL_M1 + m4c_cols

    specs = {
        "S8_M1_unpen": ("Unpenalised clinical Cox (post-hoc)", CLINICAL_M1),
        "S8_M1_dev": ("Deviance-tuned M1 clinical (post-hoc)", CLINICAL_M1),
        "S8_M4c_dev": ("Deviance-tuned M4c image (post-hoc)", m4c_cols),
        "S8_M5_dev": ("Deviance-tuned M5 shared penalty (post-hoc)", m5_cols),
        "S8_M5_pf0_dev": ("Deviance-tuned M5 clinical unpenalised (post-hoc)", m5_cols),
        "S8_M5_late_fusion": ("Late-fusion stack unpen M1 + dev M4c (post-hoc)", m5_cols),
    }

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

    for ri, repeat in enumerate(repeats):
        rr = splits[splits["repeat"] == repeat]
        for fold in sorted(rr["outer_fold"].unique()):
            te_ids = rr.loc[rr["outer_fold"] == fold, "patient_id"].tolist()
            te_pos = [position[p] for p in te_ids]
            tr_pos = [i for i in range(len(patients)) if i not in set(te_pos)]
            tr_frame, te_frame = frame.iloc[tr_pos], frame.iloc[te_pos]
            y_tr, y_te = y_all[tr_pos], y_all[te_pos]
            ev_te = np.array([r[0] for r in y_te])
            tm_te = np.array([r[1] for r in y_te])
            seed = SEED + int(repeat) * 100 + int(fold)

            clin_tr_df, clin_te_df, clin_kept = preprocess_fold(tr_frame, te_frame, CLINICAL_M1, CLINICAL_M1)
            img_tr_df, img_te_df, img_kept = preprocess_fold(tr_frame, te_frame, m4c_cols, m4c_cols)
            m5_tr_df, m5_te_df, m5_kept = preprocess_fold(tr_frame, te_frame, m5_cols, m5_cols)

            X_clin_tr, X_clin_te = clin_tr_df.to_numpy(float), clin_te_df.to_numpy(float)
            X_img_tr, X_img_te = img_tr_df.to_numpy(float), img_te_df.to_numpy(float)
            X_m5_tr, X_m5_te = m5_tr_df.to_numpy(float), m5_te_df.to_numpy(float)
            pf_m5 = np.array([0.0 if c in CLINICAL_M1 else 1.0 for c in m5_kept], dtype=float)

            # 1. Unpenalised M1
            lp, sv, hr, meta, cuts = fit_unpenalised_fold(X_clin_tr, y_tr, X_clin_te)
            accum["S8_M1_unpen"]["kept"].append(len(clin_kept))
            accum["S8_M1_unpen"]["lp"][ri, te_pos] = lp
            accum["S8_M1_unpen"]["surv"][ri, te_pos] = sv
            accum["S8_M1_unpen"]["hor"][ri, te_pos] = hr
            if np.isfinite(cuts).all():
                accum["S8_M1_unpen"]["tertile"][ri, te_pos] = np.digitize(lp, cuts)
            accum["S8_M1_unpen"]["fold_c"].append(float(concordance_index_censored(ev_te, tm_te, lp)[0]))
            accum["S8_M1_unpen"]["hyper"].append(
                {"repeat": int(repeat), "fold": int(fold), "n_features_kept": len(clin_kept), **meta}
            )

            # 2-4. Deviance-tuned Coxnet models
            for mname, Xtr, Xte, pf, n_kept in [
                ("S8_M1_dev", X_clin_tr, X_clin_te, None, len(clin_kept)),
                ("S8_M4c_dev", X_img_tr, X_img_te, None, len(img_kept)),
                ("S8_M5_dev", X_m5_tr, X_m5_te, None, len(m5_kept)),
                ("S8_M5_pf0_dev", X_m5_tr, X_m5_te, pf_m5, len(m5_kept)),
            ]:
                lp, sv, hr, meta, cuts = fit_deviance_fold(Xtr, y_tr, Xte, seed, penalty_factor=pf)
                accum[mname]["kept"].append(n_kept)
                accum[mname]["lp"][ri, te_pos] = lp
                accum[mname]["surv"][ri, te_pos] = sv
                accum[mname]["hor"][ri, te_pos] = hr
                if np.isfinite(cuts).all():
                    accum[mname]["tertile"][ri, te_pos] = np.digitize(lp, cuts)
                if meta["is_zero_coef"]:
                    accum[mname]["zero"] += 1
                elif not np.allclose(lp, lp[0]):
                    accum[mname]["fold_c"].append(float(concordance_index_censored(ev_te, tm_te, lp)[0]))
                accum[mname]["hyper"].append(
                    {"repeat": int(repeat), "fold": int(fold), "n_features_kept": n_kept, **meta}
                )

            # 5. Late fusion stack
            lp, sv, hr, meta, cuts = fit_late_fusion_fold(X_clin_tr, X_clin_te, X_img_tr, X_img_te, y_tr, seed)
            accum["S8_M5_late_fusion"]["kept"].append(len(clin_kept) + len(img_kept))
            accum["S8_M5_late_fusion"]["lp"][ri, te_pos] = lp
            accum["S8_M5_late_fusion"]["surv"][ri, te_pos] = sv
            accum["S8_M5_late_fusion"]["hor"][ri, te_pos] = hr
            if np.isfinite(cuts).all():
                accum["S8_M5_late_fusion"]["tertile"][ri, te_pos] = np.digitize(lp, cuts)
            accum["S8_M5_late_fusion"]["fold_c"].append(float(concordance_index_censored(ev_te, tm_te, lp)[0]))
            accum["S8_M5_late_fusion"]["hyper"].append(
                {"repeat": int(repeat), "fold": int(fold), "n_features_kept": len(clin_kept) + len(img_kept), **meta}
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
        name: evaluate(pooled_lp[name], pooled_lp[name], pooled_surv[name], pooled_hor[name], y_all, "cox")
        for name in specs
    }

    pairs = [
        ("S8_M5_dev", "S8_M1_dev"),
        ("S8_M5_pf0_dev", "S8_M1_unpen"),
        ("S8_M5_pf0_dev", "S8_M1_dev"),
        ("S8_M5_late_fusion", "S8_M1_unpen"),
    ]
    boot = paired_bootstrap(pooled_lp, pooled_surv, y_all, pairs, SEED)

    ladder_df = pd.DataFrame([
        {
            "model": name,
            "role": specs[name][0],
            "k_declared": len(specs[name][1]),
            "k_kept_median": float(np.median(accum[name]["kept"])),
            "successful_folds": len(accum[name]["fold_c"]),
            "zero_coef_folds": accum[name]["zero"],
            "harrell_c_pooled": metrics[name]["harrell_c"],
            "harrell_c_lower": boot["harrell_c"][name]["lower"],
            "harrell_c_upper": boot["harrell_c"][name]["upper"],
            "harrell_c_per_fold_mean": float(np.mean(accum[name]["fold_c"])) if accum[name]["fold_c"] else None,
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
    ladder_df.to_csv(out_dir / "model_ladder_cohortA_s8_posthoc.csv", index=False)

    oof = pd.DataFrame({
        "patient_id": patients,
        TIME_COLUMN: frame[TIME_COLUMN],
        EVENT_COLUMN: frame[EVENT_COLUMN],
    })
    for name in specs:
        oof[f"risk_{name}"] = pooled_lp[name]
        oof[f"raw_lp_{name}"] = pooled_lp[name]
        oof[f"tertile_{name}"] = pooled_tertile[name]
    oof.to_csv(out_dir / "oof_predictions_cohortA_s8_posthoc.csv", index=False)

    np.savez_compressed(
        out_dir / "pooled_survival_cohortA_s8_posthoc.npz",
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
    hyper_df.to_csv(out_dir / "hyperparameters_cohortA_s8_posthoc.csv", index=False)

    paired_df = pd.DataFrame([
        {
            "comparison": k,
            "family": "posthoc_diagnostic",
            "delta_c_observed": v["delta_c_observed"],
            "delta_c_mean": v["mean"],
            "delta_c_lower": v["lower"],
            "delta_c_upper": v["upper"],
            "p_raw": v["p_raw"],
            "excludes_zero": bool(v["lower"] > 0 or v["upper"] < 0) if v["lower"] is not None else None,
            "delta_ibs_observed": v["delta_ibs_observed"],
            "delta_ibs_lower": v["delta_ibs_lower"],
            "delta_ibs_upper": v["delta_ibs_upper"],
        }
        for k, v in boot["paired_delta_c"].items()
    ])
    paired_df.to_csv(out_dir / "paired_differences_cohortA_s8_posthoc.csv", index=False)

    summary = {
        "experiment": "S8_posthoc_diagnostics",
        "post_hoc": True,
        "cohort": "A",
        "patients": len(patients),
        "events": events,
        "seed": SEED,
        "n_bootstrap": N_BOOTSTRAP,
        "protocol_lock_hash": lock_now,
        "split_ids_sha256": sha256(splits_path),
        "runtime_seconds": round(time.time() - t0, 2),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__,
            "scikit_survival": sksurv.__version__,
        },
    }
    (out_dir / "run_summary_cohortA_s8_posthoc.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    print("=" * 78)
    print(f"S8 POST-HOC DIAGNOSTICS COMPLETE ({summary['runtime_seconds']:.1f}s)")
    print("=" * 78)
    print(ladder_df[["model", "harrell_c_pooled", "uno_c", "integrated_brier", "calibration_slope", "calibration_ok"]].to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\nPAIRED DIAGNOSTIC COMPARISONS:")
    print(paired_df[["comparison", "delta_c_observed", "delta_c_lower", "delta_c_upper", "p_raw", "delta_ibs_observed", "delta_ibs_lower", "delta_ibs_upper"]].to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
