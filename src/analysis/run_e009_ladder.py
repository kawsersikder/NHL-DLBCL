"""E-009: Phase 3B survival model ladder.

Implements protocol §§3, 5-9. Every model is fitted on identical Cohort A
patients and identical frozen outer splits, so paired comparisons are valid.
The primary estimand is the paired difference in out-of-fold discrimination
between M5 (clinical + image) and M1 (clinical alone).

Nothing here selects a model. The ladder is fixed, the folds are fixed, the
hyperparameter grids are fixed, and the complete table is published including
models that fail. Reporting only the best C-index is listed in the novelty
landscape as an invalidating practice.

Post-audit implementation fixes (see reports/phase_03c_post_audit_erratum_and_amendment.md):
1. Out-of-fold linear predictors are pooled on their raw (unstandardised) log-hazard
   scale so Cox calibration slope measures true calibration (target = 1.0) rather
   than prognostic separation per SD; RSF cumulative-hazard outputs are excluded
   from Cox linear-predictor calibration slope (N/A).
2. Discrete fixed clinical indices (M0a IPI Score, M0b R-IPI group) preserve their
   raw integer scores for pooled discrimination without per-fold tie-breaking noise,
   while fold-internal Cox fits provide survival curves and raw-LP calibration.
3. Inner-CV alpha selection scores all-zero collapsed folds at chance C = 0.50
   and requires valid non-NaN inner folds before averaging.
4. Paired bootstrap reports observed delta-C, continuity-corrected two-sided p_raw,
   and exact Holm-Bonferroni adjusted p-values across the 7-comparison secondary family.
5. Pooled out-of-fold predictions are averaged across the 10 repeats for patient-level
   paired bootstrap inference (§7.4).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

from joblib import Parallel, delayed
from sksurv.ensemble import RandomSurvivalForest
from sksurv.functions import StepFunction
from sksurv.linear_model import CoxnetSurvivalAnalysis, CoxPHSurvivalAnalysis
from sksurv.metrics import (
    concordance_index_censored,
    concordance_index_ipcw,
    cumulative_dynamic_auc,
    integrated_brier_score,
)
from sksurv.nonparametric import kaplan_meier_estimator
from sksurv.util import Surv
from sklearn.model_selection import StratifiedKFold

import sksurv
import sklearn


SEED = 20260830
INNER_FOLDS = 5
N_BOOTSTRAP = 1000
EXPECTED_PATIENTS = 170
EXPECTED_EVENTS = 58

EVENT_COLUMN = "Follow-up Status"
TIME_COLUMN = "OS"

# Protocol §7: IBS over [0.25, 5.0]; AUC and O/E at exact 1/2/3/5-year horizons.
TIME_GRID = np.linspace(0.25, 5.0, 50)
AUC_HORIZONS = [1.0, 2.0, 3.0, 5.0]
HORIZON_TIMES = np.array(AUC_HORIZONS, dtype=float)
UNO_TAU = 5.0
CALIBRATION_SLOPE_BOUNDS = (0.7, 1.3)
DISCRETE_SCORE_MODELS = {"M0a", "M0b"}
SECONDARY_FAMILY = {
    "M0a_minus_M1",
    "M0b_minus_M1",
    "M2_minus_M1",
    "M3_minus_M1",
    "M4a_minus_M1",
    "M4b_minus_M1",
    "M4c_minus_M1",
}

# RSF outer folds are parallelised across persistent loky worker processes with
# `n_jobs=1` per forest and sequential inner CV inside each worker (no nested pools).
# Threading inside `tune_rsf` gives no speedup on Windows because scikit-survival's
# tree builder is GIL-bound (~28s/fold vs ~7.5s warm loky across 10 workers).
RSF_N_JOBS = max(1, min(10, (os.cpu_count() or 2) - 2))
RSF_BACKEND = "loky"

L1_RATIOS = [0.1, 0.5, 0.9, 1.0]
N_ALPHAS = 20
RSF_GRID = [
    {"min_samples_leaf": leaf, "max_features": features}
    for leaf in (5, 10, 20)
    for features in ("sqrt", 0.33)
]

# Protocol §2, frozen partition. Order matters: it is the §6.2 pruning tie-break.
F0 = [
    "patch_count_total", "patch_count_primary", "patch_count_low_tissue",
    "cell_count_total", "cell_count_primary",
    *[f"patch_tissue_fraction_{s}" for s in ("median", "iqr", "p10", "p90")],
]
F1A = [
    f"cell_{descriptor}_{stat}"
    for descriptor in (
        "area_px", "perimeter_px", "eccentricity", "solidity",
        "circularity", "major_axis_px", "minor_axis_px",
    )
    for stat in ("median", "iqr", "p10", "p90")
]
F1B = [
    f"cell_rgb_mean_{channel}_{stat}"
    for channel in ("r", "g", "b")
    for stat in ("median", "iqr", "p10", "p90")
]
F2 = [
    f"patch_{descriptor}_{stat}"
    for descriptor in (
        "primary_cell_count", "nuclear_foreground_fraction",
        "nearest_neighbour_median_px", "delaunay_edge_median_px",
    )
    for stat in ("median", "iqr", "p10", "p90")
]
F1 = F1A + F1B

CLINICAL_M1 = ["Age", "ECOG PS", "LDH", "EN", "Stage"]
CATEGORICAL_COLUMNS = {"ECOG PS", "LDH", "EN", "Stage", "IPI Score", "RIPI Risk Group"}
ENTROPY = ["entropy_mean", "entropy_median", "entropy_iqr", "entropy_p10", "entropy_p90"]
POSITIONAL_GEOMETRY = [
    f"{descriptor}_{stat}"
    for descriptor in ("rectCenter_x", "rectCenter_y", "ellip_centroid_x", "ellip_centroid_y")
    for stat in ("mean", "std")
]

CENTRAL_VIEW = [c for c in F1 + F2 if c.endswith("_median")]
SPREAD_VIEW = [c for c in F1 + F2 if c.endswith(("_iqr", "_p10", "_p90"))]


ON_KAGGLE = Path("/kaggle/working").exists()
KAGGLE_INPUT = Path("/kaggle/input")


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def find_input(filename: str) -> Path:
    """Locate an input file anywhere under the Kaggle input mounts."""
    for candidate in sorted(KAGGLE_INPUT.rglob(filename)):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(
        f"{filename} not found under {KAGGLE_INPUT}; attach dlbcl-phase3b-inputs "
        "(v2 or later) and dlbcl-morph-tables"
    )


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def protocol_lock_hash(protocol_md: Path, protocol_yaml: Path) -> str:
    """Recompute the §13 lock hash; mirrors build_split_ids.py exactly."""
    text = protocol_md.read_text(encoding="utf-8").replace("\r\n", "\n")
    body = text.split("## 13. Sign-off")[0]
    twin = protocol_yaml.read_text(encoding="utf-8").replace("\r\n", "\n")
    body_digest = hashlib.sha256(body.encode("utf-8")).hexdigest()
    twin_digest = hashlib.sha256(twin.encode("utf-8")).hexdigest()
    return hashlib.sha256(f"{body_digest}:{twin_digest}".encode("utf-8")).hexdigest()


def prune_redundant(frame: pd.DataFrame, order: list[str], threshold: float = 0.90) -> list[str]:
    """Protocol §6.2. Drop columns correlating |rho| > threshold with an earlier one.

    `order` is the frozen family order, so the retained column is deterministic
    and cannot be tuned. Computed on the training fold only.
    """
    columns = [c for c in order if c in frame.columns]
    if len(columns) < 2:
        return columns
    correlation = frame[columns].corr(method="spearman").abs().to_numpy()
    kept: list[int] = []
    for index in range(len(columns)):
        if all(correlation[index, earlier] <= threshold for earlier in kept):
            kept.append(index)
    return [columns[i] for i in kept]


def survival_array(frame: pd.DataFrame) -> np.ndarray:
    return Surv.from_arrays(
        event=frame[EVENT_COLUMN].to_numpy().astype(bool),
        time=frame[TIME_COLUMN].to_numpy().astype(float),
    )


def tune_coxnet(x_train: np.ndarray, y_train: np.ndarray, seed: int) -> dict:
    """Inner CV over l1_ratio x alpha. Criterion: mean inner Harrell C (§6.4)."""
    events = np.array([row[0] for row in y_train])
    inner = StratifiedKFold(n_splits=INNER_FOLDS, shuffle=True, random_state=seed)
    folds = list(inner.split(x_train, events))
    evaluable_folds = [
        idx for idx, (_, test_index) in enumerate(folds) if events[test_index].sum() >= 2
    ]

    best = {"score": -np.inf, "l1_ratio": L1_RATIOS[0], "alpha": None, "alphas": None}
    for l1_ratio in L1_RATIOS:
        alphas = None
        # Coxnet can diverge when the path reaches very small alphas at low EPV.
        # Back off to a shorter path rather than dropping the fold.
        for alpha_min_ratio in (0.01, 0.05, 0.1):
            try:
                path = CoxnetSurvivalAnalysis(
                    l1_ratio=l1_ratio, n_alphas=N_ALPHAS, alpha_min_ratio=alpha_min_ratio
                ).fit(x_train, y_train)
                alphas = list(path.alphas_)
                break
            except (ArithmeticError, ValueError):
                continue
        if alphas is None or not evaluable_folds:
            continue

        scores = np.full((len(folds), len(alphas)), np.nan)
        for fold_index, (train_index, test_index) in enumerate(folds):
            if events[test_index].sum() < 2:
                continue
            try:
                model = CoxnetSurvivalAnalysis(
                    l1_ratio=l1_ratio, alphas=alphas
                ).fit(x_train[train_index], y_train[train_index])
            except Exception:
                continue
            ev_test = np.array([row[0] for row in y_train[test_index]])
            tm_test = np.array([row[1] for row in y_train[test_index]])
            for alpha_index, alpha in enumerate(alphas):
                try:
                    prediction = model.predict(x_train[test_index], alpha=alpha)
                    # Record constant/all-zero shrinkage predictions as chance (0.50)
                    # rather than NaN so collapsed folds are not dropped by nanmean.
                    if np.allclose(prediction, prediction[0]):
                        scores[fold_index, alpha_index] = 0.5
                    else:
                        scores[fold_index, alpha_index] = concordance_index_censored(
                            ev_test, tm_test, prediction
                        )[0]
                except Exception:
                    continue

        eval_scores = scores[evaluable_folds]
        complete_cols = np.all(np.isfinite(eval_scores), axis=0)
        if np.any(complete_cols):
            mean_scores = np.where(complete_cols, eval_scores.mean(axis=0), np.nan)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mean_scores = np.nanmean(eval_scores, axis=0)
        if np.all(np.isnan(mean_scores)):
            continue
        position = int(np.nanargmax(mean_scores))
        if mean_scores[position] > best["score"]:
            best = {
                "score": float(mean_scores[position]),
                "l1_ratio": l1_ratio,
                "alpha": float(alphas[position]),
                "alphas": alphas,
            }
    return best


def tune_rsf(
    x_train: np.ndarray, y_train: np.ndarray, seed: int, use_parallel: bool = True
) -> dict:
    events = np.array([row[0] for row in y_train])
    inner = StratifiedKFold(n_splits=INNER_FOLDS, shuffle=True, random_state=seed)
    folds = list(inner.split(x_train, events))

    def score_one(params: dict, train_index: np.ndarray, test_index: np.ndarray) -> float:
        model = RandomSurvivalForest(
            n_estimators=500, random_state=seed, n_jobs=1, **params
        ).fit(x_train[train_index], y_train[train_index])
        return concordance_index_censored(
            np.array([row[0] for row in y_train[test_index]]),
            np.array([row[1] for row in y_train[test_index]]),
            model.predict(x_train[test_index]),
        )[0]

    tasks = [
        (grid_index, params, train_index, test_index)
        for grid_index, params in enumerate(RSF_GRID)
        for train_index, test_index in folds
        if events[test_index].sum() >= 2
    ]
    if use_parallel:
        results = Parallel(n_jobs=RSF_N_JOBS, backend=RSF_BACKEND)(
            delayed(score_one)(params, train_index, test_index)
            for _, params, train_index, test_index in tasks
        )
    else:
        results = [
            score_one(params, train_index, test_index)
            for _, params, train_index, test_index in tasks
        ]

    grouped: dict[int, list[float]] = {}
    for (grid_index, *_), score in zip(tasks, results):
        grouped.setdefault(grid_index, []).append(score)

    best = {"score": -np.inf, **RSF_GRID[0]}
    for grid_index, scores in grouped.items():
        if scores and np.mean(scores) > best["score"]:
            best = {"score": float(np.mean(scores)), **RSF_GRID[grid_index]}
    return best


def _fit_rsf_outer_fold(
    train_values: np.ndarray,
    y_train: np.ndarray,
    test_values: np.ndarray,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray]:
    """Fit and score one RSF outer fold cleanly inside a worker process (n_jobs=1)."""
    chosen = tune_rsf(train_values, y_train, seed, use_parallel=False)
    model = RandomSurvivalForest(
        n_estimators=500,
        random_state=seed,
        n_jobs=1,
        min_samples_leaf=chosen["min_samples_leaf"],
        max_features=chosen["max_features"],
    ).fit(train_values, y_train)
    train_risk = model.predict(train_values)
    test_risk = model.predict(test_values)
    test_survival = survival_probabilities(model, test_values, TIME_GRID)
    test_horizons = survival_probabilities(model, test_values, HORIZON_TIMES)
    is_zero = bool(np.allclose(train_risk, train_risk[0]))
    chosen["is_zero_coef"] = is_zero
    cuts = (
        np.array([np.nan, np.nan])
        if is_zero
        else np.percentile(train_risk, [100 / 3, 200 / 3])
    )
    return test_risk, test_survival, test_horizons, chosen, cuts


def survival_probabilities(model, x: np.ndarray, times: np.ndarray, **kwargs) -> np.ndarray:
    """Predicted S(t) on the fixed grid, clipped to the model's support."""
    try:
        functions = model.predict_survival_function(x, **kwargs)
    except Exception:
        return np.full((len(x), len(times)), np.nan)
    output = np.empty((len(x), len(times)))
    for index, function in enumerate(functions):
        if isinstance(function, StepFunction):
            lower, upper = function.x[0], function.x[-1]
            clipped = np.clip(times, lower, upper)
            output[index] = function(clipped)
        else:
            output[index] = np.nan
    return output


def fit_fold(
    x_train: pd.DataFrame,
    y_train: np.ndarray,
    x_test: pd.DataFrame,
    learner: str,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray]:
    """Return raw out-of-fold risk score, grid S(t), exact-horizon S(t), hyperparameters, and cuts."""
    train_values = x_train.to_numpy(dtype=float)
    test_values = x_test.to_numpy(dtype=float)

    if learner == "rsf":
        return _fit_rsf_outer_fold(train_values, y_train, test_values, seed)
    elif x_train.shape[1] == 1:
        # A single covariate is not penalised - shrinkage would simply delete it.
        model = CoxPHSurvivalAnalysis(alpha=1e-6).fit(train_values, y_train)
        chosen = {"learner": "unpenalised_cox", "reason": "single_covariate"}
        train_risk = model.predict(train_values)
        test_risk = model.predict(test_values)
        test_survival = survival_probabilities(model, test_values, TIME_GRID)
        test_horizons = survival_probabilities(model, test_values, HORIZON_TIMES)
    else:
        chosen = tune_coxnet(train_values, y_train, seed)
        if chosen["alpha"] is None:
            chosen = {**chosen, "is_zero_coef": True}
            return (
                np.full(len(x_test), np.nan),
                np.full((len(x_test), len(TIME_GRID)), np.nan),
                np.full((len(x_test), len(HORIZON_TIMES)), np.nan),
                chosen,
                np.array([np.nan, np.nan]),
            )
        # Refit along the full warm-started path, then read off the chosen alpha.
        # Refitting at a single alpha from cold diverges at this EPV.
        model = CoxnetSurvivalAnalysis(
            l1_ratio=chosen["l1_ratio"],
            alphas=chosen["alphas"],
            fit_baseline_model=True,
        ).fit(train_values, y_train)
        train_risk = model.predict(train_values, alpha=chosen["alpha"])
        test_risk = model.predict(test_values, alpha=chosen["alpha"])
        test_survival = survival_probabilities(
            model, test_values, TIME_GRID, alpha=chosen["alpha"]
        )
        test_horizons = survival_probabilities(
            model, test_values, HORIZON_TIMES, alpha=chosen["alpha"]
        )
        chosen = {k: v for k, v in chosen.items() if k != "alphas"}

    is_zero = bool(np.allclose(train_risk, train_risk[0]))
    chosen["is_zero_coef"] = is_zero

    # Protocol §7.5: risk-tertile cut-points come from the TRAINING fold only and
    # are applied to held-out patients. Collapsed null folds yield NaN rather than
    # dumping all test patients into one arbitrary tertile.
    if is_zero:
        cuts = np.array([np.nan, np.nan])
    else:
        cuts = np.percentile(train_risk, [100 / 3, 200 / 3])
    return test_risk, test_survival, test_horizons, chosen, cuts


def ibs_grid_mask(max_time: float) -> np.ndarray:
    """Mask TIME_GRID points strictly below follow-up support without truncating t=5.0."""
    upper = min(float(max_time) - 1e-6, float(TIME_GRID[-1]))
    return (TIME_GRID >= TIME_GRID[0]) & (TIME_GRID <= upper)


def holm_adjust(p_values: list[float]) -> list[float]:
    """Exact Holm-Bonferroni step-down adjusted p-values preserving original order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda pair: pair[1])
    adjusted = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, (orig_idx, p_val) in enumerate(indexed):
        scaled = min(1.0, float(p_val) * (m - rank))
        running_max = max(running_max, scaled)
        adjusted[orig_idx] = running_max
    return adjusted.tolist()


def evaluate(
    risk: np.ndarray,
    raw_lp: np.ndarray,
    survival: np.ndarray,
    horizon_survival: np.ndarray,
    y_all: np.ndarray,
    learner: str,
    mask: np.ndarray | None = None,
) -> dict:
    """Discrimination, raw-LP calibration and overall accuracy for pooled predictions."""
    if mask is None:
        mask = np.ones(len(risk), dtype=bool)
    mask = mask & np.isfinite(risk)
    y = y_all[mask]
    estimate = risk[mask]
    events = np.array([row[0] for row in y])
    times = np.array([row[1] for row in y])

    result: dict[str, float | None] = {"n": int(mask.sum()), "events": int(events.sum())}
    result["harrell_c"] = float(concordance_index_censored(events, times, estimate)[0])

    try:
        result["uno_c"] = float(
            concordance_index_ipcw(y_all, y, estimate, tau=UNO_TAU)[0]
        )
    except Exception:
        result["uno_c"] = None

    for horizon in AUC_HORIZONS:
        key = f"auc_{horizon:g}y"
        try:
            scores, _ = cumulative_dynamic_auc(y_all, y, estimate, [horizon])
            result[key] = float(scores[0])
        except Exception:
            result[key] = None

    predicted = survival[mask]
    if np.isfinite(predicted).all():
        grid_mask = ibs_grid_mask(float(times.max()))
        try:
            result["integrated_brier"] = float(
                integrated_brier_score(y_all, y, predicted[:, grid_mask], TIME_GRID[grid_mask])
            )
        except Exception:
            result["integrated_brier"] = None
    else:
        result["integrated_brier"] = None

    # Calibration slope: Cox regression on UNSTANDARDISED out-of-fold log-hazard LP.
    # Not applicable to RSF (summed cumulative hazard is not a Cox LP).
    raw_est = raw_lp[mask]
    if (
        learner == "rsf"
        or not np.isfinite(raw_est).all()
        or np.allclose(raw_est, raw_est[0])
    ):
        result["calibration_slope"] = None
        result["calibration_ok"] = None
    else:
        try:
            slope_model = CoxPHSurvivalAnalysis(alpha=1e-6).fit(
                raw_est.reshape(-1, 1), y
            )
            slope = float(slope_model.coef_[0])
            result["calibration_slope"] = slope
            result["calibration_ok"] = bool(
                CALIBRATION_SLOPE_BOUNDS[0] <= slope <= CALIBRATION_SLOPE_BOUNDS[1]
            )
        except Exception:
            result["calibration_slope"] = None
            result["calibration_ok"] = None

    # Calibration-in-the-large: right-continuous KM step survival & event O/E at exact horizons.
    pred_horizons = horizon_survival[mask]
    grid_times, survival_probability = kaplan_meier_estimator(events, times)
    for h_idx, horizon in enumerate(AUC_HORIZONS):
        oe_key = f"oe_events_{horizon:g}y"
        diff_key = f"citl_diff_{horizon:g}y"
        try:
            pos_idx = int(np.searchsorted(grid_times, horizon, side="right")) - 1
            obs_surv = 1.0 if pos_idx < 0 else float(survival_probability[pos_idx])
            exp_surv = float(np.mean(pred_horizons[:, h_idx]))
            obs_event = 1.0 - obs_surv
            exp_event = 1.0 - exp_surv
            result[oe_key] = (obs_event / exp_event) if exp_event > 1e-12 else None
            result[diff_key] = obs_event - exp_event
        except Exception:
            result[oe_key] = None
            result[diff_key] = None

    return result


def paired_bootstrap(
    predictions: dict[str, np.ndarray],
    survivals: dict[str, np.ndarray],
    y_all: np.ndarray,
    pairs: list[tuple[str, str]],
    seed: int,
) -> dict:
    """Patient-level paired bootstrap (§7.4). Pairs resampled jointly."""
    rng = np.random.default_rng(seed)
    events = np.array([row[0] for row in y_all])
    times = np.array([row[1] for row in y_all])
    n = len(y_all)

    obs_c: dict[str, float] = {}
    for name, risk in predictions.items():
        if np.isfinite(risk).all() and not np.allclose(risk, risk[0]):
            obs_c[name] = float(concordance_index_censored(events, times, risk)[0])

    grid_obs = ibs_grid_mask(float(times.max()))
    obs_ibs: dict[str, float] = {}
    for name, surv in survivals.items():
        if np.isfinite(surv).all():
            try:
                obs_ibs[name] = float(
                    integrated_brier_score(y_all, y_all, surv[:, grid_obs], TIME_GRID[grid_obs])
                )
            except Exception:
                pass

    per_model: dict[str, list[float]] = {name: [] for name in predictions}
    per_pair: dict[str, list[float]] = {f"{a}_minus_{b}": [] for a, b in pairs}
    per_pair_ibs: dict[str, list[float]] = {f"{a}_minus_{b}": [] for a, b in pairs}

    for _ in range(N_BOOTSTRAP):
        index = rng.integers(0, n, n)
        if events[index].sum() < 2:
            continue
        y_boot = y_all[index]
        ev_b, tm_b = events[index], times[index]

        values: dict[str, float] = {}
        for name, risk in predictions.items():
            estimate = risk[index]
            if not np.isfinite(estimate).all() or np.allclose(estimate, estimate[0]):
                continue
            try:
                values[name] = concordance_index_censored(ev_b, tm_b, estimate)[0]
            except Exception:
                continue
        for name, value in values.items():
            per_model[name].append(value)

        ibs_vals: dict[str, float] = {}
        grid_b = ibs_grid_mask(float(tm_b.max()))
        if grid_b.sum() >= 2:
            for name, surv in survivals.items():
                sb = surv[index][:, grid_b]
                if np.isfinite(sb).all():
                    try:
                        ibs_vals[name] = float(
                            integrated_brier_score(y_boot, y_boot, sb, TIME_GRID[grid_b])
                        )
                    except Exception:
                        continue

        for first, second in pairs:
            key = f"{first}_minus_{second}"
            if first in values and second in values:
                per_pair[key].append(values[first] - values[second])
            if first in ibs_vals and second in ibs_vals:
                per_pair_ibs[key].append(ibs_vals[first] - ibs_vals[second])

    def interval(samples: list[float]) -> dict:
        if len(samples) < 100:
            return {"n": len(samples), "lower": None, "upper": None, "mean": None}
        array = np.asarray(samples)
        return {
            "n": len(samples),
            "mean": float(array.mean()),
            "lower": float(np.percentile(array, 2.5)),
            "upper": float(np.percentile(array, 97.5)),
        }

    paired_out: dict[str, dict] = {}
    for first, second in pairs:
        key = f"{first}_minus_{second}"
        samples = per_pair[key]
        info = interval(samples)
        obs_delta = (obs_c[first] - obs_c[second]) if (first in obs_c and second in obs_c) else None
        if len(samples) >= 100:
            arr = np.asarray(samples)
            p_raw = float(
                min(
                    1.0,
                    2.0
                    * min(
                        (np.sum(arr <= 0.0) + 1.0) / (len(arr) + 1.0),
                        (np.sum(arr >= 0.0) + 1.0) / (len(arr) + 1.0),
                    ),
                )
            )
        else:
            p_raw = None

        ibs_info = interval(per_pair_ibs[key])
        obs_delta_ibs = (
            (obs_ibs[first] - obs_ibs[second]) if (first in obs_ibs and second in obs_ibs) else None
        )
        family = (
            "primary"
            if key == "M5_minus_M1"
            else ("secondary" if key in SECONDARY_FAMILY else "sensitivity")
        )
        paired_out[key] = {
            "family": family,
            "delta_c_observed": obs_delta,
            **info,
            "p_raw": p_raw,
            "p_holm": None,
            "holm_significant": None,
            "delta_ibs_observed": obs_delta_ibs,
            "delta_ibs_lower": ibs_info["lower"],
            "delta_ibs_upper": ibs_info["upper"],
        }

    sec_keys = [k for k, v in paired_out.items() if v["family"] == "secondary" and v["p_raw"] is not None]
    if sec_keys:
        adj = holm_adjust([paired_out[k]["p_raw"] for k in sec_keys])
        for k, p_adj in zip(sec_keys, adj):
            paired_out[k]["p_holm"] = p_adj
            paired_out[k]["holm_significant"] = bool(p_adj < 0.05)

    return {
        "harrell_c": {name: interval(values) for name, values in per_model.items()},
        "paired_delta_c": paired_out,
    }


def build_models(
    features: pd.DataFrame, include_optional: bool
) -> dict[str, dict]:
    """The frozen ladder of §3, plus the §9 sensitivity variants."""
    available = set(features.columns)

    def present(columns: list[str]) -> list[str]:
        return [c for c in columns if c in available]

    geometry = [c for c in features.columns if c.endswith(("_mean", "_std")) and c not in ENTROPY]
    m4c = F1 + F2

    ladder: dict[str, dict] = {
        "M0a": {"columns": ["IPI Score"], "order": ["IPI Score"], "role": "IPI score"},
        "M0b": {"columns": ["RIPI Risk Group"], "order": ["RIPI Risk Group"], "role": "R-IPI group"},
        "M1": {"columns": CLINICAL_M1, "order": CLINICAL_M1, "role": "Clinical Cox (primary baseline)"},
        "M2": {"columns": present(geometry), "order": present(geometry), "role": "Released geometry"},
        "M3": {"columns": ENTROPY, "order": ENTROPY, "role": "Global entropy"},
        "M4a": {"columns": F1, "order": F1, "role": "Morphology only"},
        "M4b": {"columns": F2, "order": F2, "role": "Packing only"},
        "M4c": {"columns": m4c, "order": m4c, "role": "Primary image model"},
        "M5": {"columns": CLINICAL_M1 + m4c, "order": CLINICAL_M1 + m4c, "role": "Primary incremental"},
    }
    if include_optional:
        ladder.update({
            "S3_M5_plus_F0": {
                "columns": CLINICAL_M1 + m4c + F0,
                "order": CLINICAL_M1 + m4c + F0,
                "role": "S3: does sampling exposure explain any gain?",
            },
            "S4_M4c_no_stain": {
                "columns": F1A + F2, "order": F1A + F2,
                "role": "S4: M4c without stain intensity",
            },
            "S5_M2_no_position": {
                "columns": present([c for c in geometry if c not in POSITIONAL_GEOMETRY]),
                "order": present([c for c in geometry if c not in POSITIONAL_GEOMETRY]),
                "role": "S5: M2 without positional descriptors",
            },
            "S7_central": {
                "columns": CENTRAL_VIEW, "order": CENTRAL_VIEW,
                "role": "S7: central tendency only",
            },
            "S7_spread": {
                "columns": SPREAD_VIEW, "order": SPREAD_VIEW,
                "role": "S7: spread / heterogeneity only",
            },
        })
    return ladder


def run_model(
    name: str,
    spec: dict,
    features: pd.DataFrame,
    splits: pd.DataFrame,
    patients: list[str],
    y_all: np.ndarray,
    learner: str,
) -> dict:
    position = {patient: index for index, patient in enumerate(patients)}
    repeats = sorted(splits["repeat"].unique())
    accumulated_risk = np.full((len(repeats), len(patients)), np.nan)
    accumulated_survival = np.full((len(repeats), len(patients), len(TIME_GRID)), np.nan)
    accumulated_horizons = np.full((len(repeats), len(patients), len(HORIZON_TIMES)), np.nan)
    accumulated_tertile = np.full((len(repeats), len(patients)), np.nan)
    per_fold: list[dict] = []
    chosen_records: list[dict] = []

    def record_fold_result(
        repeat_index: int,
        repeat: int,
        fold: int,
        test_positions: list[int],
        n_kept: int,
        fold_output: tuple[np.ndarray, np.ndarray, np.ndarray, dict, np.ndarray],
    ) -> None:
        risk, survival, horizon_survival, chosen, cuts = fold_output
        accumulated_risk[repeat_index, test_positions] = risk
        if np.isfinite(cuts).all():
            accumulated_tertile[repeat_index, test_positions] = np.digitize(risk, cuts)
        accumulated_survival[repeat_index, test_positions] = survival
        accumulated_horizons[repeat_index, test_positions] = horizon_survival
        if np.isfinite(risk).all() and not np.allclose(risk, risk[0]):
            fold_y = y_all[test_positions]
            per_fold.append({
                "repeat": int(repeat), "fold": int(fold), "n_features_kept": n_kept,
                "harrell_c": float(concordance_index_censored(
                    np.array([r[0] for r in fold_y]),
                    np.array([r[1] for r in fold_y]),
                    risk,
                )[0]),
            })
        chosen_records.append({"repeat": int(repeat), "fold": int(fold), "n_features_kept": n_kept, **chosen})

    rsf_tasks: list[tuple] = []
    for repeat_index, repeat in enumerate(repeats):
        repeat_rows = splits[splits["repeat"] == repeat]
        for fold in sorted(repeat_rows["outer_fold"].unique()):
            test_ids = repeat_rows.loc[repeat_rows["outer_fold"] == fold, "patient_id"].tolist()
            test_positions = [position[p] for p in test_ids]
            train_positions = [i for i in range(len(patients)) if i not in set(test_positions)]

            train_frame = features.iloc[train_positions]
            test_frame = features.iloc[test_positions]
            y_train = y_all[train_positions]

            columns = [c for c in spec["columns"] if c in features.columns]
            train_subset = train_frame[columns]

            # §6.1 imputation, training-fold statistics only (median continuous, mode categorical).
            fill_values = {
                col: (
                    float(train_subset[col].mode(dropna=True).iloc[0])
                    if col in CATEGORICAL_COLUMNS
                    else float(train_subset[col].median())
                )
                for col in columns
            }
            train_subset = train_subset.fillna(fill_values)
            test_subset = test_frame[columns].fillna(fill_values)

            # §6.2 redundancy pruning, then §6.3 scaling - both training-fold only.
            kept = prune_redundant(train_subset, spec["order"])
            train_subset, test_subset = train_subset[kept], test_subset[kept]
            centre, spread = train_subset.mean(), train_subset.std().replace(0, 1.0)
            train_scaled = (train_subset - centre) / spread
            test_scaled = (test_subset - centre) / spread

            seed = SEED + int(repeat) * 100 + int(fold)
            if learner == "rsf":
                rsf_tasks.append((
                    repeat_index, int(repeat), int(fold), test_positions, len(kept),
                    train_scaled.to_numpy(dtype=float), y_train, test_scaled.to_numpy(dtype=float), seed,
                ))
            else:
                fold_output = fit_fold(train_scaled, y_train, test_scaled, learner, seed)
                record_fold_result(repeat_index, int(repeat), int(fold), test_positions, len(kept), fold_output)

    if learner == "rsf" and rsf_tasks:
        log(f"    {name} fitting {len(rsf_tasks)} outer folds across {RSF_N_JOBS} {RSF_BACKEND} workers ...")
        rsf_outputs = Parallel(n_jobs=RSF_N_JOBS, backend=RSF_BACKEND, verbose=5)(
            delayed(_fit_rsf_outer_fold)(tr, yt, te, s)
            for (_, _, _, _, _, tr, yt, te, s) in rsf_tasks
        )
        for (repeat_index, repeat, fold, test_positions, n_kept, *_), fold_output in zip(rsf_tasks, rsf_outputs):
            record_fold_result(repeat_index, repeat, fold, test_positions, n_kept, fold_output)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pooled_raw_lp = np.nanmean(accumulated_risk, axis=0)
        pooled_survival = np.nanmean(accumulated_survival, axis=0)
        pooled_horizon_survival = np.nanmean(accumulated_horizons, axis=0)

    # Preserve exact integer ordering of discrete fixed clinical scores (M0a, M0b)
    # without cross-fold slope jitter breaking clinical ties.
    if name in DISCRETE_SCORE_MODELS and len(spec["columns"]) == 1:
        col = spec["columns"][0]
        raw_score = features[col].to_numpy(dtype=float)
        if np.isnan(raw_score).any():
            raw_score = np.where(np.isnan(raw_score), float(features[col].mode(dropna=True).iloc[0]), raw_score)
        pooled_risk = raw_score
    else:
        pooled_risk = pooled_raw_lp

    # Modal held-out tertile across repeats. Each assignment came from a
    # training-fold cut-point, so no patient's own outcome informed its group.
    pooled_tertile = np.full(len(patients), np.nan)
    for index in range(len(patients)):
        column = accumulated_tertile[:, index]
        column = column[np.isfinite(column)]
        if len(column):
            pooled_tertile[index] = np.bincount(column.astype(int), minlength=3).argmax()

    fold_scores = [record["harrell_c"] for record in per_fold]
    zero_coef_folds = int(sum(1 for record in chosen_records if record.get("is_zero_coef")))
    return {
        "model": name,
        "role": spec["role"],
        "n_features_declared": len(spec["columns"]),
        "median_features_kept": float(np.median([r["n_features_kept"] for r in chosen_records])),
        "learner": learner,
        "pooled_risk": pooled_risk,
        "pooled_raw_lp": pooled_raw_lp,
        "pooled_survival": pooled_survival,
        "pooled_horizon_survival": pooled_horizon_survival,
        "pooled_tertile": pooled_tertile,
        "per_fold_harrell_c_mean": float(np.mean(fold_scores)) if fold_scores else None,
        "per_fold_harrell_c_sd": float(np.std(fold_scores)) if fold_scores else None,
        "successful_folds": len(per_fold),
        "zero_coef_folds": zero_coef_folds,
        "hyperparameters": chosen_records,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--features", type=Path, default=Path(
        "kaggle/phase_03_morphology_survival/output_e007_full_extraction/patient_features.csv"))
    parser.add_argument("--entropy", type=Path, default=Path("reports/phase_03b_entropy_features.csv"))
    parser.add_argument("--geometry", type=Path, default=Path("reports/phase_03b_geometry_features.csv"))
    parser.add_argument("--clinical", type=Path, default=Path("data/raw/dlbcl_morph/clinical_data_cleaned.csv"))
    parser.add_argument("--splits", type=Path, default=Path("data/manifests/split_ids.csv"))
    parser.add_argument("--split-summary", type=Path, default=Path("data/manifests/split_ids_summary.json"))
    parser.add_argument("--protocol-md", type=Path, default=Path("reports/phase_03b_statistical_analysis_protocol.md"))
    parser.add_argument("--protocol-yaml", type=Path, default=Path("configs/phase_03b_analysis_protocol.yaml"))
    parser.add_argument("--out-dir", type=Path, default=Path("reports/phase_03c_results_tables"))
    parser.add_argument("--cohort", choices=["A", "B", "C"], default="A")
    parser.add_argument("--rsf", action="store_true", help="S6: also fit RSF for M1/M4c/M5")
    parser.add_argument("--sensitivity", action="store_true", help="also fit the §9 model variants")
    parser.add_argument("--smoke", action="store_true", help="2 repeats, 100 bootstraps")
    parser.add_argument(
        "--allow-amended",
        action="store_true",
        help="Allow running when the protocol lock hash differs from split generation",
    )
    args = parser.parse_args()

    global N_BOOTSTRAP
    if args.smoke:
        N_BOOTSTRAP = 100

    if ON_KAGGLE:
        args.features = find_input("patient_features.csv")
        args.entropy = find_input("phase_03b_entropy_features.csv")
        args.geometry = find_input("phase_03b_geometry_features.csv")
        args.clinical = find_input("clinical_data_cleaned.csv")
        args.splits = find_input("split_ids.csv")
        args.split_summary = find_input("split_ids_summary.json")
        args.protocol_md = find_input("phase_03b_statistical_analysis_protocol.md")
        args.protocol_yaml = find_input("phase_03b_analysis_protocol.yaml")
        if args.out_dir == Path("reports/phase_03c_results_tables"):
            args.out_dir = Path("/kaggle/working/phase_03c_results_tables")
        log(f"kaggle inputs resolved under {KAGGLE_INPUT}")

    # Chain of custody: the splits must have been generated under a signed protocol.
    split_summary = json.loads(args.split_summary.read_text(encoding="utf-8"))
    recorded = split_summary["protocol_lock_hash"]
    current = protocol_lock_hash(args.protocol_md, args.protocol_yaml)
    log(f"protocol signed by {split_summary['signed_by']} on {split_summary['signed_date']}")
    if recorded != current:
        message = (
            "ABORT: protocol changed since splits were generated\n"
            f"  splits generated under: {recorded}\n"
            f"  protocol now hashes to: {current}"
        )
        if not args.allow_amended:
            sys.exit(message)
        log(f"WARNING (--allow-amended): {message}")
    else:
        log(f"protocol lock hash verified: {current[:16]}...")

    clinical = pd.read_csv(args.clinical, dtype={"patient_id": str})
    e007 = pd.read_csv(args.features, dtype={"patient_id": str})
    entropy = pd.read_csv(args.entropy, dtype={"patient_id": str}).drop(
        columns=["qc_patch_count_eligible", "qc_patch_count_total"], errors="ignore")
    geometry = pd.read_csv(args.geometry, dtype={"patient_id": str})
    splits = pd.read_csv(args.splits, dtype={"patient_id": str})

    frame = e007.merge(entropy, on="patient_id").merge(geometry, on="patient_id").merge(
        clinical, on="patient_id")
    if len(frame) != EXPECTED_PATIENTS:
        sys.exit(f"ABORT: join produced {len(frame)} rows, expected {EXPECTED_PATIENTS} (§1.2)")

    excluded = {"A": [], "B": ["26807"], "C": ["26807", "13957"]}[args.cohort]
    if excluded:
        frame = frame[~frame["patient_id"].isin(excluded)].reset_index(drop=True)
        splits = splits[~splits["patient_id"].isin(excluded)]
    frame = frame.sort_values("patient_id", key=lambda c: c.astype(int)).reset_index(drop=True)

    patients = frame["patient_id"].tolist()
    y_all = survival_array(frame)
    events = int(frame[EVENT_COLUMN].sum())
    log(f"cohort {args.cohort}: {len(patients)} patients, {events} events")
    if args.cohort == "A" and events != EXPECTED_EVENTS:
        sys.exit(f"ABORT: {events} events, protocol §1.4 states {EXPECTED_EVENTS}")

    if args.smoke:
        splits = splits[splits["repeat"] <= 2]
        log("SMOKE MODE: 2 repeats, 100 bootstraps")

    ladder = build_models(frame, include_optional=args.sensitivity)
    results: dict[str, dict] = {}
    for name, spec in ladder.items():
        started = time.time()
        results[name] = run_model(name, spec, frame, splits, patients, y_all, "coxnet")
        fold_c = results[name]["per_fold_harrell_c_mean"]
        fold_c_txt = f"{fold_c:.4f}" if fold_c is not None else "n/a"
        log(f"{name:16s} {spec['role'][:38]:38s} "
            f"per-fold C={fold_c_txt} "
            f"({time.time() - started:.0f}s)")

    if args.rsf:
        for name in ["M1", "M4c", "M5"]:
            started = time.time()
            key = f"S6_{name}_rsf"
            results[key] = run_model(key, ladder[name], frame, splits, patients, y_all, "rsf")
            fold_c = results[key]["per_fold_harrell_c_mean"]
            fold_c_txt = f"{fold_c:.4f}" if fold_c is not None else "n/a"
            log(f"{key:16s} RSF ablation "
                f"per-fold C={fold_c_txt} "
                f"({time.time() - started:.0f}s)")

    log("evaluating pooled out-of-fold predictions ...")
    metrics = {
        name: evaluate(
            result["pooled_risk"],
            result["pooled_raw_lp"],
            result["pooled_survival"],
            result["pooled_horizon_survival"],
            y_all,
            result["learner"],
        )
        for name, result in results.items()
    }

    pairs = [(name, "M1") for name in results if name != "M1"]
    if args.rsf and "S6_M5_rsf" in results and "S6_M1_rsf" in results:
        pairs.append(("S6_M5_rsf", "S6_M1_rsf"))
    log(f"paired bootstrap, {N_BOOTSTRAP} resamples ...")
    bootstrap = paired_bootstrap(
        {name: result["pooled_risk"] for name, result in results.items()},
        {name: result["pooled_survival"] for name, result in results.items()},
        y_all, pairs, SEED,
    )

    # Smoke output never lands beside real results; it would be indistinguishable
    # from a pre-specified run once the filenames match.
    if args.smoke:
        args.out_dir = args.out_dir.with_name(args.out_dir.name + "_SMOKE")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    # Every variant gets its own filenames. Without this the primary, §9 and RSF
    # runs silently overwrite each other, and the survivor looks like the whole
    # analysis.
    suffix = f"_cohort{args.cohort}"
    if args.sensitivity:
        suffix += "_sens"
    if args.rsf:
        suffix += "_rsf"
    if args.smoke:
        suffix += "_SMOKE"

    table = pd.DataFrame([
        {
            "model": name,
            "role": results[name]["role"],
            "learner": results[name]["learner"],
            "k_declared": results[name]["n_features_declared"],
            "k_kept_median": results[name]["median_features_kept"],
            "successful_folds": results[name]["successful_folds"],
            "zero_coef_folds": results[name]["zero_coef_folds"],
            "harrell_c_pooled": metrics[name]["harrell_c"],
            "harrell_c_lower": bootstrap["harrell_c"][name]["lower"],
            "harrell_c_upper": bootstrap["harrell_c"][name]["upper"],
            "harrell_c_per_fold_mean": results[name]["per_fold_harrell_c_mean"],
            "harrell_c_per_fold_sd": results[name]["per_fold_harrell_c_sd"],
            "uno_c": metrics[name]["uno_c"],
            **{f"auc_{h:g}y": metrics[name][f"auc_{h:g}y"] for h in AUC_HORIZONS},
            "integrated_brier": metrics[name]["integrated_brier"],
            "calibration_slope": metrics[name]["calibration_slope"],
            "calibration_ok": metrics[name]["calibration_ok"],
            **{f"oe_events_{h:g}y": metrics[name][f"oe_events_{h:g}y"] for h in AUC_HORIZONS},
            **{f"citl_diff_{h:g}y": metrics[name][f"citl_diff_{h:g}y"] for h in AUC_HORIZONS},
        }
        for name in results
    ])
    table.to_csv(args.out_dir / f"model_ladder{suffix}.csv", index=False)

    delta = pd.DataFrame([
        {
            "comparison": key,
            "family": value["family"],
            "delta_c_observed": value["delta_c_observed"],
            "delta_c_mean": value["mean"],
            "delta_c_lower": value["lower"],
            "delta_c_upper": value["upper"],
            "p_raw": value["p_raw"],
            "p_holm": value["p_holm"],
            "excludes_zero": (
                None if value["lower"] is None
                else bool(value["lower"] > 0 or value["upper"] < 0)
            ),
            "holm_significant": value["holm_significant"],
            "delta_ibs_observed": value["delta_ibs_observed"],
            "delta_ibs_lower": value["delta_ibs_lower"],
            "delta_ibs_upper": value["delta_ibs_upper"],
        }
        for key, value in bootstrap["paired_delta_c"].items()
    ])
    delta.to_csv(args.out_dir / f"paired_differences{suffix}.csv", index=False)

    oof = pd.DataFrame({"patient_id": patients,
                        TIME_COLUMN: frame[TIME_COLUMN], EVENT_COLUMN: frame[EVENT_COLUMN]})
    for name, result in results.items():
        oof[f"risk_{name}"] = result["pooled_risk"]
        oof[f"raw_lp_{name}"] = result["pooled_raw_lp"]
        oof[f"tertile_{name}"] = result["pooled_tertile"]
    # Survival curves on the fixed grid and exact horizons, for calibration plots.
    np.savez_compressed(
        args.out_dir / f"pooled_survival{suffix}.npz",
        time_grid=TIME_GRID,
        horizon_times=HORIZON_TIMES,
        patient_id=np.array(patients),
        **{name: result["pooled_survival"] for name, result in results.items()},
        **{f"{name}_horizons": result["pooled_horizon_survival"] for name, result in results.items()},
    )
    oof.to_csv(args.out_dir / f"oof_predictions{suffix}.csv", index=False)

    hyperparameters = pd.DataFrame([
        {"model": name, **record}
        for name, result in results.items() for record in result["hyperparameters"]
    ])
    hyperparameters.to_csv(args.out_dir / f"hyperparameters{suffix}.csv", index=False)

    primary = bootstrap["paired_delta_c"].get("M5_minus_M1", {})
    run_summary = {
        "experiment": "E-009",
        "cohort": args.cohort,
        "patients": len(patients),
        "events": events,
        "excluded_patients": excluded,
        "smoke_mode": args.smoke,
        "protocol_lock_hash_at_split_generation": recorded,
        "protocol_lock_hash_now": current,
        "protocol_unchanged_since_splits": recorded == current,
        "signed_by": split_summary["signed_by"],
        "seed": SEED,
        "n_bootstrap": N_BOOTSTRAP,
        "split_ids_sha256": sha256(args.splits),
        "entropy_features_sha256": sha256(args.entropy),
        "geometry_features_sha256": sha256(args.geometry),
        "primary_estimand": {
            "definition": "paired delta Harrell C, M5 minus M1, cohort A (§3.2)",
            **primary,
        },
        "models_fitted": list(results),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__,
            "scikit_survival": sksurv.__version__,
        },
    }
    (args.out_dir / f"run_summary{suffix}.json").write_text(
        json.dumps(run_summary, indent=2) + "\n", encoding="utf-8")

    print("\n" + "=" * 78)
    print(f"E-009 LADDER COMPLETE | cohort {args.cohort} | {len(patients)} patients | {events} events")
    print("=" * 78)
    display = table[["model", "k_kept_median", "harrell_c_pooled", "harrell_c_lower",
                     "harrell_c_upper", "harrell_c_per_fold_mean", "uno_c",
                     "calibration_slope", "calibration_ok"]]
    print(display.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\nPRIMARY ESTIMAND: M5 vs M1 (paired delta Harrell C):")
    if primary.get("lower") is not None:
        obs_dc = primary.get("delta_c_observed")
        obs_str = f"obs={obs_dc:+.4f}, " if obs_dc is not None else ""
        print(f"  {obs_str}boot mean={primary['mean']:+.4f}  95% CI [{primary['lower']:+.4f}, {primary['upper']:+.4f}]  p={primary.get('p_raw')}")
        verdict = "EXCLUDES zero" if (primary["lower"] > 0 or primary["upper"] < 0) else "INCLUDES zero"
        print(f"  interval {verdict}")
    print(f"\nwrote {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
