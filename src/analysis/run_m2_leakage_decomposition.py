"""M2 leakage-decomposition audit on Cohort A (n = 170, 58 OS events).

Decomposes the gap between the published Stanford DLBCL-Morph geometric
baseline (C = 0.6358 optimism-corrected in E-002 / 0.635 reported) and our
locked Protocol v1.1 fold-safe M2 result (C = 0.5124 [0.4261, 0.6004]) across
isolated methodological steps on the exact same 170 patients and 44 released
geometric columns (reports/phase_03b_geometry_features.csv):

  Step 1 (published_optimism_qt_leaked):
    Exact E-002 procedure: dataset-wide QuantileTransformer(n_quantiles=10,
    random_state=42) on [44 geo cols, OS, FUS] + lifelines CoxPHFitter(penalizer=0)
    + 1,000-resample Efron optimism bootstrap (seed=42).

  Step 2 (leaked_qt_frozen_cv_unpen):
    Same dataset-wide QuantileTransformer(n_quantiles=10, random_state=42) on
    the 44 predictors, evaluated out-of-fold on the frozen 5x10 outer splits
    (split_ids.csv) with near-unpenalised ridge Cox (alpha=1e-4) to avoid
    collinear rank-deficiency while keeping penalisation negligible.

  Step 3 (fold_safe_qt_frozen_cv_unpen):
    QuantileTransformer(n_quantiles=10, random_state=42) fitted strictly inside
    each training fold on frozen 5x10 outer splits + near-unpenalised Cox (alpha=1e-4).

  Step 4 (fold_safe_std_pruned_frozen_cv_unpen):
    Protocol v1.1 fold-internal Spearman pruning (|rho| > 0.90) + StandardScaler
    + near-unpenalised Cox (alpha=1e-4) on frozen 5x10 outer splits.

  Step 5 (protocol_v1_1_M2_coxnet):
    Exact locked Protocol v1.1 M2 row read from model_ladder_cohortA.csv
    (Coxnet tuned inside each training fold, median 17 features kept).

Outputs under reports/phase_03c_results_tables/:
  - m2_leakage_decomposition_cohortA.csv
  - m2_leakage_decomposition_cohortA.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from lifelines import CoxPHFitter
from sklearn.preprocessing import QuantileTransformer
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analysis.run_e009_ladder import (  # noqa: E402
    EVENT_COLUMN,
    N_BOOTSTRAP,
    SEED as FROZEN_SEED,
    TIME_COLUMN,
    evaluate,
    protocol_lock_hash,
    prune_redundant,
)

EXPECTED_LOCK_HASH = "94c9a6ef3a3a75ef2dfde58b7fa8e64ace8d664d5938313921d3a178465c2221"
EXPECTED_PATIENTS = 170
EXPECTED_EVENTS = 58
E002_SEED = 42
E002_BOOTSTRAPS = 1000
MIN_RIDGE_ALPHA = 1e-4


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _e002_boot_one(work_qt: pd.DataFrame, idx: np.ndarray) -> tuple[float, float]:
    smp = work_qt.iloc[idx]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b_mod = CoxPHFitter(penalizer=0.0).fit(smp, duration_col=TIME_COLUMN, event_col="FUS")
        return (
            float(b_mod.score(smp, scoring_method="concordance_index")),
            float(b_mod.score(work_qt, scoring_method="concordance_index")),
        )


def run_step1_e002_optimism(
    df: pd.DataFrame, geo_cols: list[str], n_bootstraps: int = E002_BOOTSTRAPS
) -> dict[str, Any]:
    """Exact E-002 Stanford geometric optimism-bootstrap reproduction on Cohort A."""
    work = df[[*geo_cols, TIME_COLUMN, EVENT_COLUMN]].rename(columns={EVENT_COLUMN: "FUS"}).astype(float)
    qt = QuantileTransformer(n_quantiles=10, random_state=E002_SEED)
    work_qt = pd.DataFrame(qt.fit_transform(work), columns=work.columns)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cph = CoxPHFitter(penalizer=0.0).fit(work_qt, duration_col=TIME_COLUMN, event_col="FUS")
        c_apparent = float(cph.score(work_qt, scoring_method="concordance_index"))

        np.random.seed(E002_SEED)
        boot_indices = [
            np.random.choice(len(work_qt), len(work_qt), replace=True)
            for _ in range(n_bootstraps)
        ]
        pairs = Parallel(n_jobs=6, backend="loky")(
            delayed(_e002_boot_one)(work_qt, idx) for idx in boot_indices
        )
        cb = [p[0] for p in pairs]
        co = [p[1] for p in pairs]
        optimism = float(np.mean(np.asarray(cb) - np.asarray(co)))
        corrected = c_apparent - optimism

        # Adjusted bootstrap 95% CI matching phase_01b_one_shot.py
        np.random.seed(E002_SEED)
        full_mod = CoxPHFitter(penalizer=0.0).fit(work_qt, duration_col=TIME_COLUMN, event_col="FUS")
        cs = sorted(
            float(
                full_mod.score(
                    work_qt.iloc[np.random.choice(len(work_qt), len(work_qt), replace=True)],
                    scoring_method="concordance_index",
                )
            )
            for _ in range(n_bootstraps)
        )
        lo_i = max(0, round(0.025 * n_bootstraps) - 1)
        hi_i = min(n_bootstraps - 1, round(0.975 * n_bootstraps) - 1)
        ci_lo = float(cs[lo_i] - optimism)
        ci_hi = float(cs[hi_i] - optimism)

    return {
        "step": "1_published_optimism_qt_leaked",
        "description": "Dataset-wide QuantileTransformer + Cox(pen=0) + Efron 1000-bootstrap optimism",
        "c_index": corrected,
        "ci_lower": ci_lo,
        "ci_upper": ci_hi,
        "c_apparent": c_apparent,
        "optimism": optimism,
        "calibration_slope": None,
        "n_features_median": float(len(geo_cols)),
    }


def _bootstrap_ci(events: np.ndarray, times: np.ndarray, risk: np.ndarray) -> tuple[float, float, float]:
    obs = float(concordance_index_censored(events, times, risk)[0])
    rng = np.random.default_rng(FROZEN_SEED)
    samples: list[float] = []
    n = len(events)
    for _ in range(N_BOOTSTRAP):
        idx = rng.integers(0, n, n)
        if events[idx].sum() < 2:
            continue
        samples.append(float(concordance_index_censored(events[idx], times[idx], risk[idx])[0]))
    arr = np.asarray(samples, dtype=np.float64)
    return obs, float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))


def run_frozen_cv_variant(
    step_name: str,
    description: str,
    df: pd.DataFrame,
    geo_cols: list[str],
    splits: pd.DataFrame,
    mode: str,
) -> dict[str, Any]:
    """Evaluate a preprocessing/regularisation variant on the exact frozen 5x10 splits."""
    patients = df["patient_id"].tolist()
    pos = {pid: idx for idx, pid in enumerate(patients)}
    ev = df[EVENT_COLUMN].to_numpy().astype(bool)
    tm = df[TIME_COLUMN].to_numpy().astype(float)
    y_all = Surv.from_arrays(event=ev, time=tm)

    x_all = df[geo_cols].to_numpy(dtype=np.float64)
    if mode == "leaked_qt":
        x_leaked = QuantileTransformer(n_quantiles=10, random_state=E002_SEED).fit_transform(x_all)
    else:
        x_leaked = None

    repeats = sorted(splits["repeat"].unique())
    acc_risk = np.full((len(repeats), len(patients)), np.nan, dtype=np.float64)
    kept_counts: list[int] = []
    fold_cs: list[float] = []

    for r_idx, rep in enumerate(repeats):
        rep_rows = splits[splits["repeat"] == rep]
        for fold in sorted(rep_rows["outer_fold"].unique()):
            te_ids = rep_rows.loc[rep_rows["outer_fold"] == fold, "patient_id"].tolist()
            te_pos = [pos[p] for p in te_ids]
            te_set = set(te_pos)
            tr_pos = [i for i in range(len(patients)) if i not in te_set]
            y_tr = y_all[tr_pos]

            if mode == "leaked_qt":
                assert x_leaked is not None
                x_tr = x_leaked[tr_pos]
                x_te = x_leaked[te_pos]
                kept_counts.append(len(geo_cols))
            elif mode == "fold_qt":
                qt = QuantileTransformer(n_quantiles=10, random_state=E002_SEED)
                x_tr = qt.fit_transform(x_all[tr_pos])
                x_te = qt.transform(x_all[te_pos])
                kept_counts.append(len(geo_cols))
            elif mode == "fold_std_pruned":
                tr_df = df.iloc[tr_pos][geo_cols]
                te_df = df.iloc[te_pos][geo_cols]
                meds = tr_df.median()
                tr_df = tr_df.fillna(meds)
                te_df = te_df.fillna(meds)
                kept = prune_redundant(tr_df, geo_cols, threshold=0.90)
                tr_df = tr_df[kept]
                te_df = te_df[kept]
                mu = tr_df.mean()
                sd = tr_df.std().replace(0.0, 1.0)
                x_tr = ((tr_df - mu) / sd).to_numpy(dtype=np.float64)
                x_te = ((te_df - mu) / sd).to_numpy(dtype=np.float64)
                kept_counts.append(len(kept))
            else:
                raise ValueError(f"Unknown mode: {mode}")

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mod = CoxPHSurvivalAnalysis(alpha=MIN_RIDGE_ALPHA).fit(x_tr, y_tr)
            pred_te = np.asarray(mod.predict(x_te), dtype=np.float64)
            acc_risk[r_idx, te_pos] = pred_te
            fold_cs.append(float(concordance_index_censored(ev[te_pos], tm[te_pos], pred_te)[0]))

    pooled_risk = np.nanmean(acc_risk, axis=0)
    obs_c, ci_lo, ci_hi = _bootstrap_ci(ev, tm, pooled_risk)

    # Exact raw-LP calibration slope from evaluate()
    ev_out = evaluate(
        risk=pooled_risk,
        raw_lp=pooled_risk,
        survival=np.full((len(patients), 50), np.nan),
        horizon_survival=np.full((len(patients), 4), np.nan),
        y_all=y_all,
        learner="coxnet",
    )

    return {
        "step": step_name,
        "description": description,
        "c_index": obs_c,
        "ci_lower": ci_lo,
        "ci_upper": ci_hi,
        "c_apparent": None,
        "optimism": None,
        "per_fold_c_mean": float(np.mean(fold_cs)),
        "calibration_slope": ev_out.get("calibration_slope"),
        "n_features_median": float(np.median(kept_counts)),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir", type=Path, default=ROOT / "reports/phase_03c_results_tables"
    )
    parser.add_argument("--bootstraps", type=int, default=E002_BOOTSTRAPS)
    args = parser.parse_args(argv)

    t0 = time.perf_counter()
    lock = protocol_lock_hash(
        ROOT / "reports/phase_03b_statistical_analysis_protocol.md",
        ROOT / "configs/phase_03b_analysis_protocol.yaml",
    )
    if lock != EXPECTED_LOCK_HASH:
        raise RuntimeError(f"Protocol lock hash mismatch: {lock} != {EXPECTED_LOCK_HASH}")

    geo = pd.read_csv(ROOT / "reports/phase_03b_geometry_features.csv", dtype={"patient_id": str})
    clin = pd.read_csv(ROOT / "data/raw/dlbcl_morph/clinical_data_cleaned.csv", dtype={"patient_id": str})
    splits = pd.read_csv(ROOT / "data/manifests/split_ids.csv", dtype={"patient_id": str})

    df = geo.merge(clin[["patient_id", TIME_COLUMN, EVENT_COLUMN]], on="patient_id", how="inner")
    df = df.sort_values("patient_id", key=lambda s: s.astype(int)).reset_index(drop=True)
    if len(df) != EXPECTED_PATIENTS or int(df[EVENT_COLUMN].sum()) != EXPECTED_EVENTS:
        raise RuntimeError(f"Unexpected Cohort A size/events: {len(df)} / {df[EVENT_COLUMN].sum()}")

    geo_cols = [c for c in geo.columns if c != "patient_id"]
    log(f"Running M2 leakage decomposition across {len(df)} patients ({EXPECTED_EVENTS} events) ...")

    rows: list[dict[str, Any]] = []
    rows.append(run_step1_e002_optimism(df, geo_cols, n_bootstraps=args.bootstraps))
    log(f"  Step 1 E-002 optimism-corrected C = {rows[-1]['c_index']:.4f} (apparent {rows[-1]['c_apparent']:.4f})")

    rows.append(
        run_frozen_cv_variant(
            "2_leaked_qt_frozen_cv_unpen",
            "Dataset-wide QuantileTransformer + alpha=1e-4 Cox on frozen 5x10 CV (isolates in-sample bootstrap optimism)",
            df,
            geo_cols,
            splits,
            mode="leaked_qt",
        )
    )
    log(f"  Step 2 leaked-QT frozen CV C      = {rows[-1]['c_index']:.4f} (slope {rows[-1]['calibration_slope']:.2f})")

    rows.append(
        run_frozen_cv_variant(
            "3_fold_safe_qt_frozen_cv_unpen",
            "Fold-internal QuantileTransformer + alpha=1e-4 Cox on frozen 5x10 CV (isolates QT leakage)",
            df,
            geo_cols,
            splits,
            mode="fold_qt",
        )
    )
    log(f"  Step 3 fold-safe QT frozen CV C   = {rows[-1]['c_index']:.4f} (slope {rows[-1]['calibration_slope']:.2f})")

    rows.append(
        run_frozen_cv_variant(
            "4_fold_safe_std_pruned_frozen_cv_unpen",
            "Fold-internal Spearman |rho|>0.90 pruning + z-scaling + alpha=1e-4 Cox on frozen 5x10 CV",
            df,
            geo_cols,
            splits,
            mode="fold_std_pruned",
        )
    )
    log(f"  Step 4 pruned z-scaled unpen CV C = {rows[-1]['c_index']:.4f} (slope {rows[-1]['calibration_slope']:.2f})")

    ladder = pd.read_csv(args.out_dir / "model_ladder_cohortA.csv")
    m2_row = ladder.loc[ladder["model"] == "M2"].iloc[0]
    rows.append(
        {
            "step": "5_protocol_v1_1_M2_coxnet",
            "description": "Locked Protocol v1.1 M2 (fold-internal pruning + z-scaling + Harrell-C Coxnet)",
            "c_index": float(m2_row["harrell_c_pooled"]),
            "ci_lower": float(m2_row["harrell_c_lower"]),
            "ci_upper": float(m2_row["harrell_c_upper"]),
            "c_apparent": None,
            "optimism": None,
            "per_fold_c_mean": float(m2_row["harrell_c_per_fold_mean"]),
            "calibration_slope": float(m2_row["calibration_slope"]),
            "n_features_median": float(m2_row["k_kept_median"]),
        }
    )
    log(f"  Step 5 locked Protocol v1.1 M2 C  = {rows[-1]['c_index']:.4f}")

    # Compute sequential drops
    for i, row in enumerate(rows):
        row["delta_from_prev"] = 0.0 if i == 0 else float(row["c_index"] - rows[i - 1]["c_index"])
        row["delta_from_step1"] = float(row["c_index"] - rows[0]["c_index"])

    out_df = pd.DataFrame(rows)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.out_dir / "m2_leakage_decomposition_cohortA.csv"
    json_path = args.out_dir / "m2_leakage_decomposition_cohortA.json"
    out_df.to_csv(csv_path, index=False)

    payload = {
        "protocol_lock_hash": lock,
        "cohort": "A",
        "n_patients": EXPECTED_PATIENTS,
        "n_events": EXPECTED_EVENTS,
        "e002_bootstraps": int(args.bootstraps),
        "rows": rows,
        "runtime_sec": round(time.perf_counter() - t0, 2),
        "csv_sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    log(f"M2 LEAKAGE DECOMPOSITION COMPLETE in {payload['runtime_sec']}s -> {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
