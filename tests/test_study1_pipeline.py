"""Unit tests for Study 1 survival and protocol helpers."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
from sksurv.util import Surv

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analysis.run_e009_ladder import (  # noqa: E402
    CATEGORICAL_COLUMNS,
    TIME_GRID,
    evaluate,
    holm_adjust,
    ibs_grid_mask,
    protocol_lock_hash,
    prune_redundant,
    run_model,
    tune_coxnet,
)


class Study1PipelineTests(unittest.TestCase):
    def test_prune_redundant_respects_order(self) -> None:
        rng = np.random.default_rng(1)
        a = np.linspace(0.0, 10.0, 50)
        b = a * 2.0 + rng.normal(0.0, 0.01, size=50)
        c = rng.normal(0.0, 1.0, size=50)
        df = pd.DataFrame({"a": a, "b": b, "c": c})
        self.assertEqual(prune_redundant(df, ["a", "b", "c"], threshold=0.90), ["a", "c"])
        self.assertEqual(prune_redundant(df, ["b", "a", "c"], threshold=0.90), ["b", "c"])

    def test_categorical_mode_vs_continuous_median_imputation(self) -> None:
        self.assertIn("EN", CATEGORICAL_COLUMNS)
        # Mode of EN is 0.0 while median is 1.0 (four 0s, zero 1s? wait: [0,0,0,0,1,2,2] has median=0;
        # [0,0,0,1,2,2] has mode=0.0, median=0.5; [0,0,0,1,1,2,2] -> wait:
        # [0,0,0,0,2,2,2] on train has mode=0.0, median=0.0; try [0,0,0,0,3,3,3]? still median=0.
        # On 8 non-missing train rows [0,0,0,1,2,2,2,2]? Here mode=2.0, median=1.5!
        # And on 9 non-missing train rows [0,0,0,0,1,2,3,4,5]: mode=0.0, median=1.0!
        n = 12
        pids = [str(i) for i in range(n)]
        en_vals = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 1.0, np.nan, 2.0]
        # With test fold = last 2 pts (pids 10, 11), train has pids 0..9:
        # en_train = [0,0,0,0,1,2,3,4,5,1] -> mode = 0.0, median = 1.0!
        age_vals = [50.0, 52.0, 54.0, 56.0, 58.0, 60.0, 62.0, 64.0, 70.0, 80.0, np.nan, 61.0]
        df = pd.DataFrame({"patient_id": pids, "EN": en_vals, "Age": age_vals})
        splits = pd.DataFrame({
            "patient_id": pids,
            "repeat": [1] * n,
            "outer_fold": [1] * (n - 2) + [2, 2],
        })
        y_all = Surv.from_arrays(
            event=np.array([i % 2 == 0 for i in range(n)]),
            time=np.linspace(1.0, 6.0, n),
        )
        captured: list[tuple[pd.DataFrame, pd.DataFrame]] = []

        def fake_fit(train_s, y_tr, test_s, learner, seed):
            captured.append((train_s.copy(), test_s.copy()))
            return np.zeros(len(test_s)), np.ones((len(test_s), len(TIME_GRID))), np.ones((len(test_s), 4)), {"is_zero_coef": True}, np.array([np.nan, np.nan])

        with mock.patch("src.analysis.run_e009_ladder.fit_fold", side_effect=fake_fit):
            run_model(
                "TEST",
                {"columns": ["EN", "Age"], "order": ["EN", "Age"], "role": "test"},
                df,
                splits[splits["outer_fold"] == 2],
                pids,
                y_all,
                "coxnet",
            )
        tr_s, te_s = captured[0]
        # Before scaling: pid 10 Age -> median of 50..80 (mean of 58,60 = 59.0), EN -> mode 0.0 (NOT median 1.0).
        en_tr_raw = pd.Series([0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 1.0])
        age_tr_raw = pd.Series([50.0, 52.0, 54.0, 56.0, 58.0, 60.0, 62.0, 64.0, 70.0, 80.0])
        expected_en_scaled = (0.0 - en_tr_raw.mean()) / en_tr_raw.std()
        expected_age_scaled = (59.0 - age_tr_raw.mean()) / age_tr_raw.std()
        self.assertAlmostEqual(float(te_s["EN"].iloc[0]), expected_en_scaled, places=6)
        self.assertAlmostEqual(float(te_s["Age"].iloc[0]), expected_age_scaled, places=6)

    def test_evaluate_raw_lp_calibration_and_rsf_none(self) -> None:
        rng = np.random.default_rng(2026)
        n = 500
        z = rng.normal(0.0, 1.0, size=n)
        lp = 0.8 * z
        h0 = 0.15
        event_times = rng.exponential(scale=1.0 / (h0 * np.exp(lp)))
        censor_times = rng.uniform(3.0, 8.0, size=n)
        obs_times = np.minimum(event_times, censor_times)
        events = event_times <= censor_times
        y_all = Surv.from_arrays(event=events, time=obs_times)

        surv = np.exp(-h0 * np.outer(np.exp(lp), TIME_GRID))
        hor_times = np.array([1.0, 2.0, 3.0, 5.0])
        hor_surv = np.exp(-h0 * np.outer(np.exp(lp), hor_times))

        res_cox = evaluate(lp, lp, surv, hor_surv, y_all, learner="coxnet")
        self.assertIsNotNone(res_cox["calibration_slope"])
        self.assertGreater(res_cox["calibration_slope"], 0.8)
        self.assertLess(res_cox["calibration_slope"], 1.2)
        self.assertTrue(res_cox["calibration_ok"])

        res_rsf = evaluate(lp, lp, surv, hor_surv, y_all, learner="rsf")
        self.assertIsNone(res_rsf["calibration_slope"])
        self.assertIsNone(res_rsf["calibration_ok"])

    def test_evaluate_exact_km_step_and_event_oe(self) -> None:
        # Failure/censor times: t=1 (ev), t=3 (cens), t=4 (ev), t=6 (cens)
        y_all = Surv.from_arrays(
            event=np.array([True, False, True, False]),
            time=np.array([1.0, 3.0, 4.0, 6.0]),
        )
        # Right-continuous KM survival at t=2.0 is exact 0.75 -> observed event risk = 0.25.
        hor_surv = np.full((4, 4), 0.80)  # predicted event risk = 0.20 at every horizon
        surv = np.full((4, len(TIME_GRID)), 0.80)
        lp = np.array([0.4, 0.1, 0.3, -0.2])
        res = evaluate(lp, lp, surv, hor_surv, y_all, learner="coxnet")
        self.assertAlmostEqual(res["oe_events_2y"], 0.25 / 0.20, places=6)
        self.assertAlmostEqual(res["citl_diff_2y"], 0.25 - 0.20, places=6)

    def test_holm_adjust_exact(self) -> None:
        raw = [0.0, 0.0, 0.002, 0.004, 0.018, 0.024, 0.042]
        adj = holm_adjust(raw)
        expected = [0.0, 0.0, 0.010, 0.016, 0.054, 0.054, 0.054]
        for got, exp in zip(adj, expected):
            self.assertAlmostEqual(got, exp, places=8)
        # Permuted order must preserve correspondence cleanly.
        perm = [4, 0, 6, 2]
        perm_adj = holm_adjust([raw[i] for i in perm])
        # p_vals [0.018, 0.0, 0.042, 0.002] -> sorted ranks 0(0.0)*4=0, 1(0.002)*3=0.006, 2(0.018)*2=0.036, 3(0.042)*1=0.042
        self.assertAlmostEqual(perm_adj[0], 0.036, places=8)
        self.assertAlmostEqual(perm_adj[1], 0.0, places=8)
        self.assertAlmostEqual(perm_adj[2], 0.042, places=8)
        self.assertAlmostEqual(perm_adj[3], 0.006, places=8)

    def test_tune_coxnet_handles_pure_noise_without_nan_bias(self) -> None:
        rng = np.random.default_rng(7)
        x = rng.normal(0.0, 1.0, size=(60, 8))
        y = Surv.from_arrays(
            event=np.array([i % 2 == 0 for i in range(60)]),
            time=rng.exponential(3.0, size=60),
        )
        chosen = tune_coxnet(x, y, seed=42)
        self.assertIsNotNone(chosen["alpha"])
        self.assertTrue(np.isfinite(chosen["score"]))

    def test_ibs_grid_mask_keeps_five_year_endpoint(self) -> None:
        mask_full = ibs_grid_mask(13.88)
        self.assertEqual(int(mask_full.sum()), 50)
        self.assertTrue(bool(mask_full[-1]))
        mask_at_five = ibs_grid_mask(5.0)
        self.assertEqual(int(mask_at_five.sum()), 49)
        self.assertFalse(bool(mask_at_five[-1]))

    def test_protocol_lock_hash_matches_split_summary(self) -> None:
        summary = json.loads(
            (ROOT / "data/manifests/split_ids_summary.json").read_text(encoding="utf-8")
        )
        digest = protocol_lock_hash(
            ROOT / "reports/phase_03b_statistical_analysis_protocol.md",
            ROOT / "configs/phase_03b_analysis_protocol.yaml",
        )
        self.assertEqual(digest, summary["protocol_lock_hash"])


if __name__ == "__main__":
    unittest.main()
