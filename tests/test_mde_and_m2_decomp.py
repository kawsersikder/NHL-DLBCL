"""Unit tests for MDE precision analysis and M2 leakage decomposition."""

from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

import numpy as np
import pandas as pd
from sksurv.metrics import concordance_index_censored

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analysis import run_mde_precision_analysis as mde  # noqa: E402


class MDEAndM2DecompTests(unittest.TestCase):
    def test_paired_harrell_c_ustat_matches_sksurv_and_bootstrap_se(self) -> None:
        """U-stat Delta-C must match sksurv exactly and U-stat SE match bootstrap within 15%."""
        merged = mde.load_aligned_oof(ROOT / "reports/phase_03c_results_tables")
        ev = merged["Follow-up Status"].to_numpy().astype(bool)
        tm = merged["OS"].to_numpy().astype(float)
        r1 = merged["risk_M1"].to_numpy(dtype=float)
        r5 = merged["risk_M5"].to_numpy(dtype=float)

        c1_u, c5_u, dc_u, se_u = mde.paired_harrell_c_ustat(ev, tm, r1, r5)
        c1_sk = float(concordance_index_censored(ev, tm, r1)[0])
        c5_sk = float(concordance_index_censored(ev, tm, r5)[0])

        self.assertAlmostEqual(c1_u, c1_sk, places=12)
        self.assertAlmostEqual(c5_u, c5_sk, places=12)
        self.assertAlmostEqual(dc_u, c5_sk - c1_sk, places=12)

        # Cross-check against empirical paired bootstrap CSV
        emp = pd.read_csv(
            ROOT / "reports/phase_03c_results_tables/mde_precision_empirical_cohortA.csv"
        )
        row = emp.loc[emp["contrast"] == "M5_minus_M1"].iloc[0]
        rel_diff = abs(se_u - float(row["bootstrap_se"])) / float(row["bootstrap_se"])
        self.assertLess(rel_diff, 0.15)

    def test_mde_power_curve_monotone_and_calibrated(self) -> None:
        """Monte Carlo power curve must be finite, near 0.05 at Delta-C=0, and monotone."""
        mc = pd.read_csv(
            ROOT / "reports/phase_03c_results_tables/mde_power_curve_cohortA.csv"
        )
        self.assertTrue(np.isfinite(mc[["mean_obs_delta_c", "sd_obs_delta_c", "power_twosided_alpha005"]].to_numpy()).all())

        for regime in ("oracle_1df", "ridge_10df"):
            sub = mc[mc["regime"] == regime].sort_values("target_delta_c")
            p0 = float(sub.iloc[0]["power_twosided_alpha005"])
            p_max = float(sub.iloc[-1]["power_twosided_alpha005"])
            self.assertLess(p0, 0.08)
            self.assertGreater(p_max, 0.80)
            # Overall positive monotonicity with >= 0.85 correlation
            corr = float(np.corrcoef(sub["target_delta_c"], sub["power_twosided_alpha005"])[0, 1])
            self.assertGreater(corr, 0.95)

        o_mde_80 = float(
            mc.loc[(mc["regime"] == "oracle_1df") & (mc["target_delta_c"] == 0.06), "power_twosided_alpha005"].iloc[0]
        )
        r_mde_80 = float(
            mc.loc[(mc["regime"] == "ridge_10df") & (mc["target_delta_c"] == 0.06), "power_twosided_alpha005"].iloc[0]
        )
        self.assertGreaterEqual(o_mde_80, r_mde_80 - 0.03)

    def test_m2_leakage_decomposition_matches_ladder(self) -> None:
        """M2 decomposition Step 1 > Step 5, and Step 5 matches locked M2 exactly."""
        decomp = pd.read_csv(
            ROOT / "reports/phase_03c_results_tables/m2_leakage_decomposition_cohortA.csv"
        )
        ladder = pd.read_csv(
            ROOT / "reports/phase_03c_results_tables/model_ladder_cohortA.csv"
        )
        self.assertEqual(len(decomp), 5)
        self.assertTrue(np.isfinite(decomp["c_index"].to_numpy()).all())

        c_step1 = float(decomp.iloc[0]["c_index"])
        c_step5 = float(decomp.iloc[-1]["c_index"])
        c_m2_locked = float(ladder.loc[ladder["model"] == "M2", "harrell_c_pooled"].iloc[0])

        self.assertGreater(c_step1, 0.60)
        self.assertAlmostEqual(c_step5, c_m2_locked, places=6)
        self.assertGreater(c_step1 - c_step5, 0.10)


if __name__ == "__main__":
    unittest.main()
