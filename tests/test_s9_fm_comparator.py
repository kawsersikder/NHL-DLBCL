"""Unit and smoke tests for the S9 pathology foundation-model comparator pipeline."""

from __future__ import annotations

import importlib.util
import os
import sys
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

import numpy as np
import pandas as pd
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_EXTRACTOR_PATH = (
    ROOT / "kaggle/phase_03_morphology_survival/phase_03d_s9_extract_fm_embeddings.py"
)
_SPEC = importlib.util.spec_from_file_location("phase_03d_s9_extract_fm_embeddings", _EXTRACTOR_PATH)
assert _SPEC is not None and _SPEC.loader is not None
extractor = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(extractor)

from src.analysis import run_s9_fm_comparator as s9  # noqa: E402
from src.analysis.run_e009_ladder import TIME_GRID  # noqa: E402


class S9FMComparatorTests(unittest.TestCase):
    def test_svd_ridge_exact_equivalence(self) -> None:
        """Thin-SVD L2 ridge Cox must match full D-space L2 Cox when D > n."""
        rng = np.random.default_rng(42)
        n_tr, n_te, dim = 50, 20, 80
        x_tr = rng.normal(size=(n_tr, dim))
        x_te = rng.normal(size=(n_te, dim))
        clin_tr = rng.normal(size=(n_tr, 5))
        clin_te = rng.normal(size=(n_te, 5))
        events = rng.random(n_tr) < 0.4
        times = rng.uniform(0.5, 8.0, size=n_tr)
        y_tr = Surv.from_arrays(event=events, time=times)

        # 1. FM-only equivalence (D > n; use tol=1e-9 so unreduced reference solver converges cleanly)
        alpha = 100.0
        svd_mod, _z_tr, z_te = s9.fit_svd_ridge_cox(x_tr, y_tr, x_te, alpha=alpha)
        pred_svd = svd_mod.predict(z_te)

        x_tr_s, x_te_s, _mu, _sd = s9.standardize_fit_transform(x_tr, x_te)
        full_mod = CoxPHSurvivalAnalysis(alpha=alpha, n_iter=500, tol=1e-9).fit(x_tr_s, y_tr)
        pred_full = full_mod.predict(x_te_s)
        np.testing.assert_allclose(pred_svd, pred_full, rtol=1e-5, atol=1e-6)

        # 2. Clinical (pf=0 / 1e-6) + FM (alpha) equivalence
        svd_pf0, _zc_tr, zc_te = s9.fit_svd_ridge_cox(
            x_tr, y_tr, x_te, alpha=alpha, x_clin_tr=clin_tr, x_clin_te=clin_te
        )
        pred_pf0_svd = svd_pf0.predict(zc_te)

        alpha_full_vec = np.concatenate([np.full(5, 1e-6), np.full(dim, alpha)])
        full_pf0 = CoxPHSurvivalAnalysis(alpha=alpha_full_vec, n_iter=500, tol=1e-9).fit(
            np.hstack([clin_tr, x_tr_s]), y_tr
        )
        pred_pf0_full = full_pf0.predict(np.hstack([clin_te, x_te_s]))
        np.testing.assert_allclose(pred_pf0_svd, pred_pf0_full, rtol=1e-5, atol=1e-6)

    def test_svd_ridge_no_test_leakage(self) -> None:
        """Corrupting held-out test embeddings must not change training SVD or chosen alpha."""
        rng = np.random.default_rng(7)
        n_tr, n_te, dim = 45, 15, 64
        x_tr = rng.normal(size=(n_tr, dim))
        x_te_a = rng.normal(size=(n_te, dim))
        x_te_b = x_te_a * 1e4 + 500.0
        y_tr = Surv.from_arrays(
            event=(rng.random(n_tr) < 0.45), time=rng.uniform(0.5, 7.0, size=n_tr)
        )

        chosen_a = s9.tune_svd_ridge_deviance(x_tr, y_tr, seed=123)
        chosen_b = s9.tune_svd_ridge_deviance(x_tr, y_tr, seed=123)
        self.assertEqual(chosen_a["alpha"], chosen_b["alpha"])

        mod_a, ztr_a, _ = s9.fit_svd_ridge_cox(x_tr, y_tr, x_te_a, alpha=chosen_a["alpha"])
        mod_b, ztr_b, _ = s9.fit_svd_ridge_cox(x_tr, y_tr, x_te_b, alpha=chosen_b["alpha"])
        np.testing.assert_array_equal(ztr_a, ztr_b)
        np.testing.assert_array_equal(mod_a.coef_, mod_b.coef_)

    def test_breslow_survival_monotone_and_bounded(self) -> None:
        """Breslow baseline survival must stay in [0, 1] and non-increasing across TIME_GRID."""
        rng = np.random.default_rng(99)
        y_tr = Surv.from_arrays(
            event=(rng.random(60) < 0.4), time=rng.uniform(0.2, 8.0, size=60)
        )
        risk_tr = rng.normal(size=60)
        risk_te = rng.normal(size=15)

        surv, lp = s9.fit_breslow_survival_curves(risk_tr, y_tr, risk_te, TIME_GRID)
        self.assertEqual(surv.shape, (15, len(TIME_GRID)))
        self.assertTrue(np.isfinite(surv).all())
        self.assertTrue(np.isfinite(lp).all())
        self.assertTrue(np.all((surv >= 0.0) & (surv <= 1.0)))
        diffs = np.diff(surv, axis=1)
        self.assertTrue(np.all(diffs <= 1e-12))

    def test_abmil_trains_deterministically(self) -> None:
        """Gated ABMIL must train deterministically on synthetic patient bags."""
        rng = np.random.default_rng(2026)
        n_tr, n_te, dim = 30, 8, 16
        tr_pids = [f"p{i}" for i in range(n_tr)]
        te_pids = [f"q{i}" for i in range(n_te)]
        bags = {
            pid: rng.normal(size=(6, dim)).astype(np.float32) for pid in tr_pids + te_pids
        }
        y_tr = Surv.from_arrays(
            event=np.array([i % 3 == 0 for i in range(n_tr)]),
            time=rng.uniform(0.5, 6.0, size=n_tr),
        )

        lp_a, sv_a, _hr_a, meta_a, _ = s9.fit_abmil_fold(
            tr_pids, te_pids, bags, y_tr, seed=101, max_epochs=8, tune_wd=False
        )
        lp_b, sv_b, _hr_b, meta_b, _ = s9.fit_abmil_fold(
            tr_pids, te_pids, bags, y_tr, seed=101, max_epochs=8, tune_wd=False
        )
        self.assertTrue(np.isfinite(lp_a).all())
        self.assertTrue(np.isfinite(sv_a).all())
        np.testing.assert_allclose(lp_a, lp_b, atol=1e-7)
        np.testing.assert_allclose(sv_a, sv_b, atol=1e-7)
        self.assertEqual(meta_a["epochs"], meta_b["epochs"])

    def test_s9_end_to_end_synthetic_smoke(self) -> None:
        """Run full S9 pipeline (2 repeats, 120 bootstraps, ABMIL on) on synthetic Cohort A."""
        patch_qc_path = (
            ROOT / "kaggle/phase_03_morphology_survival/output_e007_full_extraction/patch_qc.csv"
        )
        qc = pd.read_csv(patch_qc_path, dtype={"patient_id": str, "patch_id": str})
        rng = np.random.default_rng(12345)
        dim = 16
        synth_emb = rng.normal(scale=0.5, size=(len(qc), dim)).astype(np.float16)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            emb_dir = tmp_path / "emb"
            out_dir = tmp_path / "out"
            emb_dir.mkdir(parents=True, exist_ok=True)
            np.save(emb_dir / "patch_embeddings_fp16.npy", synth_emb)
            pd.DataFrame(
                {
                    "row_idx": np.arange(len(qc), dtype=np.int64),
                    "patient_id": qc["patient_id"],
                    "patch_id": qc["patch_id"],
                }
            ).to_csv(emb_dir / "patch_index.csv", index=False)

            orig_ep = s9.ABMIL_MAX_EPOCHS
            orig_inner_ep = s9.ABMIL_INNER_EPOCHS
            orig_alpha_grid = s9.SVD_ALPHA_GRID
            s9.ABMIL_MAX_EPOCHS = 6
            s9.ABMIL_INNER_EPOCHS = 4
            s9.SVD_ALPHA_GRID = np.array([1.0, 10.0, 100.0])
            try:
                rc = s9.main(
                    [
                        "--embeddings-dir",
                        str(emb_dir),
                        "--model-key",
                        "synth_smoke",
                        "--out-dir",
                        str(out_dir),
                        "--repeats",
                        "2",
                        "--n-bootstrap",
                        "120",
                    ]
                )
            finally:
                s9.ABMIL_MAX_EPOCHS = orig_ep
                s9.ABMIL_INNER_EPOCHS = orig_inner_ep
                s9.SVD_ALPHA_GRID = orig_alpha_grid

            self.assertEqual(rc, 0)
            expected_files = [
                "model_ladder_cohortA_s9_synth_smoke.csv",
                "paired_differences_cohortA_s9_synth_smoke.csv",
                "oof_predictions_cohortA_s9_synth_smoke.csv",
                "pooled_survival_cohortA_s9_synth_smoke.npz",
                "hyperparameters_cohortA_s9_synth_smoke.csv",
                "run_summary_cohortA_s9_synth_smoke.json",
            ]
            for fname in expected_files:
                self.assertTrue((out_dir / fname).is_file(), f"Missing {fname}")

            ladder = pd.read_csv(out_dir / "model_ladder_cohortA_s9_synth_smoke.csv")
            self.assertEqual(len(ladder), 5)
            self.assertTrue(np.isfinite(ladder["harrell_c_pooled"]).all())
            self.assertTrue(np.isfinite(ladder["integrated_brier"]).all())

            paired = pd.read_csv(out_dir / "paired_differences_cohortA_s9_synth_smoke.csv")
            self.assertEqual(len(paired), 15)
            self.assertTrue(np.isfinite(paired["delta_c_observed"]).all())
            self.assertTrue(np.isfinite(paired["delta_c_lower"]).all())

    def test_extractor_inventory_and_registry(self) -> None:
        """Verify MODEL_REGISTRY structure and exact E-007 inventory against local patches."""
        for key in ("phikon_v2", "virchow2", "uni2_h"):
            self.assertIn(key, extractor.MODEL_REGISTRY)
            spec = extractor.MODEL_REGISTRY[key]
            self.assertIn("hf_id", spec)
            self.assertIn("embed_dim", spec)
            self.assertGreater(spec["embed_dim"], 0)

        patches_root = ROOT / "DLBCLMorph/Patches/HE"
        if not patches_root.is_dir():
            self.skipTest("Local DLBCLMorph/Patches/HE not present")
        rc = extractor.main(["--patches-root", str(patches_root), "--verify-inventory-only"])
        self.assertEqual(rc, 0)


if __name__ == "__main__":
    unittest.main()
