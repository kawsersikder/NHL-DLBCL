# Phase 3D (S9 Post-Hoc): Frozen Pathology Foundation-Model Comparator

This runbook extracts frozen patch embeddings on Kaggle GPU using your existing `kawsersikder/dlbcl-morph-patches` dataset (**zero re-upload**) and evaluates them locally against the exact frozen Cohort A splits (`data/manifests/split_ids.csv`) and `M1` / `M4c` / `S8` baselines.

> **Post-hoc amendment note:** `S9` is an exploratory post-hoc diagnostic comparator (not part of signed Protocol v1.1). Signed `reports/phase_03b_statistical_analysis_protocol.md`, `configs/phase_03b_analysis_protocol.yaml`, and `data/manifests/split_ids.csv` remain unmodified.

---

## Step 1 — Kaggle GPU Extraction (Outcome-Blind)

### Notebook settings
1. Open a fresh Kaggle Notebook.
2. **Accelerator:** `GPU T4 x2` or `GPU P100` (single GPU works cleanly).
3. **Internet:** `On` (needed to download HuggingFace weights).
4. **Input Dataset:** Attach `kawsersikder/dlbcl-morph-patches` only (no clinical/outcome tables).

### Option A — Run ungated `phikon_v2` immediately (0 HuggingFace setup)
1. Paste the entire contents of `kaggle/phase_03_morphology_survival/phase_03d_s9_extract_fm_embeddings.py` into a Kaggle code cell (or upload it and run `%run phase_03d_s9_extract_fm_embeddings.py --model phikon_v2`).
2. Keep `MODEL_KEY = "phikon_v2"` and `SMOKE_TEST = False`.
3. Click **Save Version → Save & Run All**.
   - Estimated runtime on T4: **~6–13 minutes** for all `30,007` patches (`170` patients).
   - Verifies exact E-007 inventory hashes (`cdb1b0ae...`, `10d1e96e...`) before inference.
   - Outputs land in `/kaggle/working/phase_03d_s9_fm_phikon_v2/`:
     - `patch_embeddings_fp16.npy` (~60 MB)
     - `patch_index.csv`
     - `extraction_summary.json`

### Option B — Toggle gated `virchow2` (40x-aware) or `uni2_h` once HF access is approved
1. Accept the model license on HuggingFace (`paige-ai/Virchow2` and/or `MahmoodLab/UNI2-h` with your institutional email).
2. In Kaggle: **Add-ons → Secrets → Add a new secret**:
   - Label: `HF_TOKEN`
   - Value: your HuggingFace read token.
   - Toggle the `HF_TOKEN` secret **ON** for the notebook.
3. Ensure `timm >= 1.0.9` is available (if needed, run `!pip install -q --upgrade timm huggingface_hub` in a setup cell first).
4. Change `MODEL_KEY = "virchow2"` (or `"uni2_h"`) at the top of the cell and run **Save & Run All**.
   - `virchow2` output: ~150 MB (`2560-d`, trained on 5x/10x/20x/40x).
   - `uni2_h` output: ~90 MB (`1536-d`).

---

## Step 2 — Download Embeddings to Local Workspace

Download the output folder for each model into `data/processed/fm_embeddings/<model_key>/` (gitignored):

```text
data/processed/fm_embeddings/phikon_v2/
  ├── patch_embeddings_fp16.npy
  ├── patch_index.csv
  └── extraction_summary.json
```

---

## Step 3 — Run Leakage-Safe Frozen-Split Evaluation Locally

From the repository root (`f:\Research Projects\NHL-DLBCL`):

```powershell
$env:KMP_DUPLICATE_LIB_OK='TRUE'
python src/analysis/run_s9_fm_comparator.py `
  --embeddings-dir data/processed/fm_embeddings/phikon_v2 `
  --model-key phikon_v2
```

(Add `--skip-abmil` if you want SVD-ridge + clinical late-fusion models only in <10 seconds.)

### Outputs written to `reports/phase_03c_results_tables/`
- `model_ladder_cohortA_s9_<model_key>.csv`
- `paired_differences_cohortA_s9_<model_key>.csv`
- `oof_predictions_cohortA_s9_<model_key>.csv`
- `pooled_survival_cohortA_s9_<model_key>.npz`
- `hyperparameters_cohortA_s9_<model_key>.csv`
- `run_summary_cohortA_s9_<model_key>.json`

> **Magnification disclosure:** DLBCL-Morph's released patches (`224x224`) were cropped at `40x` (`0.25 um/px`), whereas `phikon_v2` and `uni2_h` conventionally expect `20x` (`0.5 um/px`). `virchow2` explicitly includes `40x` in pretraining. Report this distinction alongside any `S9` table.
