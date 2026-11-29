# Model weights: provenance

| Field | Value |
|---|---|
| File | `models/he.tar` |
| Downloaded | 2026-08-23 |
| Source | https://zenodo.org/records/8065174/files/he.tar?download=1 |
| Size | 452,539,789 bytes |
| MD5 | `ab487b656117e7eb23f005691ace5276`, verified against the Zenodo API record |
| Licence | CC BY 4.0 |
| What it is | HoLy-Net pretrained H&E model (HoVer-Net-derived, DLBCL-specific), Naji et al. 2024, *Computers in Biology and Medicine*, doi:10.1016/j.compbiomed.2024.107978 |
| Original intended use | Phase 2 QC pilot on LyNSeC + DLBCL-Morph, then Model-2 nucleus segmentation |
| Current status | **Unused for downstream feature extraction (historical freeze 2026-08-28; 2026-11-29 erratum).** The 2026-08-28 smoke test (`E-003`) tested only `n = 1` tile (`0_l2.npy`) and reported Dice `0.2819`, prompting adoption of the E-001 U-Net recovery branch. A zero-trust audit on 2026-11-29 proved `0_l2.npy` has a corrupted upstream GT mask (our E-001 U-Net also scores `0.2736` against `0_l2` GT while agreeing with `he.tar` at `0.9119`) and verified `he.tar` works properly (`mean Dice = 0.8987` on valid LyNSeC 2 tiles `100_l2`–`103_l2`). The `0.2819` reproducibility-failure claim is **retracted**. Retain `models/he.tar` for provenance; see `reports/phase_03c_post_audit_erratum_and_amendment.md`. |
| Recovery route | `kaggle/phase_02_segmentation_qc/phase_02_unet_recovery_qc.py`; rationale in `reports/phase_02_recovery_plan.md` |
