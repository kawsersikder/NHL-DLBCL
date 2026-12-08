"""Phase 3D (S9 post-hoc): outcome-blind pathology foundation-model embedding extractor.

Extracts frozen patch-level embeddings for all 30,007 H&E patches (170 patients)
in DLBCL-Morph using verified pathology foundation models:
  - phikon_v2 : owkin/phikon-v2 (ungated, ViT-L/16, 1024-d, 224x224)
  - virchow2  : paige-ai/Virchow2 (gated auto, ViT-H/14 multi-mag incl. 40x, 2560-d)
  - uni2_h    : MahmoodLab/UNI2-h (gated auto, ViT-H/14, 1536-d, 224x224)

This script is strictly outcome-blind: it never reads clinical tables or survival
outcomes. It verifies the exact E-007 frozen patient/patch inventory hashes
before running GPU inference and records output SHA-256 digests for provenance.

Kaggle usage:
  Paste this entire file into a Kaggle GPU notebook cell (Internet ON, attach
  `kawsersikder/dlbcl-morph-patches`), edit MODEL_KEY below if desired, and run.
  For gated models (`virchow2`, `uni2_h`), add a Kaggle Secret named `HF_TOKEN`.

Local CLI usage:
  python kaggle/phase_03_morphology_survival/phase_03d_s9_extract_fm_embeddings.py --model phikon_v2
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from PIL import Image


# =============================================================================
# Top-level Kaggle cell configuration (overridden by CLI flags if provided)
# =============================================================================
MODEL_KEY = "phikon_v2"  # Options: "phikon_v2", "virchow2", "uni2_h"
SMOKE_TEST = False
BATCH_SIZE = 64
NUM_WORKERS = 2

EXPECTED_PATIENT_COUNT = 170
EXPECTED_PATCH_COUNT = 30_007
EXPECTED_PATIENT_INVENTORY_SHA256 = (
    "cdb1b0aed4c70325e7202cb7d3ca80a7ef490c3eb19edb6904ba8ea796b5e50c"
)
EXPECTED_PATCH_INVENTORY_SHA256 = (
    "10d1e96e4b6789a12745dc274e61d99ee34b6f798097fc1b27e07d1c31548d97"
)

ON_KAGGLE = Path("/kaggle/working").exists()
KAGGLE_INPUT = Path("/kaggle/input")

MODEL_REGISTRY: dict[str, dict[str, Any]] = {
    "phikon_v2": {
        "hf_id": "owkin/phikon-v2",
        "backend": "transformers",
        "embed_dim": 1024,
        "gated": False,
        "license": "Owkin non-commercial",
        "native_note": (
            "ViT-L/16 (DINOv2), 224x224; trained primarily at 20x (0.5 um/px). "
            "DLBCL-Morph released patches are 224x224 at 40x (0.25 um/px) — "
            "evaluated directly on the identical E-007/E-008 frozen patch set."
        ),
    },
    "virchow2": {
        "hf_id": "paige-ai/Virchow2",
        "backend": "timm_virchow2",
        "embed_dim": 2560,
        "gated": True,
        "license": "CC-BY-NC-ND-4.0",
        "native_note": (
            "ViT-H/14, 224x224; trained across 5x/10x/20x/40x magnifications; "
            "concatenates CLS token (1280-d) + mean of 256 patch tokens after 4 register tokens (1280-d)."
        ),
    },
    "uni2_h": {
        "hf_id": "MahmoodLab/UNI2-h",
        "backend": "timm_uni2h",
        "embed_dim": 1536,
        "gated": True,
        "license": "CC-BY-NC-ND-4.0",
        "native_note": (
            "ViT-H/14 (DINOv2), 224x224; convention 0.5 um/px (20x). "
            "DLBCL-Morph released patches are 224x224 at 40x (0.25 um/px) — "
            "evaluated directly on the identical E-007/E-008 frozen patch set."
        ),
    },
}


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def sha256_file(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(block_size):
            digest.update(block)
    return digest.hexdigest()


def canonical_list_sha256(values: list[str]) -> str:
    """Hash a compact JSON list identically to phase_03a_e007_full_extraction.py."""
    payload = json.dumps(values, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def breadth_first_directories(root: Path, max_depth: int = 7):
    current = [root]
    for _ in range(max_depth + 1):
        current.sort(
            key=lambda path: (
                "dlbcl-morph-patches" not in str(path).lower(),
                str(path),
            )
        )
        yield from current
        next_level: list[Path] = []
        for directory in current:
            try:
                next_level.extend(path for path in directory.iterdir() if path.is_dir())
            except OSError:
                continue
        if not next_level:
            return
        current = next_level


def find_he_directory() -> Path:
    for directory in breadth_first_directories(KAGGLE_INPUT):
        candidate = directory / "HE"
        if not candidate.is_dir():
            continue
        patient = next((path for path in candidate.iterdir() if path.is_dir()), None)
        if patient is not None and next(patient.glob("*.png"), None) is not None:
            return candidate
    raise FileNotFoundError(
        "HE/<patient_id>/<patch_id>.png tree not found under /kaggle/input; "
        "attach kawsersikder/dlbcl-morph-patches"
    )


def discover_input_inventory(he_root: Path) -> tuple[list[str], list[str], list[tuple[str, str, Path]]]:
    """Return sorted patients, canonical patch strings, and (patient_id, patch_id, path) rows."""
    patient_directories = sorted(
        (path for path in he_root.iterdir() if path.is_dir() and path.name.isdigit()),
        key=lambda path: int(path.name),
    )
    patients = [path.name for path in patient_directories]
    inventory: list[str] = []
    records: list[tuple[str, str, Path]] = []
    for patient_dir in patient_directories:
        patch_paths = sorted(patient_dir.glob("*.png"), key=lambda path: int(path.stem))
        for patch_path in patch_paths:
            inventory.append(f"{patient_dir.name}/{patch_path.name}")
            records.append((patient_dir.name, patch_path.stem, patch_path))
    return patients, inventory, records


def resolve_hf_token() -> str | None:
    token = os.environ.get("HF_TOKEN") or os.environ.get("HUGGINGFACE_HUB_TOKEN")
    if token:
        return token.strip()
    if ON_KAGGLE:
        try:
            from kaggle_secrets import UserSecretsClient  # type: ignore

            secret = UserSecretsClient().get_secret("HF_TOKEN")
            if secret:
                return str(secret).strip()
        except Exception:
            pass
    return None


def ensure_hf_login_if_needed(model_spec: dict[str, Any]) -> None:
    if not model_spec["gated"]:
        return
    token = resolve_hf_token()
    if not token:
        raise RuntimeError(
            f"Model '{model_spec['hf_id']}' is gated and requires a HuggingFace token. "
            "Set environment variable HF_TOKEN or add a Kaggle Secret named 'HF_TOKEN'."
        )
    from huggingface_hub import login

    login(token=token, add_to_git_credential=False)
    log(f"Authenticated to HuggingFace Hub for gated model {model_spec['hf_id']}.")


def load_foundation_model(model_key: str, device: Any):
    import torch

    spec = MODEL_REGISTRY[model_key]
    ensure_hf_login_if_needed(spec)
    backend = spec["backend"]
    hf_id = spec["hf_id"]

    if backend == "transformers":
        from transformers import AutoImageProcessor, AutoModel

        processor = AutoImageProcessor.from_pretrained(hf_id)
        model = AutoModel.from_pretrained(hf_id).to(device).eval()

        def preprocess(pil_img: Image.Image) -> torch.Tensor:
            inputs = processor(images=pil_img, return_tensors="pt")
            return inputs["pixel_values"].squeeze(0)

        def forward_fn(batch_tensor: torch.Tensor) -> torch.Tensor:
            outputs = model(pixel_values=batch_tensor)
            return outputs.last_hidden_state[:, 0, :]

        return model, preprocess, forward_fn

    import timm
    from timm.data import resolve_data_config
    from timm.data.transforms_factory import create_transform

    if backend == "timm_virchow2":
        model = timm.create_model(
            f"hf-hub:{hf_id}",
            pretrained=True,
            mlp_layer=timm.layers.SwiGLUPacked,
            act_layer=torch.nn.SiLU,
        )
        data_cfg = resolve_data_config(model.pretrained_cfg, model=model)
        preprocess = create_transform(**data_cfg)
        model = model.to(device).eval()

        def forward_fn(batch_tensor: torch.Tensor) -> torch.Tensor:
            output = model(batch_tensor)
            if output.ndim != 3 or output.shape[1] != 261:
                raise RuntimeError(
                    f"Unexpected Virchow2 token tensor shape {tuple(output.shape)}; expected (B, 261, 1280)."
                )
            class_token = output[:, 0]
            patch_tokens = output[:, 5:]  # skip 1 CLS + 4 register tokens
            return torch.cat([class_token, patch_tokens.mean(dim=1)], dim=-1)

        return model, preprocess, forward_fn

    if backend == "timm_uni2h":
        timm_kwargs = {
            "img_size": 224,
            "patch_size": 14,
            "depth": 24,
            "num_heads": 24,
            "init_values": 1e-5,
            "embed_dim": 1536,
            "mlp_ratio": 2.66667 * 2,
            "num_classes": 0,
            "no_embed_class": True,
            "mlp_layer": timm.layers.SwiGLUPacked,
            "act_layer": torch.nn.SiLU,
            "reg_tokens": 8,
            "dynamic_img_size": True,
        }
        model = timm.create_model(f"hf-hub:{hf_id}", pretrained=True, **timm_kwargs)
        data_cfg = resolve_data_config(model.pretrained_cfg, model=model)
        preprocess = create_transform(**data_cfg)
        model = model.to(device).eval()

        def forward_fn(batch_tensor: torch.Tensor) -> torch.Tensor:
            return model(batch_tensor)

        return model, preprocess, forward_fn

    raise ValueError(f"Unknown backend: {backend}")


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model",
        choices=sorted(MODEL_REGISTRY),
        default=MODEL_KEY,
        help="Pathology foundation model key.",
    )
    parser.add_argument("--batch-size", type=int, default=BATCH_SIZE)
    parser.add_argument("--num-workers", type=int, default=NUM_WORKERS)
    parser.add_argument("--patches-root", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument(
        "--smoke",
        type=int,
        default=10 if SMOKE_TEST else 0,
        help="If >0, process only the first N patients and skip full-cohort gates.",
    )
    parser.add_argument(
        "--verify-inventory-only",
        action="store_true",
        help="Verify patient/patch counts and SHA-256 inventory hashes, then exit.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    args, _unknown = build_arg_parser().parse_known_args(argv)
    model_key = args.model
    spec = MODEL_REGISTRY[model_key]

    if args.patches_root is None:
        patches_root = find_he_directory() if ON_KAGGLE else Path("DLBCLMorph/Patches/HE")
    else:
        patches_root = args.patches_root

    if args.out_dir is None:
        out_dir = (
            Path(f"/kaggle/working/phase_03d_s9_fm_{model_key}")
            if ON_KAGGLE
            else Path(f"data/processed/fm_embeddings/{model_key}")
        )
    else:
        out_dir = args.out_dir

    log(f"S9 FM Extractor | model={model_key} ({spec['hf_id']}) | smoke={args.smoke}")
    log(f"patches_root: {patches_root}")

    if not patches_root.is_dir():
        raise FileNotFoundError(f"Patches root not found: {patches_root}")

    patients, inventory, records = discover_input_inventory(patches_root)
    patient_sha = canonical_list_sha256(patients)
    patch_sha = canonical_list_sha256(inventory)
    log(f"Discovered {len(patients)} patients, {len(records):,} patches")
    log(f"patient_inventory_sha256: {patient_sha}")
    log(f"patch_inventory_sha256:   {patch_sha}")

    if not args.smoke:
        if len(patients) != EXPECTED_PATIENT_COUNT:
            raise RuntimeError(f"Expected {EXPECTED_PATIENT_COUNT} patients, got {len(patients)}")
        if len(records) != EXPECTED_PATCH_COUNT:
            raise RuntimeError(f"Expected {EXPECTED_PATCH_COUNT} patches, got {len(records)}")
        if patient_sha != EXPECTED_PATIENT_INVENTORY_SHA256:
            raise RuntimeError(
                f"Patient inventory SHA-256 mismatch: {patient_sha} != {EXPECTED_PATIENT_INVENTORY_SHA256}"
            )
        if patch_sha != EXPECTED_PATCH_INVENTORY_SHA256:
            raise RuntimeError(
                f"Patch inventory SHA-256 mismatch: {patch_sha} != {EXPECTED_PATCH_INVENTORY_SHA256}"
            )
        log("Canonical E-007 inventory hash gate: PASS")

    if args.verify_inventory_only:
        return 0

    if args.smoke:
        keep_patients = set(patients[: args.smoke])
        records = [r for r in records if r[0] in keep_patients]
        log(f"SMOKE MODE: restricted to {len(keep_patients)} patients, {len(records):,} patches")

    import torch
    from torch.utils.data import DataLoader, Dataset

    class PatchDataset(Dataset):
        def __init__(self, items: list[tuple[str, str, Path]], tfm: Any) -> None:
            self.items = items
            self.tfm = tfm

        def __len__(self) -> int:
            return len(self.items)

        def __getitem__(self, idx: int) -> torch.Tensor:
            _, _, path = self.items[idx]
            with Image.open(path) as img:
                rgb = img.convert("RGB")
                return self.tfm(rgb)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    log(f"Device: {device}" + (f" ({torch.cuda.get_device_name(0)})" if device.type == "cuda" else ""))

    model, preprocess, forward_fn = load_foundation_model(model_key, device)
    expected_dim = int(spec["embed_dim"])

    dataset = PatchDataset(records, preprocess)
    loader = DataLoader(
        dataset,
        batch_size=args.batch_size,
        shuffle=False,
        num_workers=args.num_workers if device.type == "cuda" else 0,
        pin_memory=(device.type == "cuda"),
    )

    embeddings = np.empty((len(records), expected_dim), dtype=np.float16)
    offset = 0
    with torch.inference_mode():
        for batch_idx, batch in enumerate(loader):
            batch = batch.to(device, non_blocking=(device.type == "cuda"))
            if device.type == "cuda":
                with torch.autocast("cuda", dtype=torch.float16):
                    feats = forward_fn(batch)
            else:
                feats = forward_fn(batch)
            feats_np = feats.float().cpu().numpy()
            if feats_np.ndim != 2 or feats_np.shape[1] != expected_dim:
                raise RuntimeError(
                    f"Unexpected embedding shape {feats_np.shape}; expected (*, {expected_dim})"
                )
            if not np.isfinite(feats_np).all():
                raise RuntimeError(f"Non-finite embeddings encountered in batch {batch_idx}")
            end = offset + len(feats_np)
            embeddings[offset:end] = feats_np.astype(np.float16)
            offset = end
            if end % 5000 < args.batch_size or end == len(records):
                log(f"  Extracted {end:,}/{len(records):,} patches")

    if offset != len(records):
        raise RuntimeError(f"Row count mismatch: wrote {offset}, expected {len(records)}")
    if not np.isfinite(embeddings).all():
        raise RuntimeError("Final embedding array contains non-finite values")
    if float(np.std(embeddings.astype(np.float32))) <= 1e-6:
        raise RuntimeError("Final embedding array has near-zero variance")

    out_dir.mkdir(parents=True, exist_ok=True)
    emb_path = out_dir / "patch_embeddings_fp16.npy"
    idx_path = out_dir / "patch_index.csv"
    summary_path = out_dir / "extraction_summary.json"

    np.save(emb_path, embeddings)
    index_df = pd.DataFrame(
        [
            {"row_idx": i, "patient_id": pid, "patch_id": patch_id}
            for i, (pid, patch_id, _) in enumerate(records)
        ]
    )
    index_df.to_csv(idx_path, index=False)

    summary = {
        "experiment": f"S9_fm_extraction_{model_key}",
        "post_hoc": True,
        "outcome_blind": True,
        "model_key": model_key,
        "hf_id": spec["hf_id"],
        "license": spec["license"],
        "embed_dim": expected_dim,
        "smoke": bool(args.smoke),
        "patients": len({r[0] for r in records}),
        "patches": len(records),
        "patient_inventory_sha256": patient_sha,
        "patch_inventory_sha256": patch_sha,
        "embeddings_file": emb_path.name,
        "embeddings_sha256": sha256_file(emb_path),
        "patch_index_sha256": sha256_file(idx_path),
        "magnification_caveat": spec["native_note"],
        "runtime_seconds": round(time.time() - t0, 2),
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "torch": torch.__version__,
            "cuda_available": bool(torch.cuda.is_available()),
            "gpu_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
            "numpy": np.__version__,
        },
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log(
        f"S9 FM EXTRACTION COMPLETE | model={model_key} | patches={len(records):,} | "
        f"dim={expected_dim} | runtime={summary['runtime_seconds']}s | out={out_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
