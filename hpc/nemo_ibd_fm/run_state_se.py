#!/usr/bin/env python3
"""Run Arc STATE SE-600M (`state emb`) on perturbed_panel.h5ad and export unperturbed_state_se.h5ad."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np

from common_io import save_embeddings_npz


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--model-dir", type=Path, required=True)
    p.add_argument("--out-npz", type=Path, required=True)
    p.add_argument("--out-unpert-h5ad", type=Path, required=True)
    p.add_argument("--work-dir", type=Path, required=True)
    p.add_argument("--checkpoint", default=None)
    args = p.parse_args()

    args.work_dir.mkdir(parents=True, exist_ok=True)
    out_h5ad = args.work_dir / "state_se_embedded.h5ad"

    cmd = [
        "state",
        "emb",
        "transform",
        "--model-folder", str(args.model_dir),
        "--input", str(args.h5ad),
        "--output", str(out_h5ad),
        "--embed-key", "X_state",
        "--batch-size", "64",
    ]
    ckpt_default = args.model_dir / "se600m_epoch16.ckpt"
    if args.checkpoint:
        cmd.extend(["--checkpoint", args.checkpoint])
    elif ckpt_default.exists():
        cmd.extend(["--checkpoint", str(ckpt_default)])

    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    ad_out = ad.read_h5ad(out_h5ad)
    emb_key = "X_state" if "X_state" in ad_out.obsm else next(iter(ad_out.obsm.keys()))
    emb = np.asarray(ad_out.obsm[emb_key])

    save_embeddings_npz(args.out_npz, ad_out, emb)

    # Export clean unperturbed cells with X_state attached for ST-SE-Replogle inference.
    unpert_mask = ad_out.obs["edit_type"].astype(str) == "none"
    ad_unpert = ad_out[unpert_mask].copy()
    args.out_unpert_h5ad.parent.mkdir(parents=True, exist_ok=True)
    ad_unpert.write_h5ad(args.out_unpert_h5ad)
    print(f"STATE SE-600M finished: emb={emb.shape} ({emb_key}), unpert={ad_unpert.n_obs}")


if __name__ == "__main__":
    main()
