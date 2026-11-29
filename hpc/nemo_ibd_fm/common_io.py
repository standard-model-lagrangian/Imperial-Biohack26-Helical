#!/usr/bin/env python3
"""Shared I/O and coverage helpers for NEMO FM perturbation scripts."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


OBS_KEEP_COLS = [
    "orig_cell_id",
    "individual_id",
    "cohort",
    "chip_version",
    "label",
    "condition",
    "role",
    "target_gene",
    "target_ensembl",
    "edit_type",
    "qualifying_de",
    "edit_scope",
    "orig_total",
    "gene_expressed_before",
]


def read_tsv(path: Path) -> pd.DataFrame:
    # Keep "none"/"null" strings as literal values rather than NaN.
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""])


def save_embeddings_npz(
    out_path: Path,
    adata,
    emb: np.ndarray,
    extra: dict | None = None,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "obs_names": adata.obs_names.to_numpy(dtype=str),
        "emb": np.asarray(emb, dtype=np.float16),
    }
    for col in OBS_KEEP_COLS:
        if col in adata.obs.columns:
            val = adata.obs[col].to_numpy()
            if col in ("orig_total",):
                payload[col] = val.astype(np.float32)
            elif col in ("qualifying_de", "gene_expressed_before"):
                payload[col] = val.astype(bool)
            else:
                payload[col] = val.astype(str)
    if extra:
        payload.update(extra)
    np.savez_compressed(out_path, **payload)
