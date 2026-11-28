"""Edits applied to raw counts before a model sees them. Shared by every model runner.

All edits keep each cell's original total (orig_total) for normalisation (hook A), so a
change to one gene does not rescale the others. Geneformer's realistic knockdown and
overexpression (hook B) follow from editing counts and re-ranking with the fixed total.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def reference_stats(X_ref: np.ndarray, tot_ref: np.ndarray, oe_quantile: float) -> dict:
    """Per-gene median and high quantile of the reference, in per-total units."""
    norm = X_ref / tot_ref[:, None]
    return {"median": np.median(norm, axis=0), "high": np.quantile(norm, oe_quantile, axis=0)}


def apply_edit(Xc: np.ndarray, tot: np.ndarray, gene_idx: np.ndarray, edit_type: str,
               ref: dict, kd_factor: float, alpha: float) -> np.ndarray:
    """Return an edited copy of Xc (cells x genes, raw counts) for the genes in gene_idx."""
    X = Xc.copy()
    if edit_type == "KO":
        X[:, gene_idx] = 0.0
    elif edit_type == "KD":
        X[:, gene_idx] *= kd_factor
    elif edit_type == "OE":
        target = ref["high"][gene_idx][None, :] * tot[:, None]
        X[:, gene_idx] = np.maximum(X[:, gene_idx], target)
    elif edit_type in ("PATHWAY", "SETNULL"):
        target = ref["median"][gene_idx][None, :] * tot[:, None]
        X[:, gene_idx] = X[:, gene_idx] + alpha * (target - X[:, gene_idx])
    else:
        raise ValueError(edit_type)
    return X


def changed_rows(Xc: np.ndarray, Xe: np.ndarray, gene_idx: np.ndarray) -> np.ndarray:
    return np.any(np.abs(Xc[:, gene_idx] - Xe[:, gene_idx]) > 1e-6, axis=1)


def parse_genes(s: str) -> list[str]:
    return [g for g in str(s).split(";") if g]


def load_design(path) -> pd.DataFrame:
    return pd.read_csv(path)
