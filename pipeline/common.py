"""Shared helpers: config, paths, gene exclusion lists, gene identifiers, logging."""
from __future__ import annotations

import json
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = Path(__file__).resolve().parent / "config.yaml"


def load_config(path: str | Path | None = None) -> dict:
    with open(path or DEFAULT_CONFIG, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def out_dir(cfg: dict, *parts: str) -> Path:
    p = REPO / cfg["paths"]["out"]
    for part in parts:
        p = p / part
    p.mkdir(parents=True, exist_ok=True)
    return p


def cache_dir(cfg: dict) -> Path:
    p = REPO / cfg["paths"]["cache"]
    p.mkdir(parents=True, exist_ok=True)
    return p


def get_logger(name: str) -> logging.Logger:
    log = logging.getLogger(name)
    if not log.handlers:
        h = logging.StreamHandler(sys.stdout)
        h.setFormatter(logging.Formatter("%(asctime)s %(name)s %(levelname)s %(message)s", "%H:%M:%S"))
        log.addHandler(h)
        log.setLevel(logging.INFO)
    return log


def slug(label: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", label).strip("_")


def write_json(obj, path: Path) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, default=_json_default)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


# --------------------------------------------------------------------------- genes

STRESS_GENES = {
    # Immediate-early and heat-shock genes induced by tissue dissociation (O'Flanagan et al. 2019; van den Brink et al. 2017)
    "FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "ATF3", "IER2", "IER3", "IER5",
    "DUSP1", "DUSP6", "ZFP36", "ZFP36L1", "NR4A1", "NR4A2", "NR4A3", "KLF2", "KLF4", "KLF6",
    "HSPA1A", "HSPA1B", "HSPA6", "HSPA8", "HSPB1", "HSPH1", "HSP90AA1", "HSP90AB1", "DNAJB1",
    "DNAJA1", "CRYAB", "PPP1R15A", "GADD45B", "BTG2", "SOCS3", "CCN1", "CYR61", "MT1X", "MT2A",
}
SEX_GENES = {
    "XIST", "TSIX", "RPS4Y1", "RPS4Y2", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY",
    "NLGN4Y", "TXLNGY", "PRKY",
}
HOUSEKEEPING = {
    "ACTB", "ACTG1", "GAPDH", "B2M", "TMSB4X", "TMSB10", "MALAT1", "NEAT1", "EEF1A1", "TPT1",
    "FTL", "FTH1", "UBC", "UBB", "PPIA", "TUBA1B", "MYL6", "PFN1", "CFL1",
}
_PATTERNS = [
    r"^MT-", r"^MRP[LS]\d", r"^RP[LS]\d", r"^RP[LS]P", r"^HB[ABDEGMQZ]\d?$", r"^IG[HKL][VDJCMGAE]",
    r"^LINC\d", r"-AS\d", r"-DT$", r"^LOC\d", r"^MIR\d", r"^SNOR[AD]", r"^ENSG\d", r"^A[CLP]\d{6}\.\d",
    r"^Z\d{5}\.\d", r"^[A-Z]{2}\d{6}\.\d",
]
_PAT = re.compile("|".join(_PATTERNS))


def base_symbol(names: pd.Index) -> pd.Series:
    """Undo AnnData var_names_make_unique for the 24 duplicated symbols (RGS5-1 -> RGS5).

    Only strips '-1' when the stripped name is itself a gene in the table, so genuine symbols
    such as NKX2-1 are left alone.
    """
    present = set(names)
    out = []
    for n in names:
        if n.endswith("-1") and n[:-2] in present:
            out.append(n[:-2])
        else:
            out.append(n)
    return pd.Series(out, index=names)


def is_duplicate_copy(names: pd.Index) -> np.ndarray:
    present = set(names)
    return np.array([n.endswith("-1") and n[:-2] in present for n in names])


def exclusion_reason(symbol: str) -> str | None:
    """Why a gene can never be a candidate or a null, or None if it is allowed."""
    if symbol in STRESS_GENES:
        return "dissociation_stress"
    if symbol in SEX_GENES:
        return "sex_linked"
    if symbol in HOUSEKEEPING:
        return "housekeeping"
    if _PAT.search(symbol):
        if symbol.startswith("MT-"):
            return "mitochondrial"
        if symbol.startswith(("RPL", "RPS", "MRPL", "MRPS")):
            return "ribosomal"
        if symbol.startswith("HB"):
            return "haemoglobin"
        if symbol.startswith("IG"):
            return "immunoglobulin"
        return "unannotated_or_noncoding"
    return None


def exclusion_table(symbols: pd.Series) -> pd.Series:
    return symbols.map(exclusion_reason)


def detection_by_label(cfg: dict) -> pd.DataFrame:
    """Share of metacells with the gene detected, per focus label (genes x labels). Cached."""
    path = out_dir(cfg) / "detection_by_label.csv"
    if path.exists():
        return pd.read_csv(path, index_col=0)
    import anndata as ad
    mc = ad.read_h5ad(out_dir(cfg) / "metacells.h5ad")
    rows = {}
    for lb in cfg["focus_labels"]:
        sub = mc[mc.obs["label"] == lb]
        rows[lb] = np.asarray((sub.X > 0).mean(0)).ravel()
    df = pd.DataFrame(rows, index=mc.var_names)
    df.to_csv(path)
    return df


def symbol_map(cfg: dict) -> tuple[pd.DataFrame, dict]:
    """Gene table without duplicate copies, and Ensembl ID -> symbol."""
    gt = pd.read_csv(out_dir(cfg) / "gene_table.csv")
    gt = gt[~gt["duplicate_copy"]].set_index("symbol")
    return gt, dict(zip(gt["ensembl_id"], gt.index))


def load_csv_if(path: Path, **kw) -> pd.DataFrame | None:
    return pd.read_csv(path, **kw) if Path(path).exists() else None


def load_inputs(cfg: dict, label: str):
    """Reference + control metacells for one label, as written by s05_build_inputs.py."""
    import anndata as ad
    path = out_dir(cfg, "inputs") / f"{slug(label)}.h5ad"
    return ad.read_h5ad(path)
