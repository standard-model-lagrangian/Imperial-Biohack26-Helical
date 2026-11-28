#!/usr/bin/env python
"""
Donor pseudobulk DESeq2 for the IBDverse terminal-ileum atlas, with the DE
step run by ClawBio's `rnaseq-de` skill (PyDESeq2 backend).

Pipeline
--------
1. Pseudobulk: read focus cells from X in backed mode, validate integer counts,
   and sum counts per
   donor x cell type, add pooled groups (Macrophages_all, Monocytes_all,
   Myeloid_all).
2. Design: ~ mean_pct_mito + mean_n_genes + age bin + sex [+ cohort] + condition,
   QC means z-scored per comparison; constant terms omitted; confounded fits rejected.
3. DE with ClawBio: for every group x contrast x scope (Discovery, Replication,
   combined) a counts.csv + metadata.csv is written and passed to ClawBio's
   rnaseq-de `run_analysis(..., backend="pydeseq2")`. Each run gets the full
   ClawBio report folder: report.md, QC table, PCA / volcano / MA plots,
   result.json, and a reproducibility bundle (commands.sh, checksums).
   The backend is forced to pydeseq2: ClawBio's "auto" mode would silently
   fall back to a Welch t-test if PyDESeq2 failed to import.
4. Replication table and per-gene summary across cell types, preserving the
   existing downstream output filenames.

ClawBio backend notes
---------------------
- LFC shrinkage: ClawBio applies apeGLM shrinkage only when the coefficient
  exactly matches the contrast, and
  then REPLACES log2FoldChange with the shrunk value. p-values are unshrunk Wald.
- No lfcSE / stat columns in ClawBio's output; size factors are PyDESeq2's
  default ratio method. A local backend adapter preserves continuous QC terms;
  age bins, sex and cohort remain categorical.
- PyDESeq2 inside ClawBio uses all CPUs it can see; the job script caps this.

Example
-------
python clawbio_deseq2_pipeline.py --h5ad IBDverse_TI_atlas_300k_cells.h5ad \
    --outdir results_clawbio_deseq2

Quick test:
python clawbio_deseq2_pipeline.py --outdir test_out \
    --groups Fibroblasts --contrasts CD_inflamed:Healthy --scopes combined

Re-summarise finished runs only (no h5ad needed):
python clawbio_deseq2_pipeline.py --outdir results_clawbio_deseq2 --collect-only
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import logging
import re
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

log = logging.getLogger("clawbio_deseq2")
COND_CODE = {"Healthy": "Healthy", "CD_inflamed": "CD_inflamed", "CD_uninflamed": "CD_uninflamed"}
FOCUS_LABELS = [
    "Fibroblasts", "Macrophages CCL3/4+ CXCL9/10+", "Macrophages CD163-hi",
    "Macrophages CD163-lo", "Macrophages ITGA4+", "Monocytes S100A8/9+", "Monocytes SOD2+",
]
POOLED_GROUPS = {
    "Macrophages_all": [x for x in FOCUS_LABELS if x.startswith("Macrophages")],
    "Monocytes_all": [x for x in FOCUS_LABELS if x.startswith("Monocytes")],
    # Preserve the intended macrophage + monocyte pool (not all atlas Myeloid cells).
    "Myeloid_all": [x for x in FOCUS_LABELS if x.startswith(("Macrophages", "Monocytes"))],
}
DEFAULT_CONTRASTS = ["CD_inflamed:Healthy", "CD_uninflamed:Healthy"]
DEFAULT_SCOPES = ["Discovery", "Replication", "combined"]
QC_COLS = ["mean_pct_mito", "mean_n_genes"]
PRIMARY_GROUPS = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+"]
MODEL_VERSION = "donor_celltype_qc_v1"



def safe_name(value):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def build_pseudobulk(h5ad, labels, chunk_size):
    """Stream X from disk; sum integer counts per individual_id and label."""
    import anndata as ad
    from scipy import sparse

    a = ad.read_h5ad(h5ad, backed="r")
    try:
        obs = a.obs
        required = ["individual_id", "label", "condition", "cohort", "age_binned_10", "sex"]
        missing = sorted(set(required) - set(obs.columns))
        if missing:
            raise ValueError(f"Missing atlas obs columns: {missing}")
        if obs[["individual_id", "label", "condition", "cohort"]].isna().any().any():
            raise ValueError("Missing donor, label, condition or cohort annotations")
        unknown = set(obs["condition"]) - set(COND_CODE)
        if unknown:
            raise ValueError(f"Unknown atlas conditions: {unknown}")
        labels = list(dict.fromkeys(labels))
        missing = set(labels) - set(obs["label"])
        if missing:
            raise ValueError(f"Labels absent from atlas: {sorted(missing)}")
        if not a.var_names.is_unique:
            raise ValueError("Gene names must be unique for pseudobulk output")
        meta_cols = [c for c in required if c not in ("individual_id", "label")]
        grouped = obs.groupby("individual_id", observed=True)
        conflicts = grouped[meta_cols].nunique(dropna=False).gt(1)
        if conflicts.any().any():
            raise ValueError("Donor annotations are inconsistent across cells: "
                             + str(conflicts.sum()[conflicts.sum() > 0].to_dict()))
        donor_meta = grouped[meta_cols].first()
        donor_meta.index = donor_meta.index.astype(str)
        donors = donor_meta.index
        donor_codes = donors.get_indexer(obs["individual_id"].astype(str))
        label_values = obs["label"].astype(str).to_numpy()
        mito = a.var_names.str.upper().str.startswith("MT-")
        if not mito.any():
            raise ValueError("No mitochondrial genes found: expected human gene symbols starting MT- in var_names")
        log.info("Mitochondrial features: %d", int(mito.sum()))
        qc_sums = {label: np.zeros((len(donors), 2), dtype=float) for label in labels}
        totals = {label: np.zeros((len(donors), a.n_vars), dtype=np.int64) for label in labels}
        ncells = {label: pd.Series(0, index=donors, dtype=np.int64) for label in labels}
        log.info("Atlas: %d cells x %d genes, %d donors; counts source X", a.n_obs, a.n_vars, len(donors))
        for start in range(0, a.n_obs, chunk_size):
            stop = min(start + chunk_size, a.n_obs)
            selected = np.isin(label_values[start:stop], labels)
            if not selected.any():
                continue
            x = a.X[start:stop][selected]
            values = x.data if sparse.issparse(x) else np.asarray(x)
            if (not np.isfinite(values).all() or (values < 0).any()
                    or (values != np.floor(values)).any() or (values >= 2**63).any()):
                raise ValueError("X must contain finite, nonnegative integer raw counts; normalized values cannot be used")
            x = sparse.csr_matrix(x, dtype=np.int64)
            x.sum_duplicates()
            x.eliminate_zeros()
            cell_total = np.asarray(x.sum(axis=1)).ravel()
            if (cell_total == 0).any():
                raise ValueError("Zero-count cells have undefined mitochondrial percentages; remove them before analysis")
            cell_qc = np.column_stack([
                100.0 * np.asarray(x[:, mito].sum(axis=1)).ravel() / cell_total,
                np.diff(x.indptr),
            ])
            dc = donor_codes[start:stop][selected]
            lc = label_values[start:stop][selected]
            for label in labels:
                positions = np.flatnonzero(lc == label)
                if not len(positions):
                    continue
                membership = sparse.csr_matrix(
                    (np.ones(len(positions), dtype=np.int64), (dc[positions], positions)),
                    shape=(len(donors), len(dc)),
                )
                totals[label] += (membership @ x).toarray()
                qc_sums[label] += membership @ cell_qc
                ncells[label] += np.bincount(dc[positions], minlength=len(donors))
            log.info("Aggregated cells %d/%d", stop, a.n_obs)
        counts = {label: pd.DataFrame(x, index=donors, columns=a.var_names) for label, x in totals.items()}
        qc = {label: pd.DataFrame(qc_sums[label], index=donors, columns=QC_COLS).div(
            ncells[label].replace(0, np.nan), axis=0) for label in labels}
        return counts, ncells, donor_meta, a.var.copy(), qc
    finally:
        a.file.close()


def add_pooled(counts, ncells, pooled, qc):
    for name, members in pooled.items():
        # A partial selection must not be presented as the complete pooled group.
        if not all(member in counts for member in members):
            log.warning("Skipping %s: requires all labels %s", name, members)
            continue
        counts[name] = sum((counts[m] for m in members[1:]), counts[members[0]].copy())
        ncells[name] = sum((ncells[m] for m in members[1:]), ncells[members[0]].copy())
        qc[name] = sum(qc[m].fillna(0).mul(ncells[m], axis=0) for m in members).div(
            ncells[name].replace(0, np.nan), axis=0)


def make_metadata(donor_meta, donors, args, scope, qc):
    """QC is continuous (z-scored per comparison); demographic terms are categorical."""
    md = donor_meta.loc[donors, ["condition"]].copy()
    md["condition"] = md["condition"].astype(str)
    candidates = QC_COLS.copy()
    if not args.no_cohort_covariate and scope == "combined":
        candidates.append("cohort")
    if not args.no_sex:
        candidates.append("sex")
    if not args.no_age:
        candidates.append("age_binned_10")
    design = np.column_stack([np.ones(len(md)), pd.get_dummies(md["condition"], drop_first=True, dtype=float)])
    covs, dropped, scaling = [], [], {}
    for col in candidates:
        if col in QC_COLS:
            raw = pd.to_numeric(qc.loc[donors, col], errors="raise").astype(float)
            if not np.isfinite(raw).all():
                raise ValueError(f"Missing/nonfinite {col} for eligible donors")
            scale = float(raw.std(ddof=0))
            scaling[col] = {"mean": float(raw.mean()), "sd": scale}
            values = (raw - raw.mean()) / scale if scale > 0 else raw * 0
            encoded = values.to_numpy()[:, None] if scale > 0 else np.empty((len(md), 0))
        else:
            values = donor_meta.loc[donors, col].astype("string").fillna("Unknown")
            values = values.replace({"NA": "Unknown", "??": "Unknown", "": "Unknown"})
            encoded = pd.get_dummies(values, drop_first=True, dtype=float).to_numpy()
        trial = np.column_stack([design, encoded])
        if encoded.shape[1] == 0:
            dropped.append(f"{col}:constant")
            continue
        if np.linalg.matrix_rank(trial) < trial.shape[1]:
            raise ValueError(f"{col} is confounded with other model terms; refusing an inconsistently adjusted fit")
        if trial.shape[1] >= len(md):
            raise ValueError("No residual degrees of freedom for the requested covariates")
        md[col] = values
        covs.append(col)
        design = trial
    md.attrs["qc_scaling"] = scaling
    md.attrs["n_parameters"] = design.shape[1]
    return md, covs, dropped


def comparison_quality(n_test, n_ref, n_parameters, args):
    residual_df = n_test + n_ref - n_parameters
    reasons = []
    if min(n_test, n_ref) < args.rank_min_donors:
        reasons.append("low_donor_count")
    if residual_df < args.rank_min_residual_df:
        reasons.append("low_residual_df")
    return dict(n_test=n_test, n_ref=n_ref, n_parameters=n_parameters,
                residual_df=residual_df, sparse_comparison=bool(reasons),
                sparse_reason=";".join(reasons), ranking_eligible=not reasons)


# --------------------------------------------------------------------------
# ClawBio skill loader
# --------------------------------------------------------------------------
def load_clawbio_rnaseq():
    """Import ClawBio's rnaseq-de skill module from the installed package."""
    try:
        import clawbio
    except ImportError:
        sys.exit("ClawBio is not installed: pip install clawbio")
    script = Path(clawbio.__file__).parent / "skills" / "rnaseq-de" / "rnaseq_de.py"
    if not script.exists():
        sys.exit(f"ClawBio rnaseq-de skill not found at {script}")
    spec = importlib.util.spec_from_file_location("clawbio_rnaseq_de", script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    ver = getattr(clawbio, "__version__", "?")
    if ver != "0.7.1":
        raise RuntimeError("Continuous-QC adapter requires clawbio==0.7.1 (see requirements.txt)")
    install_continuous_backend(mod)
    return mod, script, ver


def install_continuous_backend(skill):
    """Replace only ClawBio's categorical-only DE hook; retain reports and filtering."""
    def continuous_de(counts, metadata, formula_terms, factor, numerator, denominator):
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats

        md = metadata.copy()
        for term in formula_terms:
            if term in QC_COLS:
                md[term] = pd.to_numeric(md[term], errors="raise").astype(float)
            elif term == factor:
                levels = [denominator] + [v for v in md[term].astype(str).unique() if v != denominator]
                md[term] = pd.Categorical(md[term].astype(str), categories=levels)
            else:
                md[term] = md[term].astype("category")
        dds = DeseqDataSet(counts=counts.T.astype(np.int64), metadata=md,
                          design="~ " + " + ".join(formula_terms), refit_cooks=True)
        matrix = dds.obsm["design_matrix"]
        expected = 1 + sum(1 if term in QC_COLS else md[term].nunique() - 1 for term in formula_terms)
        if matrix.shape[1] != expected or np.linalg.matrix_rank(np.asarray(matrix, dtype=float)) != expected:
            raise ValueError("PyDESeq2 design does not match the validated continuous-QC design")
        dds.deseq2()
        stats = DeseqStats(dds, contrast=[factor, numerator, denominator])
        stats.summary()
        info = dict(lfc_shrinkage_applied=False, lfc_shrinkage_coeff="", lfc_shrinkage_note="")
        coeff = skill._resolve_shrinkage_coeff(dds, factor, numerator)
        if coeff and skill._coefficient_matches_contrast(stats, dds, coeff):
            try:
                stats.lfc_shrink(coeff=coeff)
                info.update(lfc_shrinkage_applied=True, lfc_shrinkage_coeff=coeff)
            except Exception as exc:
                info["lfc_shrinkage_note"] = str(exc)
        else:
            info["lfc_shrinkage_note"] = "No coefficient matching the contrast; retained unshrunk LFC"
        result = skill._require_gene_column(stats.results_df.reset_index(), identifier_name=counts.index.name)
        return result[["gene", "baseMean", "log2FoldChange", "pvalue", "padj"]].sort_values("padj"), info

    skill._try_de_pydeseq2 = continuous_de


# --------------------------------------------------------------------------
# Args
# --------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h5ad", default=str(HERE / "IBDverse_TI_atlas_300k_cells.h5ad"), help="IBDverse_TI_atlas_300k_cells.h5ad (not needed with --collect-only)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--collect-only", action="store_true",
                   help="Skip pseudobulk/DE; rebuild summary tables from existing runs/")
    p.add_argument("--pseudobulk-only", action="store_true",
                   help="Validate and save pseudobulk counts and donor metadata without ClawBio/DESeq2")
    g = p.add_argument_group("cells / groups")
    g.add_argument("--labels", nargs="+", default=FOCUS_LABELS)
    g.add_argument("--no-pooled", action="store_true")
    g.add_argument("--groups", nargs="+", default=None, help="Only run these groups (labels or pooled names)")
    g.add_argument("--min-cells", type=int, default=10, help="Min cells for a donor to enter a group's pseudobulk")
    g.add_argument("--min-donors", type=int, default=5, help="Min donors per condition to run a test")
    g.add_argument("--chunk-size", type=int, default=20000)
    g = p.add_argument_group("design")
    g.add_argument("--contrasts", nargs="+", default=DEFAULT_CONTRASTS, help="test:ref pairs")
    g.add_argument("--scopes", nargs="+", default=DEFAULT_SCOPES)
    g.add_argument("--no-sex", action="store_true")
    g.add_argument("--no-age", action="store_true")
    g.add_argument("--no-cohort-covariate", action="store_true")
    g = p.add_argument_group("filtering / stats")
    g.add_argument("--min-gene-count", type=int, default=10)
    g.add_argument("--min-gene-frac", type=float, default=0.5,
                   help="Keep genes with >= min-gene-count in >= this fraction of the smaller group")
    g.add_argument("--rank-min-donors", type=int, default=10,
                   help="Minimum donors per condition for inclusion in gene rankings")
    g.add_argument("--rank-min-residual-df", type=int, default=10,
                   help="Minimum residual degrees of freedom for gene rankings")
    g.add_argument("--alpha", type=float, default=0.05)
    g.add_argument("--rep-pvalue", type=float, default=0.05)
    g.add_argument("--save-pseudobulk", action="store_true")
    g.add_argument("--overwrite", action="store_true", help="Redo runs that already have results")
    args = p.parse_args(argv)
    if args.collect_only and args.pseudobulk_only:
        p.error("--collect-only and --pseudobulk-only are mutually exclusive")
    if not args.collect_only and not Path(args.h5ad).is_file():
        p.error(f"Input file not found: {args.h5ad}")
    for name in ("chunk_size", "min_cells", "min_donors", "min_gene_count", "rank_min_donors", "rank_min_residual_df"):
        if getattr(args, name) <= 0:
            p.error(f"--{name.replace('_', '-')} must be positive")
    if not 0 < args.min_gene_frac <= 1:
        p.error("--min-gene-frac must be in (0, 1]")
    if not 0 < args.alpha < 1 or not 0 < args.rep_pvalue < 1:
        p.error("--alpha and --rep-pvalue must be in (0, 1)")
    if set(args.scopes) - set(DEFAULT_SCOPES):
        p.error(f"--scopes must be chosen from {DEFAULT_SCOPES}")
    return args


# --------------------------------------------------------------------------
# One DE run through ClawBio
# --------------------------------------------------------------------------
def run_one_clawbio(skill, counts: pd.DataFrame, md: pd.DataFrame, covs: list[str],
                    test: str, ref: str, rundir: Path, args):
    """counts: donors x genes (raw). md: donors x [covs + condition] (coded)."""
    tcode, rcode = COND_CODE[test], COND_CODE[ref]
    n_small = int(md["condition"].value_counts().min())
    need = max(3, int(np.ceil(args.min_gene_frac * n_small)))

    inputs = rundir / "inputs"
    report = rundir / "clawbio_report"
    if report.exists():
        shutil.rmtree(report)  # ClawBio refuses non-empty output dirs
    inputs.mkdir(parents=True, exist_ok=True)

    cts = counts.T.copy()  # genes x donors, as ClawBio expects
    cts.index.name = "gene"
    cts.columns = cts.columns.astype(str)
    # drop all-zero genes up front (smaller csv); ClawBio applies the real filter
    cts = cts.loc[cts.sum(axis=1) > 0]
    cts_path = inputs / "counts.csv"
    cts.to_csv(cts_path)
    meta = md.copy()
    meta.index = meta.index.astype(str)
    meta.index.name = "sample_id"
    meta_path = inputs / "metadata.csv"
    meta.reset_index().to_csv(meta_path, index=False)
    (inputs / "qc_scaling.json").write_text(json.dumps(md.attrs["qc_scaling"], indent=2))

    formula = "~ " + " + ".join(covs + ["condition"])
    contrast = f"condition,{tcode},{rcode}"
    # The stock ClawBio CLI categorises numeric QC; it is NOT an equivalent command.
    (rundir / "backend_notes.txt").write_text(
        "Run clawbio_deseq2_pipeline.py to reproduce this fit. The stock ClawBio CLI "
        "does not preserve continuous QC. See inputs/qc_scaling.json for z-score parameters.\n")
    log.info("    ClawBio rnaseq-de | %s | %s | min %d counts in %d donors",
             formula, contrast, args.min_gene_count, need)

    with warnings.catch_warnings():
        warnings.simplefilter("default")
        info = skill.run_analysis(
            counts_path=cts_path, metadata_path=meta_path, formula=formula, contrast=contrast,
            output_dir=report, backend="pydeseq2",
            min_count=args.min_gene_count, min_samples=need,
        )
    if info.get("backend_used") != "pydeseq2":
        raise RuntimeError(f"ClawBio used backend {info.get('backend_used')}, expected pydeseq2")

    res = pd.read_csv(report / "tables" / "de_results.csv")
    res["gene"] = res["gene"].astype(str)
    res = res.set_index("gene").rename(columns={"log2FoldChange": "log2FC"})
    # group means on ClawBio's normalised scale (log1p CPM) for expression filtering
    norm = pd.read_csv(report / "tables" / "normalized_counts.csv", index_col=0)
    norm.index = norm.index.astype(str)
    tcols = [c for c in norm.columns if c in set(meta.index[meta["condition"] == tcode])]
    rcols = [c for c in norm.columns if c in set(meta.index[meta["condition"] == rcode])]
    res["mean_log1pCPM_test"] = norm[tcols].mean(axis=1).reindex(res.index)
    res["mean_log1pCPM_ref"] = norm[rcols].mean(axis=1).reindex(res.index)
    res["signed_logp"] = np.sign(res["log2FC"]) * -np.log10(res["pvalue"].clip(lower=1e-300))
    res["lfc_shrunk"] = bool(info.get("lfc_shrinkage_applied"))
    return res, formula, info


# --------------------------------------------------------------------------
# Summaries (same logic and file names as deseq2_pseudobulk.py)
# --------------------------------------------------------------------------
def summarise(long: pd.DataFrame, main_c: str, outdir: Path, args, gene_info=None):
    if "model_version" not in long or not long["model_version"].eq(MODEL_VERSION).all():
        raise ValueError("Legacy DE results lack continuous-QC adjustment. Rerun into a new output directory.")
    # Clear only generated summary files so stricter thresholds cannot leave stale hits.
    for name in ["replication_all.csv.gz", "replication_hits.csv",
                 f"gene_summary_{main_c}_combined.csv", f"gene_priority_{main_c}_combined.csv"]:
        (outdir / name).unlink(missing_ok=True)
    long = long.copy()
    # Recompute eligibility so --collect-only honours the current ranking thresholds.
    long["ranking_eligible"] = ((long[["n_test", "n_ref"]].min(axis=1) >= args.rank_min_donors)
                                & (long["residual_df"] >= args.rank_min_residual_df))
    long["sparse_comparison"] = ~long["ranking_eligible"]
    long["sparse_reason"] = [
        ";".join(reason for flag, reason in [(min(t, r) < args.rank_min_donors, "low_donor_count"),
                   (df < args.rank_min_residual_df, "low_residual_df")] if flag)
        for t, r, df in zip(long.n_test, long.n_ref, long.residual_df)]
    long.to_csv(outdir / "all_results_long.csv.gz", index=False)
    long = long.loc[long["ranking_eligible"]].copy()
    cols = ["log2FC", "pvalue", "padj", "baseMean"]
    rep_tables = []
    for (g, c), d in long.groupby(["group", "contrast"]):
        parts = {}
        for s in ["Discovery", "Replication", "combined"]:
            x = d[d["scope"] == s]
            if len(x):
                parts[s] = x.set_index("gene")[cols].add_suffix(f"_{s[:4].lower()}")
        if "Discovery" not in parts or "Replication" not in parts:
            continue
        m = parts["Discovery"].join(parts["Replication"], how="inner")
        if "combined" in parts:
            m = m.join(parts["combined"], how="left")
        same_dir = np.sign(m["log2FC_disc"]) == np.sign(m["log2FC_repl"])
        m["replicated"] = (m["padj_disc"] < args.alpha) & (m["pvalue_repl"] < args.rep_pvalue) & same_dir
        m["replicated_either"] = same_dir & (
            ((m["padj_disc"] < args.alpha) & (m["pvalue_repl"] < args.rep_pvalue))
            | ((m["padj_repl"] < args.alpha) & (m["pvalue_disc"] < args.rep_pvalue)))
        m["direction"] = np.where(m["log2FC_disc"] > 0, "up", "down")
        m.insert(0, "contrast", c)
        m.insert(0, "group", g)
        rep_tables.append(m.reset_index())
    rep = None
    if rep_tables:
        rep = pd.concat(rep_tables, ignore_index=True)
        rep.to_csv(outdir / "replication_all.csv.gz", index=False)
        hits = rep[rep["replicated_either"]].sort_values(["group", "contrast", "pvalue_disc"])
        hits.to_csv(outdir / "replication_hits.csv", index=False)
        log.info("Replicated hits: %d gene x group rows", len(hits))
    else:
        log.warning("No Discovery + Replication pairs: no replication table.")

    comb = long[(long["scope"] == "combined") & (long["contrast"] == main_c)]
    if not len(comb):
        log.warning("No combined-scope runs for %s: no gene summary.", main_c)
        return
    piv_lfc = comb.pivot_table(index="gene", columns="group", values="log2FC")
    piv_padj = comb.pivot_table(index="gene", columns="group", values="padj")
    summ = pd.DataFrame(index=piv_lfc.index)
    summ["n_groups_tested"] = piv_padj.notna().sum(axis=1)
    summ["n_groups_sig_up"] = ((piv_padj < args.alpha) & (piv_lfc > 0)).sum(axis=1)
    summ["n_groups_sig_down"] = ((piv_padj < args.alpha) & (piv_lfc < 0)).sum(axis=1)
    cc = comb.dropna(subset=["pvalue"])
    best = cc.loc[cc.groupby("gene")["pvalue"].idxmin(), ["gene", "group", "log2FC", "padj"]]
    summ = summ.join(best.set_index("gene").add_prefix("best_"))
    if rep is not None:
        rr = rep[rep["contrast"] == main_c]
        for d in ("up", "down"):
            summ[f"n_groups_replicated_{d}"] = (
                rr[rr["replicated_either"] & (rr["direction"] == d)].groupby("gene").size())
            summ[f"n_groups_replicated_{d}"] = summ[f"n_groups_replicated_{d}"].fillna(0).astype(int)
    summ = summ.join(piv_lfc.add_prefix("log2FC__")).join(piv_padj.add_prefix("padj__"))
    if gene_info is not None and "gene_ids" in gene_info.columns:
        summ.insert(0, "ensembl_id", gene_info["gene_ids"].reindex(summ.index).values)
    sort_cols = [c for c in ["n_groups_replicated_up", "n_groups_sig_up"] if c in summ.columns]
    summ = summ.sort_values(sort_cols + ["best_padj"], ascending=[False] * len(sort_cols) + [True])
    summ.index.name = "gene"
    summ.to_csv(outdir / f"gene_summary_{main_c}_combined.csv")
    # Priority ranking uses only the prespecified well-supported cell types.
    primary = comb[comb["group"].isin(PRIMARY_GROUPS)]
    primary_rows = []
    for gene, rows in primary.groupby("gene"):
        best = rows.sort_values("pvalue").iloc[0]
        primary_rows.append(dict(gene=gene, n_primary_groups_tested=len(rows),
            n_primary_groups_sig=int((rows.padj < args.alpha).sum()),
            best_group=best["group"], best_log2FC=best.log2FC, best_padj=best.padj))
    priority = pd.DataFrame(primary_rows, columns=["gene", "n_primary_groups_tested",
        "n_primary_groups_sig", "best_group", "best_log2FC", "best_padj"])
    priority.sort_values(["n_primary_groups_sig", "best_padj"], ascending=[False, True]).to_csv(
        outdir / f"gene_priority_{main_c}_combined.csv", index=False)
    log.info("Gene summary written (%d genes); sparse runs excluded", len(summ))


def check_run_manifest(outdir, args):
    config = {k: v for k, v in vars(args).items() if k not in
              {"outdir", "overwrite", "collect_only", "save_pseudobulk", "chunk_size"}}
    path = Path(args.h5ad).resolve()
    config.update(model_version=MODEL_VERSION, h5ad=str(path),
                  input_size=path.stat().st_size, input_mtime_ns=path.stat().st_mtime_ns)
    fingerprint = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()
    manifest = outdir / "analysis_manifest.json"
    if any((outdir / "runs").glob("*/results.csv")):
        if not manifest.exists() or json.loads(manifest.read_text()).get("fingerprint") != fingerprint:
            raise ValueError("Existing results use a different or unverified model/configuration. Use a new --outdir.")
    manifest.write_text(json.dumps(dict(fingerprint=fingerprint, configuration=config), indent=2))


def collect_runs(outdir: Path) -> pd.DataFrame:
    frames = []
    for f in sorted((outdir / "runs").glob("*/results.csv")):
        frames.append(pd.read_csv(f))
    if not frames:
        sys.exit(f"No runs/*/results.csv under {outdir}")
    return pd.concat(frames, ignore_index=True)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main(argv=None):
    args = parse_args(argv)
    outdir = Path(args.outdir)
    (outdir / "runs").mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.StreamHandler(sys.stdout),
                  logging.FileHandler(outdir / "clawbio_deseq2.log")],
    )
    logging.getLogger("matplotlib").setLevel(logging.WARNING)

    contrasts = []
    for c in args.contrasts:
        if c.count(":") != 1:
            sys.exit(f"Invalid contrast {c!r}; expected test:ref")
        t, r = c.split(":")
        if t == r:
            sys.exit("Contrast test and reference must differ")
        for x in (t, r):
            if x not in COND_CODE:
                sys.exit(f"Unknown condition '{x}' in {c}; use {list(COND_CODE)}")
        contrasts.append((t, r))
    main_c = f"{contrasts[0][0]}_vs_{contrasts[0][1]}"

    if args.collect_only:
        summarise(collect_runs(outdir), main_c, outdir, args)
        return 0

    if not args.pseudobulk_only:
        check_run_manifest(outdir, args)
        skill, skill_path, cb_ver = load_clawbio_rnaseq()
        import pydeseq2
        log.info("ClawBio %s rnaseq-de from %s | pydeseq2 %s", cb_ver, skill_path,
                 getattr(pydeseq2, "__version__", "?"))
        log.info("Args: %s", json.dumps(vars(args)))

    counts, ncells, donor_meta, gene_info, qc = build_pseudobulk(args.h5ad, args.labels, args.chunk_size)
    if not args.no_pooled:
        add_pooled(counts, ncells, POOLED_GROUPS, qc)
    groups = list(counts)
    if args.groups:
        unknown = set(args.groups) - set(groups)
        if unknown:
            sys.exit(f"Unknown or unavailable groups: {sorted(unknown)}; available: {groups}")
        groups = [g for g in groups if g in args.groups]
        if not groups:
            sys.exit(f"--groups matched nothing; available: {list(counts)}")
    log.info("Groups: %s", groups)

    nc_tab = pd.DataFrame({g: ncells[g] for g in counts}).fillna(0).astype(int)
    nc_tab.join(donor_meta[["condition", "cohort"]]).to_csv(outdir / "cells_per_donor_group.csv")
    donor_meta.to_csv(outdir / "donor_metadata.csv")
    gene_info.to_csv(outdir / "gene_metadata.csv")
    pd.concat(qc, names=["group", "individual_id"]).to_csv(outdir / "donor_celltype_qc.csv")
    if args.save_pseudobulk or args.pseudobulk_only:
        pb = outdir / "pseudobulk"
        pb.mkdir(exist_ok=True)
        for g in groups:
            counts[g].to_csv(pb / f"{safe_name(g)}.csv.gz")

    if args.pseudobulk_only:
        log.info("Pseudobulk validation complete. Outputs in %s", outdir)
        return 0

    run_log = []
    for g in groups:
        keep = ncells[g].index[ncells[g] >= args.min_cells]
        for (t, r) in contrasts:
            for scope in args.scopes:
                tag = f"{safe_name(g)}__{t}_vs_{r}__{scope}"
                rundir = outdir / "runs" / tag
                fn = rundir / "results.csv"
                dm = donor_meta.loc[donor_meta.index.intersection(keep)]
                dm = dm[dm["condition"].isin([t, r])]
                if scope != "combined":
                    dm = dm[dm["cohort"] == scope]
                n_t, n_r = int((dm["condition"] == t).sum()), int((dm["condition"] == r).sum())
                entry = dict(group=g, contrast=f"{t}_vs_{r}", scope=scope, n_test=n_t, n_ref=n_r)
                log.info("[%s] %s vs %s | %s | donors %d vs %d", g, t, r, scope, n_t, n_r)
                if min(n_t, n_r) < args.min_donors:
                    run_log.append({**entry, "status": "skipped_min_donors"})
                    continue
                if fn.exists() and not args.overwrite:
                    log.info("    cached: %s", fn)
                    cached = pd.read_csv(fn, nrows=1).iloc[0]
                    for key in ["n_parameters", "residual_df", "sparse_comparison", "sparse_reason", "ranking_eligible", "primary_group"]:
                        entry[key] = cached[key]
                    run_log.append({**entry, "status": "cached"})
                    continue
                if args.overwrite:
                    fn.unlink(missing_ok=True)
                try:
                    md, covs, dropped = make_metadata(donor_meta, list(dm.index), args, scope, qc[g])
                    quality = comparison_quality(n_t, n_r, md.attrs["n_parameters"], args)
                    entry.update(quality, primary_group=g in PRIMARY_GROUPS)
                    if quality["sparse_comparison"]:
                        log.warning("    Excluded from rankings: %s (residual df=%d)",
                                    quality["sparse_reason"], quality["residual_df"])
                    res, formula, info = run_one_clawbio(skill, counts[g].loc[md.index], md, covs,
                                                         t, r, rundir, args)
                except Exception as e:
                    log.exception("    FAILED: %s", e)
                    run_log.append({**entry, "status": f"failed: {e}"})
                    continue
                if "gene_ids" in gene_info.columns:
                    res.insert(0, "ensembl_id", gene_info["gene_ids"].reindex(res.index).values)
                out = res.reset_index()
                out.insert(0, "scope", scope)
                out.insert(0, "contrast", f"{t}_vs_{r}")
                out.insert(0, "group", g)
                for key, value in quality.items():
                    out[key] = value
                out["primary_group"] = g in PRIMARY_GROUPS
                out["model_version"] = MODEL_VERSION
                out.to_csv(fn, index=False)
                sig = res["padj"] < args.alpha
                run_log.append({**entry, "status": "ok", "design": formula,
                                "dropped_covariates": ",".join(dropped), "n_genes": len(res),
                                "n_sig": int(sig.sum()),
                                "n_up": int((sig & (res["log2FC"] > 0)).sum()),
                                "n_down": int((sig & (res["log2FC"] < 0)).sum()),
                                "lfc_shrunk": bool(info.get("lfc_shrinkage_applied"))})
                log.info("    %d genes padj<%.2g", int(sig.sum()), args.alpha)

    pd.DataFrame(run_log).to_csv(outdir / "run_summary.csv", index=False)
    if not any((outdir / "runs").glob("*/results.csv")):
        log.warning("No successful DE runs; see run_summary.csv for skipped/failed comparisons")
        return 1 if any(str(row["status"]).startswith("failed:") for row in run_log) else 0
    summarise(collect_runs(outdir), main_c, outdir, args, gene_info)
    log.info("Done. Outputs in %s", outdir)
    return 1 if any(str(row["status"]).startswith("failed:") for row in run_log) else 0


if __name__ == "__main__":
    sys.exit(main())
