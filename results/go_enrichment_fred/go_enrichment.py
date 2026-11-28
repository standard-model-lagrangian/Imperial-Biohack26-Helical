#!/usr/bin/env python
"""
GO / pathway enrichment for the ClawBio DESeq2 pseudobulk results
(CD_inflamed vs Healthy, combined scope, 4 primary groups:
Fibroblasts, Macrophages CD163-hi, CD163-lo, ITGA4+).

What it does
------------
1. Reads results_clawbio_deseq2/all_results_long.csv.gz and keeps the
   primary-group combined-scope rows for the chosen contrast.
2. Background = every gene tested in at least one of those models
   (not the whole genome).
3. Gene lists:
     strict  = padj < alpha in all 4 primary groups, same sign in all 4
     relaxed = padj < alpha in >= 2 primary groups, same sign in all sig groups
   each split into up / down / all.
4. Optional artefact filter (on by default, --keep-artefacts to disable):
   immunoglobulin genes (IGH*/IGK*/IGL*, JCHAIN), ribosomal RPL*/RPS*,
   mitochondrial MT-*, REG1A/REG1B/REG3A, IL7R, and immediate-early genes
   (FOS, FOSB, JUN, JUNB, IER2, EGR1...). --keep-ieg keeps only the IEGs.
5. Over-representation analysis (one-sided hypergeometric, BH per library)
   against GO BP / MF / CC, Reactome, KEGG and MSigDB Hallmark.
6. Preranked GSEA (gseapy.prerank) on a combined statistic: Stouffer-combined
   signed z across the primary groups (z from the Wald p-value, sign of LFC).
7. Writes tables, dotplots and a markdown summary to results_go_enrichment/.

Gene-set libraries are Enrichr GMTs, downloaded once into
results_go_enrichment/gene_sets/ and read from disk afterwards, so later runs
are fully offline. Use --gmt-dir to point at your own GMT files.

Example (Windows, from the repo root):
    set MPLBACKEND=Agg
    .venv-atlas\\Scripts\\python.exe clawbio_deseq2\\go_enrichment.py
    .venv-atlas\\Scripts\\python.exe clawbio_deseq2\\go_enrichment.py --keep-artefacts --no-gsea
    .venv-atlas\\Scripts\\python.exe clawbio_deseq2\\go_enrichment.py --source fred

--source fred reads Frederick's Stage 05 limma-voom output
(results/stage_05_donor_de: full/primary.tsv.gz + replicated.tsv), inflamed vs
healthy in CD163-hi, CD163-lo and ITGA4+ macrophages, and writes to
results_go_enrichment_fred/.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import urllib.request
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import hypergeom, norm  # noqa: E402

PRIMARY_GROUPS = ["Fibroblasts", "Macrophages CD163-hi",
                  "Macrophages CD163-lo", "Macrophages ITGA4+"]

LIBRARIES = {
    "GO_BP": "GO_Biological_Process_2025",
    "GO_MF": "GO_Molecular_Function_2025",
    "GO_CC": "GO_Cellular_Component_2025",
    "Reactome": "Reactome_Pathways_2024",
    "KEGG": "KEGG_2021_Human",
    "Hallmark": "MSigDB_Hallmark_2020",
}
ENRICHR_URL = ("https://maayanlab.cloud/Enrichr/geneSetLibrary"
               "?mode=text&libraryName={}")

ARTEFACT_PATTERNS = {
    "immunoglobulin": r"^(?:IGH[AGMDEVJ]|IGK[CVJ]|IGL[CVJL]|JCHAIN$)",
    "ribosomal": r"^(?:RP[LS]\d+[A-Z]?\d*L?|RPLP\d|RPSA)$",
    "mitochondrial": r"^MT-",
    "epithelial_ambient": r"^(?:REG1A|REG1B|REG3A|REG4|DEFA5|DEFA6|PLA2G2A|LCN2)$",
    "lymphoid_ambient": r"^IL7R$",
    "immediate_early": r"^(?:FOS|FOSB|JUN|JUNB|JUND|IER2|IER3|EGR1|ATF3|DUSP1|KLF2|KLF4|ZFP36|NR4A1)$",
}


# ----------------------------------------------------------------- inputs
def load_results(path: Path, contrast: str, scope: str) -> pd.DataFrame:
    cols = ["group", "contrast", "scope", "gene", "log2FC", "pvalue", "padj"]
    df = pd.read_csv(path, usecols=cols)
    df = df[(df.contrast == contrast) & (df.scope == scope)
            & df.group.isin(PRIMARY_GROUPS)].copy()
    if df.empty:
        sys.exit(f"No rows for {contrast}/{scope} in {path}")
    return df


def flag_artefacts(genes: pd.Index, keep_ieg: bool) -> pd.Series:
    out = pd.Series("", index=genes)
    for name, pat in ARTEFACT_PATTERNS.items():
        if keep_ieg and name == "immediate_early":
            continue
        hit = genes.str.contains(pat, regex=True)
        out[hit & (out == "")] = name
    return out


def per_gene_table(df: pd.DataFrame, alpha: float) -> pd.DataFrame:
    lfc = df.pivot_table(index="gene", columns="group", values="log2FC")
    padj = df.pivot_table(index="gene", columns="group", values="padj")
    pval = df.pivot_table(index="gene", columns="group", values="pvalue")
    sig = padj < alpha
    sig_up = sig & (lfc > 0)
    sig_dn = sig & (lfc < 0)
    t = pd.DataFrame(index=lfc.index)
    t["n_tested"] = lfc.notna().sum(1)
    t["n_sig"] = sig.sum(1)
    t["n_sig_up"] = sig_up.sum(1)
    t["n_sig_down"] = sig_dn.sum(1)
    t["mean_log2FC"] = lfc.mean(1)
    t["mean_sig_log2FC"] = lfc.where(sig).mean(1)
    # Stouffer-combined signed z (p-values two-sided Wald, sign from LFC)
    z = np.sign(lfc) * norm.isf(pval.clip(lower=1e-300) / 2)
    t["stouffer_z"] = z.sum(1) / np.sqrt(z.notna().sum(1))
    for g in lfc.columns:
        t[f"log2FC__{g}"] = lfc[g]
        t[f"padj__{g}"] = padj[g]
    return t


# ---- Frederick's Stage 05 limma-voom results (results/stage_05_donor_de)
FRED_LABELS = {"itga4": "Macrophages ITGA4+", "cd163_hi": "Macrophages CD163-hi",
               "cd163_lo": "Macrophages CD163-lo", "fibro": "Fibroblasts"}


def load_fred(fred_dir: Path, contrast: str, labels: list[str]) -> pd.DataFrame:
    """Long table with one row per label x cohort x gene (group = 'label|cohort')."""
    df = pd.read_csv(fred_dir / "full" / "primary.tsv.gz", sep="\t",
                     usecols=["label_code", "cohort", "contrast", "symbol",
                              "log2FC", "p", "q_within_label"])
    df = df[(df.contrast == contrast) & df.label_code.isin(labels)].dropna(subset=["symbol"])
    if df.empty:
        sys.exit(f"No rows for {contrast} / {labels} in {fred_dir}")
    df = df.rename(columns={"symbol": "gene", "p": "pvalue", "q_within_label": "padj"})
    df["group"] = df.label_code + "|" + df.cohort
    # a few symbols map to >1 Ensembl ID: keep the smallest p per group
    df = df.sort_values("pvalue").drop_duplicates(["group", "gene"])
    return df


def fred_gene_lists(fred_dir: Path, df: pd.DataFrame, contrast: str,
                    labels: list[str], alpha: float) -> dict[str, list[str]]:
    """strict  = Frederick's replicated.tsv (FDR in both cohorts, same direction)
    relaxed = Discovery FDR < alpha and same sign in Replication (his DE-pool rule)
    Genes whose direction disagrees between labels are dropped."""
    rep = pd.read_csv(fred_dir / "replicated.tsv", sep="\t")
    rep = rep[(rep.contrast == contrast) & rep.label_code.isin(labels)]
    strict_dir = rep.groupby("symbol").direction.agg(set)

    w = df.pivot_table(index=["gene", "label_code"], columns="cohort",
                       values=["log2FC", "padj"])
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w.dropna(subset=["log2FC_Discovery", "log2FC_Replication"])
    hit = w[(w.padj_Discovery < alpha)
            & (np.sign(w.log2FC_Discovery) == np.sign(w.log2FC_Replication))]
    relaxed_dir = (np.sign(hit.log2FC_Discovery).map({1.0: "higher", -1.0: "lower"})
                   .groupby(level="gene").agg(set))

    lists = {}
    for tier, d in (("strict", strict_dir), ("relaxed", relaxed_dir)):
        up = sorted(g for g, s in d.items() if s == {"higher"})
        dn = sorted(g for g, s in d.items() if s == {"lower"})
        lists[f"{tier}_up"], lists[f"{tier}_down"] = up, dn
        lists[f"{tier}_all"] = sorted(up + dn)
    return lists


def gene_lists(t: pd.DataFrame, n_groups: int) -> dict[str, list[str]]:
    lists = {}
    strict = {
        "strict": t[(t.n_sig_up == n_groups) | (t.n_sig_down == n_groups)],
        "relaxed": t[((t.n_sig >= 2) & ((t.n_sig_up == 0) | (t.n_sig_down == 0)))],
    }
    for tier, sub in strict.items():
        up = sub[sub.n_sig_up > 0].index.tolist()
        dn = sub[sub.n_sig_down > 0].index.tolist()
        lists[f"{tier}_up"] = sorted(up)
        lists[f"{tier}_down"] = sorted(dn)
        lists[f"{tier}_all"] = sorted(up + dn)
    return lists


# ----------------------------------------------------------------- gene sets
def read_gmt(path: Path) -> dict[str, set[str]]:
    sets = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            genes = {g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()}
            sets[parts[0]] = genes
    return sets


def get_library(key: str, gmt_dir: Path, offline: bool) -> dict[str, set[str]]:
    name = LIBRARIES[key]
    path = gmt_dir / f"{name}.gmt"
    if not path.exists():
        if offline:
            raise FileNotFoundError(f"{path} missing and --offline set")
        print(f"  downloading {name} from Enrichr ...")
        gmt_dir.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(ENRICHR_URL.format(name), timeout=120) as r:
            path.write_bytes(r.read())
    return read_gmt(path)


def clean_term(term: str) -> str:
    term = re.sub(r"\s*\((GO:\d+)\)", r" [\1]", term)
    term = re.sub(r"\s*R-HSA-\d+$", "", term)
    return term


# ----------------------------------------------------------------- ORA
def ora(genes: list[str], background: set[str], library: dict[str, set[str]],
        min_size: int, max_size: int) -> pd.DataFrame:
    query = set(genes) & background
    N, n = len(background), len(query)
    rows = []
    for term, members in library.items():
        m = members & background
        K = len(m)
        if K < min_size or K > max_size:
            continue
        hits = query & m
        k = len(hits)
        if k == 0:
            continue
        p = hypergeom.sf(k - 1, N, K, n)
        rows.append((term, k, K, n, N, (k / n) / (K / N), p, ";".join(sorted(hits))))
    res = pd.DataFrame(rows, columns=["term", "overlap", "set_size_bg", "n_query",
                                      "n_background", "fold_enrichment", "pvalue",
                                      "genes"])
    if res.empty:
        return res
    # BH over all tested terms (including those with zero overlap, p = 1)
    n_tests = sum(1 for s in library.values()
                  if min_size <= len(s & background) <= max_size)
    res = res.sort_values("pvalue").reset_index(drop=True)
    ranks = np.arange(1, len(res) + 1)
    q = res.pvalue.values * n_tests / ranks
    res["padj"] = np.minimum(1, np.minimum.accumulate(q[::-1])[::-1])
    res["term_clean"] = res.term.map(clean_term)
    return res


# ----------------------------------------------------------------- plots
def dotplot(res: pd.DataFrame, title: str, out: Path, top: int = 15) -> None:
    sub = res.head(top).iloc[::-1]
    if sub.empty:
        return
    fig, ax = plt.subplots(figsize=(8.5, 0.38 * len(sub) + 1.4))
    sc = ax.scatter(sub.fold_enrichment, range(len(sub)),
                    s=30 + 18 * sub.overlap, c=-np.log10(sub.padj),
                    cmap="viridis", edgecolor="k", linewidth=0.4)
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels([t if len(t) < 70 else t[:67] + "..." for t in sub.term_clean],
                       fontsize=8)
    ax.set_xlabel("Fold enrichment (vs tested-gene background)")
    ax.set_title(title, fontsize=10)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label("-log10 FDR")
    for k in sorted({int(sub.overlap.min()), int(sub.overlap.max())}):
        ax.scatter([], [], s=30 + 18 * k, c="grey", label=f"{k} genes")
    ax.legend(loc="lower right", fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def gsea_barplot(res: pd.DataFrame, title: str, out: Path, top: int = 12) -> None:
    sig = res.sort_values("FDR q-val")
    up = sig[sig.NES > 0].head(top)
    dn = sig[sig.NES < 0].head(top)
    sub = pd.concat([dn.iloc[::-1], up.iloc[::-1]])
    if sub.empty:
        return
    fig, ax = plt.subplots(figsize=(8.5, 0.32 * len(sub) + 1.4))
    colors = ["#c0392b" if v > 0 else "#2e6da4" for v in sub.NES]
    ax.barh(range(len(sub)), sub.NES, color=colors)
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels([clean_term(t)[:70] for t in sub.Term], fontsize=8)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("NES (red = up in CD inflamed, blue = down)")
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------- main
def main() -> None:
    here = Path(__file__).resolve().parent
    root = here.parent
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["clawbio", "fred"], default="clawbio",
                    help="clawbio = this repo's DESeq2 run; fred = Frederick's "
                         "Stage 05 limma-voom results")
    ap.add_argument("--de-dir", type=Path, default=None,
                    help="default results_clawbio_deseq2 (clawbio) or "
                         "results/stage_05_donor_de (fred)")
    ap.add_argument("--outdir", type=Path, default=None,
                    help="default results_go_enrichment (clawbio) or "
                         "results_go_enrichment_fred (fred)")
    ap.add_argument("--fred-labels", nargs="+", default=["itga4", "cd163_hi", "cd163_lo"],
                    help="fred only: label codes (fibro has a Replication fit only)")
    ap.add_argument("--gmt-dir", type=Path, default=root / "results_go_enrichment" / "gene_sets",
                    help="folder of cached Enrichr GMTs")
    ap.add_argument("--contrast", default=None,
                    help="default CD_inflamed_vs_Healthy (clawbio) or "
                         "inflamed_vs_healthy (fred)")
    ap.add_argument("--scope", default="combined")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--fdr", type=float, default=0.05, help="enrichment FDR cutoff")
    ap.add_argument("--libraries", nargs="+", default=list(LIBRARIES))
    ap.add_argument("--min-size", type=int, default=10)
    ap.add_argument("--max-size", type=int, default=500)
    ap.add_argument("--keep-artefacts", action="store_true",
                    help="do not remove Ig/ribosomal/MT/REG1A/IL7R/IEG genes")
    ap.add_argument("--keep-ieg", action="store_true",
                    help="remove other artefacts but keep immediate-early genes")
    ap.add_argument("--no-gsea", action="store_true")
    ap.add_argument("--gsea-perm", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--offline", action="store_true",
                    help="fail instead of downloading missing GMTs")
    args = ap.parse_args()

    fred = args.source == "fred"
    if args.contrast is None:
        args.contrast = "inflamed_vs_healthy" if fred else "CD_inflamed_vs_Healthy"
    if args.de_dir is None:
        args.de_dir = root / ("results/stage_05_donor_de" if fred else "results_clawbio_deseq2")
    if args.outdir is None:
        args.outdir = root / ("results_go_enrichment_fred" if fred else "results_go_enrichment")
    out = args.outdir
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    gmt_dir = args.gmt_dir

    print(f"Loading DE results ({args.source}) ...")
    if fred:
        df = load_fred(args.de_dir, args.contrast, args.fred_labels)
        args.design = (f"Frederick Stage 05 limma-voom, {args.contrast}, labels "
                       f"{', '.join(FRED_LABELS.get(l, l) for l in args.fred_labels)}; "
                       "Discovery and Replication fitted separately")
        args.strict_def = ("strict = replicated.tsv (FDR < 0.05 in both cohorts, same "
                           "direction); relaxed = Discovery FDR < 0.05 and same sign in "
                           "Replication; genes discordant between labels dropped")
    else:
        df = load_results(args.de_dir / "all_results_long.csv.gz", args.contrast, args.scope)
        args.design = (f"ClawBio PyDESeq2, {args.contrast}, {args.scope} scope, "
                       "4 primary groups")
        args.strict_def = ("strict = padj < alpha in all 4 groups, same sign; relaxed = "
                           "padj < alpha in >= 2 groups, same sign")
    t = per_gene_table(df, args.alpha)
    t["artefact_class"] = flag_artefacts(t.index, args.keep_ieg)
    n_groups = df.group.nunique()

    background_all = set(t.index.str.upper())
    if args.keep_artefacts:
        removed = pd.Index([])
    else:
        removed = t.index[t.artefact_class != ""]
    t_clean = t.drop(index=removed)
    background = set(t_clean.index.str.upper())
    t.to_csv(out / "tables" / "gene_table.csv")

    if fred:
        lists = fred_gene_lists(args.de_dir, df, args.contrast, args.fred_labels, args.alpha)
    else:
        lists = gene_lists(t, n_groups)
    lists_clean = {k: [g for g in v if g not in set(removed)] for k, v in lists.items()}
    every = set(lists["relaxed_all"]) | set(lists["strict_all"])
    removed_in_lists = sorted(every & set(removed))
    with open(out / "tables" / "gene_lists.txt", "w") as fh:
        for k, v in lists_clean.items():
            fh.write(f"{k}\t{len(v)}\t{','.join(v)}\n")
    pd.DataFrame({"gene": removed_in_lists,
                  "artefact_class": t.loc[removed_in_lists, "artefact_class"].values,
                  "in_strict": [g in lists["strict_all"] for g in removed_in_lists]}
                 ).to_csv(out / "tables" / "artefacts_removed_from_lists.csv", index=False)

    print(f"  groups: {n_groups}, background {len(background)} genes "
          f"({len(background_all) - len(background)} artefact genes removed)")
    for k, v in lists_clean.items():
        print(f"  {k}: {len(v)}")

    libs = {}
    for key in args.libraries:
        libs[key] = {term: {g for g in genes}
                     for term, genes in get_library(key, gmt_dir, args.offline).items()}
        print(f"  {key}: {len(libs[key])} sets")

    # ---------------- ORA
    print("Running over-representation analysis ...")
    all_ora = []
    for lname, genes in lists_clean.items():
        genes_u = [g.upper() for g in genes]
        for key, lib in libs.items():
            res = ora(genes_u, background, lib, args.min_size, args.max_size)
            if res.empty:
                continue
            res.insert(0, "library", key)
            res.insert(0, "gene_list", lname)
            all_ora.append(res)
            res.to_csv(out / "tables" / f"ora_{lname}_{key}.csv", index=False)
            sig = res[res.padj < args.fdr]
            if not sig.empty and lname.split("_")[1] in ("up", "down"):
                dotplot(sig, f"{key}: {lname} ({len(genes)} genes)",
                        out / "plots" / f"ora_{lname}_{key}.png")
    ora_all = pd.concat(all_ora, ignore_index=True) if all_ora else pd.DataFrame()
    ora_all.to_csv(out / "tables" / "ora_all.csv", index=False)

    # ---------------- prerank GSEA
    gsea_all = pd.DataFrame()
    if not args.no_gsea:
        import gseapy as gp
        print("Running preranked GSEA on Stouffer z ...")
        rnk = t_clean[t_clean.n_tested >= 2]["stouffer_z"].dropna()
        rnk.index = rnk.index.str.upper()
        rnk = rnk[~rnk.index.duplicated()].sort_values(ascending=False)
        rnk.to_csv(out / "tables" / "prerank_stouffer_z.rnk", sep="\t", header=False)
        parts = []
        for key in [k for k in ("GO_BP", "Reactome", "Hallmark", "KEGG") if k in libs]:
            gs = {k: sorted(v) for k, v in libs[key].items()}
            pre = gp.prerank(rnk=rnk, gene_sets=gs, min_size=15, max_size=args.max_size,
                             permutation_num=args.gsea_perm, threads=args.threads,
                             seed=42, outdir=None, verbose=False)
            r = pre.res2d.copy()
            for c in ("NES", "ES", "NOM p-val", "FDR q-val", "FWER p-val"):
                r[c] = pd.to_numeric(r[c], errors="coerce")
            r.insert(0, "library", key)
            r = r.sort_values(["FDR q-val", "NES"], key=None)
            r.to_csv(out / "tables" / f"gsea_prerank_{key}.csv", index=False)
            gsea_barplot(r, f"Preranked GSEA ({key}), Stouffer z across {n_groups} fits",
                         out / "plots" / f"gsea_prerank_{key}.png")
            parts.append(r)
            print(f"  {key}: {(r['FDR q-val'] < 0.05).sum()} sets FDR<0.05")
        gsea_all = pd.concat(parts, ignore_index=True)

    write_summary(out, args, t, lists_clean, removed_in_lists, ora_all, gsea_all,
                  len(background))
    print(f"Done. Outputs in {out}")


def write_summary(out, args, t, lists, removed, ora_all, gsea_all, n_bg) -> None:
    L = []
    L.append(f"# GO / pathway enrichment: {args.design}\n")
    L.append(f"- Gene lists: {args.strict_def}.")
    L.append(f"- Background: {n_bg} genes tested in at least one of these models.")
    L.append(f"- DE significance: padj < {args.alpha}; enrichment FDR < {args.fdr} "
             f"(one-sided hypergeometric, BH per library and gene list); "
             f"set size {args.min_size}-{args.max_size} after intersecting with background.")
    L.append("- Artefact filter: " + ("OFF" if args.keep_artefacts else
             "ON (Ig, ribosomal, MT-, REG1A/REG ambient, IL7R"
             + (")" if args.keep_ieg else ", immediate-early FOS/JUN/IER2/EGR1...)")))
    if removed:
        L.append(f"- Removed from gene lists: {', '.join(removed)}")
    L.append("\n## Gene lists\n")
    L.append("| list | n |\n|---|---|")
    for k, v in lists.items():
        L.append(f"| {k} | {len(v)} |")
    if not ora_all.empty:
        for lname in ("strict_up", "strict_down", "relaxed_up", "relaxed_down"):
            L.append(f"\n## ORA: {lname} ({len(lists[lname])} genes)\n")
            sub = ora_all[(ora_all.gene_list == lname) & (ora_all.padj < args.fdr)]
            if sub.empty:
                L.append("No terms at FDR < cutoff.")
                continue
            for key in sub.library.unique():
                s = sub[sub.library == key].head(8)
                L.append(f"**{key}**\n")
                L.append("| term | overlap/size | fold | FDR | genes |\n|---|---|---|---|---|")
                for _, r in s.iterrows():
                    g = r.genes.split(";")
                    gs = ", ".join(g[:12]) + (f" (+{len(g) - 12})" if len(g) > 12 else "")
                    L.append(f"| {r.term_clean} | {r.overlap}/{r.set_size_bg} | "
                             f"{r.fold_enrichment:.1f} | {r.padj:.1e} | {gs} |")
                L.append("")
    if not gsea_all.empty:
        L.append("\n## Preranked GSEA (Stouffer z across fits, genes tested in >= 2 fits)\n")
        for key in gsea_all.library.unique():
            s = gsea_all[(gsea_all.library == key) & (gsea_all["FDR q-val"] < 0.05)]
            for direction, ss in (("up", s[s.NES > 0]), ("down", s[s.NES < 0])):
                ss = ss.sort_values("NES", ascending=direction == "down").head(8)
                if ss.empty:
                    continue
                L.append(f"**{key}, {direction} in CD inflamed**\n")
                L.append("| term | NES | FDR | leading edge (first 10) |\n|---|---|---|---|")
                for _, r in ss.iterrows():
                    le = str(r.Lead_genes).split(";")[:10]
                    L.append(f"| {clean_term(r.Term)} | {r.NES:.2f} | "
                             f"{r['FDR q-val']:.1e} | {', '.join(le)} |")
                L.append("")
    (out / "SUMMARY.md").write_text("\n".join(L), encoding="utf-8")


if __name__ == "__main__":
    main()
