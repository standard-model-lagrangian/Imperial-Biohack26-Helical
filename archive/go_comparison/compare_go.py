#!/usr/bin/env python
"""
Compare two go_enrichment.py runs (default: ClawBio DESeq2 vs Frederick's
Stage 05 limma-voom) and write results/go_comparison/.

    .venv-atlas\\Scripts\\python.exe clawbio_deseq2\\compare_go.py
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

LIBS = ["GO_BP", "Reactome", "Hallmark", "KEGG"]
LISTS = ["strict_up", "strict_down", "relaxed_up", "relaxed_down"]


def read_lists(p: Path) -> dict[str, set[str]]:
    out = {}
    for line in p.read_text().splitlines():
        k, _, genes = line.split("\t")
        out[k] = set(genes.split(",")) if genes else set()
    return out


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", type=Path, default=root / "results_go_enrichment",
                    help="run A (full output folder)")
    ap.add_argument("--b", type=Path, default=root / "results_go_enrichment_fred")
    ap.add_argument("--name-a", default="Szonja (ClawBio DESeq2)")
    ap.add_argument("--name-b", default="Frederick (limma-voom)")
    ap.add_argument("--outdir", type=Path, default=root / "results" / "go_comparison")
    ap.add_argument("--fdr", type=float, default=0.05)
    args = ap.parse_args()
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    A, B = "A", "B"

    # ---------------- gene lists
    la, lb = read_lists(args.a / "tables/gene_lists.txt"), read_lists(args.b / "tables/gene_lists.txt")
    bga = set(pd.read_csv(args.a / "tables/gene_table.csv", usecols=[0]).iloc[:, 0])
    bgb = set(pd.read_csv(args.b / "tables/gene_table.csv", usecols=[0]).iloc[:, 0])
    bg = bga & bgb
    grows = []
    for ka in LISTS:
        for kb in LISTS:
            if ka.split("_")[1] != kb.split("_")[1]:
                continue
            a, b = la[ka] & bg, lb[kb] & bg
            inter = a & b
            grows.append(dict(list_A=ka, list_B=kb, n_A=len(a), n_B=len(b),
                              overlap=len(inter),
                              jaccard=len(inter) / max(1, len(a | b)),
                              pct_A_in_B=100 * len(inter) / max(1, len(a)),
                              shared_genes=",".join(sorted(inter))))
    # opposite-direction conflicts
    conflicts = sorted((la["relaxed_up"] & lb["relaxed_down"]) | (la["relaxed_down"] & lb["relaxed_up"]))
    gl = pd.DataFrame(grows)
    gl.to_csv(out / "gene_list_overlap.csv", index=False)

    # ---------------- terms
    oa = pd.read_csv(args.a / "tables/ora_all.csv")
    ob = pd.read_csv(args.b / "tables/ora_all.csv")
    trows = []
    for lst in LISTS:
        for lib in LIBS:
            a = oa[(oa.gene_list == lst) & (oa.library == lib)].set_index("term")
            b = ob[(ob.gene_list == lst) & (ob.library == lib)].set_index("term")
            terms = a.index.union(b.index)
            m = pd.DataFrame(index=terms)
            m["padj_A"] = a.padj.reindex(terms).fillna(1.0)
            m["padj_B"] = b.padj.reindex(terms).fillna(1.0)
            m = m[(m.padj_A < args.fdr) | (m.padj_B < args.fdr)]
            m["status"] = np.select([(m.padj_A < args.fdr) & (m.padj_B < args.fdr),
                                     m.padj_A < args.fdr], ["shared", "A_only"], "B_only")
            m["genes_A"] = a.genes.reindex(m.index)
            m["genes_B"] = b.genes.reindex(m.index)
            m["term_clean"] = a.term_clean.reindex(m.index).fillna(b.term_clean.reindex(m.index))
            m.insert(0, "library", lib)
            m.insert(0, "gene_list", lst)
            trows.append(m.reset_index(names="term"))
    tt = pd.concat(trows, ignore_index=True).sort_values(
        ["gene_list", "library", "status", "padj_A"])
    tt.to_csv(out / "term_comparison.csv", index=False)

    # GSEA NES agreement
    grow = []
    for lib in LIBS:
        ga = pd.read_csv(args.a / f"tables/gsea_prerank_{lib}.csv").set_index("Term")
        gb = pd.read_csv(args.b / f"tables/gsea_prerank_{lib}.csv").set_index("Term")
        j = ga[["NES", "FDR q-val"]].join(gb[["NES", "FDR q-val"]], lsuffix="_A", rsuffix="_B",
                                          how="inner")
        j.insert(0, "library", lib)
        grow.append(j.reset_index())
    gs = pd.concat(grow, ignore_index=True)
    gs.to_csv(out / "gsea_nes_comparison.csv", index=False)

    # ---------------- plots
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
    ax = axes[0]
    for lst, mk, col in (("strict_up", "o", "#c0392b"), ("relaxed_up", "^", "#e67e22")):
        s = tt[(tt.gene_list == lst) & (tt.library.isin(["GO_BP", "Reactome", "Hallmark", "KEGG"]))]
        ax.scatter(-np.log10(s.padj_A), -np.log10(s.padj_B), s=14, alpha=0.6,
                   marker=mk, color=col, label=f"{lst} ({len(s)} terms)")
    lim = max(ax.get_xlim()[1], ax.get_ylim()[1])
    ax.plot([0, lim], [0, lim], "k:", lw=0.7)
    ax.axhline(-np.log10(args.fdr), color="grey", lw=0.5)
    ax.axvline(-np.log10(args.fdr), color="grey", lw=0.5)
    s = tt[(tt.gene_list == "strict_up") & (tt.status == "shared")].copy()
    s["score"] = -np.log10(s.padj_A) - np.log10(s.padj_B)
    for _, r in s.nlargest(8, "score").iterrows():
        ax.annotate(r.term_clean.split(" [")[0][:38], (-np.log10(r.padj_A), -np.log10(r.padj_B)),
                    fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xscale("symlog", linthresh=2)
    ax.set_yscale("symlog", linthresh=2)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.set_xlabel(f"-log10 FDR, {args.name_a}")
    ax.set_ylabel(f"-log10 FDR, {args.name_b}")
    ax.set_title("ORA terms significant in either run (up lists)", fontsize=10)
    ax.legend(fontsize=8, frameon=False)

    ax = axes[1]
    for lib, col in zip(LIBS, ["#1b9e77", "#d95f02", "#7570b3", "#e7298a"]):
        g = gs[gs.library == lib]
        rho = g[["NES_A", "NES_B"]].corr(method="spearman").iloc[0, 1]
        ax.scatter(g.NES_A, g.NES_B, s=6, alpha=0.35, color=col, label=f"{lib} (rho={rho:.2f})")
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel(f"NES, {args.name_a}")
    ax.set_ylabel(f"NES, {args.name_b}")
    ax.set_title("Preranked GSEA: all gene sets tested in both", fontsize=10)
    ax.legend(fontsize=8, frameon=False, markerscale=2)
    fig.tight_layout()
    fig.savefig(out / "go_comparison_scatter.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---------------- summary
    L = [f"# GO comparison: {args.name_a} vs {args.name_b}\n",
         "A = `results/go_enrichment` (ClawBio PyDESeq2, combined Discovery+Replication model, "
         "4 groups incl. fibroblasts; strict = FDR<0.05 in all 4 groups, relaxed = in >=2).",
         "B = `results/go_enrichment_fred` (limma-voom, cohorts fitted separately, 3 macrophage "
         "labels; strict = replicated in both cohorts in any label, relaxed = Discovery FDR "
         "plus same sign in Replication).",
         "Both use the same gene sets, artefact filter and tested-gene background. Gene "
         f"overlaps are computed on the {len(bg)} genes tested in both.\n",
         "## Gene lists\n",
         "| A list | B list | n A | n B | overlap | Jaccard | % of A in B |",
         "|---|---|---|---|---|---|---|"]
    for _, r in gl.iterrows():
        L.append(f"| {r.list_A} | {r.list_B} | {r.n_A} | {r.n_B} | {r.overlap} | "
                 f"{r.jaccard:.2f} | {r.pct_A_in_B:.0f}% |")
    L.append(f"\nGenes going opposite ways (relaxed lists): {len(conflicts)}"
             + (f" ({', '.join(conflicts[:20])})" if conflicts else ""))
    su = gl[(gl.list_A == "strict_up") & (gl.list_B == "strict_up")].iloc[0]
    L.append(f"\nStrict-up genes in both: {su.shared_genes.replace(',', ', ')}\n")

    L.append("## Significant ORA terms (FDR < 0.05)\n")
    L.append("| gene list | library | shared | A only | B only |\n|---|---|---|---|---|")
    for (lst, lib), g in tt.groupby(["gene_list", "library"], sort=False):
        c = g.status.value_counts()
        L.append(f"| {lst} | {lib} | {c.get('shared', 0)} | {c.get('A_only', 0)} | {c.get('B_only', 0)} |")

    for lst in ("strict_up", "relaxed_up"):
        L.append(f"\n### {lst}: top shared terms\n")
        L.append("| library | term | FDR A | FDR B |\n|---|---|---|---|")
        s = tt[(tt.gene_list == lst) & (tt.status == "shared")].copy()
        s["score"] = np.log10(s.padj_A) + np.log10(s.padj_B)
        for _, r in s.nsmallest(15, "score").iterrows():
            L.append(f"| {r.library} | {r.term_clean} | {r.padj_A:.1e} | {r.padj_B:.1e} |")
        for st, nm in (("A_only", args.name_a), ("B_only", args.name_b)):
            col = "padj_A" if st == "A_only" else "padj_B"
            s2 = tt[(tt.gene_list == lst) & (tt.status == st)].nsmallest(8, col)
            L.append(f"\n**{lst}, only in {nm}:** "
                     + "; ".join(f"{r.term_clean} ({r.library}, {r[col]:.0e})"
                                 for _, r in s2.iterrows()))

    L.append("\n## Preranked GSEA agreement (all sets tested in both)\n")
    L.append("| library | sets | Spearman NES | same sign | both FDR<0.05 same sign |\n|---|---|---|---|---|")
    for lib in LIBS:
        g = gs[gs.library == lib]
        rho = g[["NES_A", "NES_B"]].corr(method="spearman").iloc[0, 1]
        same = (np.sign(g.NES_A) == np.sign(g.NES_B)).mean() * 100
        both = ((g["FDR q-val_A"] < 0.05) & (g["FDR q-val_B"] < 0.05)
                & (np.sign(g.NES_A) == np.sign(g.NES_B))).sum()
        L.append(f"| {lib} | {len(g)} | {rho:.2f} | {same:.0f}% | {both} |")
    (out / "SUMMARY.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "SUMMARY.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
