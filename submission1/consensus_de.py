"""Consensus DE per gene: Stage 05 limma-voom (Discovery and Replication fitted separately) x Szonja's
PyDESeq2 screen (combined fit, plus Discovery/Replication replication call), inflamed CD vs healthy.

Classes (first match):
  A_both_replicated        same direction in both analyses; Stage 05 FDR in both cohorts (or fibroblast support
                           under both alternative specifications) and PyDESeq2 replicated across cohorts
  B_both_significant       same direction in both analyses, weaker replication
  C_stage05_only           Stage 05 direction call, PyDESeq2 not significant in any primary label
  D_pydeseq2_breadth_only  PyDESeq2 significant (same sign) in >=2 primary labels, absent from Stage 05
  E_pydeseq2_single_group  PyDESeq2 significant in one primary label only
  X_conflict_or_mixed      the analyses disagree, or a gene changes in both directions
  Z_none                   no DE call

Usage (from the repo root): consensus_de.py <szonja_gene_summary.csv> <out.tsv>
"""
import sys

import numpy as np
import pandas as pd

PRIMARY = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+"]


def build(sz: pd.DataFrame, repo: str = ".") -> pd.DataFrame:
    gi = pd.read_csv(f"{repo}/results/de_pool/gene_index.tsv.gz", sep="\t").set_index("gene_id")
    gl = pd.read_csv(f"{repo}/results/de_pool/gene_label_evidence.tsv.gz", sep="\t")
    prim = gl[(gl.specification == "primary") & gl.discovery_supported].copy()
    prim["lfc"] = prim.log2FC_Discovery
    fib = gl[gl.specification.isin(["released20", "strict10"]) & (gl.label_code == "fibro") & gl.both_supported]
    fib = fib.groupby(["gene_id", "label_code"]).filter(lambda d: d.specification.nunique() == 2)
    fib = fib.assign(lfc=fib[["log2FC_Discovery", "log2FC_Replication"]].mean(axis=1)).drop_duplicates(["gene_id", "label_code"])
    F = pd.concat([prim[["gene_id", "label_code", "lfc"]], fib[["gene_id", "label_code", "lfc"]]])
    F["dir"] = np.sign(F.lfc).astype(int)
    Fg = {g: d for g, d in F.groupby("gene_id")}

    sz = sz.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id").set_index("ensembl_id")
    rows = []
    for gid in set(Fg) | set(sz.index):
        f = Fg.get(gid, F.iloc[0:0])
        r = {"gene_id": gid, "symbol": gi.symbol.get(gid, sz.gene.get(gid) if gid in sz.index else None)}
        r["F_pool"] = bool(gi.primary_discovery_concordant.get(gid, False) or gi.fibro_supported_both_alternative_specs.get(gid, False))
        r["F_both_fdr"] = bool(gi.primary_both_fdr.get(gid, False) or gi.fibro_supported_both_alternative_specs.get(gid, False))
        r["F_up_labels"] = ";".join(sorted(f[f.dir > 0].label_code))
        r["F_down_labels"] = ";".join(sorted(f[f.dir < 0].label_code))
        r["F_max_abs_lfc"] = float(f.lfc.abs().max()) if len(f) else 0.0
        s_up, s_dn, best_abs = [], [], 0.0
        if gid in sz.index:
            s = sz.loc[gid]
            for g in PRIMARY:
                p, l = s.get(f"padj__{g}"), s.get(f"log2FC__{g}")
                if pd.notna(p) and p < 0.05:
                    (s_up if l > 0 else s_dn).append(g)
                    best_abs = max(best_abs, abs(l))
            r["S_rep_up"], r["S_rep_down"] = int(s.n_groups_replicated_up), int(s.n_groups_replicated_down)
            r["S_n_primary_tested"] = int(sum(pd.notna(s.get(f"padj__{g}")) for g in PRIMARY))
        else:
            r["S_rep_up"] = r["S_rep_down"] = r["S_n_primary_tested"] = 0
        r["S_up_groups"], r["S_down_groups"] = ";".join(s_up), ";".join(s_dn)
        r["S_max_abs_lfc_sig"] = best_abs
        fdir = 1 if r["F_up_labels"] and not r["F_down_labels"] else -1 if r["F_down_labels"] and not r["F_up_labels"] else (0 if not len(f) else 2)
        sdir = 1 if s_up and not s_dn else -1 if s_dn and not s_up else (0 if not (s_up or s_dn) else 2)
        agree = fdir in (1, -1) and fdir == sdir
        s_rep = (r["S_rep_up"] if sdir == 1 else r["S_rep_down"] if sdir == -1 else 0) > 0
        if agree and r["F_both_fdr"] and s_rep:
            c = "A_both_replicated"
        elif agree:
            c = "B_both_significant"
        elif fdir in (1, -1) and sdir == 0:
            c = "C_stage05_only"
        elif sdir in (1, -1) and fdir == 0 and len(s_up) + len(s_dn) >= 2:
            c = "D_pydeseq2_breadth_only"
        elif sdir in (1, -1) and fdir == 0:
            c = "E_pydeseq2_single_group"
        elif fdir != 0 or sdir != 0:
            c = "X_conflict_or_mixed"
        else:
            c = "Z_none"
        d = fdir if fdir in (1, -1) else sdir if sdir in (1, -1) else 0
        r["consensus"] = c
        r["consensus_dir"] = "" if c.startswith(("X", "Z")) else ("up" if d == 1 else "down")
        rows.append(r)
    return pd.DataFrame(rows).sort_values(["consensus", "symbol"])


if __name__ == "__main__":
    out = build(pd.read_csv(sys.argv[1]))
    out.to_csv(sys.argv[2], sep="\t", index=False)
    print(out.consensus.value_counts().sort_index().to_string())
