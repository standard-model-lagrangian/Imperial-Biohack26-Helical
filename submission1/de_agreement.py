"""Direction agreement across every scRNA DE result we hold, for Leif's 39 genes that are in submission 1.
Contrast: inflamed CD vs healthy. Run from the repo root after build_submission1.py:
    uv run --no-project --with pandas python -I submission1/de_agreement.py
Sources: Stage 05 limma-voom (Discovery, Replication; nine technical sensitivities; shared chip-lot fit),
Szonja PyDESeq2 (combined fit, seven groups), Leif PyDESeq2 (combined fit, split-half stability),
Krzak 2026 per-cell MAST (both cohorts), Stage 03 cell-level Wilcoxon (within-cluster, top markers only).
"""
import io
import subprocess

import numpy as np
import pandas as pd

LEIF, SZONJA = "2033d2c871e54c73379efedf7f18898a4678cff1", "63f69e565926d2b1c437910f260455014bc96d6f"
LAB = {"fibro": "FIB", "cd163_hi": "CD163hi", "cd163_lo": "CD163lo", "itga4": "ITGA4"}
SZ_LAB = {"Fibroblasts": "FIB", "Macrophages CD163-hi": "CD163hi", "Macrophages CD163-lo": "CD163lo", "Macrophages ITGA4+": "ITGA4",
          "Macrophages_all": "MAC_all", "Monocytes_all": "MONO_all", "Myeloid_all": "MYEL_all"}
LF_LAB = {"fibroblast": "FIB", "mac_CD163hi": "CD163hi", "mac_CD163lo": "CD163lo", "mac_ITGA4": "ITGA4", "macrophage": "MAC_all", "fib": "FIB"}


def git_csv(commit, path, **kw):
    raw = subprocess.run(["git", "show", f"{commit}:{path}"], check=True, capture_output=True).stdout
    return pd.read_csv(io.BytesIO(raw), compression="gzip" if path.endswith(".gz") else None, **kw)


sub = pd.read_csv("submission1/submission1_evidence.tsv", sep="\t", index_col=0)
genes = sub[sub.leif39].set_index("symbol")
ids = dict(zip(genes.index, sub[sub.leif39].index))
rows = []  # gene, source, label, lfc, significant

gl = pd.read_csv("results/de_pool/gene_label_evidence.tsv.gz", sep="\t")
gl = gl[gl.gene_id.isin(ids.values())]
for r in gl.itertuples():
    if r.specification == "primary" or (r.label_code == "fibro" and r.specification == "released20"):
        for coh in ["Discovery", "Replication"]:
            l, q = getattr(r, f"log2FC_{coh}"), getattr(r, f"q_family_{coh}")
            if pd.notna(l):
                rows.append((r.symbol, f"S05 limma {coh[:4]}" + ("" if r.specification == "primary" else " (fib alt)"), LAB[r.label_code], l, q < 0.05))
sens = pd.read_csv("results/de_pool/pair_sensitivities.tsv.gz", sep="\t")
sens = sens[sens.gene_id.isin(ids.values())]
chip = pd.read_csv("results/shared_chip_lot/effects.tsv.gz", sep="\t")
chip = chip[chip.gene_id.isin(ids.values())]
for r in chip.itertuples():
    rows.append(({v: k for k, v in ids.items()}[r.gene_id], f"S05 chip-lot {r.cohort[:4]}", LAB[r.label_code], r.log2FC, r.q_family < 0.05))

sz = git_csv(SZONJA, "results_clawbio_deseq2/gene_summary_CD_inflamed_vs_Healthy_combined.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")
for g, gid in ids.items():
    if gid in sz.index:
        for grp, lab in SZ_LAB.items():
            l, p = sz.loc[gid, f"log2FC__{grp}"], sz.loc[gid, f"padj__{grp}"]
            if pd.notna(l):
                rows.append((g, "Szonja PyDESeq2", lab, l, pd.notna(p) and p < 0.05))

m = git_csv(LEIF, "results/master_candidates.tsv.gz", sep="\t", low_memory=False).set_index("symbol")
for g in ids:
    for tok in str(m.loc[g, "our_de_where"]).split(";"):
        if ":" in tok:
            k, v = tok.split(":")
            rows.append((g, "Leif PyDESeq2", LF_LAB[k.strip("+-?")], float(v), not k.endswith("?")))
    for tok in str(m.loc[g, "paper_de_where"]).split(";"):
        if tok and tok != "nan":
            rows.append((g, "Krzak MAST (replicated)", LF_LAB.get(tok[1:].replace("mac_CD163", "mac_CD163"), tok[1:]), 1.0 if tok[0] == "+" else -1.0, True))
pap = pd.read_csv("results/DE_donor_vs_paper.tsv", sep="\t")
pap = pap[pap.gene_id.isin(ids.values())]
for r in pap.itertuples():
    for coh, fc, q in [("Disc", r.paperFCD, r.paperQD), ("Repl", r.paperFCR, r.paperQR)]:
        if pd.notna(fc):
            rows.append((r.symbol, f"Krzak MAST {coh}", LAB[r.label_code], fc, pd.notna(q) and q < 0.05))

D = pd.DataFrame(rows, columns=["gene", "source", "label", "lfc", "sig"])
D["sign"] = np.sign(D.lfc).astype(int)

out = []
for g, d in D.groupby("gene"):
    s = d[d.sig]
    labels_up = sorted(set(s[s.sign > 0].label)); labels_dn = sorted(set(s[s.sign < 0].label))
    same_label_conflict = sorted(lab for lab in set(labels_up) & set(labels_dn))
    gid = ids[g]
    ss = sens[sens.gene_id == gid]
    n_flip = int((~ss.status.isin(["same_direction", "same_direction_both_fdr", "unknown"])).sum())
    n_unknown = int((ss.status == "unknown").sum())
    cohort_conflict = []
    for (src, lab), x in d[d.source.str.startswith(("S05 limma", "Krzak MAST D", "Krzak MAST R"))].assign(src=lambda x: x.source.str.split().str[0]).groupby(["src", "label"]):
        if x.sign.nunique() > 1 and x.sig.any():
            cohort_conflict.append(f"{src}:{lab}")
    out.append({"gene": g, "rank": int(genes.loc[g, "rank"]), "consensus": genes.loc[g, "consensus"], "sig_up_labels": ",".join(labels_up),
                "sig_down_labels": ",".join(labels_dn), "same_label_sign_conflict": ",".join(same_label_conflict),
                "cohort_sign_conflict": ",".join(cohort_conflict), "n_sig_results": int(d.sig.sum()), "n_results": len(d),
                "s05_sensitivity_direction_flips": n_flip, "s05_sensitivity_not_estimable": n_unknown, "n_sensitivity_rows": len(ss)})
O = pd.DataFrame(out).sort_values("rank")
O.to_csv("submission1/de_agreement_leif14.tsv", sep="\t", index=False)
D.sort_values(["gene", "label", "source"]).to_csv("submission1/de_agreement_leif14_long.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(O.to_string(index=False))
print("\nsensitivity statuses:", sens.status.value_counts().to_dict())
