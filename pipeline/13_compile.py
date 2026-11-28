"""One row per gene, one membership column per candidate list, plus cell-type scope. No ranking. Usage: 13_compile.py <pseudobulk.h5ad> <work_dir>"""
import sys
from itertools import combinations

import anndata as ad
import numpy as np
import pandas as pd

pb = ad.read_h5ad(sys.argv[1])
R = sys.argv[2]
T = f"{R}/tables"
o = pb.obs
MAC = ["Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+"]
grp = o["category"].astype(str).copy()
grp[o.label == "Fibroblasts"] = "FIB"
grp[o.label.isin(MAC)] = "MAC"
grp[o.label.astype(str).str.startswith("Monocytes")] = "MONO"
def cpm_table(mask):
    t = {}
    for g in sorted(grp.unique()):
        v = np.asarray(pb.X[(grp == g).values & mask].sum(0)).ravel()
        t[g] = v / v.sum() * 1e6
    t = pd.DataFrame(t, index=pb.var["gene_ids"].values)
    return t[~t.index.duplicated()]
cpm = cpm_table(np.ones(pb.n_obs, dtype=bool))          # all conditions pooled
cpm_inf = cpm_table((o.condition == "CD_inflamed").values)   # inflamed only: cytokines are induced there
FOCUS = ["FIB", "MAC", "MONO"]

neg = pd.read_csv(f"{T}/negatives.tsv", sep="\t").drop_duplicates("ensembl_id").set_index("ensembl_id")
sym2ens = {s: e for e, s in zip(pb.var["gene_ids"].values, pb.var_names)}
m = pd.DataFrame(index=pb.var["gene_ids"].values)
m = m[~m.index.duplicated()]
m["symbol"] = pd.Series(pb.var_names.values, index=pb.var["gene_ids"].values)[~pb.var["gene_ids"].duplicated().values]
m["neg_hard"] = m.index.map(neg.hard_categories).fillna("")
m["neg_soft"] = m.index.map(neg.soft_flags).fillna("")

# ---- scope: does the gene relate to fibroblasts, macrophages or monocytes? ----
foc = np.maximum(cpm[FOCUS].max(axis=1), cpm_inf[FOCUS].max(axis=1))
oth = np.maximum(cpm.drop(columns=FOCUS).max(axis=1), cpm_inf.drop(columns=FOCUS).max(axis=1))
m["focus_cpm_max"] = foc.round(1)
m["focus_best"] = cpm[FOCUS].idxmax(axis=1)
m["other_lineage_cpm_max"] = oth.round(1)
m["other_lineage_top"] = cpm.drop(columns=FOCUS).idxmax(axis=1)
m["focus_share"] = (foc / (foc + oth).clip(lower=1e-9)).round(2)
# expressed in a focus cell type: clearly present (>= 10 CPM), or low but not dwarfed by another lineage
# expressed in a focus cell type: at least 3 CPM there, and at least a quarter of the level in the highest other lineage.
# The ratio guards against stray RNA and mislabelled cells (an epithelial gene at 20 CPM in "fibroblasts" is not a fibroblast gene).
m["in_focus_cells"] = (foc >= 3) & (foc >= 0.25 * oth)

# ---- L1 clinical ----
cl = pd.read_csv(f"{T}/crohns_clinical_targets.tsv", sep="\t")
cl["ens"] = cl.ensembl_id.where(cl.ensembl_id.notna() & (cl.ensembl_id != ""), cl.symbol.map(sym2ens))
cl = cl.dropna(subset=["ens"]).drop_duplicates("ens").set_index("ens")
m["L1_clinical_crohns"] = m.index.isin(cl.index)
for c in ("verdict", "max_phase_crohns", "drugs", "actions"):
    m["clin_" + c] = m.index.map(cl[c]).fillna("")
# ---- L2-L4 Open Targets ----
ot = pd.read_csv(f"{T}/candidates_open_targets.tsv", sep="\t", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
pc = ot[ot.biotype == "protein_coding"]
top = pd.to_numeric(pc.cd_overall, errors="coerce").dropna().sort_values(ascending=False)
m["ot_cd_overall"] = m.index.map(top).round(3)
m["ot_cd_rank"] = m.index.map(pd.Series(range(1, len(top) + 1), index=top.index))
m["L2_ot_top500_cd"] = m.ot_cd_rank <= 500
ca = pd.read_csv(f"{T}/causal_evidence.tsv", sep="\t", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
m["gwas_cd_score"] = m.index.map(ca["cd__gwas_credible_sets"])
m["L3_gwas_cd"] = m.gwas_cd_score.fillna(0) > 0
rare = ca[[c for c in ca if any(c.endswith("__" + s) for s in ("eva", "gene_burden", "genomics_england", "orphanet", "clingen", "gene2phenotype", "uniprot_literature", "uniprot_variants"))]].max(axis=1)
m["L4_rare_variant"] = m.index.map(rare).fillna(0) > 0
# ---- L5 mouse ----
mcols = [c for c in ca if c.startswith("mouse_") and not c.endswith("_alleles")]
m["L5_mouse"] = m.index.isin(ca.index[ca[mcols].notna().any(axis=1)])
m["mouse_direction"] = np.where(m.index.map(ca["mouse_colitis_decreased_on_mutation"]).notna(), "mutation protects (gene drives disease)",
                        np.where(m.index.map(ca[["mouse_colitis_increased_on_mutation", "mouse_spontaneous_gut_inflammation"]].notna().any(axis=1)).fillna(False).astype(bool),
                                 "mutation worsens (gene is protective)", ""))
# ---- L6 effector genes ----
eff = [x.strip() for x in open(f"{T}/krzak2026_ibd_effector_genes.tsv") if x.strip() and not x.startswith("#")][1:]
m["L6_effector45"] = m.symbol.isin(eff)
# ---- L7 paper DE (granular, replicated) ----
kz = pd.read_csv(f"{T}/krzak2026_de_evidence.tsv", sep="\t").set_index("symbol")
rc = [c for c in kz if c.endswith("_replicated_lfc")]
def gran(row):
    return ";".join(f"{'+' if row[c] > 0 else '-'}{c[6:-15]}" for c in rc if pd.notna(row[c]))
kz["where"] = kz.apply(gran, axis=1)
m["paper_de_where"] = m.symbol.map(kz["where"]).fillna("")
m["L7_paper_de"] = m.paper_de_where != ""
# ---- L8 our DE (granular) ----
runs = f"{R}/results/rigor/runs"
ours = {}
for g in ("fibroblast", "macrophage", "mac_CD163lo", "mac_CD163hi", "mac_ITGA4"):
    d = pd.read_csv(f"{runs}/{g}__full.csv").drop_duplicates("gene").set_index("gene").dropna(subset=["padj"])
    a, b = (pd.read_csv(f"{runs}/{g}__{c}.csv").drop_duplicates("gene").set_index("gene") for c in ("Discovery", "Replication"))
    sig = d[d.padj < 0.05]
    c = sig.index.intersection(a.index).intersection(b.index)
    rep = set(c[(a.pvalue[c] < 0.05) & (b.pvalue[c] < 0.05) & (np.sign(a.log2FoldChange[c]) == np.sign(sig.log2FoldChange[c])) & (np.sign(b.log2FoldChange[c]) == np.sign(sig.log2FoldChange[c]))])
    for gene, lfc in sig.log2FoldChange.items():
        ours.setdefault(gene, []).append(f"{'+' if lfc > 0 else '-'}{g}{'' if gene in rep else '?'}:{lfc:.2f}")
m["our_de_where"] = m.symbol.map({k: ";".join(v) for k, v in ours.items()}).fillna("")
m["L8_our_de"] = m.our_de_where != ""
m["our_de_replicated"] = m.our_de_where.map(lambda s: any(not x.split(":")[0].endswith("?") for x in s.split(";")) if s else False)
m["our_de_max_abs_lfc"] = m.our_de_where.map(lambda s: max((abs(float(x.split(":")[1])) for x in s.split(";")), default=np.nan) if s else np.nan)
# ---- L9 specific expression in a focus cell type ----
spec = {}
for f in FOCUS:
    others = cpm.drop(columns=[f] + (["MAC", "MONO"] if f in ("MAC", "MONO") else [])).max(axis=1)
    spec[f] = (cpm[f] >= 20) & (cpm[f] >= 2 * others)
m["focus_specific_in"] = pd.DataFrame(spec).apply(lambda r: ";".join(k for k in FOCUS if r[k]), axis=1)
m["L9_focus_specific"] = m.focus_specific_in != ""

L = [c for c in m if c.startswith("L") and c[1].isdigit()]
m["n_lists"] = m[L].sum(axis=1)
m["prior_lists"] = m[[c for c in L if c[:2] in ("L1", "L2", "L3", "L4", "L5", "L6")]].sum(axis=1)
m["atlas_lists"] = m[[c for c in L if c[:2] in ("L7", "L8", "L9")]].sum(axis=1)
out = m[m.n_lists > 0].sort_values("symbol")
out.to_csv(f"{T}/master_candidates.tsv", sep="\t")

ok = out[out.neg_hard == ""]
print(f"genes on at least one list: {len(out)} ({len(ok)} after removing hard negatives)")
print("\nlist sizes (after hard negatives) and how many are expressed in the three cell types:")
for c in L:
    x = ok[ok[c]]
    print(f"  {c:20s} {len(x):5d} | in focus cells {int(x.in_focus_cells.sum()):5d} ({x.in_focus_cells.mean():.0%})")
de = ok[ok.L8_our_de]
print(f"  our DE detail: any FDR<5% {len(de)}; replicated in both cohorts {int(de.our_de_replicated.sum())}; replicated and above 1.4-fold {int((de.our_de_replicated & (de.our_de_max_abs_lfc > 0.5)).sum())}; replicated and above 2-fold {int((de.our_de_replicated & (de.our_de_max_abs_lfc > 1)).sum())}")
print("\npairwise overlaps:")
print(pd.DataFrame([[int((ok[a] & ok[b]).sum()) for b in L] for a in L], index=[c[:16] for c in L], columns=[c[:2] for c in L]).to_string())
print("\ngenes by number of lists:", ok.n_lists.value_counts().sort_index().to_dict())
both = ok[(ok.prior_lists > 0) & (ok.atlas_lists > 0)]
print(f"prior knowledge only: {int(((ok.prior_lists > 0) & (ok.atlas_lists == 0)).sum())} | atlas only: {int(((ok.prior_lists == 0) & (ok.atlas_lists > 0)).sum())} | both: {len(both)}")
print(f"both, and expressed in focus cells: {int(both.in_focus_cells.sum())}")
t5 = ok[ok.L2_ot_top500_cd]
print(f"\nOpen Targets top 500: {len(t5)} in atlas; in focus cells {int(t5.in_focus_cells.sum())}; also clinical {int(t5.L1_clinical_crohns.sum())}, GWAS {int(t5.L3_gwas_cd.sum())}, mouse {int(t5.L5_mouse.sum())}, "
      f"effector {int(t5.L6_effector45.sum())}, paper DE {int(t5.L7_paper_de.sum())}, our DE {int(t5.L8_our_de.sum())}, focus-specific {int(t5.L9_focus_specific.sum())}, any atlas list {int((t5.atlas_lists > 0).sum())}")
drop = ok[(ok.L1_clinical_crohns | ok.L6_effector45) & ~ok.in_focus_cells]
print(f"\nclinical or effector genes NOT expressed in the three cell types ({len(drop)}):")
print("  " + ", ".join(f"{r.symbol}[{r.focus_cpm_max:g} vs {r.other_lineage_top} {r.other_lineage_cpm_max:g}]" for r in drop.sort_values("other_lineage_cpm_max", ascending=False).itertuples()))
print("\nscope check on familiar genes:")
for s in ("TNF", "IL23A", "IL12B", "IL6", "IL1B", "OSM", "OSMR", "TNFSF15", "ITGA4", "ITGB7", "JAK1", "IL23R", "S1PR1", "MADCAM1", "NOD2", "IL10", "FUT2", "HNF4A", "CD3E", "IL17A", "IL2RA", "CCR9"):
    r = m[m.symbol == s]
    if len(r):
        r = r.iloc[0]
        print(f"  {s:8s} in_focus={str(bool(r.in_focus_cells)):5s} focus {r.focus_cpm_max:7.1f} ({r.focus_best}) | other {r.other_lineage_cpm_max:7.1f} ({r.other_lineage_top}) | lists {[c[:2] for c in L if r[c]]}")
