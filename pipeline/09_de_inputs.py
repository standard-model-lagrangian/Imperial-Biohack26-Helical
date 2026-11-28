"""Export pseudobulk inputs for the rigor runs: per-subtype groups, per-cohort splits and permuted labels. Usage: python -I rigor_export.py <pseudobulk.h5ad> <out_dir> <n_perm>"""
import sys
import anndata as ad, numpy as np, pandas as pd
pb = ad.read_h5ad(sys.argv[1]); out = sys.argv[2]; NP = int(sys.argv[3])
o = pb.obs
donors = o.drop_duplicates("individual_id").set_index("individual_id")
MAC = ["Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+"]
MONO = ["Monocytes S100A8/9+", "Monocytes SOD2+"]
G = {"fibroblast": ["Fibroblasts"], "macrophage": MAC, "monocyte": MONO,
     "mac_CD163lo": MAC[:1], "mac_CD163hi": MAC[1:2], "mac_ITGA4": MAC[2:3], "mac_CXCL9_10": MAC[3:],
     "mono_S100A8_9": MONO[:1], "mono_SOD2": MONO[1:]}
rng = np.random.default_rng(20261128)
rows = []
for name, labels in G.items():
    sub = pb[o["label"].isin(labels)]
    X = pd.DataFrame(sub.X.toarray(), columns=pb.var_names).groupby(sub.obs["individual_id"].values).sum()
    n = sub.obs.groupby("individual_id", observed=True)["n_cells"].sum().loc[X.index]
    md = donors.loc[X.index, ["condition", "sex", "cohort"]].copy()
    md["age"] = donors.loc[X.index, "age_binned_10"].astype(float) / 10
    md["n_cells"] = n.values
    keep = (n >= 10).values & (md.condition != "CD_uninflamed").values
    X, md = X[keep].astype(int), md[keep]
    md["condition"] = md.condition.map({"Healthy": "Healthy", "CD_inflamed": "CDinfl"})
    md.index.name = "sample_id"
    c = md.condition.value_counts().to_dict()
    rows.append({"group": name, "healthy": c.get("Healthy", 0), "inflamed": c.get("CDinfl", 0), "median_cells": float(md.n_cells.median()) if len(md) else 0})
    if min(c.get("Healthy", 0), c.get("CDinfl", 0)) < 8:
        continue                                           # too few donors to fit anything
    def write(tag, m):
        m.reset_index().to_csv(f"{out}/{name}__{tag}_metadata.csv", index=False)
        X.loc[m.index].T.rename_axis("gene").to_csv(f"{out}/{name}__{tag}_counts.csv")
    write("full", md)
    for coh in ("Discovery", "Replication"):
        m = md[md.cohort == coh]
        if m.condition.value_counts().min() >= 5:
            write(coh, m)
    if name in ("fibroblast", "macrophage"):
        for i in range(NP):                                # shuffle labels within cohort: keeps group sizes and covariates
            m = md.copy()
            for coh in m.cohort.unique():
                ix = m.index[m.cohort == coh]
                m.loc[ix, "condition"] = rng.permutation(m.loc[ix, "condition"].values)
            write(f"perm{i:02d}", m)
pd.DataFrame(rows).to_csv(f"{out}/groups.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
