"""Encode the source paper's own DE (Krzak 2026, Supp. Table 4 file MOESM5) as per-gene evidence. Usage: python -I encode_paper_de.py <papers_dir> <tables_dir>"""
import sys
from collections import defaultdict
import numpy as np, openpyxl, pandas as pd
P, T = sys.argv[1:3]
rows = list(openpyxl.load_workbook(f"{P}/41588_2026_2634_MOESM5_ESM.xlsx", read_only=True)["no_CD_uninflamed-disease"].iter_rows(values_only=True, max_col=10))
d = pd.DataFrame(rows[1:], columns=rows[0])
d = d[d["significant"].astype(str) == "True"].copy()
d["log2fc"] = pd.to_numeric(d["log2fc"], errors="coerce")
FOCUS = {"Fibroblasts": "fib", "Macrophages CD163+": "mac_CD163lo", "Macrophages CD163++": "mac_CD163hi", "Macrophages ITGA4+": "mac_ITGA4",
         "Macrophages CCL3/4+ CXCL9/10+": "mac_CXCL9_10", "Monocytes S100A8/9+": "mono_S100A8_9", "Monocytes SOD2+": "mono_SOD2"}
out = defaultdict(dict); summ = []
for ct, sub in d.groupby("manual_annotation"):
    piv = sub.drop_duplicates(["cohort", "gene_symbol"]).pivot(index="gene_symbol", columns="cohort", values="log2fc")
    for c in ("Discovery", "Replication", "Full"):
        if c not in piv: piv[c] = np.nan
    rep = piv.index[piv.Discovery.notna() & piv.Replication.notna() & (np.sign(piv.Discovery) == np.sign(piv.Replication))]
    key = FOCUS.get(ct)
    for g in rep:
        s = "+" if piv.Discovery[g] > 0 else "-"
        out[g].setdefault("all_celltypes_replicated", []).append(s + ct)
        if key: out[g][f"krzak_{key}_replicated_lfc"] = round(float(np.nanmean([piv.Discovery[g], piv.Replication[g]])), 3)
    if key:
        for g in piv.index[piv.Full.notna()]: out[g][f"krzak_{key}_full_lfc"] = round(float(piv.Full[g]), 3)
        summ.append((ct, int(piv.Full.notna().sum()), len(rep), int((piv.Discovery[rep] > 0).sum())))
res = pd.DataFrame.from_dict(out, orient="index")
res["all_celltypes_replicated"] = res["all_celltypes_replicated"].map(lambda v: ";".join(v) if isinstance(v, list) else "")
res["n_celltypes_replicated_up"] = res["all_celltypes_replicated"].str.count(r"\+")
res.index.name = "symbol"; res.sort_index().to_csv(f"{T}/krzak2026_de_evidence.tsv", sep="\t")
print(pd.DataFrame(summ, columns=["cell type", "significant, full cohort", "replicated in both cohorts", "of which up"]).to_string(index=False))
fc = [c for c in res if c.endswith("_replicated_lfc")]
print("genes replicated-up in any focus cell type:", int((res[fc] > 0).any(axis=1).sum()), "| in monocytes:", int((res[[c for c in fc if 'mono' in c]] > 0).any(axis=1).sum()))
m = res["krzak_mono_S100A8_9_replicated_lfc"].dropna().sort_values(ascending=False)
print("monocyte S100A8/9+ replicated up:", ", ".join(m.index[m > 0][:60]))
print("monocyte S100A8/9+ replicated down:", ", ".join(m.index[m < 0][:30]))
