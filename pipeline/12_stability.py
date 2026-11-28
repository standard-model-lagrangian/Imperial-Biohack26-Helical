"""Share of random half-splits in which a gene is nominally significant with the same sign in both halves. Usage: stability_score.py <runs_dir> <full_runs_dir> <out.tsv>"""
import glob, os, sys
from collections import defaultdict
import numpy as np, pandas as pd
RUN, FULL, OUT = sys.argv[1:4]
ld = lambda f: pd.read_csv(f).drop_duplicates("gene").set_index("gene")
res, summ = {}, []
for g in ("fibroblast", "macrophage", "mac_CD163lo", "mac_CD163hi", "mac_ITGA4"):
    full = ld(f"{FULL}/{g}__full.csv").dropna(subset=["padj"])
    sig = full.index[full.padj < 0.05]
    hit = pd.Series(0, index=sig); n = 0
    for fa in sorted(glob.glob(f"{RUN}/{g}__split*A.csv")):
        fb = fa[:-5] + "B.csv"
        if not os.path.exists(fb): continue
        a, b = ld(fa).reindex(sig), ld(fb).reindex(sig)
        ok = (a.pvalue < 0.05) & (b.pvalue < 0.05) & (np.sign(a.log2FoldChange) == np.sign(b.log2FoldChange)) & (np.sign(a.log2FoldChange) == np.sign(full.log2FoldChange[sig]))
        hit += ok.fillna(False).astype(int); n += 1
    s = hit / n
    res[g] = s
    summ.append((g, n, len(sig), round(s.mean(), 2), int((s >= 0.8).sum()), int((s == 0).sum())))
df = pd.DataFrame(res)
out = pd.DataFrame({"stability": df.max(axis=1).round(2), "best_group": df.idxmax(axis=1)})
out.index.name = "symbol"; out.to_csv(OUT, sep="\t")
print(pd.DataFrame(summ, columns=["group", "splits", "significant genes", "mean stability", "stable in >=80% of splits", "never stable"]).to_string(index=False))
