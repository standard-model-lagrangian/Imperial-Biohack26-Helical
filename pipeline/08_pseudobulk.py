"""Sum raw counts per (donor, cell label) from a backed h5ad, in chunks. Usage: python -I make_pseudobulk.py <atlas.h5ad> <out.h5ad>"""
import sys
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp

a = ad.read_h5ad(sys.argv[1], backed="r")
obs = a.obs
key = obs["individual_id"].astype(str) + "|" + obs["label"].astype(str)
codes, groups = pd.factorize(key)
G = len(groups)
acc = sp.csr_matrix((G, a.n_vars), dtype=np.float64)
step = 20000
for s in range(0, a.n_obs, step):
    e = min(s + step, a.n_obs)
    x = a.X[s:e]
    ind = sp.csr_matrix((np.ones(e - s), (codes[s:e], np.arange(e - s))), shape=(G, e - s))
    acc = acc + ind @ x
    print(f"{e}/{a.n_obs}", flush=True)
total_in = 0.0  # verify nothing was lost: compare grand totals on a second pass over row sums
for s in range(0, a.n_obs, 50000):
    total_in += a.X[s:s + 50000].sum()
assert abs(acc.sum() - total_in) < 1e-6 * total_in, (acc.sum(), total_in)

donor_cols = ["individual_id", "disease_status", "ti_ses_inflamed", "condition", "sex", "age_binned_10", "cohort",
              "bead_version", "chip_version", "enzyme_lot_BLP"]
first = obs.assign(_g=codes).groupby("_g", observed=True).first()
po = first[donor_cols + ["label", "category"]].copy()
po.index = groups
po["n_cells"] = np.bincount(codes, minlength=G)
po["n_counts"] = np.asarray(acc.sum(1)).ravel()
out = ad.AnnData(X=acc.tocsr().astype(np.float32), obs=po.astype({c: str for c in po.columns if c not in ("n_cells", "n_counts")}), var=a.var.copy())
out.write_h5ad(sys.argv[2], compression="gzip")
print(out, "\ntotal counts", acc.sum(), "== atlas", total_in)
