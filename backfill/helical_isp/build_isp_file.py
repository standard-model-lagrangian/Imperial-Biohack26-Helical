"""Build one combined perturbation file for the Helical platform (in-silico knockout of the final-list genes).

Blocks per cell type: `reference` (healthy, unedited), `control` (inflamed CD, unedited), one knockout copy of the
control cells per expressed final-list gene, and expression-matched `null_<gene>` knockouts. Raw counts only; the
model normalises its own input. Knockout = counts set to 0 (Geneformer reads rank, so partial knockdown may not
change its input).

    uv run --no-project --with anndata,pandas,numpy,scipy python -I backfill/helical_isp/build_isp_file.py
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

OUT = Path("artifacts/helical_isp"); OUT.mkdir(parents=True, exist_ok=True)
MAN = Path("backfill/helical_isp")
LABELS = ["Macrophages ITGA4+", "Macrophages CD163-hi", "Fibroblasts"]
N_REF, N_CTRL, MAX_GENES, N_NULL, MIN_DET = 150, 100, 30, 5, 0.10
rng = np.random.default_rng(20261129)

final = pd.read_csv("backfill/submission2_candidates/D_top100.csv")
A = ad.read_h5ad("artifacts/IBDverse_focus_69k_qc_clean.h5ad")
A = A[A.obs.qc_pass_focus_strict.astype(bool)].copy() if "qc_pass_focus_strict" in A.obs else A
X = A.X.tocsr() if sp.issparse(A.X) else sp.csr_matrix(A.X)
bad = A.var_names.str.match(r"^(MT-|RP[SL]\d|HB[AB]|IG[HKL][VDJC]|HLA-)")


def donor_balanced(idx, n):
    """Pick n cells spreading evenly over donors."""
    d = A.obs.individual_id.to_numpy()[idx]
    order = rng.permutation(len(idx))
    rank = pd.Series(d[order]).groupby(d[order]).cumcount().to_numpy()
    return idx[order[np.argsort(rank, kind="stable")][:n]]


blocks, man = [], []
for lab in LABELS:
    obs = A.obs
    ref = donor_balanced(np.flatnonzero((obs.label == lab) & (obs.condition == "Healthy")), N_REF)
    ctl = donor_balanced(np.flatnonzero((obs.label == lab) & (obs.condition == "CD_inflamed")), N_CTRL)
    det = np.asarray((X[ctl] > 0).mean(0)).ravel()
    cand = [(g, det[A.var_names.get_loc(g)]) for g in final.gene if g in A.var_names]
    genes = [g for g, f in sorted(cand, key=lambda t: -t[1]) if f >= MIN_DET][:MAX_GENES]
    # expression-matched nulls: random non-list genes whose detection matches the candidates' quantiles
    pool = np.flatnonzero(~bad & ~A.var_names.isin(final.gene) & (det >= MIN_DET))
    qs = np.quantile([det[A.var_names.get_loc(g)] for g in genes], np.linspace(0.1, 0.9, N_NULL))
    nulls = []
    for q in qs:
        near = pool[np.argsort(np.abs(det[pool] - q))[:25]]
        near = [j for j in near if A.var_names[j] not in nulls]
        nulls.append(A.var_names[rng.choice(near)])
    def block(idx, tag, ko=None):
        M = X[idx].copy().tolil() if ko is not None else X[idx].copy()
        if ko is not None:
            M[:, A.var_names.get_loc(ko)] = 0
            M = M.tocsr()
        o = obs.iloc[idx].copy()
        o["perturbation"] = tag
        o.index = [f"{c}__{tag}" for c in o.index]
        return ad.AnnData(M, obs=o, var=A.var.copy())
    blocks += [block(ref, "reference"), block(ctl, "control")]
    for g in genes:
        blocks.append(block(ctl, g, ko=g))
    for g in nulls:
        blocks.append(block(ctl, f"null_{g}", ko=g))
    for g in genes + nulls:
        man.append(dict(label=lab, gene=g, role="null" if g in nulls else "candidate",
                        rank_in_list=int(final.set_index("gene")["rank"].get(g, -1)), det_control=round(float(det[A.var_names.get_loc(g)]), 3)))
    print(f"{lab}: ref {len(ref)} ({obs.individual_id.iloc[ref].nunique()} donors), ctrl {len(ctl)} "
          f"({obs.individual_id.iloc[ctl].nunique()} donors), genes {len(genes)}, nulls {nulls}")

C = ad.concat(blocks, merge="same")
C.obs["perturbation"] = C.obs["perturbation"].astype(str)
for c in C.obs.columns:
    if C.obs[c].dtype == object:
        C.obs[c] = C.obs[c].astype(str)
assert C.obs_names.is_unique
C.write_h5ad(OUT / "ibd_final_list_ko.h5ad", compression="gzip")
pd.DataFrame(man).to_csv(MAN / "isp_manifest.tsv", sep="\t", index=False)
print(C.shape, f"{(OUT / 'ibd_final_list_ko.h5ad').stat().st_size / 1e6:.1f} MB")
