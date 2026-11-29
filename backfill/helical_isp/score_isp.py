"""Score the Helical in-silico knockout embeddings by the rules fixed in README.md (written before download).

    uv run --no-project --with anndata,pandas,numpy,scipy,scikit-learn python -I backfill/helical_isp/score_isp.py \
        geneformer=artifacts/helical_isp/geneformer.<ext> scgpt=artifacts/helical_isp/scgpt.<ext>

Each model's embedding is joined to the input file by cell id when the artifact carries ids. A bare matrix is
accepted only if its row count equals the input's (11,250), and its rows are then assumed to follow the input order.
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, norm, spearmanr
from sklearn.decomposition import PCA

SRC = Path("artifacts/helical_isp/ibd_final_list_ko.h5ad")
OUT = Path("backfill/helical_isp")
LABELS = ["Macrophages ITGA4+", "Macrophages CD163-hi", "Fibroblasts"]
CODE = {"Macrophages ITGA4+": "itga4", "Macrophages CD163-hi": "cd163_hi", "Fibroblasts": "fibro"}

A = ad.read_h5ad(SRC)
obs = A.obs[["label", "perturbation"]].astype(str).copy()
base_id = pd.Series(A.obs_names.str.rsplit("__", n=1).str[0], index=A.obs_names)
man = pd.read_csv(OUT / "isp_manifest.tsv", sep="\t", keep_default_na=False)  # role "null" is not NaN
man["tag"] = np.where(man.role.eq("null"), "null_" + man.gene, man.gene)
notes = []


def load_emb(path):
    """Return an (n_cells x dim) array in input order."""
    p = Path(path)
    ids = None
    if p.suffix == ".npy":
        E = np.load(p, allow_pickle=False)
    elif p.suffix == ".npz":
        z = np.load(p, allow_pickle=False)
        E = z[z.files[0]]
    elif p.suffix == ".h5ad":
        B = ad.read_h5ad(p)
        key = next((k for k in B.obsm if "emb" in k.lower() or "x_" in k.lower()), None)
        E = np.asarray(B.obsm[key]) if key else (B.X.toarray() if sp.issparse(B.X) else np.asarray(B.X))
        notes.append(f"{p.name}: used {'obsm[' + key + ']' if key else 'X'} of shape {E.shape}")
        ids = B.obs_names
    elif p.suffix in (".csv", ".tsv", ".parquet"):
        D = pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", index_col=0)
        E, ids = D.select_dtypes("number").to_numpy(), D.index
    else:
        raise SystemExit(f"unknown embedding format: {p}")
    E = np.asarray(E, dtype=np.float64)
    if ids is not None and pd.Index(ids).isin(A.obs_names).all() and len(ids) == A.n_obs:
        E = pd.DataFrame(E, index=ids).loc[A.obs_names].to_numpy()
        notes.append(f"{p.name}: joined on cell ids")
    else:
        assert E.shape[0] == A.n_obs, f"{p.name}: {E.shape[0]} rows, expected {A.n_obs}, and no usable cell ids"
        notes.append(f"{p.name}: no matching cell ids; assumed rows follow input order ({E.shape[0]} rows)")
    return E


def unit(M):
    return M / np.linalg.norm(M, axis=-1, keepdims=True)


def cos_d(M, c):
    return 1.0 - unit(M) @ unit(c)


def score(E, model):
    cents = np.vstack([E[(obs.label == l).to_numpy() & obs.perturbation.isin(["reference", "control"]).to_numpy()].mean(0) for l in LABELS])
    nearest = lambda M: np.array(LABELS)[np.argmax(unit(M) @ unit(cents).T, axis=1)]
    rows, summ = [], []
    for lab in LABELS:
        m = (obs.label == lab).to_numpy()
        ref = E[m & (obs.perturbation == "reference").to_numpy()]
        cm = m & (obs.perturbation == "control").to_numpy()
        ctl, ctl_ids = E[cm], base_id[cm].to_numpy()
        H = ref.mean(0)
        dref, dctl = cos_d(ref, H), cos_d(ctl, H)
        auc = mannwhitneyu(dctl, dref).statistic / (len(dctl) * len(dref))
        own_ctl = float((nearest(ctl) == lab).mean())
        pair = []  # row-order check: an edited copy should be nearest its own unedited cell (chance = 1/100)
        for _, r in man[man.label == lab].iterrows():
            gm = m & (obs.perturbation == r.tag).to_numpy()
            assert (base_id[gm].to_numpy() == ctl_ids).all(), (lab, r.tag)
            G = E[gm]
            pair.append((np.argmax(unit(G) @ unit(ctl).T, axis=1) == np.arange(len(ctl))).mean())
            shift = (dctl - cos_d(G, H)) / dctl
            rows.append(dict(model=model, label=lab, gene=r.gene, role=r.role, rank_in_list=r.rank_in_list,
                             mean_shift=shift.mean(), frac_cells_toward=(shift > 0).mean(),
                             own_type_share=float((nearest(G) == lab).mean()), own_type_share_control=own_ctl))
        summ.append(dict(model=model, label=lab, auroc_ref_vs_control=auc, d_control_to_H=dctl.mean(), d_ref_to_H=dref.mean(),
                         pair_recovery_min=min(pair)))
    S = pd.DataFrame(rows)
    out = []
    for lab, g in S.groupby("label", sort=False):
        nul = g[g.role == "null"].mean_shift
        g = g.assign(null_mean=nul.mean(), null_sd=nul.std(ddof=1), null_max=nul.max())
        g["margin"] = g.mean_shift - g.null_mean
        g["z"] = g.margin / g.null_sd
        g["beats_null"] = (g.role == "candidate") & (g.mean_shift > g.null_max) & (g.z > 1.64)
        g["identity_ok"] = g.own_type_share >= g.own_type_share_control - 0.02
        out.append(g)
    return pd.concat(out), pd.DataFrame(summ)


def pca_baseline():
    X = A.X.tocsr().astype(np.float64)
    X = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X
    X.data = np.log1p(X.data)
    fit = obs.perturbation.isin(["reference", "control"]).to_numpy()
    mu = np.asarray(X[fit].mean(0)).ravel()
    var = np.asarray(X[fit].multiply(X[fit]).mean(0)).ravel() - mu ** 2
    keep = set(np.argsort(-var)[:3000]) | {A.var_names.get_loc(g) for g in man.gene}
    cols = np.array(sorted(keep))
    Xd = X[:, cols].toarray()
    return PCA(50, random_state=0).fit(Xd[fit]).transform(Xd)


def de_signed_z():
    de = pd.read_csv("results/stage_05_donor_de/full/primary.tsv.gz", sep="\t")
    de = de[de.contrast.eq("inflamed_vs_healthy")]
    de["sz"] = np.sign(de.log2FC) * norm.isf(de.p.clip(lower=1e-300) / 2)
    return de.groupby(["label_code", "symbol"]).sz.mean()


models = dict(a.split("=", 1) for a in sys.argv[1:])
scores, summary = [], []
for name, path in [("no-model PCA baseline", None)] + list(models.items()):
    E = pca_baseline() if path is None else load_emb(path)
    s, m = score(E, name)
    scores.append(s); summary.append(m)
S, M = pd.concat(scores, ignore_index=True), pd.concat(summary, ignore_index=True)
DZ = de_signed_z()
S["de_signed_z"] = [DZ.get((CODE[l], g), np.nan) for l, g in zip(S.label, S.gene)]

cand = S[S.role == "candidate"]
base = cand[cand.model == "no-model PCA baseline"].set_index(["label", "gene"]).margin
ext = []
for (model, lab), g in cand.groupby(["model", "label"], sort=False):
    gi = g.set_index("gene")
    ext.append(dict(model=model, label=lab, n_genes=len(g), n_beats_null=int(g.beats_null.sum()),
                    n_identity_fail=int((~g.identity_ok).sum()),
                    rho_vs_baseline=spearmanr(gi.margin, base.loc[lab].reindex(gi.index)).statistic if model != "no-model PCA baseline" else np.nan,
                    rho_vs_DE=spearmanr(gi.margin, gi.de_signed_z, nan_policy="omit").statistic))
M = M.merge(pd.DataFrame(ext), on=["model", "label"])

fm = [m for m in models]
hits = (cand[cand.model.isin(fm)].assign(ok=lambda d: d.beats_null & d.identity_ok)
        .pivot_table(index=["label", "gene", "rank_in_list"], columns="model", values=["ok", "margin", "z"], aggfunc="first"))
hits.columns = [f"{a}_{b}" for a, b in hits.columns]
hits["n_models_ok"] = hits[[f"ok_{m}" for m in fm]].astype(bool).sum(axis=1)
by = ["label", "n_models_ok"] + [f"margin_{m}" for m in fm[:1]]
hits = hits.reset_index().sort_values(by, ascending=[True] + [False] * (len(by) - 1))

S.to_csv(OUT / "isp_scores.tsv", sep="\t", index=False, float_format="%.5g")
M.to_csv(OUT / "isp_summary.tsv", sep="\t", index=False, float_format="%.4g")
hits.to_csv(OUT / "isp_hits.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print("\n".join(notes)); print()
print(M.round(3).to_string(index=False)); print()
print(hits[hits.n_models_ok == len(fm)].round(3).to_string(index=False) if len(fm) else "")
