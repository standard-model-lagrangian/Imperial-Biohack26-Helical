"""Post-hoc re-score of the Helical knockout embeddings on a centred, whitened, learned disease axis (not pre-registered).
Per cell type: PCA(30, whiten) fitted on reference+control cells; logistic-regression axis healthy vs inflamed
(donor-grouped 5-fold AUROC reported); score = mean shift of each knockout along the axis as a fraction of the
control-to-healthy gap, against the 5 matched null genes.

    uv run --no-project --with anndata,numpy,pandas,scikit-learn python -I backfill/helical_isp/axis_rescore.py
"""
import anndata as ad, numpy as np, pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
A = ad.read_h5ad("artifacts/helical_isp/ibd_final_list_ko.h5ad", backed="r")
o = A.obs[["label", "perturbation", "individual_id"]].astype(str).reset_index(drop=True)
man = pd.read_csv("backfill/helical_isp/isp_manifest.tsv", sep="\t", keep_default_na=False)
rows = []
for model in ["geneformer", "scgpt"]:
    E = np.load(f"artifacts/helical_isp/{model}.npy").astype(float)
    for lab in o.label.unique():
        m = (o.label == lab).to_numpy(); fit = m & o.perturbation.isin(["reference", "control"]).to_numpy()
        Z = PCA(30, whiten=True, random_state=0).fit(E[fit]).transform(E)          # centred + whitened
        y = (o.perturbation[fit] == "reference").astype(int).to_numpy()
        clf = LogisticRegression(C=0.1, max_iter=2000)
        cv = cross_val_predict(clf, Z[fit], y, groups=o.individual_id[fit], cv=GroupKFold(5), method="decision_function")
        auc = roc_auc_score(y, cv)
        clf.fit(Z[fit], y); w = clf.coef_[0] / np.linalg.norm(clf.coef_[0])
        ctl = m & (o.perturbation == "control").to_numpy(); ref = m & (o.perturbation == "reference").to_numpy()
        gap = (Z[ref] @ w).mean() - (Z[ctl] @ w).mean()
        for _, r in man[man.label == lab].iterrows():
            tag = r.gene if r.role == "candidate" else "null_" + r.gene
            g = m & (o.perturbation == tag).to_numpy()
            d = Z[g] - Z[ctl]
            rows.append(dict(model=model, label=lab, gene=r.gene, role=r.role, donor_cv_auc=auc,
                             frac_gap=((d @ w).mean() / gap), purity=np.nanmean(np.abs(d @ w) / np.linalg.norm(d, axis=1))))
R = pd.DataFrame(rows)
out = []
for (mo, lab), g in R.groupby(["model", "label"]):
    nul = g[g.role == "null"].frac_gap; c = g[g.role == "candidate"]
    z = (c.frac_gap - nul.mean()) / nul.std()
    out.append(dict(model=mo, label=lab, auc=round(g.donor_cv_auc.iloc[0], 2), median_frac_gap=round(c.frac_gap.median(), 4),
                    max_frac_gap=round(c.frac_gap.max(), 4), top=c.loc[c.frac_gap.idxmax(), "gene"], n_beat_all_nulls=int((c.frac_gap > nul.max()).sum()),
                    n_z_gt_1_64=int((z > 1.64).sum()), median_purity=round(g.purity.median(), 3)))
print(pd.DataFrame(out).to_string(index=False))
W = R[R.role == "candidate"].pivot_table(index=["label", "gene"], columns="model", values="frac_gap")
print("cross-model rho of gene scores:", W.groupby(level=0).apply(lambda d: round(d.corr(method="spearman").iloc[0, 1], 2)).to_dict())
