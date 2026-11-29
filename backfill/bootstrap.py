"""Step 3: donor bootstrap of footprint activity through the Stage 05 primary design.

Python re-implementation of the Stage 05 fit (R is not installed locally): same donors and design
(age decade, sex, condition), the same tested genes per fit (stands in for filterByExpr), TMM, voom weights,
weighted least squares. No empirical-Bayes moderation. Fidelity is checked against Stage 05 first.

    uv run --no-project --with pandas,numpy,scipy,statsmodels python -I backfill/bootstrap.py [B]
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from scipy.stats import t as tdist
from statsmodels.nonparametric.smoothers_lowess import lowess

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fplib import B, MAC, build_matrix, load_footprints, ulm_t, ulm_t_matrix  # noqa: E402

NB = int(sys.argv[1]) if len(sys.argv) > 1 else 200
CNT = Path("artifacts/donor_de_work/run.8kCSJr/counts")
rng = np.random.default_rng(29112026)

prof = pd.read_csv(CNT / "profiles.tsv", sep="\t")
genes = pd.read_csv(CNT / "strict_genes.tsv", sep="\t")
mem = pd.read_csv("results/stage_05_donor_de/fit_membership.tsv.gz", sep="\t")
mem = mem[(mem.scenario == "primary") & (mem.contrast == "inflamed_vs_healthy")]
de = pd.read_csv("results/stage_05_donor_de/full/primary.tsv.gz", sep="\t")
de = de[de.contrast == "inflamed_vs_healthy"]


def tmm(counts):
    """edgeR TMM normalisation factors (counts: genes x samples)."""
    lib = counts.sum(0)
    uq = np.array([np.quantile(c / l, 0.75) for c, l in zip(counts.T, lib)])
    ref = int(np.argmin(np.abs(uq - uq.mean())))
    f = np.ones(counts.shape[1])
    for j in range(counts.shape[1]):
        o, r = counts[:, j], counts[:, ref]
        ok = (o > 0) & (r > 0)
        lo, lr = np.log2(o[ok] / lib[j]), np.log2(r[ok] / lib[ref])
        M, A = lo - lr, (lo + lr) / 2
        v = (lib[j] - o[ok]) / lib[j] / o[ok] + (lib[ref] - r[ok]) / lib[ref] / r[ok]
        n = len(M)
        lM, hM = int(np.floor(n * 0.3)) + 1, n - int(np.floor(n * 0.3))
        lA, hA = int(np.floor(n * 0.05)) + 1, n - int(np.floor(n * 0.05))
        rM, rA = M.argsort().argsort() + 1, A.argsort().argsort() + 1
        keep = (rM >= lM) & (rM <= hM) & (rA >= lA) & (rA <= hA)
        f[j] = 2 ** (np.sum(M[keep] / v[keep]) / np.sum(1 / v[keep]))
    return f / np.exp(np.mean(np.log(f)))


def wls(E, W, X):
    """Batched weighted least squares; returns condition coef, t, df (last column of X is condition)."""
    XtWX = np.einsum("gn,np,nq->gpq", W, X, X)
    XtWy = np.einsum("gn,np,gn->gp", W, X, E)
    beta = np.linalg.solve(XtWX, XtWy[..., None])[..., 0]
    res = E - beta @ X.T
    df = X.shape[0] - X.shape[1]
    s2 = (W * res ** 2).sum(1) / df
    cov_cc = np.linalg.inv(XtWX)[:, -1, -1]
    return beta[:, -1], beta[:, -1] / np.sqrt(s2 * cov_cc), df, beta


def fit(counts, X):
    lib0 = counts.sum(0)
    lib = lib0 * tmm(counts)
    E = np.log2((counts + 0.5) / (lib + 1) * 1e6)
    _, _, df, beta = wls(E, np.ones_like(E), X)
    res = E - beta @ X.T
    sx = E.mean(1) + np.mean(np.log2(lib + 1)) - np.log2(1e6)
    sy = np.sqrt(np.sqrt((res ** 2).sum(1) / df))
    lo = lowess(sy, sx, frac=0.5, delta=0.01 * (sx.max() - sx.min()), return_sorted=True)
    fitted = beta @ X.T + np.log2(lib + 1) - np.log2(1e6)
    pred = np.interp(fitted, lo[:, 0], lo[:, 1])
    W = 1 / np.maximum(pred, 1e-8) ** 4
    coef, t, df, _ = wls(E, W, X)
    z = np.sign(t) * norm.isf(np.clip(2 * tdist.sf(np.abs(t), df) / 2, 1e-300, 1))
    return coef, z


def design(d):
    return np.column_stack([np.ones(len(d)), d.age_decade.to_numpy(float), (d.sex == "male").astype(float),
                            (d.group == "CD_inflamed").astype(float)])


FP, cyto_cols, fmap, ctrl = load_footprints()
by_label = pd.read_csv(B / "reversal_footprints_by_label.tsv", sep="\t")
fids = sorted(FP)
fid_rows, boot = [], {}
for lab in MAC:
    m = prof[(prof["mask"] == "strict") & (prof.label_code == lab)].reset_index(drop=True)
    with gzip.open(CNT / f"strict_{lab}.i32.gz", "rb") as fh:
        M = np.frombuffer(fh.read(), dtype="<i4").reshape(len(m), len(genes)).T
    assert (M.sum(0) == m.library_umi.to_numpy()).all()
    for co in ["Discovery", "Replication"]:
        d = mem[(mem.label_code == lab) & (mem.cohort == co)].reset_index(drop=True)
        tested = de[(de.label_code == lab) & (de.cohort == co)]
        gi = genes.reset_index().set_index("gene_id").loc[tested.gene_id, "index"].to_numpy()
        cols = m.reset_index().set_index("individual_id").loc[d.donor_id, "index"].to_numpy()
        C = M[np.ix_(gi, cols)].astype(float)
        sym = tested.symbol.to_numpy()
        coef, z = fit(C, design(d))
        ref = np.sign(tested.log2FC) * norm.isf(np.clip(tested.p, 1e-300, 1) / 2)
        rho = spearmanr(z, ref).statistic
        fid_rows.append(dict(label=lab, cohort=co, n_donors=len(d), n_genes=len(gi), spearman_signed_z=rho,
                             spearman_log2FC=spearmanr(coef, tested.log2FC).statistic, passes_0_95=rho >= 0.95))
        print(f"{lab} {co}: donors {len(d)}, genes {len(gi)}, fidelity rho {rho:.3f}", flush=True)
        # bootstrap: resample donors with replacement within condition
        groups = [np.flatnonzero(d.group.to_numpy() == g) for g in ["CD_inflamed", "Healthy"]]
        keep = ~pd.Index(sym).duplicated()
        XF, Mk, ok = build_matrix(sym[keep], FP, fids)
        s0 = pd.Series(z, index=sym)[keep]
        assert np.allclose(ulm_t_matrix(s0.to_numpy(), XF, Mk, ok)[ok], [ulm_t(s0, *FP[f]) for f in np.array(fids)[ok]])
        T = np.full((NB, len(fids)), np.nan)
        for b in range(NB):
            idx = np.concatenate([rng.choice(g, size=len(g), replace=True) for g in groups])
            X = design(d.iloc[idx])
            if np.linalg.matrix_rank(X) < X.shape[1]:
                continue
            _, zb = fit(C[:, idx], X)
            T[b] = ulm_t_matrix(zb[keep], XF, Mk, ok)
        boot[(lab, co)] = T

fid = pd.DataFrame(fid_rows)
fid.to_csv(B / "fidelity.tsv", sep="\t", index=False)
FID_OK = bool(fid.passes_0_95.all())

rows = []
for co in ["Discovery", "Replication"]:
    Tm = np.nanmean(np.stack([boot[(l, co)] for l in MAC]), axis=0)  # label-averaged t per resample
    full = by_label[by_label.label.isin(MAC) & (by_label.cohort == co)].groupby("footprint").activity_t.mean()
    for j, f in enumerate(fids):
        v = Tm[:, j][np.isfinite(Tm[:, j])]
        if len(v) == 0:
            continue
        rows.append(dict(footprint=f, cohort=co, full_t=full.get(f, np.nan), boot_lo=np.quantile(v, 0.025),
                         boot_hi=np.quantile(v, 0.975), frac_pos=float((v > 0).mean()), n_boot=len(v)))
ci = pd.DataFrame(rows)
ci["fidelity_ok"] = FID_OK
ci.to_csv(B / "bootstrap_ci.tsv", sep="\t", index=False)
print(fid.to_string(index=False))
print(f"FIDELITY OK (all >= 0.95): {FID_OK}")
print(ci[ci.footprint.isin(set(fmap.footprint) | set(ctrl.footprint))].round(2).to_string(index=False))
