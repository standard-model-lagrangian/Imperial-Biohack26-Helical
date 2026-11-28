"""Stage 2: score every edit, per label and model.

  1 disease axis on donor-averaged embeddings (held-out-donor AUROC = go/no-go)
  2 shift of control cells along the axis towards healthy, as a fraction of the disease gap
  3 margin over detection-matched nulls (single-gene edits) or set-nulls (pathway edits) -> z
  4 identity check: edited cells must stay nearest their own label's centroid
  5 positive-control calibration
  6 donor bootstrap 95% interval of the margin
  7 linear baseline: ridge model of axis score on expression, predicted shift for the same edit

Outputs: outputs/scores/<model>.csv, outputs/scores/<model>_qc.json
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

from common import get_logger, load_config, load_inputs, out_dir, slug, write_json
from edits import apply_edit, parse_genes
from scoring_lib import cosine_dist, donor_cv_auroc, fit_axis

log = get_logger("s20")


def label_centroids(model: str, cfg: dict, labels: list[str]) -> dict:
    """Own-label centroids at the chosen layer, from every label's unedited cells."""
    cents = {}
    for lb in labels:
        f = out_dir(cfg, "emb", model) / f"pert_{slug(lb)}.npz"
        if not f.exists():
            continue
        z = np.load(f, allow_pickle=True)
        own = z["labels"] == lb
        cents[lb] = z["base_emb"][own].astype(np.float64).mean(0)
    return cents


def nearest_label(E: np.ndarray, cents: dict) -> np.ndarray:
    names = list(cents)
    C = np.stack([cents[n] for n in names])
    En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-12)
    Cn = C / (np.linalg.norm(C, axis=1, keepdims=True) + 1e-12)
    return np.array(names)[np.argmax(En @ Cn.T, axis=1)]


def linear_baseline(cfg, inp, ed, gap, axis_fn_scores):
    """Ridge regression of the axis score on log expression of all edited genes; predicted shift per edit."""
    X = np.asarray(inp.X.todense(), dtype=np.float64) if hasattr(inp.X, "todense") else np.asarray(inp.X, np.float64)
    tot = inp.obs["orig_total"].values.astype(np.float64)
    var_index = {g: i for i, g in enumerate(inp.var_names)}
    genes = sorted({g for s in ed["genes"] for g in parse_genes(s) if g in var_index})
    gi = np.array([var_index[g] for g in genes])
    logx = np.log1p(X[:, gi] / tot[:, None] * 1e4)
    model = Ridge(alpha=10.0).fit(logx, axis_fn_scores)
    beta = dict(zip(genes, model.coef_))
    ci = np.where(inp.obs["state"].values == "control")[0]
    ref = {"median": inp.var["ref_median"].values, "high": inp.var["ref_high"].values}
    d = cfg["design"]
    preds = []
    for _, row in ed.iterrows():
        g_idx = np.array([var_index[g] for g in parse_genes(row["genes"]) if g in var_index])
        if len(g_idx) == 0:
            preds.append(np.nan)
            continue
        Xe = apply_edit(X[ci], tot[ci], g_idx, row["edit_type"], ref, d["kd_factor"], d["pathway"]["alpha"])
        dlog = np.log1p(Xe[:, g_idx] / tot[ci, None] * 1e4) - np.log1p(X[ci][:, g_idx] / tot[ci, None] * 1e4)
        b = np.array([beta[inp.var_names[j]] for j in g_idx])
        preds.append(float(np.mean(-(dlog @ b)) / gap))
    return np.array(preds)


def score_model(model: str, cfg: dict) -> tuple[pd.DataFrame, dict]:
    s = cfg["score"]
    rng = np.random.default_rng(s["seed"])
    edits_all = pd.read_csv(out_dir(cfg, "design") / "edits.csv", keep_default_na=False, na_values=[""])  # role "null" must stay a string
    labels = [lb for lb in cfg["focus_labels"] if (out_dir(cfg, "emb", model) / f"pert_{slug(lb)}.npz").exists()]
    cents = label_centroids(model, cfg, labels)
    rows, qc = [], {}
    for label in labels:
        z = np.load(out_dir(cfg, "emb", model) / f"pert_{slug(label)}.npz", allow_pickle=True)
        state, donors = z["state"], z["donors"]
        E0 = z["base_emb"].astype(np.float64)
        y = (state == "control").astype(int)
        auroc = donor_cv_auroc(E0, donors, y, seed=s["seed"])
        axis = fit_axis(E0, donors, y)
        sc0 = axis(E0)
        dm = pd.Series(sc0).groupby(donors).mean()
        dy = pd.Series(y).groupby(donors).first()
        gap = dm[dy == 1].mean() - dm[dy == 0].mean()
        ci = z["control_idx"]
        s_ctrl = sc0[ci]
        H = E0[state == "reference"].mean(0)
        P0 = z["base_prog"].astype(np.float64)
        Hp = np.nanmean(P0[state == "reference"], axis=0)
        ctrl_donors = donors[ci]

        # edit_id is unique within a label only, so filter by label first
        ed = edits_all[edits_all["label"] == label].set_index("edit_id").loc[z["edit_ids"]].reset_index()
        EMB, PRG, CHG = z["emb"].astype(np.float64), z["prog"].astype(np.float64), z["changed"]
        n_e, n_c = CHG.shape
        S = np.zeros((n_e, n_c))
        cent_shift = np.zeros(n_e)
        prog_shift = np.full(n_e, np.nan)
        ident = np.zeros(n_e)
        base_lab = nearest_label(E0[ci], cents) if len(cents) > 1 else np.array([label] * n_c)
        d0 = cosine_dist(E0[ci], H)
        dp0 = cosine_dist(P0[ci], Hp) if not np.isnan(Hp).any() else None
        for k in range(n_e):
            ch = CHG[k]
            if not ch.any():
                continue
            S[k, ch] = (s_ctrl[ch] - axis(EMB[k, ch])) / gap
            de = d0.copy()
            de[ch] = cosine_dist(EMB[k, ch], H)
            cent_shift[k] = np.mean((d0 - de) / d0)
            if dp0 is not None:
                ok = ch & ~np.isnan(PRG[k]).any(1) & ~np.isnan(dp0)
                if ok.any():
                    prog_shift[k] = np.mean((dp0[ok] - cosine_dist(PRG[k, ok], Hp)) / dp0[ok])
            if len(cents) > 1:
                new_lab = nearest_label(EMB[k, ch], cents)
                ident[k] = np.mean((new_lab != label) & (base_lab[ch] == label))
        mean_shift = S.mean(1)

        # Null matching: same edit type, the 10 nulls closest in detection; set-nulls for pathway edits.
        role = ed["role"].values
        etype = ed["edit_type"].values
        det = ed["detection"].values.astype(float)
        match = []
        for k in range(n_e):
            if role[k] in ("null", "set_null"):
                match.append(np.array([], dtype=int))
                continue
            if etype[k] == "PATHWAY":
                pool = np.where(role == "set_null")[0]
            else:
                pool = np.where((role == "null") & (etype == etype[k]))[0]
                if len(pool) > 10:
                    pool = pool[np.argsort(np.abs(det[pool] - det[k]))[:10]]
            match.append(pool)

        # Donor bootstrap of mean shifts
        uniq = np.unique(ctrl_donors)
        member = np.stack([ctrl_donors == u for u in uniq]).astype(float)  # donors x cells
        boot = np.zeros((s["n_boot"], n_e))
        for b in range(s["n_boot"]):
            w = rng.multinomial(len(uniq), np.ones(len(uniq)) / len(uniq)) @ member
            boot[b] = (S * w[None, :]).sum(1) / w.sum()

        # Linear baseline needs the expression inputs
        inp = load_inputs(cfg, label)
        if len(inp) == len(state):
            lin = linear_baseline(cfg, inp, ed, gap, sc0)
        else:  # smoke runs use a subset of cells
            lin = np.full(n_e, np.nan)

        for k in range(n_e):
            pool = match[k]
            if len(pool) >= 2:
                null_sd = np.std(mean_shift[pool], ddof=1)
                null_mu = mean_shift[pool].mean()
                z_k = (mean_shift[k] - null_mu) / null_sd if null_sd > 0 else np.nan
                margin_b = boot[:, k] - boot[:, pool].mean(1)
                lo, hi = np.percentile(margin_b, [2.5, 97.5])
            else:
                null_mu, z_k, lo, hi = np.nan, np.nan, np.nan, np.nan
            rows.append({
                "model": model, "label": label, "edit_id": ed.loc[k, "edit_id"], "edit_type": etype[k],
                "target_gene": ed.loc[k, "target_gene"], "role": role[k], "detection": det[k],
                "n_changed": int(CHG[k].sum()), "mean_shift": mean_shift[k], "null_mean": null_mu,
                "z": z_k, "ci_low": lo, "ci_high": hi, "centroid_shift": cent_shift[k],
                "programme_shift": prog_shift[k], "identity_fail": ident[k],
                "identity_ok": ident[k] <= s["identity_max_fail"], "linear_shift": lin[k],
                "layer": int(z["layer"]), "auroc": auroc, "go": auroc >= s["go_auroc"],
            })
        df_l = pd.DataFrame(rows[-n_e:])
        pos = df_l[df_l["role"] == "positive"]
        pass_frac = float((pos["z"] > 1.645).mean()) if len(pos) else float("nan")
        cand = df_l[df_l["role"].isin(["candidate", "positive"])]
        rho = cand[["mean_shift", "linear_shift"]].corr("spearman").iloc[0, 1] if cand["linear_shift"].notna().sum() > 3 else float("nan")
        qc[label] = {"auroc": auroc, "go": bool(auroc >= s["go_auroc"]), "disease_gap": float(gap),
                     "n_control": int(n_c), "n_edits": int(n_e), "positive_pass_frac": pass_frac,
                     "positive_calibrated": bool(pass_frac >= s["pos_pass_frac"]) if not np.isnan(pass_frac) else None,
                     "spearman_model_vs_linear": rho,
                     "n_candidates_z_gt_2": int((cand["z"] > 2).sum())}
        log.info("[%s] %s: AUROC %.3f, positives passing %.2f, model-vs-linear rho %.2f", model, label,
                 auroc, pass_frac, rho if rho == rho else float("nan"))
    return pd.DataFrame(rows), qc


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--models", nargs="*", default=["geneformer", "scgpt"])
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    od = out_dir(cfg, "scores")
    for m in args.models:
        if not any(out_dir(cfg, "emb", m).glob("pert_*.npz")):
            log.warning("no embeddings for %s, skipped", m)
            continue
        df, qc = score_model(m, cfg)
        df.to_csv(od / f"{m}.csv", index=False)
        write_json(qc, od / f"{m}_qc.json")


if __name__ == "__main__":
    main()
