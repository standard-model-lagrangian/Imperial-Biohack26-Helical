#!/usr/bin/env python3
"""Cross-model agreement and ensemble for the frozen-FM linear-probe ISP (run isp_probe_check.py per model first).

Ensemble score per block = mean of per-model null-calibrated z, each capped at +/-5, (negative = toward healthy). Agreement = number of
models with z < -1 in the healthy-ward direction. The controls and the DE-residual test are repeated on the ensemble.

    uv run --no-project --with pandas --with scipy --with scikit-learn python -I hpc/nemo_ibd_fm/isp_probe_ensemble.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

OUT = Path("results/isp_probe_check")
MODELS = [m for m in ["geneformer", "transcriptformer", "state_se", "scgpt"] if (OUT / f"{m}_probe_isp_blocks.tsv").exists()]
KEY = ["label", "role", "target_gene", "edit_type"]

tabs = {m: pd.read_csv(OUT / f"{m}_probe_isp_blocks.tsv", sep="\t", keep_default_na=False, na_values=[""]) for m in MODELS}
W = tabs[MODELS[0]][KEY + ["n_expressed", "log2FC", "de_score_signed"]].copy()
for m, t in tabs.items():
    W = W.merge(t[KEY + ["z", "z_resid_de"]].rename(columns={"z": f"z_{m}", "z_resid_de": f"zr_{m}"}), on=KEY)
zc = [f"z_{m}" for m in MODELS]
W["z_ens"] = W[zc].clip(-5, 5).mean(axis=1)   # cap so one model with a tight null (scGPT) cannot dominate
W["n_models_healthyward"] = (W[zc] < -1).sum(axis=1)
null = W[W.role == "null_bg"].groupby(["label", "edit_type"]).z_ens.agg(["mean", "std"])
W = W.join(null, on=["label", "edit_type"])
W["z_ens_cal"] = (W.z_ens - W["mean"]) / W["std"]       # re-calibrate the averaged z against the same nulls
W = W.drop(columns=["mean", "std"])
for et in ["KO", "OE"]:
    m = (W.edit_type == et) & W.de_score_signed.notna()
    b1, b0 = np.polyfit(W.loc[m, "de_score_signed"], W.loc[m, "z_ens_cal"], 1)
    W.loc[m, "z_ens_resid_de"] = W.loc[m, "z_ens_cal"] - (b0 + b1 * W.loc[m, "de_score_signed"])

# ------------------------------------------------------------------ pairwise agreement
agree = []
for et in ["KO", "OE"]:
    for sub, mask in [("all blocks", W.edit_type == et), ("candidates", (W.edit_type == et) & (W.role == "candidate"))]:
        s = W[mask]
        for i, a in enumerate(MODELS):
            for b in MODELS[i + 1:]:
                agree.append({"edit": et, "subset": sub, "pair": f"{a} vs {b}", "rho_z": spearmanr(s[f"z_{a}"], s[f"z_{b}"])[0],
                              "rho_z_resid_de": spearmanr(s[f"zr_{a}"], s[f"zr_{b}"])[0]})
agree = pd.DataFrame(agree)

# ------------------------------------------------------------------ controls on the ensemble
def test(name, sel, col, sign):
    c, n = W[sel & (W.edit_type == sel_et[name])][col].dropna(), W[(W.role == "null_bg") & (W.edit_type == sel_et[name])][col].dropna()
    hc, hn = sign * c, sign * n
    return {"set": name, "score": col, "n": len(c), "auroc_expected_dir": roc_auc_score(np.r_[np.ones(len(hc)), np.zeros(len(hn))], np.r_[hc, hn]),
            "mw_p": mannwhitneyu(hc, hn, alternative="greater").pvalue}

intrinsic = W.target_gene.isin(["JAK1", "JAK2", "TYK2", "MAP3K8", "TNF", "TNFSF15"]) & (W.role == "pos_ctrl")
sel_et = {"pos KO cell-intrinsic": "KO", "neg ctrl KO": "KO", "candidates KO": "KO", "NR3C1 OE": "OE"}
rows = []
for col in ["z_ens_cal", "z_ens_resid_de"]:
    rows += [test("pos KO cell-intrinsic", intrinsic, col, -1), test("neg ctrl KO", W.role == "neg_ctrl", col, -1),
             test("candidates KO", W.role == "candidate", col, -1), test("NR3C1 OE", W.target_gene.eq("NR3C1") & (W.role == "pos_ctrl"), col, -1)]
ctrl = pd.DataFrame(rows)

# ------------------------------------------------------------------ gene ranking from candidate KOs
K = W[(W.role == "candidate") & (W.edit_type == "KO")].copy()
G = (K.sort_values("z_ens_cal").groupby("target_gene")
     .agg(best_label=("label", "first"), best_z_ens=("z_ens_cal", "first"), best_z_ens_resid_de=("z_ens_resid_de", "first"),
          n_models_healthyward=("n_models_healthyward", "first"), n_labels_tested=("label", "size"),
          labels_z_below_minus2=("z_ens_cal", lambda s: int((s < -2).sum())), log2FC_best=("log2FC", "first"),
          **{f"z_{m}": (f"z_{m}", "first") for m in MODELS})
     .sort_values("best_z_ens").reset_index())
G.insert(0, "fm_rank", np.arange(1, len(G) + 1))
W.to_csv(OUT / "ensemble_blocks.tsv", sep="\t", index=False)
agree.to_csv(OUT / "ensemble_model_agreement.tsv", sep="\t", index=False)
ctrl.to_csv(OUT / "ensemble_controls_vs_null.tsv", sep="\t", index=False)
G.to_csv(OUT / "ensemble_candidate_ranking.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.precision", 3)
print("models:", MODELS)
print("\n== pairwise Spearman of null-calibrated z\n", agree.to_string(index=False))
print("\n== ensemble controls vs null\n", ctrl.to_string(index=False))
print("\n== candidate genes by best ensemble KO z (top 25)\n", G.head(25).to_string(index=False))
print("\nmodels agreeing (z<-1) on best block:", G.n_models_healthyward.value_counts().sort_index().to_dict())
