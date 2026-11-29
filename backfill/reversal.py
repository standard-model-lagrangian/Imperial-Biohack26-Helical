"""Step 2: footprint reversal against the Stage 05 disease signatures, the validation gate and the DE-echo check.

Rules are fixed in backfill/PREREGISTRATION.md. Run from the repo root:
    uv run --no-project --with pandas,numpy,scipy python -I backfill/reversal.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

B = Path("backfill")
R = B / "refs"
MAC = ["cd163_hi", "cd163_lo", "itga4"]
N_PERM = 1000
rng = np.random.default_rng(20261129)

ANCHORS = {
    "TNFA": "TNF TNFRSF1A TNFRSF1B", "IL12": "IL12A IL12B IL12RB1 IL12RB2", "IL6": "IL6 IL6R IL6ST",
    "IL17A": "IL17A IL17RA IL17RC", "IL13": "IL13 IL13RA1 IL4R", "IL10": "IL10 IL10RA IL10RB",
    "IFNG": "IFNG IFNGR1 IFNGR2", "IL1B": "IL1B IL1A IL1R1 IL1RAP", "IL4": "IL4 IL4R IL2RG", "IL15": "IL15 IL15RA IL2RB",
    "IL21": "IL21 IL21R", "MCSF": "CSF1 CSF1R", "CXCL12": "CXCL12 CXCR4 ACKR3", "HGF": "HGF MET",
    "TRAIL": "TNFSF10 TNFRSF10A TNFRSF10B TNFRSF10C TNFRSF10D", "IFN1": "IFNA1 IFNB1 IFNAR1 IFNAR2", "TGFB1": "TGFB1 TGFBR1 TGFBR2",
}

# ---------------------------------------------------------------- disease signatures: signed z per (label, cohort)
de = pd.read_csv("results/stage_05_donor_de/full/primary.tsv.gz", sep="\t")
de = de[(de.contrast == "inflamed_vs_healthy") & de.symbol.notna()]
de["z"] = np.sign(de.log2FC) * norm.isf(np.clip(de.p, 1e-300, 1) / 2)
sig = {}
for (lab, co), d in de.groupby(["label_code", "cohort"]):
    d = d.reindex(d.z.abs().sort_values(ascending=False).index).drop_duplicates("symbol")
    sig[(lab, co)] = d.set_index("symbol").z
print("signatures:", {k: len(v) for k, v in sig.items()})

# ---------------------------------------------------------------- footprints (weights for switching the footprint ON)
cyto = pd.read_csv(R / "cytosig_signature.centroid", sep="\t")
prog = pd.read_csv(R / "progeny_top500.tsv", sep="\t")
coll = pd.read_csv(R / "collectri.tsv", sep="\t")
fmap = pd.read_csv(B / "footprint_map.tsv", sep="\t")
ctrl = pd.read_csv(B / "controls.tsv", sep="\t")
pool = pd.read_csv(B / "pool.tsv", sep="\t")

wanted = set(fmap.footprint) | set(ctrl.footprint) | {f"CYTO:{c}" for c in cyto.columns}
FP = {}
for f in sorted(wanted):
    kind, name = f.split(":", 1)
    if kind == "CYTO":
        w = cyto[name]
        anchors = set(ANCHORS.get(name, "").split())
    elif kind == "PROG":
        w = prog[prog.source == name].set_index("target").weight
        anchors = set()
    else:
        w = coll[coll.source == name].groupby("target").weight.mean()
        anchors = {name}
    # remove anchors and every pool or control gene mapped to this footprint, so a gene cannot score on its own DE
    anchors |= set(fmap.gene[fmap.footprint == f]) | {g for gs in ctrl.gene[ctrl.footprint == f] for g in gs.split(";")}
    FP[f] = (w[~w.index.isin(anchors)], anchors)


def ulm(s, w, perm=True):
    """t of slope of s ~ w over all signature genes (w = 0 off-footprint); permutation z over shuffled s."""
    x = w.reindex(s.index).fillna(0.0).to_numpy()
    if (x != 0).sum() < 5:
        return np.nan, np.nan, int((x != 0).sum())
    y = s.to_numpy()
    n = len(y)
    def tstat(Y):
        Yc = Y - Y.mean(axis=-1, keepdims=True); xc = x - x.mean()
        r = (Yc @ xc) / (np.sqrt((Yc ** 2).sum(-1)) * np.sqrt((xc ** 2).sum()))
        return r * np.sqrt((n - 2) / (1 - r ** 2))
    t = float(tstat(y[None])[0])
    if not perm:
        return t, np.nan, int((x != 0).sum())
    P = np.stack([rng.permutation(y) for _ in range(N_PERM)])
    tp = tstat(P)
    return t, float((t - tp.mean()) / tp.std()), int((x != 0).sum())


rows = []
for f, (w, anchors) in FP.items():
    for (lab, co), s in sig.items():
        s2 = s[~s.index.isin(anchors)]
        t, z, k = ulm(s2, w)
        rows.append(dict(footprint=f, label=lab, cohort=co, activity_t=t, activity_z=z, n_fp_genes=k))
A = pd.DataFrame(rows)
A.to_csv(B / "reversal_footprints_by_label.tsv", sep="\t", index=False)
mac = A[A.label.isin(MAC)].groupby(["footprint", "cohort"]).agg(activity_z=("activity_z", "mean"), activity_t=("activity_t", "mean"),
                                                                 n_labels=("activity_z", "count")).reset_index()
FZ = mac.pivot(index="footprint", columns="cohort", values="activity_z")
FT = mac.pivot(index="footprint", columns="cohort", values="activity_t")
fib = A[(A.label == "fibro") & (A.cohort == "Replication")].set_index("footprint").activity_z.rename("fibro_Replication_z")
out = FZ.add_suffix("_z").join(FT.add_suffix("_t")).join(fib)
out.to_csv(B / "reversal_footprints.tsv", sep="\t")

# ---------------------------------------------------------------- validation gate (controls: block = reversal is +activity)
gate_rows, passed = [], True
cyto_all = [f"CYTO:{c}" for c in cyto.columns]
for co in ["Discovery", "Replication"]:
    pos = [FZ.loc[f, co] for f in ctrl.footprint[ctrl.role == "positive"]]
    neg = [FZ.loc[f, co] for f in ctrl.footprint[ctrl.role == "negative"]]
    auroc = np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg])
    n_sig = int(sum(p > 1.64 for p in pos))
    med_all = float(np.median(FZ.loc[cyto_all, co]))
    c1, c2, c3 = auroc >= 7 / 9, n_sig >= 2, np.mean(pos) > med_all
    passed &= c1 and c2 and c3
    gate_rows.append(dict(cohort=co, auroc_pos_vs_neg=auroc, cond1_auroc_ge_7of9=c1, n_pos_z_gt_1_64=n_sig, cond2=c2,
                          mean_pos_z=np.mean(pos), median_all_cytosig_z=med_all, cond3=c3, cohort_pass=c1 and c2 and c3))
gate = pd.DataFrame(gate_rows)
gate["GATE_PASSED"] = passed
gate.to_csv(B / "gate.tsv", sep="\t", index=False)
ctab = ctrl.join(out, on="footprint")
ctab.to_csv(B / "controls_scored.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- gene-level reversal (best class; shared footprints give shared scores)
order = {"direct": 0, "receptor": 1, "pathway": 2, "inverse": 3}
fm = fmap.assign(o=fmap.evidence_class.map(order))
best_o = fm.groupby("gene").o.transform("min")
fm = fm[fm.o == best_o]
sign = pool.set_index("symbol").intervention.map({"inhibit": 1.0, "activate": -1.0})
g = []
for gene, d in fm.groupby("gene"):
    s = sign.get(gene, np.nan)
    if d.evidence_class.iloc[0] == "inverse":
        s = -s  # blocking a brake switches the footprint on
    zz = FZ.loc[d.footprint]
    g.append(dict(symbol=gene, scored_footprints=";".join(d.footprint), n_genes_sharing=int(fmap.footprint.isin(d.footprint).sum()),
                  reversal_z_Discovery=s * zz["Discovery"].mean(), reversal_z_Replication=s * zz["Replication"].mean()))
GR = pd.DataFrame(g)
GR["reversal_z_mean"] = GR[["reversal_z_Discovery", "reversal_z_Replication"]].mean(axis=1)
GR["replicated_reversal"] = (GR.reversal_z_Discovery > 1.64) & (GR.reversal_z_Replication > 1.64)
GR.to_csv(B / "reversal_genes.tsv", sep="\t", index=False)

# DE echo: reversal vs the gene's own absolute DE z (mean over cohorts of its max |z| across macrophage labels)
absde = {}
for gene in GR.symbol:
    v = [max(abs(sig[(l, co)].get(gene, 0.0)) for l in MAC) for co in ["Discovery", "Replication"]]
    absde[gene] = np.mean(v)
rho, p = spearmanr(GR.reversal_z_mean, GR.symbol.map(absde), nan_policy="omit")

pd.set_option("display.width", 200)
print("\nControls (label-averaged reversal z if blocked):")
print(ctab[["mechanism", "role", "footprint", "Discovery_z", "Replication_z"]].to_string(index=False))
print("\nGate:"); print(gate.to_string(index=False))
print(f"\nGATE PASSED: {passed}")
print(f"DE echo: Spearman(reversal z, |DE z|) = {rho:.2f} (p {p:.2g}, n {GR.reversal_z_mean.notna().sum()})")
print("\nGene-level reversal:")
print(GR.sort_values("reversal_z_mean", ascending=False).to_string(index=False))
print("\nCytoSig background (Discovery, Replication z):")
print(FZ.loc[cyto_all].sort_values("Discovery", ascending=False).round(2).T.to_string())
