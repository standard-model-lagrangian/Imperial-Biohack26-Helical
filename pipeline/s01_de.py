"""Stage 0.5 inputs / PLAN step 2: donor-level pseudobulk DE per fine label, replication
across Discovery and Replication cohorts, a plain DE baseline ranking, and differential
abundance of the focus labels.

Outputs (outputs/de/):
  de_results.csv        label x cohort x contrast x gene: log2FC, pvalue, padj, baseMean
  replicated.csv        per label x gene: full-cohort stats + replication flags (inflamed vs healthy)
  baseline_ranking.csv  plain DE ranking (our local copy of the leaderboard baseline)
  abundance.csv         per label: share of a donor's focus cells, inflamed vs healthy
"""
from __future__ import annotations

import argparse
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

from common import get_logger, load_config, out_dir

log = get_logger("s01")
warnings.filterwarnings("ignore")


def pseudobulk(focus: ad.AnnData) -> tuple[pd.DataFrame, pd.DataFrame]:
    obs = focus.obs
    keys = obs["individual_id"].astype(str) + "|" + obs["label"].astype(str)
    codes, uniq = pd.factorize(keys)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    counts = (G @ sp.csr_matrix(focus.X)).tocsr()
    meta = obs.assign(key=keys).drop_duplicates("key").set_index("key").loc[uniq,
        ["individual_id", "label", "condition", "cohort", "sex", "age_binned_10"]].copy()
    meta["n_cells"] = np.bincount(codes)
    df = pd.DataFrame.sparse.from_spmatrix(counts, index=uniq, columns=focus.var_names)
    return df, meta


def run_deseq(counts: pd.DataFrame, meta: pd.DataFrame, test: str, ref: str, n_cpus: int, min_group: int):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    meta = meta.copy()
    meta["condition"] = meta["condition"].astype(str)
    meta["sex"] = meta["sex"].astype(str)
    meta["age"] = meta["age_binned_10"].astype(float)
    groups = meta["condition"].value_counts()
    if groups.get(test, 0) < min_group or groups.get(ref, 0) < min_group:
        return None
    X = counts.loc[meta.index].sparse.to_dense().astype(int)
    keep = (X >= 10).sum(0) >= min_group
    X = X.loc[:, keep]
    design = "~sex + age + condition" if meta["sex"].nunique() > 1 else "~age + condition"
    inf = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(counts=X, metadata=meta[["condition", "sex", "age"]], design=design,
                       refit_cooks=True, inference=inf, quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", test, ref], inference=inf, quiet=True)
    ds.summary()
    res = ds.results_df[["baseMean", "log2FoldChange", "pvalue", "padj"]].copy()
    res["n_test"] = int(groups[test])
    res["n_ref"] = int(groups[ref])
    return res


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--labels", nargs="*", help="subset of labels (default: all focus labels)")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    d = cfg["de"]
    st = cfg["states"]
    out = out_dir(cfg, "de")
    focus = ad.read_h5ad(out_dir(cfg) / "focus_cells.h5ad")
    counts, meta = pseudobulk(focus)
    meta = meta[meta["n_cells"] >= d["min_cells_per_donor"]]
    labels = args.labels or cfg["focus_labels"]

    rows = []
    contrasts = [(st["control"], st["reference"], ["All", "Discovery", "Replication"]),
                 (st["secondary"], st["reference"], ["All"])]
    for label in labels:
        m_label = meta[meta["label"] == label]
        for test, ref, cohorts in contrasts:
            for cohort in cohorts:
                m = m_label[m_label["condition"].isin([test, ref])]
                if cohort != "All":
                    m = m[m["cohort"] == cohort]
                res = run_deseq(counts, m, test, ref, d["n_cpus"], d["min_donors_per_group"])
                if res is None:
                    log.info("%s | %s vs %s | %s: too few donors, skipped", label, test, ref, cohort)
                    continue
                res = res.reset_index(names="gene").assign(label=label, cohort=cohort, contrast=f"{test}_vs_{ref}")
                rows.append(res)
                log.info("%s | %s vs %s | %s: %d genes, %d padj<%.2f", label, test, ref, cohort,
                         len(res), (res["padj"] < d["padj"]).sum(), d["padj"])
    de = pd.concat(rows, ignore_index=True)
    de.to_csv(out / "de_results.csv", index=False)

    # Replication: inflamed vs healthy, same sign in both cohorts with nominal p < rep_p in each.
    main_c = f"{st['control']}_vs_{st['reference']}"
    x = de[de["contrast"] == main_c].pivot_table(index=["label", "gene"], columns="cohort",
                                                  values=["log2FoldChange", "pvalue", "padj"])
    x.columns = [f"{a}_{b}" for a, b in x.columns]
    x = x.reset_index()
    for col in ["log2FoldChange_Discovery", "log2FoldChange_Replication", "pvalue_Discovery", "pvalue_Replication"]:
        if col not in x:
            x[col] = np.nan
    has_rep = x["pvalue_Discovery"].notna() & x["pvalue_Replication"].notna()
    same_sign = np.sign(x["log2FoldChange_Discovery"]) == np.sign(x["log2FoldChange_Replication"])
    nominal = (x["pvalue_Discovery"] < d["rep_p"]) & (x["pvalue_Replication"] < d["rep_p"])
    sig_all = x["padj_All"] < d["padj"]
    x["replication_tested"] = has_rep
    x["replicated"] = sig_all & has_rep & same_sign & nominal
    # Labels where one cohort lacks donors: fall back to full-cohort significance, flagged.
    x["significant_unreplicated"] = sig_all & ~has_rep
    x["direction"] = np.where(x["log2FoldChange_All"] > 0, "up", "down")
    x.to_csv(out / "replicated.csv", index=False)
    log.info("replicated genes per label:\n%s", x[x["replicated"]].groupby("label").size())

    # Plain DE baseline: best full-cohort padj across labels, then |log2FC|; no filtering.
    b = de[(de["contrast"] == main_c) & (de["cohort"] == "All")].dropna(subset=["padj"])
    b = b.assign(abs_lfc=b["log2FoldChange"].abs()).sort_values(["padj", "abs_lfc"], ascending=[True, False])
    b = b.drop_duplicates("gene").reset_index(drop=True)
    b["rank"] = np.arange(1, len(b) + 1)
    b[["rank", "gene", "label", "log2FoldChange", "padj"]].to_csv(out / "baseline_ranking.csv", index=False)

    # Differential abundance of focus labels (focus cells kept in full, so shares are natural).
    share = pd.crosstab(focus.obs["individual_id"], focus.obs["label"], normalize="index")
    cond = focus.obs.drop_duplicates("individual_id").set_index("individual_id")["condition"].astype(str)
    ab = []
    for label in share.columns:
        a = share.loc[cond[cond == st["control"]].index.intersection(share.index), label]
        h = share.loc[cond[cond == st["reference"]].index.intersection(share.index), label]
        stat = mannwhitneyu(a, h, alternative="two-sided")
        ab.append({"label": label, "mean_share_inflamed": a.mean(), "mean_share_healthy": h.mean(),
                   "log2_ratio": np.log2((a.mean() + 1e-4) / (h.mean() + 1e-4)), "pvalue": stat.pvalue})
    pd.DataFrame(ab).to_csv(out / "abundance.csv", index=False)
    log.info("done")


if __name__ == "__main__":
    main()
