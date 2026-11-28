"""Verify count and DE artifacts, join the two cohorts and summarize sensitivity."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

KEY = ["contrast", "label_code", "gene_id"]
FIT = ["scenario", "cohort", "contrast", "label_code"]
ARMS = {"inflamed_vs_healthy": ("CD_inflamed", "Healthy"),
        "uninflamed_vs_healthy": ("CD_uninflamed", "Healthy"),
        "inflamed_vs_uninflamed": ("CD_inflamed", "CD_uninflamed")}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_counts(counts):
    manifest = json.loads((counts / "counts_manifest.json").read_text())
    if manifest["source_sha256"] != sha(Path(__file__).with_name("prepare_donor_de.py")):
        raise ValueError("Preparation script differs from the counted run")
    for name, digest in manifest["files"].items():
        if sha(counts / name) != digest:
            raise ValueError(f"Corrupt count input: {name}")


def save(table, path):
    table.to_csv(path, sep="\t", index=False, na_rep="")


def cohort_pairs(table, columns):
    indexed = table[KEY + ["cohort"] + columns]
    left = indexed[indexed.cohort == "Discovery"].drop(columns="cohort")
    right = indexed[indexed.cohort == "Replication"].drop(columns="cohort")
    return left.merge(right, on=KEY, validate="one_to_one", suffixes=("_D", "_R"))


def donor_plot(primary, points, samples, out):
    comparison = "inflamed_vs_healthy"
    hits = primary[primary.contrast == comparison].sort_values(["max_cohort_q", "gene_id"])
    if hits.empty:
        return
    names = hits.label_code.unique()
    fig, axes = plt.subplots(len(names), 2, squeeze=False, figsize=(10, 2.75 * len(names) + 1))
    joined = points[points.contrast == comparison].merge(
        samples[["label_code","cohort","contrast","donor_id","group"]],
        on=["label_code","cohort","contrast","donor_id"], validate="many_to_one")
    rng = np.random.default_rng(42)
    for i, label in enumerate(names):
        for j, direction in enumerate(["higher","lower"]):
            ax = axes[i,j]
            candidates = hits[(hits.label_code == label) & (hits.direction == direction)]
            if candidates.empty:
                ax.set_visible(False)
                continue
            gene = candidates.iloc[0]
            d = joined[(joined.label_code == label) & (joined.gene_id == gene.gene_id)]
            ax.set_title(f"{gene['label']}  ·  {gene.symbol}", loc="left", fontsize=10, fontweight="bold")
            ticks = []
            for x, (co, group) in enumerate([(c, g) for c in ["Discovery","Replication"]
                                              for g in ["Healthy","CD_inflamed"]]):
                vals = d[(d.cohort == co) & (d.group == group)].sort_values("donor_id").logCPM
                ax.scatter(x+rng.uniform(-.18,.18,len(vals)), vals, s=15, alpha=.75, linewidths=0,
                           color="#396a85" if group == "Healthy" else "#b15b38")
                ax.plot([x-.21,x+.21],[vals.median()]*2, color="#21272a", lw=1.6)
                ticks.append(f"{co}\n{'Healthy' if group == 'Healthy' else 'Inflamed CD'}")
            ax.set_xticks(range(4), ticks, fontsize=7.5)
            ax.set_ylabel("log₂ CPM", fontsize=8)
            ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("Donor expression in inflamed CD and healthy biopsies", ha="left", x=.075,
                 fontsize=15, fontweight="bold")
    fig.text(.075,.022,"Each point is one biopsy. Bars show group medians. Gene selection uses the larger of the two cohort FDRs.", fontsize=8)
    fig.tight_layout(rect=[0,.045,1,.95], h_pad=1.4)
    fig.savefig(out / "donor_expression.png", dpi=150, facecolor="white")
    plt.close(fig)


def summarize(counts, out):
    load = lambda name: pd.read_table(out / name, keep_default_na=False)
    if sha(counts / "profiles.tsv") != sha(out / "profiles.tsv"):
        raise ValueError("Fitted and prepared profiles differ")
    profiles = load("profiles.tsv")
    cohorts = profiles.groupby("individual_id").cohort.nunique()
    if not (cohorts == 1).all() or len(cohorts) != 343:
        raise ValueError("Cohort leakage or missing donors")
    by_cond = profiles.groupby(["mask","label","condition","cohort"], as_index=False).agg(
        cells=("n_cells", "sum"), donors_present=("n_cells", lambda x: (x > 0).sum()),
        lineage_flags=("cells_off_lineage", "sum"), cycling_flags=("cells_cycling", "sum"))
    save(by_cond, out / "qc_by_condition.tsv")
    plans = load("scenarios.tsv").set_index("scenario")
    status = load("eligibility.tsv")
    summaries, stability = [], []
    primary = None
    for name, plan in plans.iterrows():
        tab = pd.read_table(out / "full" / f"{name}.tsv.gz")
        if tab.duplicated(KEY + ["cohort"]).any() or set(tab.scenario) != {name}:
            raise ValueError(f"Duplicate hypotheses or wrong scenario: {name}")
        for _, family in tab.groupby(["cohort","contrast"]):
            np.testing.assert_allclose(family.q_family, false_discovery_control(family.p), rtol=1e-10)
        if not ((tab.CI_low <= tab.log2FC) & (tab.log2FC <= tab.CI_high)).all():
            raise ValueError("Invalid confidence interval")
        expected = status[status.scenario == name]
        m = profiles[(profiles["mask"] == plan["mask"]) & (profiles.n_cells >= plan.floor) &
                     (profiles.library_umi >= 10000)]
        if plan.chemistry in {"chip_g","shared_gem"}:
            m = m[m.chip_version == "chip-g"]
        elif plan.chemistry == "known_adjusted":
            m = m[m.chip_version.isin(["chip-b","chip-g"])]
        if len(expected) != 7 * 2 * len(ARMS) or expected.duplicated(FIT).any():
            raise ValueError("Incomplete test register")
        for record in expected.itertuples(index=False):
            a, b = ARMS[record.contrast]
            d = m[(m.label_code == record.label_code) & (m.cohort == record.cohort)]
            if plan.chemistry == "shared_gem":
                d = d[d.condition.isin([a,b]) & (d.gem_lot != "NA")]
                d = d[d.groupby("gem_lot").condition.transform("nunique") == 2]
            if (sum(d.condition == a), sum(d.condition == b)) != (record.n_test, record.n_reference):
                raise ValueError("Inconsistent design denominator")
        fitted = tab.groupby(FIT, as_index=False).agg(
            observed=("gene_id","size"), discoveries=("q_family",lambda x: (x < .05).sum()))
        summary = expected.merge(fitted, on=FIT, how="left", validate="one_to_one")
        if not (summary.observed.fillna(0) == summary.tested_genes).all():
            raise ValueError(f"Output and eligibility disagree for {name}")
        summaries.append(summary.drop(columns="observed"))
        if name == "primary":
            common = cohort_pairs(tab, ["symbol","qc_note","n_test","n_reference","log2FC","CI_low",
                                        "CI_high","q_family","loo_low","loo_high"])
            same = common.log2FC_D * common.log2FC_R > 0
            primary = common[(common.q_family_D < .05) & (common.q_family_R < .05) & same].copy()
            primary = primary.rename(columns={"symbol_D":"symbol","qc_note_D":"qc_note"}).drop(columns=["symbol_R","qc_note_R"])
            primary["loo_sign_stable"] = np.logical_and.reduce(
                [primary[f"loo_{bound}_{co}"] * primary[f"log2FC_{co}"] > 0
                 for co in ["D","R"] for bound in ["low","high"]])
            continue
        paired = primary[KEY+["log2FC_D"]].rename(columns={"log2FC_D":"primary_effect"}).merge(
            cohort_pairs(tab, ["log2FC","q_family"]), on=KEY, how="left", validate="one_to_one")
        paired["scenario"] = name
        paired["both_tested"] = paired[["log2FC_D","log2FC_R"]].notna().all(axis=1)
        paired["direction_retained"] = (paired.log2FC_D*paired.primary_effect > 0) & (paired.log2FC_R*paired.primary_effect > 0)
        paired["supported_again"] = paired.direction_retained & (paired.q_family_D < .05) & (paired.q_family_R < .05)
        stability.append(paired)
    stability = pd.concat(stability, ignore_index=True)
    save(stability, out / "replicated_sensitivities.tsv")
    checks = stability.groupby(KEY, as_index=False).agg(sensitivities_tested=("both_tested","sum"),
            sensitivities_same_direction=("direction_retained","sum"), sensitivities_both_fdr=("supported_again","sum"))
    primary = primary.merge(checks, on=KEY, validate="one_to_one")
    primary["max_cohort_q"] = primary[["q_family_D","q_family_R"]].max(axis=1)
    primary["direction"] = np.where(primary.log2FC_D > 0, "higher", "lower")
    primary["label"] = primary.label_code.map(profiles.set_index("label_code").label.to_dict())
    save(primary.sort_values(["contrast","max_cohort_q","gene_id"]), out / "replicated.tsv")
    samples = load("primary_sample_diagnostics.tsv")
    points = pd.read_table(out / "replicated_donor_logCPM.tsv.gz")
    expected_points = primary[["n_test_D","n_test_R","n_reference_D","n_reference_R"]].sum().sum()
    if len(points) != expected_points or points.duplicated(KEY+["cohort","donor_id"]).any():
        raise ValueError("Incomplete per-donor evidence")
    donor_plot(primary, points, samples, out)
    (out / "plot_version.txt").write_text(f"matplotlib {matplotlib.__version__}\n")
    for (co, label, comparison), group in points.groupby(["cohort","label_code","contrast"]):
        s = samples[(samples.cohort==co)&(samples.label_code==label)&(samples.contrast==comparison)]
        if set(s.donor_id) != set(group.donor_id):
            raise ValueError("Per-donor expression disagrees with fitted samples")
    save(pd.concat(summaries, ignore_index=True), out / "fit_summary.tsv")
    scripts = [Path(__file__).with_name(x) for x in
               ["prepare_donor_de.py","fit_donor_de.R","summarize_donor_de.py","run_donor_de.sh"]]
    save(pd.DataFrame([{"script":s.name,"sha256":sha(s)} for s in scripts]), out / "code_versions.tsv")
    files = [f for f in sorted(out.rglob("*")) if f.is_file() and f.name != "checksums.sha256"]
    (out / "checksums.sha256").write_text("".join(f"{sha(f)}  {f.relative_to(out)}\n" for f in files))
    print(f"Verified {len(status)} planned fits and {len(primary)} cohort-supported gene–label pairs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path)
    parser.add_argument("results", type=Path, nargs="?")
    args = parser.parse_args()
    check_counts(args.counts)
    if args.results is not None:
        summarize(args.counts, args.results)
