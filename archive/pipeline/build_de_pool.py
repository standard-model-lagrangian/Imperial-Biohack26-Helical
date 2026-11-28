"""Export focus-cell DE evidence for downstream joins, without ranking interventions."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1]
source = root / "results/stage_05_donor_de"
out = root / "results/de_pool"
out.mkdir(exist_ok=True)
keys = ["gene_id", "symbol", "label_code", "contrast"]
rows = []
for spec in ["primary", "strict10", "released20"]:
    tab = pd.read_table(source / "full" / f"{spec}.tsv.gz")
    tab = tab[tab.contrast.eq("inflamed_vs_healthy")]
    if spec != "primary":
        tab = tab[tab.label_code.eq("fibro")]
    metrics = ["log2FC", "CI_low", "CI_high", "q_family", "mean_logCPM", "n_test", "n_reference"]
    paired = tab.pivot(index=keys, columns="cohort", values=metrics)
    paired.columns = ["_".join(x) for x in paired.columns]
    paired = paired.reset_index()
    paired["specification"] = spec
    paired["concordant"] = paired.log2FC_Discovery * paired.log2FC_Replication > 0
    paired["discovery_supported"] = paired.concordant & (paired.q_family_Discovery < .05)
    paired["both_supported"] = paired.discovery_supported & (paired.q_family_Replication < .05)
    rows.append(paired)
long = pd.concat(rows, ignore_index=True)
assert not long.duplicated(keys+["specification"]).any()
long.to_csv(out/"gene_label_evidence.tsv.gz", sep="\t", index=False)
index = pd.read_csv(next((root/"results").glob("stage_01*/tables/gene_qc_summary.csv")),usecols=["gene_ids","gene_symbol"]).rename(columns={"gene_ids":"gene_id","gene_symbol":"symbol"})
assert index.gene_id.is_unique
strong = long[long.specification.eq("primary")]
fib = long[long.label_code.eq("fibro") & long.both_supported].groupby("gene_id").specification.nunique()
index["primary_tested_any_cohort"] = index.gene_id.isin(strong.gene_id)
index["primary_tested_both_same_label"] = index.gene_id.isin(strong.dropna(subset=["q_family_Discovery","q_family_Replication"]).gene_id)
index["primary_discovery_concordant"] = index.gene_id.isin(strong.loc[strong.discovery_supported,"gene_id"])
index["primary_both_fdr"] = index.gene_id.isin(strong.loc[strong.both_supported,"gene_id"])
index["fibro_supported_both_alternative_specs"] = index.gene_id.isin(fib[fib==2].index)
index.to_csv(out/"gene_index.tsv.gz",sep="\t",index=False)
print(index.iloc[:,2:].sum())
print(index[index.primary_discovery_concordant|index.fibro_supported_both_alternative_specs].shape)
