"""Attach donor-deletion and batch/QC sensitivity to DE pool pairs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

KEY = ["label_code", "gene_id"]
CONTRAST = "inflamed_vs_healthy"


def paired(table, metrics):
    wide = table.pivot(index=KEY, columns="cohort", values=metrics)
    wide.columns = ["_".join(pair) for pair in wide.columns]
    return wide.reindex(columns=[f"{metric}_{co}" for metric in metrics for co in ("Discovery", "Replication")])


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, default=root / "results/stage_05_donor_de")
    parser.add_argument("--chip", type=Path, default=root / "results/shared_chip_lot/effects.tsv.gz")
    parser.add_argument("--out", type=Path, default=root / "results/de_pool")
    args = parser.parse_args()

    def stage_effects(scenario):
        table = pd.read_table(args.stage / "full" / f"{scenario}.tsv.gz")
        return table[table.contrast.eq(CONTRAST)]

    main_fit = stage_effects("primary")
    metrics = ["log2FC", "CI_low", "CI_high", "q_family", "loo_low", "loo_high"]
    effects = paired(main_fit, metrics)
    co_names = ("Discovery", "Replication")
    agrees = effects.log2FC_Discovery * effects.log2FC_Replication > 0
    pool = effects[agrees & effects.q_family_Discovery.lt(.05)].copy()
    pool["both_primary_fdr"] = pool.q_family_Replication.lt(.05)
    for co in co_names:
        lower = pool[f"loo_low_{co}"]
        upper = pool[f"loo_high_{co}"]
        effect = pool[f"log2FC_{co}"]
        pool[f"donor_deletion_sign_stable_{co}"] = ((lower*effect > 0) & (upper*effect > 0)).where(
            lower.notna() & upper.notna()).astype("boolean")
    symbols = main_fit.drop_duplicates(KEY).set_index(KEY).symbol
    pool["symbol"] = symbols
    tests = []
    scenarios = pd.read_table(args.stage / "scenarios.tsv")
    for scenario in [*scenarios.scenario[scenarios.scenario.ne("primary")], "shared_chip_lot"]:
        source = pd.read_table(args.chip) if scenario == "shared_chip_lot" else stage_effects(scenario)
        alt = paired(source, ["log2FC", "CI_low", "CI_high", "q_family"]).reindex(pool.index)
        assessed = alt[["log2FC_Discovery","log2FC_Replication"]].notna().all(axis=1)
        same = (alt.log2FC_Discovery*pool.log2FC_Discovery > 0) & (
            alt.log2FC_Replication*pool.log2FC_Replication > 0)
        supports_both = same & alt.q_family_Discovery.lt(.05) & alt.q_family_Replication.lt(.05)
        alt["status"] = np.select([~assessed, ~same, supports_both],
                                  ["unknown", "direction_changed", "same_direction_both_fdr"],
                                  default="same_direction")
        alt["scenario"] = scenario
        tests.append(alt.reset_index())
    combined = pd.concat(tests, ignore_index=True)
    chip_status = combined[combined.scenario.eq("shared_chip_lot")].set_index(KEY).status
    pool["shared_chip_lot_status"] = chip_status
    pool["contrast"] = CONTRAST
    if not len(pool) or combined.duplicated([*KEY, "scenario"]).any():
        raise ValueError("Invalid DE robustness join")
    compression = {"method": "gzip", "mtime": 0}
    pool.reset_index().to_csv(args.out / "pair_robustness.tsv.gz", sep="\t", index=False, compression=compression)
    combined.to_csv(args.out / "pair_sensitivities.tsv.gz", sep="\t", index=False, compression=compression)
    print(pd.crosstab(pool.both_primary_fdr, pool.shared_chip_lot_status).to_string())


if __name__ == "__main__":
    main()
