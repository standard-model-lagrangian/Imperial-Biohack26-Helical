"""Build the per-label model inputs: donor-balanced reference and control metacells.

Edits are applied on the fly by the model runners (edits.py), so only the unedited cells are
stored. The reference uses the lineage-level reference for rare labels (config).

Output: outputs/inputs/<label>.h5ad with obs: state (reference/control), label, individual_id,
orig_total; var: gene_ids, ref_median, ref_high (per-total reference stats for edits).
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import get_logger, load_config, out_dir, slug
from edits import reference_stats

log = get_logger("s05")


def donor_balanced(obs: pd.DataFrame, n_max: int, rng) -> np.ndarray:
    """Round-robin over donors so no donor dominates; returns positional indices."""
    by_donor = {d: list(rng.permutation(np.where(obs["individual_id"].values == d)[0]))
                for d in obs["individual_id"].unique()}
    picked = []
    while len(picked) < n_max and any(by_donor.values()):
        for d in list(by_donor):
            if by_donor[d]:
                picked.append(by_donor[d].pop())
                if len(picked) >= n_max:
                    break
    return np.array(sorted(picked), dtype=int)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    b = cfg["build"]
    rng = np.random.default_rng(b["seed"])
    mc = ad.read_h5ad(out_dir(cfg) / "metacells.h5ad")
    obs = mc.obs

    for label in cfg["focus_labels"]:
        ref_labels = [label]
        own_ref = obs[(obs["label"] == label) & (obs["state"] == "reference")]
        n_ref_donors, n_ref_mc = own_ref["individual_id"].nunique(), len(own_ref)
        too_few = n_ref_donors < cfg["min_reference_donors"] or n_ref_mc < cfg["min_reference_metacells"]
        if too_few and label in cfg["lineage_reference"]:
            ref_labels = cfg["lineage_reference"][label]
            log.info("%s: %d healthy donors / %d metacells, using lineage reference %s",
                     label, n_ref_donors, n_ref_mc, ref_labels)

        ctrl_mask = ((obs["label"] == label) & (obs["state"] == "control")).values
        ref_mask = (obs["label"].isin(ref_labels) & (obs["state"] == "reference")).values
        ci = np.where(ctrl_mask)[0][donor_balanced(obs[ctrl_mask], b["max_control_per_label"], rng)]
        ri = np.where(ref_mask)[0][donor_balanced(obs[ref_mask], b["max_reference_per_label"], rng)]
        sub = mc[np.concatenate([ri, ci])].copy()
        sub.obs["state"] = ["reference"] * len(ri) + ["control"] * len(ci)
        sub.obs["block_label"] = label

        Xr = np.asarray(sp.csr_matrix(sub.X[: len(ri)]).todense(), dtype=np.float64)
        stats = reference_stats(Xr, sub.obs["orig_total"].values[: len(ri)], cfg["design"]["oe_quantile"])
        sub.var["ref_median"] = stats["median"]
        sub.var["ref_high"] = stats["high"]
        path = out_dir(cfg, "inputs") / f"{slug(label)}.h5ad"
        sub.write_h5ad(path, compression="gzip")
        log.info("%s: %d reference (%d donors), %d control (%d donors) -> %s", label, len(ri),
                 sub.obs.iloc[: len(ri)]["individual_id"].nunique(), len(ci),
                 sub.obs.iloc[len(ri):]["individual_id"].nunique(), path.name)


if __name__ == "__main__":
    main()
