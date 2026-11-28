"""Measure donor-level detection for DE candidates across the released atlas."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_donor_de import INPUT_SHA, LABELS, field, sha

SENTINELS = {"ITGA4", "JAK2", "NOD2", "OSM", "OSMR"}
GROUP = ["label", "condition", "cohort"]


def aggregate(atlas, index, requested_ids):
    with h5py.File(atlas) as h5:
        obs = pd.DataFrame({key: field(h5["obs"][key]) for key in GROUP + ["individual_id"]})
        features = pd.Index(field(h5["var/gene_ids"]))
        genes = index[index.gene_id.isin(requested_ids)].copy().reset_index(drop=True)
        selected = features.get_indexer(genes.gene_id)
        if len(genes) != len(requested_ids) or (selected < 0).any() or not features.is_unique:
            raise ValueError("Candidate Ensembl IDs must map uniquely to the atlas")
        donor_label = ["individual_id", *GROUP]
        profiles = obs.groupby(donor_label, observed=True, sort=True).size().rename("n_cells").reset_index()
        row_ids = pd.MultiIndex.from_frame(profiles[donor_label]).get_indexer(pd.MultiIndex.from_frame(obs[donor_label]))
        if (row_ids < 0).any():
            raise ValueError("Missing donor or cell label")
        shape = (len(profiles), len(genes))
        counts = np.zeros(shape, dtype=np.int64)
        detections = np.zeros(shape, dtype=np.int32)
        library_sizes = np.zeros(len(profiles), dtype=np.int64)
        x = h5["X"]
        ptr = x["indptr"][:].astype(np.int64)
        for start in range(0, len(obs), 2000):
            end = min(start + 2000, len(obs))
            span = slice(ptr[start], ptr[end])
            values = x["data"][span].astype(np.int64)
            block = sparse.csr_matrix((values, x["indices"][span], ptr[start:end+1] - ptr[start]),
                                      shape=(end-start, len(features)))
            np.add.at(library_sizes, row_ids[start:end], np.asarray(block.sum(axis=1)).ravel())
            subset = block[:, selected]
            donor_sum = sparse.csr_matrix((np.ones(end-start, dtype=np.int32),
                                           (row_ids[start:end], np.arange(end-start))),
                                          shape=(len(profiles), end-start))
            umi = (donor_sum @ subset).tocoo()
            detected = (donor_sum @ (subset > 0).astype(np.int32)).tocoo()
            counts[umi.row, umi.col] += umi.data
            detections[detected.row, detected.col] += detected.data
        profiles["library_umi"] = library_sizes
        profiles["focus_label_kept_in_full"] = profiles.label.isin(LABELS.values())
        if not ((counts > 0) == (detections > 0)).all() or np.any(detections > profiles.n_cells.to_numpy()[:, None]):
            raise ValueError("Inconsistent donor detection counts")
        if library_sizes.min() <= 0 or np.any(counts.sum(axis=1) > library_sizes):
            raise ValueError("Invalid donor library totals")
        return profiles, genes, counts, detections


def report(profiles, genes, counts, detections):
    groups = profiles.groupby(GROUP, observed=True).indices
    combinations = pd.MultiIndex.from_product([sorted(profiles[k].unique()) for k in GROUP])
    results = []
    for group in combinations:
        ids = groups.get(group, [])
        selected = profiles.iloc[ids]
        n_cells = selected.n_cells.sum()
        n_detected = (counts[ids] > 0).sum(axis=0)
        cells_detected = detections[ids].sum(axis=0)
        if len(ids):
            cpm = counts[ids] / selected.library_umi.to_numpy()[:, None] * 1e6
            q25, median, q75 = np.quantile(cpm, [.25, .5, .75], axis=0)
        else:
            q25 = median = q75 = np.nan
        results.append(pd.DataFrame({"gene_id": genes.gene_id, **dict(zip(GROUP, group)),
                                     "donors_measured": len(ids), "donors_detected": n_detected,
                                     "donor_fraction_detected": n_detected / len(ids) if len(ids) else np.nan,
                                     "cells_measured": n_cells, "cells_detected": cells_detected,
                                     "cell_fraction_detected": cells_detected / n_cells if n_cells else np.nan,
                                     "donor_CPM_q25": q25, "donor_CPM_median": median, "donor_CPM_q75": q75}))
    return pd.concat(results, ignore_index=True)


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=root / "data/IBDverse_TI_atlas_300k_cells.h5ad")
    parser.add_argument("--gene-index", type=Path, default=root / "results/de_pool/gene_index.tsv.gz")
    parser.add_argument("--extra-ids", type=Path, help="Optional extra Ensembl IDs, one per line")
    parser.add_argument("--out", type=Path, required=True, help="New directory")
    args = parser.parse_args()
    if args.out.exists() or sha(args.atlas) != INPUT_SHA["released"]:
        raise ValueError("Expected the verified released atlas and a fresh output directory")
    index = pd.read_table(args.gene_index)
    candidate = index.primary_discovery_concordant | index.fibro_supported_both_alternative_specs
    sentinel = index.symbol.isin(SENTINELS)
    requested = set(index.loc[candidate | sentinel, "gene_id"])
    if args.extra_ids:
        requested.update(line.strip() for line in args.extra_ids.read_text().splitlines() if line.strip())
    index["de_candidate"] = candidate
    index["paper_sentinel"] = sentinel
    profiles, genes, counts, detections = aggregate(args.atlas, index, requested)
    if profiles.n_cells.sum() != 300000 or profiles.label.nunique() != 57 or profiles.individual_id.nunique() != 343:
        raise ValueError("Unexpected atlas coverage")
    coverage = report(profiles, genes, counts, detections)
    args.out.mkdir(parents=True)
    compression = {"method": "gzip", "mtime": 0, "compresslevel": 4}
    for table, name in [(profiles, "donor_profiles"), (genes, "genes"), (coverage, "coverage")]:
        table.to_csv(args.out / f"{name}.tsv.gz", sep="\t", index=False, compression=compression)
    # Matrix rows and columns follow the two metadata TSVs exactly.
    for data in (counts, detections):
        if data.max() > np.iinfo(np.uint32).max:
            raise OverflowError("Donor expression matrix exceeds uint32")
    np.savez_compressed(args.out / "donor_expression.npz", umi_counts=counts.astype(np.uint32),
                        cells_detected=detections.astype(np.uint32))
    print(f"{len(genes)} genes, {len(profiles)} donor–label profiles, {len(coverage)} cohort–condition–label–gene rows")


if __name__ == "__main__":
    main()
