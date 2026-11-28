"""Build audited donor-by-label count profiles for the IBDverse DE comparisons."""
import argparse
import gzip
import hashlib
import json
import platform
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy
from scipy import sparse

LABELS = {
    "itga4": "Macrophages ITGA4+", "cd163_hi": "Macrophages CD163-hi",
    "cd163_lo": "Macrophages CD163-lo", "fibro": "Fibroblasts",
    "s100": "Monocytes S100A8/9+", "sod2": "Monocytes SOD2+",
    "ccl3": "Macrophages CCL3/4+ CXCL9/10+",
}
META = ["individual_id", "sanger_sample_id", "condition", "cohort", "sex", "age_binned_10",
        "chip_version", "bead_version", "chip_lot", "gem_lot", "atlas"]
PANELS = {
    "T": ["CD3D", "CD3E", "TRAC"], "plasma": ["MZB1", "DERL3", "JCHAIN"],
    "glial": ["SOX10", "PLP1", "MPZ", "CDH19"], "cycling": ["MKI67", "TOP2A", "CDK1"],
}
MARKERS = ["FCGR3B", "CXCR2", "FCN1", "VCAN", "CSF1R", "CD68", "HLA-DRA",
           "C1QA", "DEFA5", "DEFA6", "REG1A", "IGHA1", "IGKC", "JCHAIN"]
INPUT_SHA = {
    "released": "cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a",
    "strict": "7a257745da6812e10426624cfea58e9542ab0e52e06e1792195aaf27e1c46370",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def field(node):
    if node.attrs.get("encoding-type") == "nullable-string-array":
        if node["mask"][:].any():
            raise ValueError(f"Missing values in {node.name}")
        return node["values"].asstr()[:]
    if isinstance(node, h5py.Group):
        values = node["categories"]
        categories = values.asstr()[:] if values.dtype.kind in "OS" else values[:]
        return pd.Categorical.from_codes(node["codes"][:], categories)
    return node.asstr()[:] if node.dtype.kind in "OS" else node[:]


def aggregate(path, mode, output, donor_meta=None, source_cells=None):
    if sha(path) != INPUT_SHA[mode]:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    masks = ["released", "pre_doublet"] if mode == "released" else ["strict", "lineage_sensitivity"]
    with h5py.File(path) as h:
        obs = pd.DataFrame({k: field(h["obs"][k]) for k in META + ["label", "cell_id"]})
        if not obs.cell_id.is_unique:
            raise ValueError("Duplicate cell identifiers")
        donors = obs[META].drop_duplicates().sort_values("individual_id").reset_index(drop=True)
        if len(donors) != 343 or not donors.individual_id.is_unique or not donors.sanger_sample_id.is_unique:
            raise ValueError("Ambiguous donor metadata")
        if donor_meta is not None:
            pd.testing.assert_frame_equal(donors.astype(str), donor_meta.astype(str))
        selected = obs.label.isin(LABELS.values()).to_numpy()
        cells = obs.loc[selected, ["cell_id", "individual_id", "label"]].astype(str).set_index("cell_id")
        if mode == "strict":
            pd.testing.assert_frame_equal(cells, source_cells.loc[cells.index])
        if len(cells) != {"released": 69005, "strict": 63094}[mode]:
            raise ValueError("Unexpected focus population")
        features = pd.DataFrame({"gene_id": field(h["var/gene_ids"]), "symbol": field(h["var/_index"])})
        if not features.gene_id.is_unique or not features.symbol.is_unique:
            raise ValueError("Ambiguous gene lookup")
        features.to_csv(output / f"{mode}_genes.tsv", sep="\t", index=False)
        symbols = pd.Index(features.symbol)
        lookup = {k: symbols.get_indexer(v) for k, v in {**PANELS, "markers": MARKERS}.items()}
        if any(np.any(ix < 0) for ix in lookup.values()):
            raise ValueError("Missing a required QC marker")
        mt = np.asarray(symbols.str.startswith("MT-"))
        hb = np.asarray(symbols.str.fullmatch(r"HB[ABDEGMQZ][0-9]*"))
        donor_index = pd.Index(donors.individual_id).get_indexer(obs.individual_id)
        label_index = pd.Index(LABELS.values()).get_indexer(obs.label)
        n_donor, n_gene = len(donors), len(features)
        group = label_index * n_donor + donor_index
        n_group = len(LABELS) * n_donor
        totals = {k: np.zeros((n_group, n_gene), dtype=np.int64) for k in masks}
        records = []
        X = h["X"]
        ptr = X["indptr"][:].astype(np.int64)
        for start in range(0, len(obs), 1200):
            end = min(start + 1200, len(obs))
            keep = selected[start:end]
            if not keep.any():
                continue
            span = slice(ptr[start], ptr[end])
            vals = X["data"][span]
            if not np.all(np.isfinite(vals) & (vals >= 0) & (vals == np.floor(vals))):
                raise ValueError("Invalid count entries")
            block = sparse.csr_matrix((vals, X["indices"][span], ptr[start:end+1]-ptr[start]),
                                      shape=(end-start, n_gene))[keep].astype(np.int64)
            ix = group[start:end][keep]
            total = np.asarray(block.sum(axis=1)).ravel()
            qc = pd.DataFrame({"group": ix, "cell_umi": total, "cell_genes": block.getnnz(axis=1),
                               "mt_pct": 100 * np.asarray(block[:, mt].sum(axis=1)).ravel() / np.maximum(total, 1)})
            hb_counts = np.asarray(block[:, hb].sum(axis=1)).ravel()
            qc["standard_gates"] = (qc.cell_genes >= 200) & (qc.mt_pct <= 20) & (100 * hb_counts <= 5 * total)
            for name in PANELS:
                qc[name] = (block[:, lookup[name]] > 0).getnnz(axis=1) >= 2
            qc["off_lineage"] = qc[["T", "plasma", "glial"]].any(axis=1)
            marker_detection = (block[:, lookup["markers"]] > 0).toarray()
            qc[MARKERS] = marker_detection
            records.append(qc)
            for mask in masks:
                take = np.ones(len(qc), bool)
                if mask == "lineage_sensitivity":
                    take = ~qc.off_lineage.to_numpy()
                elif mask == "pre_doublet":
                    take = qc.standard_gates.to_numpy()
                ids = np.flatnonzero(take)
                mapping = sparse.csr_matrix((np.ones(len(ids), dtype=np.int64), (ix[take], ids)),
                                            shape=(n_group, len(qc)))
                chunk = (mapping @ block).tocoo()
                totals[mask][chunk.row, chunk.col] += chunk.data
        all_qc = pd.concat(records, ignore_index=True)
        summaries = []
        for mask in masks:
            qc = all_qc
            if mask == "lineage_sensitivity":
                qc = qc.loc[~qc.off_lineage]
            elif mask == "pre_doublet":
                qc = qc.loc[qc.standard_gates]
                if len(qc) != 63259:
                    raise ValueError("Pre-doublet gates disagree with the stage 01 attrition record")
            grouped = qc.groupby("group")
            metrics = grouped.agg(n_cells=("cell_umi", "size"), library_umi=("cell_umi", "sum"),
                                  median_cell_umi=("cell_umi", "median"), median_cell_genes=("cell_genes", "median"),
                                  median_mt_pct=("mt_pct", "median"), max_cell_umi=("cell_umi", "max"))
            metrics = metrics.join(grouped[list(PANELS) + ["off_lineage"] + MARKERS].sum().add_prefix("cells_"))
            metrics = metrics.reindex(range(n_group))
            count_cols = ["n_cells", "library_umi"] + [c for c in metrics if c.startswith("cells_")]
            metrics[count_cols] = metrics[count_cols].fillna(0).astype(np.int64)
            summed = totals.pop(mask)
            if not np.array_equal(summed.sum(axis=1), metrics.library_umi):
                raise ValueError("Pseudobulk sum mismatch")
            for i, (code, label) in enumerate(LABELS.items()):
                rows = slice(i*n_donor, (i+1)*n_donor)
                counts = summed[rows]
                if counts.max() > np.iinfo(np.int32).max:
                    raise OverflowError("Counts exceed on-disk int32 capacity")
                with gzip.GzipFile(filename=str(output / f"{mask}_{code}.i32.gz"), mode="wb",
                                   compresslevel=3, mtime=0) as stream:
                    stream.write(counts.astype("<i4").tobytes())
                meta = donors.copy()
                meta["label_code"], meta["label"], meta["mask"] = code, label, mask
                meta["detected_genes"] = (counts > 0).sum(axis=1)
                summaries.append(pd.concat([meta, metrics.iloc[rows].reset_index(drop=True)], axis=1))
    return donors, cells, pd.concat(summaries, ignore_index=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--released", type=Path, required=True)
    p.add_argument("--clean", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    donors, cells, released = aggregate(args.released, "released", args.out)
    _, _, strict = aggregate(args.clean, "strict", args.out, donors, cells)
    summaries = pd.concat([released, strict], ignore_index=True)
    summaries.to_csv(args.out / "profiles.tsv", index=False, sep="\t")
    manifest = {"inputs": INPUT_SHA, "source_sha256": sha(Path(__file__)),
                "python": platform.python_version(), "numpy": np.__version__, "h5py": h5py.__version__,
                "pandas": pd.__version__, "scipy": scipy.__version__,
                "profiles": summaries.groupby("mask").n_cells.sum().to_dict(),
                "files": {f.name: sha(f) for f in sorted(args.out.iterdir())}}
    (args.out / "counts_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(manifest["profiles"], flush=True)


if __name__ == "__main__":
    main()
