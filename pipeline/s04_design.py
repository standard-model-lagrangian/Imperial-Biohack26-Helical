"""Stage 0.6-0.7: controls and the perturbation design table.

For each label: candidate edits (KO/KD for genes up in CD, OE for genes down in CD),
detection-matched null genes with the same edit types, optional drug-like PATHWAY edits
(PROGENy) with same-size set-nulls.

Output: outputs/design/edits.csv with one row per edit:
  label, edit_id, edit_type, genes (;-separated), target_gene, role, detection, quintile
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd

from common import get_logger, load_config, out_dir

log = get_logger("s04")


def progeny_weights(top: int, cfg: dict | None = None) -> pd.DataFrame | None:
    if cfg is not None:  # reuse the network cached by s06
        cached = out_dir(cfg, "activity") / "progeny_net.csv"
        if cached.exists():
            net = pd.read_csv(cached)
            net = net.assign(aw=net["weight"].abs()).sort_values("aw", ascending=False).groupby("source").head(top)
            return net.rename(columns={"source": "pathway", "target": "gene"})
    try:
        import decoupler as dc
    except ImportError:
        log.warning("decoupler not installed: PATHWAY edits skipped")
        return None
    try:
        if hasattr(dc, "op") and hasattr(dc.op, "progeny"):
            net = dc.op.progeny(organism="human", top=top)
        else:
            net = dc.get_progeny(organism="human", top=top)
    except Exception as e:  # needs internet (OmniPath)
        log.warning("PROGENy download failed (%s): PATHWAY edits skipped", e)
        return None
    return net.rename(columns={"source": "pathway", "target": "gene"})


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--no-knockdown", action="store_true", help="skip KD edits to halve compute")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    d = cfg["design"]
    rng = np.random.default_rng(cfg["build"]["seed"])
    out = out_dir(cfg)

    mc = ad.read_h5ad(out / "metacells.h5ad")
    gt = pd.read_csv(out / "gene_table.csv").set_index("symbol")
    cand = pd.read_csv(out / "candidates.csv")
    allowed = gt.index[gt["exclusion"].isna() & ~gt["duplicate_copy"]]
    net = progeny_weights(d["pathway"]["top_genes"], cfg) if d["pathway"]["enabled"] else None
    lr_path = out_dir(cfg, "signalling") / "lr_axes.csv"
    lr = pd.read_csv(lr_path) if lr_path.exists() else None
    if lr is None:
        log.warning("no ligand-receptor axes (s07 not run): receptor edits skipped")

    rows = []
    for label, cl in cand.groupby("label"):
        ctrl = mc[(mc.obs["label"] == label) & (mc.obs["state"] == "control")]
        det = pd.Series(np.asarray((ctrl.X > 0).mean(0)).ravel(), index=mc.var_names)
        types_used = set()
        n = 0

        def add(edit_type, genes, target, role, detection=np.nan, quintile=-1, source="candidate_list"):
            nonlocal n
            n += 1
            rows.append({"label": label, "edit_id": f"{edit_type}:{target}:{n}", "edit_type": edit_type,
                         "genes": ";".join(genes), "target_gene": target, "role": role,
                         "detection": detection, "quintile": quintile, "source": source})

        # Candidate edits
        done = set()
        for _, r in cl.iterrows():
            role = "positive" if r["is_positive"] else "candidate"
            done.add(r["gene"])
            if r["direction"] == "down":
                add("OE", [r["gene"]], r["gene"], role, r["detection"]); types_used.add("OE")
            else:
                add("KO", [r["gene"]], r["gene"], role, r["detection"]); types_used.add("KO")
                if not args.no_knockdown:
                    add("KD", [r["gene"]], r["gene"], role, r["detection"]); types_used.add("KD")

        # Receptors of replicated ligand-receptor axes, knocked out in the RECEIVING cell type.
        # A one-cell model cannot see a signal arriving from another cell; editing the receiver
        # is how we ask "what if this incoming signal were blocked?" (flaw 4).
        if lr is not None:
            ax = lr[(lr["receiver"] == label) & lr["replicated"]].sort_values("score", ascending=False)
            for _, r in ax.iterrows():
                genes = [g for g in str(r["receptor"]).split("_") if g in det.index and g not in done]
                if not genes:
                    continue
                done.update(genes)
                add("KO", genes, genes[0] if len(genes) == 1 else r["receptor"],
                    "candidate", float(det[genes].min()), source=f"signalling:{r['sender']}:{r['ligand']}")
                types_used.add("KO")

        # Detection-matched nulls: same quintiles as the candidates' detection rates
        edges = np.quantile(cl["detection"], np.linspace(0, 1, 6))
        edges[0], edges[-1] = cfg["candidates"]["min_detection"], 1.0 + 1e-9
        pool = det[det.index.isin(allowed) & ~det.index.isin(cl["gene"])
                   & ~det.index.isin(cfg["candidates"]["positive_controls"])]
        for q in range(5):
            in_bin = pool[(pool >= edges[q]) & (pool < edges[q + 1])]
            if len(in_bin) == 0:
                continue
            pick = rng.choice(in_bin.index, size=min(d["nulls_per_quintile"], len(in_bin)), replace=False)
            for g in pick:
                for t in sorted(types_used):
                    add(t, [g], g, "null", float(det[g]), q)

        # Drug-like pathway edits + set-nulls of matched size
        if net is not None:
            sizes = []
            for g in cl["gene"]:
                pw = d["pathway"]["map"].get(g)
                if not pw:
                    continue
                genes = [x for x in net.loc[net["pathway"] == pw, "gene"] if x in det.index and det[x] > 0]
                if genes:
                    add("PATHWAY", genes, g, "candidate" if g not in cfg["candidates"]["positive_controls"] else "positive",
                        float(det.get(g, np.nan)))
                    sizes.append(len(genes))
            if sizes:
                size = int(np.median(sizes))
                expressed = pool[pool > 0].index
                for i in range(d["pathway"]["n_set_nulls"]):
                    genes = list(rng.choice(expressed, size=min(size, len(expressed)), replace=False))
                    add("SETNULL", genes, f"set{i}", "set_null")

        log.info("%s: %d edits", label, n)

    df = pd.DataFrame(rows)
    path = out_dir(cfg, "design") / "edits.csv"
    df.to_csv(path, index=False)
    log.info("wrote %s: %d edits\n%s", path, len(df), df.groupby(["label", "role"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
