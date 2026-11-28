#!/usr/bin/env python
"""GO / pathway ORA on cohort-consistent, within-cell-type DE genes.

Input : results/de_pool/gene_label_evidence.tsv.gz (Frederick, Stage 05 limma-voom)
Rule  : per cell label (primary spec, inflamed vs healthy, CD163-hi / CD163-lo /
        ITGA4+ macrophages), both cohorts tested, q_family < 0.05 in >= 1 cohort,
        the other cohort same sign or not significant, |log2FC| >= 1 in a
        significant cohort. Ig / ribosomal / MT / ambient / immediate-early removed.
Test  : one-sided hypergeometric vs genes tested in both cohorts, BH per list x library.
"""
import argparse
import os
import re
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import hypergeom  # noqa: E402

HERE = Path(__file__).resolve().parent
LABELS = {"cd163_hi": "Macrophages CD163-hi", "cd163_lo": "Macrophages CD163-lo",
          "itga4": "Macrophages ITGA4+"}
ARTEFACT = re.compile(
    r"^(?:IGH[AGMDEVJ]|IGK[CVJ]|IGL[CVJL]|JCHAIN$|RP[LS]\d+[A-Z]?\d*L?$|RPLP\d$|RPSA$|MT-"
    r"|(?:REG1A|REG1B|REG3A|REG4|DEFA5|DEFA6|PLA2G2A|LCN2|IL7R|FOS|FOSB|JUN|JUNB|JUND"
    r"|IER2|IER3|EGR1|ATF3|DUSP1|KLF2|KLF4|ZFP36|NR4A1)$)")


def read_gmt(p):
    sets = {}
    for line in open(p, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 2:
            sets[f[0]] = {g.split(",")[0].strip().upper() for g in f[2:] if g.strip()}
    return sets


def ora(query, bg, lib, lo=10, hi=500):
    q = set(query) & bg
    N, n, rows, tests = len(bg), len(q), [], 0
    for term, mem in lib.items():
        m = mem & bg
        if not lo <= len(m) <= hi:
            continue
        tests += 1
        hit = q & m
        if hit:
            rows.append((term, len(hit), len(m), (len(hit) / n) / (len(m) / N),
                         hypergeom.sf(len(hit) - 1, N, len(m), n), ";".join(sorted(hit))))
    r = pd.DataFrame(rows, columns=["term", "overlap", "set_size", "fold", "pvalue", "genes"])
    if r.empty:
        return r
    r = r.sort_values("pvalue").reset_index(drop=True)
    q_ = r.pvalue.values * tests / np.arange(1, len(r) + 1)
    r["padj"] = np.minimum(1, np.minimum.accumulate(q_[::-1])[::-1])
    return r


def dotplot(r, title, out, top=15):
    s = r.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8.5, 0.38 * len(s) + 1.4))
    sc = ax.scatter(s.fold, range(len(s)), s=30 + 18 * s.overlap, c=-np.log10(s.padj),
                    cmap="viridis", edgecolor="k", linewidth=0.4)
    ax.set_yticks(range(len(s)))
    ax.set_yticklabels([re.sub(r"\s*R-HSA-\d+$", "", t)[:70] for t in s.term], fontsize=8)
    ax.set_xlabel("Fold enrichment")
    ax.set_title(title, fontsize=10)
    fig.colorbar(sc, ax=ax, pad=0.01).set_label("-log10 FDR")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--de", type=Path, default=HERE / "input" / "gene_label_evidence.tsv.gz")
    ap.add_argument("--gmt-dir", type=Path, default=HERE / "gene_sets")
    ap.add_argument("--out", type=Path, default=HERE / "output")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--min-lfc", type=float, default=1.0)
    a = ap.parse_args()
    (a.out / "plots").mkdir(parents=True, exist_ok=True)

    d = pd.read_csv(a.de, sep="\t")
    d = d[(d.specification == "primary") & (d.contrast == "inflamed_vs_healthy")
          & d.label_code.isin(LABELS)
          & d.log2FC_Discovery.notna() & d.log2FC_Replication.notna()].copy()
    d = d[~d.symbol.astype(str).str.match(ARTEFACT)]
    sD, sR = d.q_family_Discovery < a.fdr, d.q_family_Replication < a.fdr
    lD, lR = d.log2FC_Discovery, d.log2FC_Replication
    opposite = sD & sR & (np.sign(lD) != np.sign(lR))
    big = (sD & (lD.abs() >= a.min_lfc)) | (sR & (lR.abs() >= a.min_lfc))
    d["hit"] = (sD | sR) & ~opposite & big
    d["direction"] = np.where(sD, np.sign(lD), np.sign(lR))
    d["direction"] = d.direction.map({1.0: "up", -1.0: "down"})
    d["cohorts"] = np.select([sD & sR, sD, sR], ["both", "Discovery", "Replication"], "")
    hits = d[d.hit]
    hits[["symbol", "gene_id", "label_code", "direction", "cohorts", "log2FC_Discovery",
          "q_family_Discovery", "log2FC_Replication", "q_family_Replication"]].sort_values(
        ["label_code", "direction", "symbol"]).to_csv(a.out / "de_genes.csv", index=False)

    bg = set(d.symbol.str.upper())
    lists = {"up": set(hits[hits.direction == "up"].symbol.str.upper()),
             "down": set(hits[hits.direction == "down"].symbol.str.upper())}
    lists["all"] = lists["up"] | lists["down"]

    res = []
    for gmt in sorted(a.gmt_dir.glob("*.gmt")):
        lib = read_gmt(gmt)
        for name, genes in lists.items():
            r = ora(genes, bg, lib)
            if r.empty:
                continue
            r.insert(0, "library", gmt.stem)
            r.insert(0, "gene_list", name)
            res.append(r)
            s = r[r.padj < a.fdr]
            if name != "all" and len(s):
                dotplot(s, f"{gmt.stem}: {name} ({len(genes)} genes)",
                        a.out / "plots" / f"{name}_{gmt.stem}.png")
    res = pd.concat(res, ignore_index=True)
    sig = res[res.padj < a.fdr]
    sig.to_csv(a.out / "pathways_significant.csv", index=False)

    lines = [f"background {len(bg)} genes",
             f"genes: {len(lists['all'])} (up {len(lists['up'])}, down {len(lists['down'])})"]
    for lc, nm in LABELS.items():
        h = hits[hits.label_code == lc]
        lines.append(f"  {nm}: up {(h.direction == 'up').sum()}, down {(h.direction == 'down').sum()}")
    lines.append(f"significant pathways (FDR < {a.fdr}):")
    for name in ("up", "down", "all"):
        x = sig[sig.gene_list == name]
        lines.append(f"  {name}: {len(x)} " + str(x.library.value_counts().to_dict()))
    lines.append(f"  unique terms over all lists: {sig.term.nunique()}")
    (a.out / "counts.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
