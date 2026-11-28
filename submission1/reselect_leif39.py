"""Re-select Leif's 39 "Open Targets + atlas" genes for programme enrichment and diversity.

Pool: focus-expressed Open Targets CD genes with same-sign donor-level effects in the same
cell type and family FDR < 0.05 in either cohort. Use the primary macrophage fits;
exploratory fibroblast hits must qualify in both released20 and strict10. Exclude mixed
directions across qualifying labels. Keep Leif's clinical and effector tiers fixed.
Programmes: terms at FDR < 0.05 in Frederick's Stage 05 ORA. Non-target machinery genes (proteasome, MHC-I loading,
ribosome, OXPHOS, chaperones) are removed from term members first, so terms that were enriched only through them
drop out; non-IBD disease, cell-cycle and developmental terms are dropped by name. Remaining terms are merged into
programmes when their member sets overlap (Jaccard >= 0.4). Programme weight is -log10(FDR), capped at 10.
Selection: 25 genes by greedy weighted coverage, then the 14 highest Open Targets genes left. A gene's gain is q x the sum over its three best programmes of weight x 0.5^(genes already
picked there), q = 0.6 x scaled Open Targets score + 0.4 x DE strength.
DE strength is 1.0 for significance in both cohorts in one label, or 0.6 otherwise.

Run from the repo root: uv run --no-project --with pandas python -I submission1/reselect_leif39.py
"""
import io
import re
import subprocess

import numpy as np
import pandas as pd

LEIF = "2033d2c871e54c73379efedf7f18898a4678cff1"
N = 39
K_PROG = 25  # picked for programme coverage; the rest are the highest Open Targets genes left in the pool
# ubiquitous signalling/trafficking hubs whose programme membership is generic, not disease-specific
HUBS = {"GRB2", "UBE2D1", "RHOA", "GNB4", "IGF2R"}
# manual review 2026-11-28: weak targets ("nothingburgers") removed from the pool, with the reason
REVIEW_DROP = {
    "NCF2": "CGD gene: loss of function causes IBD-like colitis, so blocking it is the wrong direction",
    "CYBB": "CGD gene (NOX2): loss of function causes IBD-like colitis, so blocking it is the wrong direction",
    "ALOX5": "zileuton (5-LOX inhibitor) gave no benefit in UC; enters only via a 5-ASA annotation",
    "PTPRC": "CD45 pan-leukocyte marker; the rise reflects immune infiltration, not a target",
    "ACTN1": "structural cytoskeletal protein, weak genetics",
    "APOE": "lipoprotein with no IBD target rationale",
    "WAS": "monogenic IBD gene: loss of function causes colitis, so blocking it is the wrong direction",
    "LILRB2": "inhibitory receptor (ILT4): blocking it activates immunity, the wrong direction",
    "SQSTM1": "autophagy cargo receptor: autophagy is protective in CD, p62 build-up is a readout",
    "SERPING1": "C1 inhibitor, interferon-induced: blocking a protease inhibitor is the wrong direction",
    "F13A1": "factor XIII falls in active IBD and substitution was tried as therapy; also a macrophage marker",
    "HIF1A": "the IBD strategy stabilises HIF (PHD inhibitors), so blocking HIF1A contradicts it",
    "STAT2": "type I interferon transducer picked only through interferon effector programmes",
    "TRIM22": "interferon-stimulated effector, same family logic as the dropped ISG effectors",
    "FMNL2": "cytoskeletal formin, same reason as ACTN1",
    "RUNX1": "haematopoietic master regulator, enters only through generic RUNX transcription terms",
    "ENPP2": "enters only through generic GO terms (AU-rich mRNA stability)",
    }
# whole effector families with the same problem: interferon effector GTPases, ISG15/ubiquitin E2 machinery, other ISG effectors
EFFECTOR_FAMILIES = re.compile(r"^(GBP\d|UBE2|IFIT\d|ISG\d|OAS\d|OASL|MX\d|PARP(9|14)|DTX3L|IFI\d+|BST2)")


def git_csv(commit, path, **kw):
    return pd.read_csv(io.BytesIO(subprocess.run(["git", "show", f"{commit}:{path}"], check=True, capture_output=True).stdout), **kw)


def cohort_evidence(pairs):
    """Summarise qualifying gene–label pairs; keep the cohort and label evidence together."""
    discovery = pairs.q_family_Discovery.lt(0.05)
    replication = pairs.q_family_Replication.lt(0.05)
    hits = pairs.loc[pairs.concordant & (discovery | replication)].copy()
    hits["direction"] = np.where(hits.log2FC_Discovery.gt(0), "up", "down")
    hits["discovery"] = discovery.loc[hits.index]
    hits["replication"] = replication.loc[hits.index]
    keys = ["gene_id", "label_code", "direction"]
    primary = hits[hits.specification.eq("primary")]
    fibro = hits[hits.label_code.eq("fibro") & hits.specification.isin(["released20", "strict10"])]
    # The same cohort must clear FDR in both exploratory specifications.
    fibro = fibro.groupby(keys).filter(lambda g: g.specification.nunique() == 2)
    fibro = fibro.groupby(keys, as_index=False)[["discovery", "replication"]].all()
    labels = pd.concat([primary, fibro[fibro.discovery | fibro.replication]], ignore_index=True)
    labels = labels[labels.groupby("gene_id").direction.transform("nunique").eq(1)].copy()
    labels["cohorts"] = np.select(
        [labels.discovery & labels.replication, labels.discovery], ["both", "Discovery"], default="Replication")
    labels["de_strength"] = np.where(labels.cohorts.eq("both"), 1.0, 0.6)
    labels["label_cohorts"] = labels.label_code + "=" + labels.cohorts
    return labels.sort_values("label_code").groupby("gene_id").agg(
        de_direction=("direction", "first"), label_cohorts=("label_cohorts", ";".join),
        de_strength=("de_strength", "max"))


MACHINERY = re.compile(r"^(PSM[ABCDEFG]\d+|POMP|ADRM1|B2M|TAP[12]|TAPBP|HLA-|RP[LS]\d|MRP[LS]|COX\d|ATP5|NDUF|UQCR|ATP6V|CYC[S1]$|EIF\d|"
                       r"HSP|DNAJ|CALR|PDIA|UBA52|UBB|UBC|RPS27A|SEM1|ELO[BC]$)")
DROP_TERM = re.compile(r"(?:Parkinson|Alzheimer|Huntington|Amyotrophic|Prion|neurodegeneration|Spinocerebellar|virus|Viral|HIV|Vpu|Vif|"
                       r"Coronavirus|Influenza|Measles|cancer|Cell Cycle|Mitotic|Mitosis|M Phase|G1 S|G2 M|S Phase|Cdc|Cyclin|APC C|"
                       r"DNA Replication|Pre-Replicative|Origins|Orc1|Chromatid|Anaphase|Metaphase|GTSE1|AURKA|Emi1|p53|Somitogenesis|"
                       r"Gastrulation|Paraxial|Nervous System|Axon|Synaptic|Cardiac|Cystic Fibrosis|ABC Transporter Disorders|"
                       r"Myc Targets|UV Response|Transport of Small Molecules|Metabolism of Amino Acids|Polyamines|Ornithine|"
                       r"Hedgehog|GLI|Hh Mutants|PCP|AXIN|DVL|Beta-Catenin by the Destruction)", re.I)

U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t", index_col=0)
ra = git_csv(LEIF, "results/ranked_all.tsv", sep="\t")
old39 = ra[ra.source == "Open Targets + atlas"].sort_values("rank").symbol.head(N).tolist()
clinical_effector = ra.loc[ra.source.ne("Open Targets + atlas"), "symbol"]
eligible = U[U.in_focus_cells & U.ot_cd_overall.gt(0) & U.symbol.notna() & U.neg_hard.isna()
             & U.exclude.isna() & ~U.neg_soft.fillna("").str.contains("housekeeping")
             & ~U.symbol.isin(clinical_effector) & ~U.symbol.isin(HUBS | REVIEW_DROP.keys())
             & ~U.symbol.str.match(EFFECTOR_FAMILIES, na=False)]
pairs = pd.read_table("results/de_pool/gene_label_evidence.tsv.gz")
pool = eligible.join(cohort_evidence(pairs), how="inner").copy()
pool["OT"] = pool.ot_cd_overall
pool["q"] = 0.6 * (pool.OT / pool.OT.max()) + 0.4 * pool.de_strength
if len(pool) < N or not pool.symbol.is_unique:
    raise ValueError("Need at least 39 eligible genes with unique symbols")

T = pd.read_csv("submission1/frederick_ora_terms.csv")
T = T[T.padj.lt(0.05) & ~T.term.str.contains(DROP_TERM)].copy()
T["w"] = (-np.log10(T.padj)).clip(upper=10)
terms = {}
for (lib, term), d in T.groupby(["library", "term"]):
    genes = {g for s in d.genes.dropna() for g in s.split(";") if not MACHINERY.match(g)}
    if len(genes) >= 3:
        terms[f"{lib}: {term}"] = (d.w.max(), genes)

# merge redundant terms into programmes
progs = []
for name, (w, genes) in sorted(terms.items(), key=lambda kv: -kv[1][0]):
    for p in progs:
        if len(genes & p["seed"]) / len(genes | p["seed"]) >= 0.4:
            p["genes"] |= genes; p["terms"].append(name); break
    else:
        progs.append({"name": name, "w": w, "seed": set(genes), "genes": set(genes), "terms": [name]})

sym_prog = {}
for i, p in enumerate(progs):
    for g in p["genes"]:
        sym_prog.setdefault(g, []).append(i)
pool["n_programmes"] = pool.symbol.map(lambda g: len(sym_prog.get(g, [])))
evidence_cols = ["symbol", "OT", "q", "de_direction", "label_cohorts", "de_strength", "n_programmes"]
pool[evidence_cols].sort_values(["q", "symbol"], ascending=[False, True]).round(4).to_csv(
    "submission1/leif39_candidate_pool.tsv", sep="\t")

counts, picked = {}, []
cand = pool.copy()
while len(picked) < K_PROG and len(cand):
    # a gene claims at most its three best programmes, so signalling hubs do not win on breadth alone
    gain = cand.apply(lambda r: r.q * sum(sorted((progs[i]["w"] * 0.5 ** counts.get(i, 0) for i in sym_prog.get(r.symbol, [])), reverse=True)[:3]), axis=1)
    if gain.max() <= 0:
        gain = cand.q  # fill by quality once no programme gain is left
    k = gain.idxmax()
    picked.append((k, float(gain[k])))
    for i in sym_prog.get(cand.at[k, "symbol"], []):
        counts[i] = counts.get(i, 0) + 1
    cand = cand.drop(k)

for k in pool.sort_values("OT", ascending=False).index:
    if len(picked) >= N:
        break
    if k not in {x for x, _ in picked}:
        picked.append((k, 0.0))
new = pool.loc[[k for k, _ in picked]].copy()
new.insert(0, "pick", range(1, len(new) + 1))
new["gain"] = [g for _, g in picked]
new["programmes"] = new.symbol.map(lambda g: "; ".join(progs[i]["name"] for i in sorted(sym_prog.get(g, []), key=lambda i: -progs[i]["w"])[:4]))
new["was_in_old39"] = new.symbol.isin(old39)
new["route"] = ["programme coverage"] * min(K_PROG, len(new)) + ["Open Targets score"] * max(0, len(new) - K_PROG)
new[["pick", *evidence_cols, "gain", "route", "programmes", "was_in_old39"]].round(4).to_csv("submission1/leif39_reselected.tsv", sep="\t")
P = pd.DataFrame([{"programme": p["name"], "weight": round(p["w"], 2), "n_terms": len(p["terms"]), "n_genes": len(p["genes"]),
                   "old39": ", ".join(sorted(set(old39) & p["genes"])), "new39": ", ".join(sorted(set(new.symbol) & p["genes"]))} for p in progs])
P[["programme", "weight", "old39", "new39", "n_terms", "n_genes"]].to_csv(
    "submission1/leif39_programme_coverage.tsv", sep="\t", index=False)

cov = lambda genes: (sum(1 for p in progs if p["genes"] & set(genes)), round(sum(p["w"] for p in progs if p["genes"] & set(genes)), 1))
print(f"eligible pool {len(pool)}; terms kept {len(terms)}; programmes {len(progs)} (total weight {sum(p['w'] for p in progs):.0f})")
print(f"pool genes in any programme: {(pool.n_programmes > 0).sum()}")
print("programmes covered (n, weight): old 39", cov(old39), "| new 39", cov(new.symbol))
print("kept from old:", ", ".join(new.symbol[new.was_in_old39]))
print("new:", ", ".join(new.symbol[~new.was_in_old39]))
print("dropped:", ", ".join(g for g in old39 if g not in set(new.symbol)))
print("\nmean OT: old", round(U.loc[U.symbol.isin(old39), "ot_cd_overall"].mean(), 3), "new", round(new.OT.mean(), 3))
print("\ntop programmes and their picks:")
for p in sorted(progs, key=lambda p: -p["w"])[:25]:
    print(f"  {p['w']:5.1f} {p['name'][:70]:<70} | {', '.join(sorted(set(new.symbol) & p['genes']))}")
print("\n" + ", ".join(f"{r.pick}.{r.symbol}" for r in new.itertuples()))

# what the swap does to Leif's top 100 under the probe hypotheses
top = git_csv(LEIF, "results/top100.csv").gene.tolist()
alt = [g for g in top if g not in set(old39)] + new.symbol.tolist()
if len(alt) != 100 or len(set(alt)) != 100 or alt[:-N] != top[:-N]:
    raise ValueError("Re-selection must keep the fixed 61 ranks and yield 100 unique genes")
V = U[U.in_atlas & U.symbol.notna()].copy()
ex = V.exclude.fillna("")
coding = ~ex.isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
V["ot_rank"] = V.ot_max.where(coding).rank(ascending=False, method="first")
trial = (V.clin_verdict.notna() | V.uc_verdict.notna() | (V.clinical.fillna(0) >= 0.45)) & ~ex.eq("supportive or off-mechanism drug target")
cur = coding & ~V.symbol.str.startswith("HLA-") & (trial | V.list_effector_genes | V.list_rare_variant | (V.gwas_cd_score.fillna(0) >= 0.8) | (V.animal.fillna(0) >= 0.5))
H = {"H1 OT100": coding & (V.ot_rank <= 100), "H2 OT300": coding & (V.ot_rank <= 300), "H3 curated": cur, "H4 focus": cur & V.in_focus_cells,
     "Frederick DE pool": V.index.isin(pool.index)}
print("\nLeif top 100, tier 4 = old 39 vs re-selected 39:")
for name, lst in [("old", top), ("re-selected", alt)]:
    print(f"  {name:12s}", {k: len(set(lst) & set(V.symbol[m])) for k, m in H.items()}, "| programmes", cov(lst))

pd.DataFrame({"rank": range(1, 101), "gene": alt}).to_csv("submission1/alt_leif_top100_reselected39.csv", index=False)
