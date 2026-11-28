"""Re-select Leif's 39 "Open Targets + atlas" genes for programme enrichment and diversity.

Pool: the 261 genes Leif's step 14 assigns to "Open Targets + atlas" (origin/leif 2033d2c), minus our exclusions,
housekeeping genes and five generic signalling hubs.
Programmes: ORA terms significant in BOTH Szonja's (PyDESeq2) and Frederick's (limma-voom) enrichments
(origin/szonja 269edb5 go_comparison/term_comparison.csv). Non-target machinery genes (proteasome, MHC-I loading,
ribosome, OXPHOS, chaperones) are removed from term members first, so terms that were enriched only through them
drop out; non-IBD disease, cell-cycle and developmental terms are dropped by name. Remaining terms are merged into
programmes when their member sets overlap (Jaccard >= 0.4). Programme weight = the weaker of the two FDRs (-log10, cap 10).
Selection: 25 genes by greedy weighted coverage, then the 14 highest Open Targets genes left. A gene's gain is q x the sum over its three best programmes of weight x 0.5^(genes already
picked there), q = 0.6 x scaled Open Targets score + 0.4 x consensus-DE strength, halved for housekeeping genes.

Run from the repo root: uv run --no-project --with pandas python -I submission1/reselect_leif39.py
"""
import io
import re
import subprocess

import numpy as np
import pandas as pd

LEIF, GO = "2033d2c871e54c73379efedf7f18898a4678cff1", "269edb5"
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
pool = ra[ra.source == "Open Targets + atlas"].set_index("ensembl_id")
pool = pool.join(U[["exclude", "consensus", "consensus_dir", "neg_soft"]])
pool = pool[pool.exclude.isna() & ~pool.neg_soft.fillna("").str.contains("housekeeping") & ~pool.symbol.isin(HUBS) & ~pool.symbol.isin(REVIEW_DROP)
            & ~pool.symbol.str.match(EFFECTOR_FAMILIES)].copy()
cw = pool.consensus.fillna("Z").str[0].map({"A": 1.0, "B": 0.8, "C": 0.6, "D": 0.5, "E": 0.3}).fillna(0.1)
pool["q"] = 0.6 * (pool.OT / pool.OT.max()) + 0.4 * cw
pool.loc[pool.neg_soft.fillna("").str.contains("housekeeping"), "q"] *= 0.5

T = git_csv(GO, "go_comparison/term_comparison.csv")
T = T[(T.status == "shared") & ~T.term_clean.str.contains(DROP_TERM)]
T["w"] = np.minimum(-np.log10(T.padj_A), -np.log10(T.padj_B)).clip(upper=10)
terms = {}
for (lib, term), d in T.groupby(["library", "term_clean"]):
    genes = {g for s in pd.concat([d.genes_A, d.genes_B]).dropna() for g in s.split(";") if not MACHINERY.match(g)}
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
new[["pick", "symbol", "gain", "q", "OT", "consensus", "consensus_dir", "n_programmes", "route", "was_in_old39", "programmes"]].round(3).to_csv("submission1/leif39_reselected.tsv", sep="\t")
P = pd.DataFrame([{"programme": p["name"], "weight": round(p["w"], 2), "n_terms": len(p["terms"]), "n_genes": len(p["genes"]),
                   "old39": ", ".join(sorted(set(old39) & p["genes"])), "new39": ", ".join(sorted(set(new.symbol) & p["genes"]))} for p in progs])
P.to_csv("submission1/leif39_programme_coverage.tsv", sep="\t", index=False)

cov = lambda genes: (sum(1 for p in progs if p["genes"] & set(genes)), round(sum(p["w"] for p in progs if p["genes"] & set(genes)), 1))
print(f"pool {len(pool)} (of 261 after exclusions); terms kept {len(terms)}; programmes {len(progs)} (total weight {sum(p['w'] for p in progs):.0f})")
print(f"pool genes in any programme: {(pool.n_programmes > 0).sum()}")
print("programmes covered (n, weight): old 39", cov(old39), "| new 39", cov(new.symbol))
print("kept from old:", ", ".join(new.symbol[new.was_in_old39]))
print("new:", ", ".join(new.symbol[~new.was_in_old39]))
print("dropped:", ", ".join(g for g in old39 if g not in set(new.symbol)))
print("\nmean OT: old", round(pool[pool.symbol.isin(old39)].OT.mean(), 3), "new", round(new.OT.mean(), 3),
      "| consensus A/B: old", int(pool[pool.symbol.isin(old39)].consensus.fillna("Z").str[0].isin(["A", "B"]).sum()), "new", int(new.consensus.fillna("Z").str[0].isin(["A", "B"]).sum()))
print("\ntop programmes and their picks:")
for p in sorted(progs, key=lambda p: -p["w"])[:25]:
    print(f"  {p['w']:5.1f} {p['name'][:70]:<70} | {', '.join(sorted(set(new.symbol) & p['genes']))}")
print("\n" + ", ".join(f"{r.pick}.{r.symbol}" for r in new.itertuples()))

# what the swap does to Leif's top 100 under the probe hypotheses
top = git_csv(LEIF, "results/top100.csv").gene.tolist()
alt = [g for g in top if g not in set(old39)] + new.symbol.tolist()
V = U[U.in_atlas & U.symbol.notna()].copy()
ex = V.exclude.fillna("")
coding = ~ex.isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
V["ot_rank"] = V.ot_max.where(coding).rank(ascending=False, method="first")
trial = (V.clin_verdict.notna() | V.uc_verdict.notna() | (V.clinical.fillna(0) >= 0.45)) & ~ex.eq("supportive or off-mechanism drug target")
cur = coding & ~V.symbol.str.startswith("HLA-") & (trial | V.list_effector_genes | V.list_rare_variant | (V.gwas_cd_score.fillna(0) >= 0.8) | (V.animal.fillna(0) >= 0.5))
c = V.consensus.str[0]
H = {"H1 OT100": coding & (V.ot_rank <= 100), "H2 OT300": coding & (V.ot_rank <= 300), "H3 curated": cur, "H4 focus": cur & V.in_focus_cells,
     "H7 atlas+OT": c.isin(["A", "B"]) & (V.ot_max.fillna(0) >= 0.05), "H8 atlas": c.isin(["A", "B"])}
print("\nLeif top 100, tier 4 = old 39 vs re-selected 39:")
for name, lst in [("old", top), ("re-selected", alt)]:
    print(f"  {name:12s}", {k: len(set(lst) & set(V.symbol[m])) for k, m in H.items()}, "| programmes", cov(lst))

pd.DataFrame({"rank": range(1, 101), "gene": alt}).to_csv("submission1/alt_leif_top100_reselected39.csv", index=False)
