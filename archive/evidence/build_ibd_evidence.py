#!/usr/bin/env python3
"""
Build a per-gene clinical / genetic evidence table for Crohn's disease (CD) and IBD
from free open databases. First version for the Imperial BioHack x Helical challenge.

Sources (all public, no key needed):
  * Open Targets Platform GraphQL API (release shown in meta, MONDO disease IDs):
      CD  MONDO_0005011 (old EFO_0000384), IBD MONDO_0005265 (old EFO_0003767),
      UC  MONDO_0005101 (old EFO_0000729, context only)
      -> overall association score + datatype scores (genetic_association, clinical,
         literature, animal_model, rna_expression, affected_pathway, somatic_mutation)
         + datasource scores, drug / clinical candidates per disease,
         tractability buckets, biotype, essentiality.
  * GWAS Catalog REST API v2: genome-wide significant associations for CD / IBD / UC,
    with author/Ensembl mapped genes.
  * ChEMBL REST API: drug_indication (MeSH CD D003424, IBD D015212, UC D003093)
    -> mechanisms -> targets -> gene symbols, with max phase for the indication.
  * DGIdb GraphQL: druggable-genome categories + number of drug interactions.

Usage:  python3 build_ibd_evidence.py --out ibd_evidence_v1.csv
Weights are defined in WEIGHTS below and documented in README.md.
"""
import argparse, json, math, sys, time
from collections import defaultdict
import requests
import pandas as pd

OT = "https://api.platform.opentargets.org/api/v4/graphql"
GWAS = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
DGIDB = "https://dgidb.org/api/graphql"

DISEASES = {"CD": "MONDO_0005011", "IBD": "MONDO_0005265", "UC": "MONDO_0005101"}
GWAS_TRAITS = {"CD": "Crohn disease", "IBD": "inflammatory bowel disease", "UC": "ulcerative colitis"}
MESH = {"CD": "D003424", "IBD": "D015212", "UC": "D003093"}

# ---- transparent weighting (a guess, tune on the leaderboard) ----
WEIGHTS = {
    "genetic": 0.35,     # OT genetic_association (CD/IBD) + GWAS Catalog mapped gene
    "clinical": 0.30,    # OT clinical datatype + best drug phase in CD/IBD/UC
    "literature": 0.15,  # OT Europe PMC text mining
    "animal": 0.15,      # OT animal_model (IMPC mouse phenotypes)
    "expression": 0.05,  # OT rna_expression (Expression Atlas DE in disease)
}
UC_DISCOUNT = 0.7        # UC-only evidence counts 70% (atlas is CD ileum)
PHASE_SCORE = {"APPROVAL": 1.0, "PHASE_4": 1.0, "PHASE_3": 0.85, "PHASE_2_3": 0.75,
               "PHASE_2": 0.65, "PHASE_1_2": 0.5, "PHASE_1": 0.4, "EARLY_PHASE_1": 0.3,
               "PRECLINICAL": 0.1, "UNKNOWN": 0.2}

# Manual curation (GUESS-level, from Claude's background knowledge, check before quoting):
# recent IBD pipeline drugs that Open Targets lists for CD/IBD/UC but without a ChEMBL
# mechanism of action, so their targets would otherwise be missed.
CURATED_DRUG_TARGETS = {
    "DUVAKITUG": ["TNFSF15"], "TULISOKIBART": ["TNFSF15"], "AFIMKIBART": ["TNFSF15"],   # anti-TL1A
    "ICOTROKINRA": ["IL23R"], "TESNATILIMAB": ["KLRK1"], "GSK-2330811": ["OSM"],
    "IVARMACITINIB": ["JAK1"], "IVARMACITINIB SULFATE": ["JAK1"], "ZASOCITINIB": ["TYK2"],
    "OMILANCOR": ["LANCL2"], "BALINATUNFIB": ["TNF"], "ADALIMUMAB FOSIMDESONIDE": ["TNF"],
    "VERCIRNON SODIUM": ["CCR9"], "EFMARODOCOKIN ALFA": ["IL22RA1"],
    "REZPEGALDESLEUKIN": ["IL2RA"], "EFAVALEUKIN ALFA": ["IL2RA"], "LUSVERTIKIMAB": ["IL7R"],
    "ROSNILIMAB": ["PDCD1"], "MUFEMILAST": ["PDE4B"], "ECLITASERTIB": ["RIPK1"],
    "TAMUZIMOD": ["S1PR1"], "USNOFLAST": ["NLRP3"], "COBITOLIMOD SODIUM": ["TLR9"],
    "TILPISERTIB FOSMECARBIL": ["MAP3K8"], "GLPG-3970": ["SIK2", "SIK3"], "IZILENDUSTAT": ["EGLN1"],
    "PL-8177": ["MC1R"], "ETIPREDNOL DICLOACETATE": ["NR3C1"],
}

S = requests.Session()


def post(url, q, v=None, tries=4):
    for i in range(tries):
        try:
            r = S.post(url, json={"query": q, "variables": v or {}}, timeout=120)
            r.raise_for_status()
            j = r.json()
            if "errors" in j:
                raise RuntimeError(j["errors"])
            return j["data"]
        except Exception as e:
            if i == tries - 1:
                raise
            print("  retry", url, e, file=sys.stderr); time.sleep(2 * (i + 1))


def get(url, params=None, tries=4):
    for i in range(tries):
        try:
            r = S.get(url, params=params, timeout=120)
            r.raise_for_status()
            return r.json()
        except Exception as e:
            if i == tries - 1:
                raise
            print("  retry", url, e, file=sys.stderr); time.sleep(2 * (i + 1))


# ------------------------------------------------------------------ Open Targets
def ot_associations(efo):
    q = """query($id:String!,$i:Int!){disease(efoId:$id){associatedTargets(page:{index:$i,size:1000}){
      count rows{target{id approvedSymbol biotype} score datatypeScores{id score} datasourceScores{id score}}}}}"""
    rows, i = [], 0
    while True:
        d = post(OT, q, {"id": efo, "i": i})["disease"]["associatedTargets"]
        rows += d["rows"]
        if len(rows) >= d["count"] or not d["rows"]:
            break
        i += 1
    return rows


def ot_drugs(efo):
    q = """query($id:String!){disease(efoId:$id){drugAndClinicalCandidates{count rows{maxClinicalStage
      drug{id name drugType mechanismsOfAction{rows{actionType targets{id approvedSymbol}}}}}}}}"""
    out = []
    for r in post(OT, q, {"id": efo})["disease"]["drugAndClinicalCandidates"]["rows"]:
        d = r.get("drug") or {}
        moa = (d.get("mechanismsOfAction") or {}).get("rows") or []
        if not any(m.get("targets") for m in moa) and d.get("name") in CURATED_DRUG_TARGETS:
            for sym in CURATED_DRUG_TARGETS[d["name"]]:
                out.append(dict(ensembl_id=None, symbol=sym, drug=d["name"], chembl=d.get("id"),
                                stage=r["maxClinicalStage"], action="curated_target", drug_type=d.get("drugType")))
        for m in moa:
            for t in m.get("targets") or []:
                out.append(dict(ensembl_id=t["id"], symbol=t["approvedSymbol"], drug=d.get("name"),
                                chembl=d.get("id"), stage=r["maxClinicalStage"], action=m.get("actionType"),
                                drug_type=d.get("drugType")))
    return out


def ot_targets(ids):
    q = """query($ids:[String!]!){targets(ensemblIds:$ids){id approvedSymbol biotype isEssential
      tractability{label modality value}}}"""
    out = []
    for k in range(0, len(ids), 400):
        out += post(OT, q, {"ids": ids[k:k + 400]})["targets"]
    return out


TRACT_CLIN = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
TRACT_DISC = {"Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket", "Med-Quality Pocket",
              "Druggable Family", "UniProt loc high conf", "GO CC high conf", "UniProt SigP or TMHMM",
              "Literature", "Chemical Probes", "UniProt loc med conf", "GO CC med conf", "Human Protein Atlas loc"}


def tract_bucket(tr):
    on = [(t["modality"], t["label"]) for t in tr or [] if t["value"]]
    mods = lambda labels: sorted({m for m, l in on if l in labels})
    clin = mods(TRACT_CLIN)
    if clin:
        return "clinical_precedence", ",".join(clin)
    disc = mods(TRACT_DISC)
    if disc:
        return "discovery_or_predicted", ",".join(disc)
    return "none", ""


# ------------------------------------------------------------------ GWAS Catalog
def gwas_assocs(trait):
    out, page = [], 0
    while True:
        j = get(GWAS, {"efo_trait": trait, "size": 500, "page": page})
        rows = (j.get("_embedded") or {}).get("associations") or []
        out += rows
        if page >= j["page"]["totalPages"] - 1 or not rows:
            break
        page += 1
    return out


# ------------------------------------------------------------------ ChEMBL
def chembl_drugs():
    rows = []
    for dis, mesh in MESH.items():
        url, params = f"{CHEMBL}/drug_indication.json", {"mesh_id": mesh, "limit": 1000}
        while url:
            j = get(url, params)
            for r in j["drug_indications"]:
                rows.append(dict(dis=dis, mol=r["molecule_chembl_id"], phase=float(r["max_phase_for_ind"] or 0)))
            nxt = j["page_meta"]["next"]
            url, params = ("https://www.ebi.ac.uk" + nxt, None) if nxt else (None, None)
    ind = pd.DataFrame(rows)
    mols = sorted(ind.mol.unique())
    mech = []
    for k in range(0, len(mols), 50):
        j = get(f"{CHEMBL}/mechanism.json", {"molecule_chembl_id__in": ",".join(mols[k:k + 50]), "limit": 1000})
        mech += [dict(mol=m["molecule_chembl_id"], tgt=m["target_chembl_id"], action=m["action_type"])
                 for m in j["mechanisms"] if m["target_chembl_id"]]
    # parent/child: mechanisms are stored on parent molecules; map salts via molecule_hierarchy
    have = {m["mol"] for m in mech}
    miss = [m for m in mols if m not in have]
    parent = {}
    for k in range(0, len(miss), 50):
        j = get(f"{CHEMBL}/molecule.json", {"molecule_chembl_id__in": ",".join(miss[k:k + 50]), "limit": 1000})
        for m in j["molecules"]:
            h = m.get("molecule_hierarchy") or {}
            if h.get("parent_chembl_id") and h["parent_chembl_id"] != m["molecule_chembl_id"]:
                parent[m["molecule_chembl_id"]] = h["parent_chembl_id"]
    ps = sorted(set(parent.values()))
    for k in range(0, len(ps), 50):
        j = get(f"{CHEMBL}/mechanism.json", {"molecule_chembl_id__in": ",".join(ps[k:k + 50]), "limit": 1000})
        inv = defaultdict(list)
        for c, p in parent.items():
            inv[p].append(c)
        for m in j["mechanisms"]:
            if m["target_chembl_id"]:
                for c in inv[m["molecule_chembl_id"]]:
                    mech.append(dict(mol=c, tgt=m["target_chembl_id"], action=m["action_type"]))
    tg = sorted({m["tgt"] for m in mech})
    tsym = defaultdict(set)
    names = {}
    for k in range(0, len(tg), 50):
        j = get(f"{CHEMBL}/target.json", {"target_chembl_id__in": ",".join(tg[k:k + 50]), "limit": 1000})
        for t in j["targets"]:
            if t.get("organism") != "Homo sapiens":
                continue
            for c in t.get("target_components") or []:
                for s in c.get("target_component_synonyms") or []:
                    if s["syn_type"] == "GENE_SYMBOL":
                        tsym[t["target_chembl_id"]].add(s["component_synonym"].upper())
    for k in range(0, len(mols), 50):
        j = get(f"{CHEMBL}/molecule.json", {"molecule_chembl_id__in": ",".join(mols[k:k + 50]), "limit": 1000})
        for m in j["molecules"]:
            names[m["molecule_chembl_id"]] = m.get("pref_name") or m["molecule_chembl_id"]
    out = []
    mech_df = pd.DataFrame(mech)
    for r in ind.merge(mech_df, on="mol").itertuples():
        for s in tsym.get(r.tgt, []):
            out.append(dict(symbol=s, dis=r.dis, drug=names.get(r.mol, r.mol), phase=r.phase, action=r.action,
                            n_components=len(tsym[r.tgt])))
    return pd.DataFrame(out)


# ------------------------------------------------------------------ DGIdb
def dgidb(symbols):
    q = """query($n:[String!]){genes(names:$n){nodes{name geneCategories{name}
           interactions{drug{name approved}}}}}"""
    out = {}
    for k in range(0, len(symbols), 100):
        try:
            nodes = post(DGIDB, q, {"n": symbols[k:k + 100]})["genes"]["nodes"]
        except Exception as e:
            print("  DGIdb batch failed", e, file=sys.stderr); continue
        for n in nodes:
            ints = n.get("interactions") or []
            out[n["name"].upper()] = dict(
                dgidb_categories=";".join(sorted({c["name"] for c in n.get("geneCategories") or []})),
                dgidb_n_drugs=len({i["drug"]["name"] for i in ints}),
                dgidb_n_approved=len({i["drug"]["name"] for i in ints if i["drug"].get("approved")}))
    return out


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="ibd_evidence_v1.csv")
    ap.add_argument("--raw-dir", default=None, help="optional folder to dump raw per-source tables")
    a = ap.parse_args()

    meta = post(OT, "{meta{dataVersion{year month}}}")["meta"]["dataVersion"]
    print(f"Open Targets release {meta['year']}.{meta['month']}", file=sys.stderr)

    # 1. OT associations
    genes = {}
    for dis, efo in DISEASES.items():
        rows = ot_associations(efo)
        print(f"OT {dis}: {len(rows)} associated targets", file=sys.stderr)
        for r in rows:
            g = genes.setdefault(r["target"]["id"], {"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                                                     "biotype": r["target"]["biotype"]})
            g[f"ot_{dis}_overall"] = r["score"]
            for d in r["datatypeScores"]:
                g[f"ot_{dis}_{d['id']}"] = d["score"]
            if dis in ("CD", "IBD"):
                top = sorted(r["datasourceScores"], key=lambda x: -x["score"])[:4]
                g.setdefault("ot_sources", set()).update(f"{x['id']}" for x in top if x["score"] > 0.1)
    df = pd.DataFrame(genes.values())
    df["ot_sources"] = df["ot_sources"].apply(lambda s: ";".join(sorted(s)) if isinstance(s, set) else "")

    # 2. OT drugs
    drugs = []
    for dis, efo in DISEASES.items():
        for d in ot_drugs(efo):
            d["dis"] = dis; drugs.append(d)
    dr = pd.DataFrame(drugs)
    print(f"OT drug-target pairs: {len(dr)}", file=sys.stderr)

    # 3. ChEMBL
    try:
        ch = chembl_drugs()
        print(f"ChEMBL drug-target-gene rows: {len(ch)}", file=sys.stderr)
    except Exception as e:
        print("ChEMBL failed:", e, file=sys.stderr); ch = pd.DataFrame(columns=["symbol", "dis", "drug", "phase", "action", "n_components"])

    # 4. GWAS
    gw = defaultdict(lambda: {"p": 1.0, "n": 0, "sole": False, "traits": set()})
    for dis, trait in GWAS_TRAITS.items():
        rows = gwas_assocs(trait)
        print(f"GWAS {dis}: {len(rows)} associations", file=sys.stderr)
        for r in rows:
            p = r.get("p_value") or 1.0
            if p > 5e-8:
                continue
            mg = sorted({x.upper() for x in r.get("mapped_genes") or [] if x and "-AS" not in x and not x.startswith("LINC")})
            for s in mg:
                e = gw[s]; e["p"] = min(e["p"], p); e["n"] += 1; e["traits"].add(dis)
                e["sole"] |= (len(mg) == 1)

    # 5. tractability / biotype / essentiality from OT
    ids = df.ensembl_id.tolist()
    tt = {t["id"]: t for t in ot_targets(ids)}
    df["tractability_bucket"], df["tractability_modalities"] = zip(*[tract_bucket(tt.get(i, {}).get("tractability")) for i in ids])
    df["ot_is_essential"] = [tt.get(i, {}).get("isEssential") for i in ids]

    # ---- assemble per-gene scores ----
    def col(c): return df[c].fillna(0) if c in df else pd.Series(0.0, index=df.index)
    sym = df.symbol.str.upper()

    df["gwas_best_p"] = [gw[s]["p"] if s in gw else None for s in sym]
    df["gwas_n_assoc"] = [gw[s]["n"] if s in gw else 0 for s in sym]
    df["gwas_traits"] = [";".join(sorted(gw[s]["traits"])) if s in gw else "" for s in sym]
    df["gwas_score"] = [min(1.0, -math.log10(gw[s]["p"]) / 20) * (1.0 if gw[s]["sole"] else 0.5) if s in gw else 0.0
                        for s in sym]

    # best drug phase per gene (OT + ChEMBL), CD/IBD full weight, UC discounted
    best = defaultdict(lambda: (0.0, "", ""))
    def upd(s, sc, label, dis):
        if sc > best[s][0]:
            best[s] = (sc, label, dis)
    for r in dr.itertuples():
        sc = PHASE_SCORE.get(r.stage, 0.2) * (UC_DISCOUNT if r.dis == "UC" else 1)
        upd(r.symbol.upper(), sc, f"{r.drug} ({r.stage}, {r.action})", r.dis)
    pmap = {4: "APPROVAL", 3: "PHASE_3", 2: "PHASE_2", 1: "PHASE_1", 0.5: "EARLY_PHASE_1"}
    for r in ch.itertuples():
        stage = pmap.get(r.phase, "UNKNOWN")
        sc = PHASE_SCORE.get(stage, 0.2) * (UC_DISCOUNT if r.dis == "UC" else 1)
        if r.n_components > 1:   # complex targets (e.g. integrin, IL-12/23 receptor): split credit
            sc *= 0.8
        upd(r.symbol, sc, f"{r.drug} (ChEMBL phase {r.phase:g}, {r.action})", r.dis)
    df["drug_phase_score"] = [best[s][0] for s in sym]
    df["best_drug"] = [best[s][1] for s in sym]
    df["best_drug_indication"] = [best[s][2] for s in sym]
    ndr = pd.concat([dr.assign(symbol=dr.symbol.str.upper())[["symbol", "drug"]], ch[["symbol", "drug"]]])
    cnt = ndr.drop_duplicates().groupby("symbol").drug.nunique()
    df["n_ibd_drugs"] = sym.map(cnt).fillna(0).astype(int)

    mx = lambda *cs: pd.concat([c for c in cs], axis=1).max(axis=1)
    df["genetic"] = mx(col("ot_CD_genetic_association"), col("ot_IBD_genetic_association"),
                       UC_DISCOUNT * col("ot_UC_genetic_association"), df["gwas_score"])
    df["clinical"] = mx(col("ot_CD_clinical"), col("ot_IBD_clinical"), UC_DISCOUNT * col("ot_UC_clinical"),
                        df["drug_phase_score"])
    df["literature"] = mx(col("ot_CD_literature"), col("ot_IBD_literature"), UC_DISCOUNT * col("ot_UC_literature"))
    df["animal"] = mx(col("ot_CD_animal_model"), col("ot_IBD_animal_model"), UC_DISCOUNT * col("ot_UC_animal_model"))
    df["expression"] = mx(col("ot_CD_rna_expression"), col("ot_IBD_rna_expression"), UC_DISCOUNT * col("ot_UC_rna_expression"))
    df["evidence_score"] = sum(w * df[k] for k, w in WEIGHTS.items())
    df["evidence_score"] = df["evidence_score"] / sum(WEIGHTS.values())
    df["n_evidence_types"] = (df[list(WEIGHTS)] > 0.1).sum(axis=1)

    # 6. DGIdb for the top 3000 genes
    top = df.sort_values("evidence_score", ascending=False).head(3000)
    dg = dgidb(top.symbol.tolist())
    print(f"DGIdb: {len(dg)} genes annotated", file=sys.stderr)
    for c in ["dgidb_categories", "dgidb_n_drugs", "dgidb_n_approved"]:
        df[c] = [dg.get(s, {}).get(c) for s in sym]

    def flag(r):
        if r.drug_phase_score > 0 or r.tractability_bucket == "clinical_precedence":
            return "clinical_precedence"
        if r.tractability_bucket == "discovery_or_predicted" or (isinstance(r.dgidb_categories, str) and "DRUGGABLE GENOME" in r.dgidb_categories):
            return "druggable_predicted"
        return "unknown"
    df["druggability_flag"] = df.apply(flag, axis=1)

    def notes(r):
        n = []
        if r.biotype != "protein_coding": n.append(f"biotype={r.biotype}")
        if r.ot_is_essential: n.append("core-essential (DepMap) - safety risk")
        if r.symbol.startswith(("HLA-",)): n.append("HLA: genetic signal hard to target")
        if r.genetic > 0.5 and r.clinical == 0: n.append("genetics-only, no IBD drug yet")
        if r.clinical > 0.5 and r.genetic < 0.1: n.append("clinical-only (drug target without genetic support)")
        if r.best_drug_indication == "UC": n.append("drug evidence from UC only")
        return "; ".join(n)
    df["notes"] = df.apply(notes, axis=1)

    df = df.sort_values("evidence_score", ascending=False).reset_index(drop=True)
    df.insert(0, "evidence_rank", range(1, len(df) + 1))
    front = ["evidence_rank", "symbol", "ensembl_id", "evidence_score", "genetic", "clinical", "literature", "animal",
             "expression", "n_evidence_types", "druggability_flag", "best_drug", "best_drug_indication", "n_ibd_drugs",
             "drug_phase_score", "gwas_best_p", "gwas_n_assoc", "gwas_traits", "gwas_score", "tractability_bucket",
             "tractability_modalities", "dgidb_categories", "dgidb_n_drugs", "dgidb_n_approved", "ot_is_essential",
             "biotype", "ot_sources", "notes"]
    otc = sorted(c for c in df.columns if c.startswith("ot_") and c not in front)
    df = df[front + otc]
    for c in df.select_dtypes("float").columns:
        df[c] = df[c].round(4)
    df.to_csv(a.out, index=False)
    if a.raw_dir:
        import os; os.makedirs(a.raw_dir, exist_ok=True)
        dr.to_csv(f"{a.raw_dir}/opentargets_drug_targets.csv", index=False)
        ch.to_csv(f"{a.raw_dir}/chembl_drug_targets.csv", index=False)
        pd.DataFrame([dict(symbol=s, best_p=v["p"], n_assoc=v["n"], sole_mapped=v["sole"], traits=";".join(sorted(v["traits"])))
                      for s, v in gw.items()]).sort_values("best_p").to_csv(f"{a.raw_dir}/gwas_catalog_genes.csv", index=False)
    print(f"wrote {a.out}: {len(df)} genes, OT release {meta['year']}.{meta['month']}", file=sys.stderr)


if __name__ == "__main__":
    main()
