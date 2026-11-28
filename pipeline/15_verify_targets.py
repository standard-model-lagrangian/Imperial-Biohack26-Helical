"""For each gene: drugs that target it (Amass GeneCore), their IBD trials, and the published trial results (BiomedCore). Usage: amass_verify_targets.py <store_dir> <genes.txt> <ibd_trials.tsv> <out_prefix>"""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from amass_client import Amass  # noqa: E402

STORE, GENES, TRIALS, OUT = sys.argv[1:5]
am = Amass(STORE)
genes = [g.strip() for g in open(GENES) if g.strip()]
trials = list(csv.DictReader(open(TRIALS), delimiter="\t"))
by_drug = defaultdict(list)
for t in trials:
    for d in t["drugs"].split("; "):
        if d:
            by_drug[d.upper()].append(t)
P23 = ("PHASE2", "PHASE2/PHASE3", "PHASE3")

ids = {}
for i in range(0, len(genes), 50):
    for r in am.lookup("genecore", [{"symbol": g} for g in genes[i:i + 50]], note="verify: gene lookup") or []:
        if r.get("amassIds"):
            ids[r["input"]["symbol"]] = r["amassIds"][0]
rows, papers = [], []
for g in genes:
    rec = am.get("genecore", f"records/{ids[g]}", {"include": "referencesDrugCore"}, note="verify: gene record") if g in ids else {}
    drugs = []
    for d in (rec.get("referencesDrugCore") or [])[:60]:
        try:
            dr = am.get("drugcore", f"records/{d}", note="verify: drug record")
        except Exception:
            continue
        acts = {m.get("actionType") for m in (dr.get("mechanismsOfAction") or []) if any(x.get("symbol") == g for x in (m.get("targets") or []))}
        ntar = len({x.get("symbol") for m in (dr.get("mechanismsOfAction") or []) for x in (m.get("targets") or [])})
        drugs.append((dr["name"], dr.get("maxClinicalStage"), ";".join(sorted(a for a in acts if a)), ntar))
    tested = [(n, st, a, k) for n, st, a, k in drugs if any(t["phase"] in P23 for t in by_drug.get(n.upper(), [])) and k <= 5]
    for name, stage, act, _ in tested:
        ts = [t for t in by_drug[name.upper()] if t["phase"] in P23]
        res = am.get("biomedcore", "records", {"query": f"{name} Crohn's disease OR ulcerative colitis", "publicationTypes": "Clinical Trial", "limit": 4},
                     note=f"verify: trial results for {name}") or []
        hits = [p for p in res if re.search(re.escape(name), f"{p.get('title') or ''} {p.get('abstract') or ''}", re.I)
                and re.search(r"crohn|colitis|inflammatory bowel", f"{p.get('title') or ''} {p.get('abstract') or ''}", re.I)]
        for p in hits:
            papers.append({"gene": g, "drug": name, "action": act, "pmid": p.get("pmid"), "year": (p.get("publicationDate") or "")[:4], "journal": p.get("journal"),
                           "title": p.get("title"), "conclusion": (p.get("abstract") or "")[-600:], "url": p.get("url")})
        rows.append({"gene": g, "drug": name, "action": act, "max_stage_any_indication": stage, "ibd_phase2_3_trials": len(ts),
                     "crohns_trials": sum("crohn" in t["conditions"].lower() for t in ts), "uc_trials": sum("colitis" in t["conditions"].lower() for t in ts),
                     "completed": sum(t["status"] == "COMPLETED" for t in ts), "active": sum(t["status"] in ("RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING") for t in ts),
                     "stopped": sum(t["status"] in ("TERMINATED", "WITHDRAWN") for t in ts),
                     "stop_reasons": " | ".join(sorted({t["why_stopped"][:140] for t in ts if t["why_stopped"]}))[:600], "result_pmids": ";".join(str(p.get("pmid")) for p in hits)})
    if not tested:
        rows.append({"gene": g, "drug": "", "action": "", "max_stage_any_indication": max((d[1] or "" for d in drugs), default=""), "ibd_phase2_3_trials": 0,
                     "crohns_trials": 0, "uc_trials": 0, "completed": 0, "active": 0, "stopped": 0, "stop_reasons": f"{len(drugs)} drugs target this gene, none in IBD phase 2-3", "result_pmids": ""})
with open(OUT + ".tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
with open(OUT + "_papers.jsonl", "w") as f:
    for p in papers:
        f.write(json.dumps(p) + "\n")
print(f"{len(genes)} genes; {len({r['gene'] for r in rows if r['drug']})} have a drug in IBD phase 2-3; {sum(1 for r in rows if r['drug'])} gene-drug pairs; {len(papers)} result papers")
