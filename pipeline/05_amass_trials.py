"""Search 1: the IBD drug and trial landscape from Amass TrialCore + DrugCore. Usage: python amass_step1_landscape.py <store_dir>      (AMASS_API_KEY must be set)"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from amass_client import Amass  # noqa: E402

STORE = Path(sys.argv[1])
am = Amass(STORE)
CONDITIONS = ["Crohn disease", "ulcerative colitis", "inflammatory bowel disease"]
PHASES = ["PHASE1", "PHASE1/PHASE2", "PHASE2", "PHASE2/PHASE3", "PHASE3"]
WINDOWS = [(None, "2011-12-31"), ("2012-01-01", "2017-12-31"), ("2018-01-01", "2021-12-31"), ("2022-01-01", None)]
IBD_RE = re.compile(r"crohn|colitis|inflammatory bowel|ibd|pouchitis|ileitis", re.I)
PHASE_RANK = {p: i for i, p in enumerate(["EARLY_PHASE1", "PHASE1", "PHASE1/PHASE2", "PHASE2", "PHASE2/PHASE3", "PHASE3", "PHASE4"])}

trials, capped = {}, []
for cond in CONDITIONS:
    for ph in PHASES:
        for lo, hi in WINDOWS:
            p = {"query": cond, "phase": ph, "studyType": "INTERVENTIONAL", "interventionType": ["DRUG", "BIOLOGICAL"],
                 "include": "referencesDrugCore", "limit": 300}
            if lo:
                p["minStartDate"] = lo
            if hi:
                p["maxStartDate"] = hi
            res = am.get("trialcore", "records", p, note=f"step1 landscape: {cond} {ph} {lo}..{hi}") or []
            if len(res) >= 300:
                capped.append((cond, ph, lo, hi))
            for t in res:
                trials[t["amassId"]] = t
print(f"trials returned: {len(trials)}; queries that hit the 300 cap: {capped}")

# keep trials whose registered conditions are actually IBD
ibd = {k: t for k, t in trials.items() if IBD_RE.search(" ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or [])))}
print(f"with an IBD condition: {len(ibd)}")

drug_ids = sorted({d for t in ibd.values() for d in (t.get("referencesDrugCore") or [])})
print(f"distinct linked drugs: {len(drug_ids)}")
drugs = {}
for i, d in enumerate(drug_ids):
    try:
        drugs[d] = am.get("drugcore", f"records/{d}", note="step1 landscape: drug record")
    except Exception as e:  # one bad record must not lose the run
        print("  drug fetch failed", d, e)
    if i % 100 == 0:
        print(f"  drugs {i}/{len(drug_ids)}", flush=True)

with open(STORE / "ibd_trials.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["nct_or_registry_id", "phase", "status", "start", "completion", "has_results", "why_stopped", "sponsor", "sponsor_type",
                "conditions", "interventions", "drugs", "targets", "title", "url"])
    for t in sorted(ibd.values(), key=lambda t: t.get("startDate") or ""):
        ds = [drugs[d] for d in (t.get("referencesDrugCore") or []) if d in drugs]
        tg = sorted({x["symbol"] for d in ds for m in (d.get("mechanismsOfAction") or []) for x in (m.get("targets") or []) if x.get("symbol")})
        w.writerow([t.get("nctId") or t.get("registryId"), t.get("phase"), t.get("overallStatus"), t.get("startDate"), t.get("completionDate"),
                    t.get("hasResults"), (t.get("whyStopped") or "").replace("\t", " ").replace("\n", " "), t.get("sponsorName"), t.get("sponsorType"),
                    "; ".join(t.get("conditions") or []), "; ".join(t.get("interventionNames") or []),
                    "; ".join(d["name"] for d in ds), "; ".join(tg), (t.get("briefTitle") or "").replace("\t", " "), t.get("url")])

# per target summary. A drug with more than 5 targets is kept but flagged, as multi-subunit mechanisms inflate counts.
tg = defaultdict(lambda: {"trials": set(), "drugs": set(), "actions": set(), "status": defaultdict(int), "stops": [], "max_phase": -1, "broad": True, "ensembl": ""})
for t in ibd.values():
    for d in (t.get("referencesDrugCore") or []):
        dr = drugs.get(d)
        if not dr:
            continue
        targets = {(x.get("ensemblId"), x.get("symbol"), m.get("actionType")) for m in (dr.get("mechanismsOfAction") or []) for x in (m.get("targets") or [])}
        n = len({s for _, s, _ in targets})
        for ens, sym, act in targets:
            if not sym:
                continue
            g = tg[sym]
            g["ensembl"] = ens or g["ensembl"]
            if t["amassId"] not in g["trials"]:
                g["status"][t.get("overallStatus") or "UNKNOWN"] += 1
                if t.get("whyStopped"):
                    g["stops"].append(f"{t.get('nctId') or t.get('registryId')}: {t['whyStopped'].strip()[:160]}")
            g["trials"].add(t["amassId"]); g["drugs"].add(dr["name"]); g["actions"].add(act or "")
            g["max_phase"] = max(g["max_phase"], PHASE_RANK.get(t.get("phase"), -1))
            g["broad"] = g["broad"] and n > 5
INV = {v: k for k, v in PHASE_RANK.items()}
with open(STORE / "ibd_target_landscape.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["symbol", "ensembl_id", "max_phase_in_ibd_trials", "n_trials", "n_completed", "n_terminated_or_withdrawn", "n_active",
                "only_via_broad_drugs", "actions", "drugs", "stop_reasons"])
    for sym, g in sorted(tg.items(), key=lambda kv: (-kv[1]["max_phase"], -len(kv[1]["trials"]))):
        s = g["status"]
        w.writerow([sym, g["ensembl"], INV.get(g["max_phase"], ""), len(g["trials"]), s.get("COMPLETED", 0),
                    s.get("TERMINATED", 0) + s.get("WITHDRAWN", 0),
                    s.get("RECRUITING", 0) + s.get("ACTIVE_NOT_RECRUITING", 0) + s.get("NOT_YET_RECRUITING", 0) + s.get("ENROLLING_BY_INVITATION", 0),
                    g["broad"], ";".join(sorted(a for a in g["actions"] if a)), "; ".join(sorted(g["drugs"])), " | ".join(g["stops"][:6])])
print(f"targets with an IBD trial: {len(tg)} ({sum(1 for g in tg.values() if not g['broad'])} excluding broad-mechanism-only)")
top = [(s, INV.get(g["max_phase"]), len(g["trials"])) for s, g in sorted(tg.items(), key=lambda kv: (-kv[1]["max_phase"], -len(kv[1]["trials"]))) if not g["broad"]]
print("phase 3 targets:", ", ".join(f"{s}({n})" for s, p, n in top if p in ("PHASE3", "PHASE2/PHASE3", "PHASE4")))
print("phase 2 targets:", ", ".join(f"{s}({n})" for s, p, n in top if p == "PHASE2"))
