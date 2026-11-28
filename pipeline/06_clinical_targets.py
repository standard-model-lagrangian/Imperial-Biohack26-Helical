"""Crohn's-only clinical target table. Usage: python -I crohns_clinical_targets.py <helical_ibd_dir>"""
import csv
import glob
import json
import re
import sys
from collections import defaultdict

R = sys.argv[1]
TAG = sys.argv[2] if len(sys.argv) > 2 else "crohns"          # crohns or uc
NAME = {"crohns": "Crohn's", "uc": "ulcerative colitis"}[TAG]
TRIALS = {"crohns": "crohn", "uc": "uc"}[TAG]
BROAD = re.compile(r"mesala|5-asa|aminosalicyl|sulfasalazine|balsalazide|olsalazine|budesonide|predniso|hydrocortisone|beclomet|dexamethasone|"
                   r"methylprednis|cortico|azathioprine|mercaptopurine|thioguanine|tioguanine|methotrexate|hydroxychloroquine|riboflavin|"
                   r"vitamin|cholecalciferol|ursodiol|curcumin|naltrexone|cannabi|thalidomide|lenalidomide|mycophenol|tacrolimus|c[iy]closporin|sirolimus|"
                   # supportive or comorbidity drugs, not aimed at intestinal inflammation
                   r"acetaminophen|paracetamol|aspirin|diphenhydramine|promethazine|statin|dronate|dronic|doxycycline|mirtazapine|somatropin|mecasermin|tirzepatide|"
                   r"semaglutide|teduglutide|calcitriol|calciferol|denosumab|vorinostat|filgrastim|lenograstim|palifermin|interferon gamma|"
                   # probe drugs from drug-interaction studies, and other non-disease-directed drugs seen in UC trials
                   r"caffeine|dextromethorphan|warfarin|midazolam|omeprazole|digoxin|metformin|rosuvastatin|amlodipine|gabapentin|glycopyrronium|"
                   r"montelukast|loratadine|dimenhydrinate|cimetidine|methylene blue|fenofibrate|everolimus|dupilumab|somatostatin|octreotide|"
                   r"methasone|triamcinolone|vamorolone|rupatadine|levocabastine|indomethacin|catridecacog|nicotine|heparin|enoxaparin|tranexamic|lidocaine|ropivacaine|bupivacaine|propofol|ketamine|morphine|oxycodone|fentanyl", re.I)
EFF = re.compile(r"efficacy|futil|did not support the medical hypothesis|lack of (emerging )?benefit|ineffect|did not meet|not meet|no benefit|insufficient (clinical )?(response|effect)", re.I)
NOT_EFF = re.compile(r"not (due|related) to (any )?(safety or |safety, or )?efficacy|no(t)? (any )?(safety or )?efficacy concern|unrelated to (safety|efficacy)", re.I)
SAFE = re.compile(r"safety|adverse|toxic|risk[- ]benefit|benefit[- ]risk", re.I)
NOT_SAFE = re.compile(r"not (due|related) to (any )?(efficacy or )?safety|no (new )?(emergent )?safety|not safety|non-safety|unrelated to safety|no new emergent safe|not linked to (any )?safety", re.I)
RANK = {"EARLY_PHASE1": 0, "PHASE1": 1, "PHASE1/PHASE2": 2, "PHASE2": 3, "PHASE2/PHASE3": 4, "PHASE3": 5, "PHASE4": 6}

# drug name -> (targets, action) from the cached Amass DrugCore records
drug_t = {}
for f in glob.glob(f"{R}/literature/amass/raw/drugcore_*.json"):
    d = json.load(open(f)).get("data")
    if not isinstance(d, dict) or "name" not in d:
        continue
    t = {(x["symbol"], x.get("ensemblId", ""), m.get("actionType") or "") for m in (d.get("mechanismsOfAction") or []) for x in (m.get("targets") or []) if x.get("symbol")}
    for name in [d["name"]] + (d.get("synonyms") or []) + (d.get("tradeNames") or []):
        drug_t.setdefault(name.lower(), (d["name"], t))
manual = []
for r in csv.DictReader((l for l in open(f"{R}/tables/manual_drug_target_curation.tsv") if not l.startswith("#")), delimiter="\t"):
    names = [r["drug"]] + [a.strip() for a in r["aliases"].split(";") if a.strip()]
    manual.append((re.compile("|".join(re.escape(n) for n in names), re.I), r["drug"], r["target_symbols"].split(";"), r["action"], r["web_check"]))
negative = {r["drug"] for r in csv.DictReader((l for l in open(f"{R}/tables/known_negative_trials.tsv") if not l.startswith("#")), delimiter="\t")}
amass = {r["nct_or_registry_id"]: r for r in csv.DictReader(open(f"{R}/literature/amass/ibd_trials.tsv"), delimiter="\t")}
approved_cd, primary = set(), set()      # (drug, target) pairs: any listed target of an approved drug / its designed target
for r in csv.DictReader((l for l in open(f"{R}/tables/approved_{TAG}_drugs.tsv") if not l.startswith("#")), delimiter="\t"):
    for sname, (canon, tg) in drug_t.items():
        if canon == r["drug"]:
            approved_cd |= {(canon.lower(), s) for s, _, _ in tg}
    primary |= {(r["drug"].lower(), s) for s in r["primary_targets"].split(";")}

T = defaultdict(lambda: {"ens": "", "trials": {}, "drugs": set(), "actions": set(), "src": set()})
n_trials = n_mapped = n_broad_only = 0
for tr in csv.DictReader(open(f"{R}/literature/ctgov/{TRIALS}_drug_trials.tsv"), delimiter="\t"):
    n_trials += 1
    hits = []   # (drug, symbol, ensembl, action, source)
    for name in (amass.get(tr["nct"], {}).get("drugs") or "").split("; "):
        if name and name.lower() in drug_t:
            canon, tg = drug_t[name.lower()]
            if BROAD.search(canon) or len({s for s, _, _ in tg}) > 5:
                continue
            hits += [(canon, s, e, a, "Amass DrugCore") for s, e, a in tg]
    for rx, drug, syms, action, chk in manual:
        if rx.search(tr["interventions"]) or rx.search(tr["title"]):
            hits += [(drug, s, "", action, f"manual ({chk})") for s in syms]
    if not hits:
        if amass.get(tr["nct"], {}).get("targets"):
            n_broad_only += 1
        continue
    n_mapped += 1
    for drug, sym, ens, act, src in hits:
        g = T[sym]
        g["ens"] = g["ens"] or ens
        g["trials"][tr["nct"]] = tr
        g["drugs"].add(drug); g["actions"].add(act); g["src"].add(src)

rows = []
for sym, g in T.items():
    trs = list(g["trials"].values())
    p23 = [t for t in trs if any(p in t["phase"] for p in ("PHASE2", "PHASE3"))]
    stop = [t for t in p23 if t["why_stopped"]]
    eff = [t for t in stop if EFF.search(t["why_stopped"]) and not NOT_EFF.search(t["why_stopped"])]
    saf = [t for t in stop if SAFE.search(t["why_stopped"]) and not NOT_SAFE.search(t["why_stopped"]) and t not in eff]
    active = [t for t in p23 if t["status"] in ("RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION")]
    appr = sorted({d for d in g["drugs"] if (d.lower(), sym) in approved_cd})
    maxp = max((RANK.get(p, -1) for t in trs for p in [t["phase"]]), default=-1)
    if any((d.lower(), sym) in primary for d in g["drugs"]):
        verdict = f"approved in {NAME}"
    elif appr:
        verdict = "approved drug, secondary target"
    elif (eff or g["drugs"] & negative) and not active:
        verdict = "failed on efficacy"
    elif eff and active:
        verdict = "mixed: an efficacy failure, but still in trials"
    elif saf and not active:
        verdict = "stopped for safety"
    elif active:
        verdict = "in active phase 2-3 trials"
    elif p23:
        verdict = "phase 2-3 completed or stopped, outcome not recorded"
    else:
        verdict = "phase 1 only"
    rows.append({"symbol": sym, "ensembl_id": g["ens"], "verdict": verdict, "max_phase": next((k for k, v in RANK.items() if v == maxp), ""),
                 "approved_drugs_cd": "; ".join(appr), "n_trials": len(trs), "n_phase2_3": len(p23), "n_active_phase2_3": len(active),
                 "n_stopped_efficacy": len(eff), "n_stopped_safety": len(saf), "n_stopped_other": len(stop) - len(eff) - len(saf),
                 "actions": ";".join(sorted(a for a in g["actions"] if a)), "drugs": "; ".join(sorted(g["drugs"])), "target_source": "; ".join(sorted(g["src"])),
                 "efficacy_stop_reasons": " | ".join(f"{t['nct']}: {t['why_stopped'][:150]}" for t in eff[:4]),
                 "safety_stop_reasons": " | ".join(f"{t['nct']}: {t['why_stopped'][:150]}" for t in saf[:3]),
                 "trial_ids": ";".join(sorted(g["trials"]))})
order = [f"approved in {NAME}", "approved drug, secondary target", "in active phase 2-3 trials", "mixed: an efficacy failure, but still in trials", "phase 2-3 completed or stopped, outcome not recorded",
         "stopped for safety", "failed on efficacy", "phase 1 only"]
rows.sort(key=lambda r: (order.index(r["verdict"]), -r["n_phase2_3"]))
with open(f"{R}/tables/{TAG}_clinical_targets.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
print(f"{NAME} drug trials: {n_trials}; with a specific mapped target: {n_mapped}; mapped only to broad drugs (dropped): {n_broad_only}")
print(f"targets: {len(rows)}")
for v in order:
    x = [r for r in rows if r["verdict"] == v]
    print(f"\n{v} ({len(x)}): " + ", ".join(f"{r['symbol']}[{r['n_phase2_3']}]" for r in x[:70]))
print("\nefficacy failures in detail:")
for r in rows:
    if r["n_stopped_efficacy"]:
        print(f"  {r['symbol']:9s} {r['verdict'][:28]:28s} | {r['drugs'][:45]:45s} | {r['efficacy_stop_reasons'][:170]}")
print("\nsafety stops in detail:")
for r in rows:
    if r["n_stopped_safety"]:
        print(f"  {r['symbol']:9s} {r['verdict'][:28]:28s} | {r['drugs'][:40]:40s} | {r['safety_stop_reasons'][:170]}")
