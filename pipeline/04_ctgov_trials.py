"""Every interventional trial of a condition with a drug or biological, from ClinicalTrials.gov API v2. Usage: 04_ctgov_trials.py <out_dir> <condition> <prefix>"""
import csv, json, sys, time, urllib.parse, urllib.request

OUT, COND, PRE = sys.argv[1:4]
FIELDS = "NCTId,BriefTitle,Phase,OverallStatus,WhyStopped,StartDate,InterventionName,InterventionType,Condition,HasResults,LeadSponsorName"
studies, token = [], None
while True:
    p = {"query.cond": COND, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "pageSize": 1000, "fields": FIELDS}
    if token:
        p["pageToken"] = token
    req = urllib.request.Request("https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(p), headers={"User-Agent": "research-script"})
    with urllib.request.urlopen(req, timeout=90) as r:
        d = json.load(r)
    studies += d.get("studies", [])
    token = d.get("nextPageToken")
    if not token:
        break
    time.sleep(0.5)
json.dump(studies, open(f"{OUT}/{PRE}_interventional_raw.json", "w"))
rows = []
for s in studies:
    ps = s["protocolSection"]
    iv = [i for i in ps.get("armsInterventionsModule", {}).get("interventions", []) if i.get("type") in ("DRUG", "BIOLOGICAL")]
    if not iv:
        continue
    st = ps.get("statusModule", {})
    rows.append({"nct": ps["identificationModule"]["nctId"], "phase": "/".join(ps.get("designModule", {}).get("phases", [])),
                 "status": st.get("overallStatus", ""), "why_stopped": " ".join((st.get("whyStopped") or "").split()),
                 "start": (st.get("startDateStruct") or {}).get("date", ""), "has_results": s.get("hasResults", ""),
                 "sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", ""),
                 "conditions": "; ".join(ps.get("conditionsModule", {}).get("conditions", [])),
                 "interventions": "; ".join(i.get("name", "") for i in iv), "title": " ".join(ps["identificationModule"].get("briefTitle", "").split())})
with open(f"{OUT}/{PRE}_drug_trials.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(len(studies), "studies,", len(rows), "with a drug or biological")
