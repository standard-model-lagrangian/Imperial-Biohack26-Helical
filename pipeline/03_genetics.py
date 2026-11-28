"""Open Targets evidence per source (GWAS credible sets, rare-variant sources) for IBD, Crohn's disease, UC. Usage: 03_genetics.py <raw_dir> <tables_dir>"""
import csv
import json
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

API = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"ibd": "MONDO_0005265", "cd": "MONDO_0005011", "uc": "MONDO_0005101"}
Q = """query($id:String!,$i:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:1000}){ count
  rows{ target{id approvedSymbol} datasourceScores{id score} } } } }"""


def page(v):
    for a in range(5):
        try:
            req = urllib.request.Request(API, json.dumps({"query": Q, "variables": v}).encode(), {"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)["data"]["disease"]["associatedTargets"]
        except Exception:
            if a == 4:
                raise
            time.sleep(3 * (a + 1))


raw, tables = Path(sys.argv[1]), Path(sys.argv[2])
g = defaultdict(dict)
for key, mondo in DISEASES.items():
    cache = raw / "ot_sources" / f"{key}.json"
    if cache.exists():
        rows = json.loads(cache.read_text())
    else:
        rows, i = [], 0
        while True:
            p = page({"id": mondo, "i": i})
            rows += p["rows"]
            if len(rows) >= p["count"] or not p["rows"]:
                break
            i += 1
        assert len(rows) == p["count"]
        cache.write_text(json.dumps(rows))
    for r in rows:
        e = r["target"]["id"]
        g[e]["symbol"] = r["target"]["approvedSymbol"]
        for s in r["datasourceScores"]:
            g[e][f"{key}__{s['id']}"] = round(s["score"], 4)
cols = ["ensembl_id", "symbol"] + sorted({k for d in g.values() for k in d} - {"symbol"})
with open(tables / "causal_evidence.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, cols, delimiter="\t", restval="")
    w.writeheader()
    for e, d in sorted(g.items(), key=lambda kv: kv[1].get("symbol", "")):
        w.writerow({"ensembl_id": e, **d})
print(len(g), "genes;", sum(1 for d in g.values() if d.get("cd__gwas_credible_sets")), "with Crohn's GWAS evidence")
