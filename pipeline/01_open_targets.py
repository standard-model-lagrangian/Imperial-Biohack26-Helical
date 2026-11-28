"""Pull every Open Targets association for IBD, Crohn disease and ulcerative colitis,. Usage: python3 pull_open_targets.py <raw_dir> <tables_dir>"""
import csv
import json
import sys
import time
import urllib.request
from pathlib import Path

API = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"ibd": "MONDO_0005265", "cd": "MONDO_0005011", "uc": "MONDO_0005101"}
STAGE_ORDER = ["UNKNOWN", "PRECLINICAL", "IND", "EARLY_PHASE_1", "PHASE_1", "PHASE_1_2",
               "PHASE_2", "PHASE_2_3", "PHASE_3", "PREAPPROVAL", "APPROVAL"]

ASSOC = """query($id:String!,$i:Int!,$n:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:$n}){
  count rows{ score datatypeScores{id score}
    target{ id approvedSymbol approvedName biotype tractability{modality label value} } } } } }"""
CLIN = """query($id:String!){ disease(efoId:$id){ drugAndClinicalCandidates{ count rows{ maxClinicalStage
  drug{ id name drugType mechanismsOfAction{ rows{ mechanismOfAction actionType targets{id approvedSymbol} } } } } } } }"""


def gql(query, variables):
    body = json.dumps({"query": query, "variables": variables}).encode()
    for attempt in range(5):
        try:
            req = urllib.request.Request(API, body, {"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                out = json.load(r)
            if "errors" in out:
                raise RuntimeError(out["errors"])
            return out["data"]
        except Exception as e:  # retry transient failures, re-raise the last
            if attempt == 4:
                raise
            print(f"  retry {attempt + 1}: {e}", file=sys.stderr)
            time.sleep(3 * (attempt + 1))


def main(raw_dir, tables_dir):
    raw_dir, tables_dir = Path(raw_dir), Path(tables_dir)
    genes = {}      # ensembl id -> row
    datatypes = set()

    for key, mondo in DISEASES.items():
        rows, i, size = [], 0, 500
        while True:
            page = gql(ASSOC, {"id": mondo, "i": i, "n": size})["disease"]["associatedTargets"]
            rows += page["rows"]
            print(f"{key}: {len(rows)}/{page['count']}", file=sys.stderr)
            if len(rows) >= page["count"] or not page["rows"]:
                break
            i += 1
        if len(rows) != page["count"]:
            raise SystemExit(f"{key}: fetched {len(rows)} of {page['count']}")
        (raw_dir / f"ot_assoc_{key}.json").write_text(json.dumps(rows))
        for r in rows:
            t = r["target"]
            g = genes.setdefault(t["id"], {
                "ensembl_id": t["id"], "symbol": t["approvedSymbol"], "name": t["approvedName"],
                "biotype": t["biotype"],
                "tractable": ";".join(sorted({f"{x['modality']}:{x['label']}"
                                              for x in (t["tractability"] or []) if x["value"]})),
            })
            g[f"{key}_overall"] = round(r["score"], 4)
            for d in r["datatypeScores"]:
                g[f"{key}_{d['id']}"] = round(d["score"], 4)
                datatypes.add(d["id"])

    # Clinical candidates: which targets have a drug tested in IBD/CD/UC, and how far it got.
    clin_rows = []
    for key, mondo in DISEASES.items():
        c = gql(CLIN, {"id": mondo})["disease"]["drugAndClinicalCandidates"]
        (raw_dir / f"ot_clinical_{key}.json").write_text(json.dumps(c["rows"]))
        for row in c["rows"]:
            drug = row["drug"]
            moa = (drug.get("mechanismsOfAction") or {}).get("rows") or []
            targets = {(t["id"], t["approvedSymbol"]) for m in moa for t in (m["targets"] or [])}
            for ens, sym in targets or {("", "")}:
                clin_rows.append({"disease": key, "drug": drug["name"], "drug_type": drug["drugType"],
                                  "stage": row["maxClinicalStage"], "ensembl_id": ens, "symbol": sym,
                                  "action": ";".join(sorted({m["actionType"] or "" for m in moa}))})
    for c in clin_rows:
        if not c["ensembl_id"]:
            continue
        g = genes.setdefault(c["ensembl_id"], {"ensembl_id": c["ensembl_id"], "symbol": c["symbol"]})
        best = g.get("max_clinical_stage", "UNKNOWN")
        if STAGE_ORDER.index(c["stage"]) >= STAGE_ORDER.index(best):
            g["max_clinical_stage"] = c["stage"]
        g.setdefault("_drugs", set()).add(c["drug"])
    for g in genes.values():
        g["drugs_in_ibd"] = ";".join(sorted(g.pop("_drugs", set())))

    cols = ["ensembl_id", "symbol", "name", "biotype", "max_clinical_stage", "drugs_in_ibd"]
    for key in DISEASES:
        cols += [f"{key}_overall"] + [f"{key}_{d}" for d in sorted(datatypes)]
    cols.append("tractable")
    with open(tables_dir / "candidates_open_targets.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(sorted(genes.values(), key=lambda g: g["symbol"] or ""))
    with open(tables_dir / "clinical_candidates.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(clin_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(clin_rows)
    print(f"{len(genes)} genes, {len(clin_rows)} drug-target-disease rows, datatypes: {sorted(datatypes)}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
