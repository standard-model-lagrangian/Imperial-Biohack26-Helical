"""Causal evidence per gene: human genetics split by source (Open Targets) and mouse mutant. Usage: python -I build_causal.py <raw_dir> <tables_dir>"""
import csv, json, sys, time, urllib.request
from collections import defaultdict
from pathlib import Path

API = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"ibd": "MONDO_0005265", "cd": "MONDO_0005011", "uc": "MONDO_0005101"}
Q = """query($id:String!,$i:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:1000}){ count
  rows{ target{id approvedSymbol} datasourceScores{id score} } } } }"""
MP = {"mouse_colitis_decreased_on_mutation": {"MP:0008539", "MP:0013299"},
      "mouse_colitis_increased_on_mutation": {"MP:0008537", "MP:0013298"},
      "mouse_spontaneous_gut_inflammation": {"MP:0001858", "MP:0002816", "MP:0003304", "MP:0003306", "MP:0000491"},
      "mouse_colitis_abnormal_unspecified": {"MP:0013296", "MP:0013297"}}


def gql(v):
    for a in range(5):
        try:
            req = urllib.request.Request(API, json.dumps({"query": Q, "variables": v}).encode(), {"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.load(r)
            if "errors" in d:
                raise RuntimeError(d["errors"])
            return d["data"]["disease"]["associatedTargets"]
        except Exception:
            if a == 4:
                raise
            time.sleep(3 * (a + 1))


def main(raw, tables):
    raw, tables = Path(raw), Path(tables)
    g = defaultdict(dict)
    sources = set()
    for key, mondo in DISEASES.items():
        cache = raw / "ot_sources" / f"{key}.json"
        if cache.exists():
            rows = json.loads(cache.read_text())
        else:
            rows, i = [], 0
            while True:
                p = gql({"id": mondo, "i": i})
                rows += p["rows"]
                if len(rows) >= p["count"] or not p["rows"]:
                    break
                i += 1
            assert len(rows) == p["count"], (key, len(rows), p["count"])
            cache.write_text(json.dumps(rows))
        for r in rows:
            e = r["target"]["id"]
            g[e]["symbol"] = r["target"]["approvedSymbol"]
            for s in r["datasourceScores"]:
                g[e][f"{key}__{s['id']}"] = round(s["score"], 4)
                sources.add(s["id"])
    print("Open Targets sources:", sorted(sources))

    # Mouse: MGI marker -> human Ensembl via HGNC's mgd_id column.
    m2h = defaultdict(set)
    sym = {}
    with open(raw / "hgnc" / "hgnc_complete_set.txt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] == "Approved" and r["ensembl_gene_id"]:
                sym[r["ensembl_gene_id"]] = r["symbol"]
                for m in r["mgd_id"].split("|"):
                    if m:
                        m2h[m].add(r["ensembl_gene_id"])
    term2col = {t: c for c, ts in MP.items() for t in ts}
    hits = defaultdict(lambda: defaultdict(set))
    with open(raw / "mgi" / "MGI_GenePheno.rpt", newline="") as f:
        for r in csv.reader(f, delimiter="\t"):
            col = term2col.get(r[4])
            if not col or "|" in r[6] or "," in r[6]:
                continue  # single-gene genotypes only
            for e in m2h.get(r[6].strip(), ()):
                hits[e][col].add(r[1])   # distinct alleles
    for e, d in hits.items():
        g[e].setdefault("symbol", sym.get(e, ""))
        for col, alleles in d.items():
            g[e][col] = len(alleles)
            g[e][col + "_alleles"] = ";".join(sorted(alleles))

    cols = ["ensembl_id", "symbol"] + sorted({k for d in g.values() for k in d} - {"symbol"})
    with open(tables / "causal_evidence.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", restval="")
        w.writeheader()
        for e, d in sorted(g.items(), key=lambda kv: kv[1].get("symbol", "")):
            w.writerow({"ensembl_id": e, **d})
    n = lambda c: sum(1 for d in g.values() if d.get(c))
    for s in sorted(sources):
        print(f"  {s:28s} ibd {n('ibd__'+s):5d}  cd {n('cd__'+s):5d}  uc {n('uc__'+s):5d}")
    for c in MP:
        ex = sorted((d["symbol"] for d in g.values() if d.get(c)))
        print(f"  {c}: {len(ex)} genes | {', '.join(ex[:60])}")
    both = sorted(d["symbol"] for d in g.values() if d.get("mouse_colitis_decreased_on_mutation") and d.get("mouse_colitis_increased_on_mutation"))
    print("  both directions reported:", both)


if __name__ == "__main__":
    main(*sys.argv[1:3])
