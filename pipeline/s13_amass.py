"""Optional: target intelligence from the Amass API (GeneCore + TrialCore) for the top
candidates, used to annotate the final list and cross-check Open Targets.

Needs AMASS_API_KEY in the environment; without it the stage exits cleanly. Paced to the
API's 60 requests per minute.

Per gene: druggability flag, target class, number of safety liabilities, DepMap essentiality,
number of drugs targeting it (GeneCore -> referencesDrugCore), and the number of IBD drug
trials returned by a TrialCore search for "<symbol> <trial_query>" (approximate: a text match,
not a curated link).

Output: outputs/amass/genecore.csv
"""
from __future__ import annotations

import argparse
import json
import os
import time

import pandas as pd
import requests

from common import get_logger, load_config, out_dir

log = get_logger("s13")


class Amass:
    def __init__(self, url: str, key: str):
        self.url = url.rstrip("/")
        self.s = requests.Session()
        self.s.headers["Authorization"] = f"Bearer {key}"

    def _req(self, method, path, **kw):
        for attempt in range(5):
            r = self.s.request(method, self.url + path, timeout=60, **kw)
            if r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
                continue
            if r.status_code >= 500 and attempt < 4:
                time.sleep(2 ** attempt)
                continue
            if r.status_code == 404:
                return None
            r.raise_for_status()
            if int(r.headers.get("X-RateLimit-Remaining", 10)) < 3:
                time.sleep(2.0)
            else:
                time.sleep(1.05)  # stay under 60 requests per minute
            return r.json().get("data")
        raise RuntimeError(f"{method} {path} failed after retries")

    def lookup_genes(self, ensembl_ids):
        data = self._req("POST", "/cores/genecore/records/lookup",
                         json={"items": [{"ensemblGeneId": e} for e in ensembl_ids]}) or []
        out = {}
        for item in data:
            if "error" not in item and item.get("amassIds"):
                out[item["input"]["ensemblGeneId"]] = item["amassIds"][0]
        return out

    def gene(self, amass_id):
        return self._req("GET", f"/cores/genecore/records/{amass_id}", params={"include": "referencesDrugCore"})

    def trials(self, query, limit=20):
        return self._req("GET", "/cores/trialcore/records",
                         params={"query": query, "interventionType": "DRUG", "limit": limit}) or []


def summarise_gene(rec: dict) -> dict:
    tract = rec.get("tractability") or {}
    safety = rec.get("safetyLiabilities") or []
    dep = rec.get("depmapEssentiality") or {}
    tclass = rec.get("targetClass") or {}
    return {
        "amass_id": rec.get("amassId"),
        "target_class": json.dumps(tclass)[:200] if tclass else "",
        "n_safety_liabilities": len(safety) if isinstance(safety, list) else int(bool(safety)),
        "depmap_essential": dep.get("isEssential") if isinstance(dep, dict) else None,
        "tractability": json.dumps(tract)[:500] if tract else "",
        "n_drugs": len(rec.get("referencesDrugCore") or []),
    }


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--top-n", type=int)
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    a = cfg["amass"]
    key = os.environ.get("AMASS_API_KEY")
    if not key:
        log.warning("AMASS_API_KEY not set: Amass stage skipped")
        return
    from s40_rank import evidence_table, score_and_filter
    t = score_and_filter(cfg, evidence_table(cfg))
    t = t[t["filter"].isna() & t["ensembl_id"].notna()].sort_values("composite", ascending=False)
    top = t.head(args.top_n or a["top_n"])
    out_path = out_dir(cfg, "amass") / "genecore.csv"
    done = pd.read_csv(out_path) if out_path.exists() else pd.DataFrame(columns=["gene"])
    todo = top[~top.index.isin(done["gene"])]
    log.info("%d genes to query (%d cached)", len(todo), len(done))

    api = Amass(a["url"], key)
    ids = {}
    ens = list(todo["ensembl_id"])
    for i in range(0, len(ens), a["lookup_batch"]):
        ids.update(api.lookup_genes(ens[i:i + a["lookup_batch"]]))
    rows = []
    for g, r in todo.iterrows():
        rec = {"gene": g, "ensembl_id": r["ensembl_id"]}
        aid = ids.get(r["ensembl_id"])
        if aid:
            data = api.gene(aid)
            if data:
                rec.update(summarise_gene(data))
        trials = api.trials(f"{g} {a['trial_query']}")
        rec["ibd_trial_hits"] = sum(g.lower() in json.dumps(t_).lower() for t_ in trials)
        rows.append(rec)
        if len(rows) % 25 == 0:
            log.info("%d / %d genes", len(rows), len(todo))
            pd.concat([done, pd.DataFrame(rows)]).to_csv(out_path, index=False)
    pd.concat([done, pd.DataFrame(rows)]).to_csv(out_path, index=False)
    log.info("done: %s", out_path)


if __name__ == "__main__":
    main()
