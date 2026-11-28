"""PLAN step 3: prior evidence and druggability from the Open Targets Platform GraphQL API.

Outputs (outputs/opentargets/):
  associations.csv   per gene: overall + datatype scores for IBD and Crohn's disease
  targets.csv        per gene: tractability by modality, antibody-accessible, essential
"""
from __future__ import annotations

import argparse
import time

import pandas as pd
import requests

from common import get_logger, load_config, out_dir

log = get_logger("s02")

ASSOC_Q = """
query($id: String!, $index: Int!, $size: Int!) {
  disease(efoId: $id) {
    associatedTargets(page: {index: $index, size: $size}) {
      count
      rows { score target { id approvedSymbol } datatypeScores { id score } }
    }
  }
}"""

TARGET_Q = """
query($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id approvedSymbol isEssential
    tractability { label modality value }
  }
}"""


def gql(url: str, query: str, variables: dict, retries: int = 4) -> dict:
    for attempt in range(retries):
        try:
            r = requests.post(url, json={"query": query, "variables": variables}, timeout=60)
            r.raise_for_status()
            js = r.json()
            if "errors" in js:
                raise RuntimeError(js["errors"])
            return js["data"]
        except Exception as e:  # network hiccups: back off and retry
            if attempt == retries - 1:
                raise
            log.warning("request failed (%s), retrying", e)
            time.sleep(2 ** attempt)


def associations(cfg: dict) -> pd.DataFrame:
    o = cfg["opentargets"]
    frames = []
    for name, efo in o["diseases"].items():
        rows, index = [], 0
        while True:
            data = gql(o["url"], ASSOC_Q, {"id": efo, "index": index, "size": o["page_size"]})
            at = data["disease"]["associatedTargets"]
            for r in at["rows"]:
                rec = {"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                       f"{name}_score": r["score"]}
                for dt in r["datatypeScores"]:
                    rec[f"{name}_{dt['id']}"] = dt["score"]
                rows.append(rec)
            index += 1
            if not at["rows"] or len(rows) >= min(at["count"], o["max_targets"]):
                break
        log.info("%s (%s): %d of %d targets", name, efo, len(rows), at["count"])
        frames.append(pd.DataFrame(rows).set_index(["ensembl_id", "symbol"]))
    df = pd.concat(frames, axis=1).reset_index().fillna(0.0)
    return df


def targets(cfg: dict, ensembl_ids: list[str], batch: int = 200) -> pd.DataFrame:
    o = cfg["opentargets"]
    rows = []
    for i in range(0, len(ensembl_ids), batch):
        data = gql(o["url"], TARGET_Q, {"ids": ensembl_ids[i:i + batch]})
        for t in data["targets"]:
            tr = pd.DataFrame(t["tractability"] or [], columns=["label", "modality", "value"])
            pos = tr[tr["value"] == True]  # noqa: E712
            mods = set(pos["modality"])
            rows.append({
                "ensembl_id": t["id"], "symbol": t["approvedSymbol"], "is_essential": bool(t["isEssential"]),
                "tract_sm": "SM" in mods, "tract_ab": "AB" in mods, "tract_protac": "PR" in mods,
                "tract_other": "OC" in mods, "tractable_any": len(mods) > 0,
                "approved_drug_any": bool((pos["label"] == "Approved Drug").any()),
                "clinical_any": bool(pos["label"].isin(["Approved Drug", "Advanced Clinical", "Phase 1 Clinical"]).any()),
            })
        log.info("targets: %d / %d", min(i + batch, len(ensembl_ids)), len(ensembl_ids))
    return pd.DataFrame(rows)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    out = out_dir(cfg, "opentargets")

    assoc = associations(cfg)
    assoc.to_csv(out / "associations.csv", index=False)

    # Druggability for every gene that could be ranked: prior-evidence genes + DE genes.
    ids = set(assoc["ensembl_id"])
    rep_path = out_dir(cfg, "de") / "replicated.csv"
    gt = pd.read_csv(out_dir(cfg) / "gene_table.csv")
    if rep_path.exists():
        rep = pd.read_csv(rep_path)
        de_genes = rep.loc[rep["padj_All"] < 0.1, "gene"].unique()
        ids |= set(gt.loc[gt["symbol"].isin(de_genes), "ensembl_id"])
    else:
        log.warning("no DE results yet; tractability only for Open Targets genes")
    for g in cfg["candidates"]["positive_controls"]:
        ids |= set(gt.loc[gt["base_symbol"] == g, "ensembl_id"])
    tg = targets(cfg, sorted(ids))
    tg.to_csv(out / "targets.csv", index=False)
    log.info("done: %d associations, %d targets", len(assoc), len(tg))


if __name__ == "__main__":
    main()
