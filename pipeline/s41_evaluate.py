"""PLAN step 8: offline evaluation before spending a submission.

Held-out set: Open Targets genes with a clinical datatype score >= evaluate.holdout_min_clinical
(drug targets with clinical precedence in IBD or Crohn's). Variants that must not see that
evidence use only the non-clinical Open Targets datatypes as prior.

Variants:
  de_baseline      plain DE ranking (our copy of the leaderboard baseline)
  data_only        prior (no clinical) + DE + specificity, no model
  data_plus_model  prior (no clinical) + DE + specificity + model
  full             all evidence (sees the clinical datatype: circular, shown for reference)

Metrics on the top 100:
  hit recovery: hits, recall, precision, AP@100, hits in top 20
  balance:      programmes covered, largest programme, fibroblast / myeloid genes,
                genes with model support
  function:     reference IBD pathways covered (s09) and FDR-weighted functional recall
Output: outputs/evaluation.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from common import get_logger, load_config, out_dir
from s40_rank import balance, build_ranking, evidence_table, score_and_filter

log = get_logger("s41")
NON_CLINICAL = ["genetic_association", "genetic_literature", "animal_model", "literature",
                "rna_expression", "somatic_mutation", "affected_pathway", "known_drug"]


def hit_metrics(genes: list[str], holdout: set[str]) -> dict:
    top = genes[:100]
    hits = np.array([g in holdout for g in top])
    prec_at = np.cumsum(hits) / np.arange(1, len(top) + 1)
    ap = float((prec_at * hits).sum() / max(min(len(holdout), 100), 1))
    return {"hits": int(hits.sum()), "recall": hits.sum() / max(len(holdout), 1),
            "precision": float(hits.mean()) if len(top) else 0.0, "ap@100": ap, "hits_top20": int(hits[:20].sum())}


def balance_metrics(cfg, t, genes) -> dict:
    b = balance(cfg, t, [g for g in genes if g in t.index])
    out = {"programmes_covered": b["programmes_covered"], "max_per_programme": b["max_per_programme"],
           "with_model_support": b["with_model_support"],
           "ref_pathways_covered": b.get("reference_pathways_covered", np.nan),
           "functional_recall_weighted": b.get("functional_recall_weighted", np.nan)}
    out.update({f"n_{k}": v for k, v in b["cell_groups"].items()})
    return out


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    t_all = score_and_filter(cfg, evidence_table(cfg))
    holdout = set(t_all.index[t_all["clinical"] >= cfg["evaluate"]["holdout_min_clinical"]])
    log.info("held-out clinical targets: %d", len(holdout))
    res = {}

    base = pd.read_csv(out_dir(cfg, "de") / "baseline_ranking.csv")["gene"].tolist()[:100]
    res["de_baseline"] = {**hit_metrics(base, holdout), **balance_metrics(cfg, t_all, base)}
    for name, kw in [("data_only", dict(prior_types=NON_CLINICAL, use_model=False)),
                     ("data_plus_model", dict(prior_types=NON_CLINICAL, use_model=True)),
                     ("full", dict())]:
        t, genes, _, _ = build_ranking(cfg, **kw)
        res[name] = {**hit_metrics(genes, holdout), **balance_metrics(cfg, t, genes)}
    df = pd.DataFrame(res).T
    df.to_csv(out_dir(cfg) / "evaluation.csv")
    log.info("\n%s", df.to_string())


if __name__ == "__main__":
    main()
