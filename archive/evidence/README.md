# Crohn's / IBD evidence table (v1, 28 Nov 2026)

Per-gene prior of how well each gene is supported as a Crohn's disease (CD) / IBD target by
open databases. Built for (a) choosing Geneformer perturbation candidates, (b) roughly 30% of
the final ranking score, and (c) a last check for strong targets missing from our list.

Files:
- `ibd_evidence_v1.csv` – one row per gene (~12k genes with any Open Targets CD/IBD/UC association), sorted by `evidence_score`.
- `build_ibd_evidence.py` – the script (Python 3, `requests` + `pandas`, ~8 min, no API keys). `python3 build_ibd_evidence.py --out ibd_evidence_v1.csv --raw-dir raw`
- `raw/` – per-source tables (Open Targets drug→target, ChEMBL drug→target, GWAS Catalog genes).

## Sources

| Source | What we take | Notes |
|---|---|---|
| Open Targets Platform GraphQL, release 26.09 | Association score and datatype scores for CD `MONDO_0005011`, IBD `MONDO_0005265`, UC `MONDO_0005101`; drug/clinical candidates per disease; tractability; biotype; DepMap essentiality | OT moved from EFO to MONDO IDs (the old EFO_0000384 etc. return nothing). The `known_drug` datatype is now called `clinical`. OT already includes ClinVar/EVA, Orphanet, gene burden, L2G credible sets, IMPC, Europe PMC, Expression Atlas, so ClinVar was not pulled separately. |
| GWAS Catalog REST API v2 | All CD / IBD / UC associations, kept p < 5e-8, mapped genes | Mapped gene = nearest/overlapping gene, not a causal call. Antisense and LINC genes dropped. |
| ChEMBL REST API | `drug_indication` for MeSH D003424 (CD), D015212 (IBD), D003093 (UC) → mechanism → target → gene symbol, with max phase for that indication | Cross-check on OT drugs; catches some trial drugs OT misses. |
| DGIdb GraphQL | Druggable-genome categories, number of interacting drugs (top 3,000 genes only) | |
| Curated map (in script) | About 30 recent IBD pipeline drugs that OT lists but ChEMBL has no mechanism for (anti-TL1A duvakitug/tulisokibart/afimkibart → TNFSF15, icotrokinra → IL23R, tamuzimod → S1PR1, etc.) | **Guess-level, from background knowledge.** Marked `curated_target` in `best_drug`. Check before quoting. |

ClinicalTrials.gov is reachable but not used: OT's clinical datatype already summarises trial stage by target.

## Scoring (transparent, tune freely)

Five components, each 0–1. For each, take the max over CD, IBD and UC, with UC-only evidence multiplied by 0.7 (our atlas is CD ileum).

- `genetic` = max(OT genetic_association, GWAS Catalog score). GWAS score = min(1, −log10(best p)/20), halved if the hit maps to more than one gene.
- `clinical` = max(OT clinical datatype, best drug phase score). Phase score: approved 1.0, phase 3 0.85, phase 2/3 0.75, phase 2 0.65, phase 1/2 0.5, phase 1 0.4. ChEMBL multi-subunit targets ×0.8.
- `literature` = OT Europe PMC text mining.
- `animal` = OT animal_model (mouse KO phenotypes).
- `expression` = OT rna_expression (Expression Atlas differential expression).

`evidence_score` = 0.35·genetic + 0.30·clinical + 0.15·literature + 0.15·animal + 0.05·expression.

The weights are a judgement call: the hidden list is described as "genetic, clinical and experimental evidence", so genetics and clinical get most weight and literature is kept low because it rewards well-studied genes.

`druggability_flag`: `clinical_precedence` (has an IBD drug or OT clinical-precedence tractability), `druggable_predicted` (OT discovery/predicted tractability for small molecule, antibody or PROTAC, or DGIdb druggable genome; broad, about half of genes), `unknown`.

`notes` flags things to watch: non-coding biotype, DepMap core-essential, HLA genes, "genetics-only, no IBD drug yet", "clinical-only (drug target without genetic support)", "drug evidence from UC only".

## Caveats

- Circularity: the hidden target list very likely draws on the same databases (OT co-authors are on the IBDverse paper). This prior will score well on hit recovery, but it is not "in silico" discovery, so the rationale should present it as a prior/filter combined with the DE and Geneformer evidence, not the ranking itself.
- Literature and drug evidence favour famous genes (TNF, IL6, PTGS2). Mesalazine/balsalazide targets (PTGS2) and supplements (VDR) show up as "clinical"; consider down-weighting symptomatic or nutritional drugs.
- Genetic signals for HLA, non-coding genes and genes in big LD blocks are hard to turn into a drug target.
- Ligand–receptor pairs split evidence: e.g. IL23A has the drug but IL23R has the genetics; OSMR has the genetics, OSM the antibody. Worth crediting both partners when ranking.
- Several genes are not expressed in fibroblasts or macrophages (e.g. ITGA4/ITGB7 on lymphocytes, IL23R on T cells); filter by expression in the atlas before using them as perturbation candidates.
- First version, run once on 28 Nov 2026; database APIs change.
