# What we did and what we found

A plain-English walk through the whole project, step by step, with the key numbers behind each step. Details are in the linked files and in [HANDOVER.md](HANDOVER.md).

**One-line summary:** careful donor-level statistics and outside clinical and genetic evidence did the work. Every "fancy" layer we added on top (four AI foundation models, measured perturbation signatures) was tested against controls and added nothing beyond the basic statistics. We report that honestly, rather than dressing it up.

---

## 1. Clean the data

We started with the IBDverse atlas: 300,000 cells from 343 people with and without Crohn's disease, from the end of the small intestine.

- Removed low-quality cells and doublets (two cells stuck together). 91.4% of the focus cells were kept (63,094), and only 0.31% were doublets.
- Checked every donor's recorded sex against their genes: 343 of 343 matched.
- Every step is checksummed so it can be rerun exactly.

See [results/QC_ANALYSIS_REPORT.md](results/QC_ANALYSIS_REPORT.md).

## 2. Find genes that change with disease, the right way

The common mistake is to treat every cell as an independent sample. We treated each **person** as one sample, and tested the two halves of the study (Discovery and Replication) **separately**, so a result had to show up twice.

- 333 gene–cell-type pairs (311 genes) change in inflamed Crohn's in **both** halves, across three macrophage types.
- They agree with the published paper: 134 of 134 comparable pairs point the same way, and 132 are significant in both published cohorts.
- A second, independent analysis (Szonja's) agrees on the biological programmes (correlation 0.88–0.94).

See [results/DE_REVIEW.md](results/DE_REVIEW.md) and [results/stage_05_donor_de/](results/stage_05_donor_de/).

## 3. Build the first submission from outside evidence

We ranked targets mainly by what is already known (approved drugs, trials, human genetics, Open Targets), and used our own atlas results to confirm and filter.

- **Leaderboard: 45.63 points, 36 hits, rank 8 of 14.** The DE-only baseline gets 2 hits.
- Our ranking quality per hit was the best among teams with 30+ hits: the top of the list is right.
- Weak spot: the written rationale scored 7/25, with 0 for model use.

See [submission1/README.md](submission1/README.md).

## 4. Test whether AI foundation models can predict good targets

We ran four single-cell foundation models (Geneformer, TranscriptFormer, STATE SE and scGPT) on the Crick cluster. For each candidate gene we "switched it off" in the computer and asked whether the cells looked healthier. We checked the answers against random genes and against drugs known to work or fail.

| Question | Answer |
|---|---|
| Can the models tell sick cells from healthy ones? | Yes: AUROC 0.76–0.85 by donor |
| Does switching off one gene move cells towards healthy? | Barely: the median gene moves 0.7% of the way |
| Do they add anything beyond the basic DE statistics? | No: AUROC 0.50–0.57 once DE is removed (0.5 = coin flip) |
| Do they pick out drugs known to work? | Weakly at best: 0.61, p 0.08 |
| Do the four models agree with each other? | Poorly: correlation 0.20–0.41 |
| Are they reliable? | STATE SE gave different answers for the same input; all four pick up lab batch (up to 0.87 for scGPT) |

The one consistent signal is the interferon-gamma / JAK–STAT1 programme in macrophages. That matches approved JAK inhibitors, but DE already shows it.

An earlier comparison (AI ensemble 0.47 vs a simple model 0.65) looked dramatic, but with only about six positive genes the two numbers cannot be told apart.

Harvey's separate Geneformer pipeline (branch `fung`) found the same thing: on held-out clinical targets, adding the model changed hits from 10 to 9.

We repeated the knockout screen on the organisers' own Helical platform, with Geneformer and scGPT, for 49 genes from our final list. It covered three cell types, used 100 inflamed cells each, and compared every gene against five random genes. The pass rules were written before the results came back. Neither model told single healthy and inflamed cells apart better than plain PCA (AUROC 0.56–0.67). No knockout moved cells towards healthy by more than 0.12% (Geneformer). Only 3 genes beat the random ones in both models, about what chance gives. See [backfill/helical_isp/README.md](backfill/helical_isp/README.md).

See [results/isp_probe_check/](results/isp_probe_check/) and [hpc/nemo_ibd_fm/README.md](hpc/nemo_ibd_fm/README.md).

## 5. Try measured perturbation signatures instead (pre-registered)

The models' guesses failed, so we tried real lab measurements: published "footprints" of what happens when a pathway, cytokine or transcription factor is switched on (PROGENy, CollecTRI and CytoSig). We asked whether blocking each candidate would undo the disease pattern. We wrote down the rules and the pass mark **before** looking at any results.

- Only 42 of 391 candidate genes had a footprint at all, and many share the same one (8 inflammasome genes share one IL-1β footprint).
- **Pass test:** blocking drugs that work (TNF, IL-12/23, IL-6) must score better than blocking ones that failed or harmed patients (IL-17A, IL-13, IL-10).
- **It failed.** In the Replication half, good and bad drugs could not be separated (0.67 against the 0.78 needed). Blocking IL-10, which protects the gut, scored as well as blocking IL-6.
- Resampling donors confirmed this is not noise: every control's signal is clearly positive.
- The reason: inflamed tissue has almost every inflammation signal switched on, so "blocking it looks helpful" is true of nearly everything.

As agreed in advance, this score changed nothing in the ranking.

See [backfill/RESULTS.md](backfill/RESULTS.md) and [backfill/PREREGISTRATION.md](backfill/PREREGISTRATION.md).

## 6. What this means for the last 39 slots

Without a working model layer, any change to ranks 62–100 rests on outside evidence alone. We compared explicit swaps under each guess about how the hidden list was built:

| List | Swaps | Open Targets top 100 | Curated, AI-visible (closest to our real score) |
|---|---|---|---|
| Submission 1 | 0 | 65 | 41 |
| Score-led swaps | 20 | 59 | 53 |

The bigger swap set likely adds hits, but about a third of its new genes are biologically weak. One (PD-L1) is actively wrong, because blocking it causes gut inflammation. The safe options are to keep the current list or make about 4 vetted swaps (CCR1, FKBP1A, RHBDF2, SIRT1).

**Final choice for submission 2: one swap.** We kept submission 1's ranks 1–99 and replaced EPSTI1 at rank 100 with CDH11 (cadherin-11). EPSTI1 was the weakest gene on outside evidence. CDH11 is raised in inflamed fibroblasts and has independent human-stricture and gut-fibrosis support. The swap ties submission 1 on eight of the nine guesses about the hidden list and loses one hit on the ninth. Two other swaps we considered were dropped:
- RNASET2 → C5AR1: RNASET2 has human Crohn's genetics, and the evidence behind C5AR1's drug (avacopan) was withdrawn in the EU.
- CPEB4 → RHBDF2: CPEB4 replicates in both cohorts, and RHBDF2 replicates in only one.

See [submission2/submission2_top100.csv](submission2/submission2_top100.csv).

## 7. The takeaway

1. **Statistics done properly beat clever models here.** One person = one sample, two separate cohorts, and agreement with the published study.
2. **Outside clinical and genetic evidence finds the hits.** 36 vs 2 for the DE baseline.
3. **We tested the fancy methods honestly and they failed.** Four foundation models and measured footprints all detect "inflamed" but cannot pick good targets beyond what DE already shows. We used controls and pre-set pass marks, so we know this rather than guess it.
4. **Example target: JAK1** (rank 12). Approved JAK1 drugs give direct evidence. Separately, all four AI models and the footprint test point to the JAK–STAT1 programme in macrophages as the main disease signal.
