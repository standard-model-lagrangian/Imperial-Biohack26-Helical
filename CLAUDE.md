# Helical hackathon workspace

Before starting, read `HANDOVER.md` for the current state, files and open tasks.

After any work here, update `HANDOVER.md`: refresh "Current state" if it changed, and append a dated entry to the "Log" saying what you did and what is left. Other agents rely on it for handover.

# Challenge context: Helical x Imperial BioHack (IBD drug targets)

Imperial BioHack x Anthropic, 28 to 29 November 2026, Imperial College London. Helical track: "Shape a billion dollar IBD pipeline in 24 hours".

## Goal

A pharma company wants new drug targets in inflammatory bowel disease (IBD), fully in silico. Combine biological foundation models with single-cell RNA-seq data to produce a **ranked list of the targets most likely to succeed as interventions**. The method is up to us.

- **Disease:** IBD (the data is Crohn's disease terminal ileum, no UC)
- **Focus cell types:** fibroblasts and macrophages (the data also keeps monocytes in full)
- **Data:** see [DATA.md](DATA.md) for the atlas, columns and caveats

## Resources

- Curated, QC'd IBD single-cell atlas (preloaded)
- Helical platform via MCP on Claude, including single-cell transcriptomics foundation models only
- Credits from Helical and Nebius (limited balance; check before expensive runs)
- Helical scientists on site both days

## Deliverables

1. **Top 100 targets, ranked**: CSV with a `rank` and a `gene` (symbol or Ensembl ID) per row.
2. **Short biological rationale**: about half a page.

Two submissions allowed. The Helical team scores each and updates the leaderboard; the best score counts.

## Scoring (100 points)

- **Hit recovery (50):**
  - 35: overlap between our top 100 and a hidden list of IBD targets (genetic, clinical and experimental evidence)
  - 15: ranking quality. Top targets placed high score best, and we must filter for the right targets
- **Functional score (25):** how well the list covers the biology behind IBD
- **Biological rationale (25):** does the reasoning make sense? Judged on data use, model use, ranking logic, **avoiding certain genes**, and one example target
- **Baseline:** must beat a simple differential expression baseline, which is on the leaderboard from the start

Implications for the work:
- Rank by evidence of therapeutic promise, not raw expression change; put the most confident targets first.
- Cover the breadth of IBD biology (several pathways and both focus cell types), not one cluster.
- Actively filter out unsuitable genes (e.g. ubiquitous housekeeping, ribosomal, mitochondrial, poorly druggable or unsafe targets) and be able to say which and why.
- Use both the data and a foundation model, and document how each contributed.
- Pick one target to walk through as a worked example in the rationale.

## Timeline

- Sat 12:00: hacking starts
- Sun 12:00: hacking ends, final submissions close
- Sun afternoon: judging; top 3 teams present live, then prizes

## Prizes

1st £750, 2nd £500, 3rd £250. Helical sweaters for winners. Top teams get a fast-track to a final-round interview for a Helical internship.

## Working notes

- Git: work on the `fung` branch (the old `harvey` branch was merged into it and deleted). Large data files (`*.h5ad`) are gitignored and must not be committed. Do not push unless asked.
- Donor is the unit of replication (343 donors); use donor-aware methods such as pseudobulk.
