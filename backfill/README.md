# Backfill: work after submission 1

Tests of whether anything beyond external evidence could improve ranks 62–100, and the submission-2 candidates that came out of it.

Read in this order:

1. [PLAN.md](PLAN.md) — what was tried and why, with the script for each step.
2. [PREREGISTRATION.md](PREREGISTRATION.md) — rules and pass marks, fixed before any score was computed.
3. [RESULTS.md](RESULTS.md) — what passed, what failed, and the swap sets considered.
4. [TILING_TREE.md](TILING_TREE.md) — map of the alternative approaches considered.

## Folders

| Path | Contents |
|---|---|
| `helical_isp/` | Knockout screen on the Helical platform (Geneformer, scGPT) and its scoring; see its [README](helical_isp/README.md). |
| `isp_diagnostics/` | Forensic checks on the foundation-model signal (coverage, DE echo, knockout/overexpression asymmetry). |
| `leif_tier2_gf/` | Geneformer scores for Leif's 119 tier-2 genes, for side-by-side comparison. |
| `submission2_candidates/` | Candidate top-100 lists (sets A–E). |
| `expression_coverage/` | Donor-level detection for the candidate pool. |
| `refs/` | Downloaded PROGENy, CollecTRI and CytoSig footprints (read-only inputs). |

Scripts and their `.tsv` outputs sit at the top level; [PLAN.md](PLAN.md) lists which script writes which file.
