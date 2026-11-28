#!/usr/bin/env Rscript
# Estimate inflamed CD versus healthy within shared chip lots in each cohort.
suppressPackageStartupMessages({ library(edgeR); library(limma) })
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: fit_shared_chip_lot.R COUNTS_DIR NEW_OUTPUT_DIR")
inputs <- args[1]
out <- args[2]
if (!dir.create(out, recursive=TRUE)) stop("Use a fresh output directory")

write_tsv <- function(table, file) write.table(table, file, sep="\t", row.names=FALSE, quote=FALSE, na="")
profiles <- read.delim(file.path(inputs, "profiles.tsv"), na.strings=c("", "NA"))
genes <- read.delim(file.path(inputs, "strict_genes.tsv"))
labels <- c("cd163_hi", "cd163_lo", "itga4")
conditions <- c("Healthy", "CD_inflamed")
fits <- membership <- eligibility <- designs <- list()

for (label in labels) {
    meta <- profiles[profiles$mask == "strict" & profiles$label_code == label,]
    stopifnot(!anyDuplicated(meta$individual_id), !anyDuplicated(genes$gene_id))
    conn <- gzfile(file.path(inputs, paste0("strict_",label,".i32.gz")), "rb")
    values <- readBin(conn, "integer", nrow(genes)*nrow(meta), size=4, endian="little")
    close(conn)
    stopifnot(length(values) == nrow(genes)*nrow(meta))
    counts <- matrix(values, nrow=nrow(genes), dimnames=list(genes$gene_id, meta$individual_id))
    stopifnot(all(colSums(counts) == meta$library_umi))

    for (co in c("Discovery", "Replication")) {
        candidates <- subset(meta, condition %in% conditions & cohort == co & chip_version == "chip-g" &
                                 !is.na(chip_lot) & n_cells >= 20 & library_umi >= 10000)
        overlap <- table(candidates$chip_lot, factor(candidates$condition, levels=conditions))
        shared_lots <- rownames(overlap)[rowSums(overlap > 0) == 2]
        d <- candidates[candidates$chip_lot %in% shared_lots,]
        d$condition <- factor(d$condition, levels=conditions)
        d$sex <- factor(d$sex, levels=c("female", "male"))
        d$age_decade <- (d$age_binned_10 - 40) / 10
        d$chip_lot <- factor(d$chip_lot)
        arm_sizes <- table(d$condition)
        key <- paste(label, co, sep=".")
        status <- data.frame(label_code=label, cohort=co, n_reference=as.integer(arm_sizes[1]),
                             n_test=as.integer(arm_sizes[2]), n_lots=length(shared_lots),
                             rank=NA_integer_, residual_df=NA_integer_, tested_genes=0L,
                             status="insufficient_donors")
        eligibility[[key]] <- status
        if (min(arm_sizes) < 8) next
        if (length(shared_lots) < 2) {
            status$status <- "single_shared_lot"
            eligibility[[key]] <- status
            next
        }
        design <- model.matrix(~ age_decade + sex + chip_lot + condition, d, na.action=na.fail)
        if (nrow(design) != nrow(d)) stop("Missing values in planned design")
        status$rank <- qr(design)$rank
        status$residual_df <- nrow(design) - status$rank
        status$status <- if (status$rank < ncol(design)) "rank_deficient" else "low_residual_df"
        eligibility[[key]] <- status
        if (status$rank < ncol(design) || status$residual_df < 5) next

        y <- DGEList(counts=counts[, d$individual_id, drop=FALSE])
        keep <- filterByExpr(y, group=d$condition)
        y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE], method="TMM")
        v <- voom(y, design, plot=FALSE)
        fit <- eBayes(lmFit(v, design), robust=TRUE)
        tt <- topTable(fit, coef="conditionCD_inflamed", number=Inf, sort.by="none", confint=TRUE)
        stopifnot(all(is.finite(tt$P.Value)), all(tt$CI.L <= tt$logFC & tt$logFC <= tt$CI.R))
        fits[[key]] <- data.frame(label_code=label, cohort=co, gene_id=rownames(tt),
                                  log2FC=tt$logFC, CI_low=tt$CI.L, CI_high=tt$CI.R,
                                  p=tt$P.Value, q_within_label=tt$adj.P.Val)
        membership[[key]] <- d[c("label_code","cohort","individual_id","condition","chip_lot",
                                "age_decade","sex","n_cells","library_umi")]
        designs[[key]] <- data.frame(label_code=label, cohort=co, individual_id=d$individual_id,
                                     as.data.frame(design), check.names=FALSE)
        status$tested_genes <- nrow(tt)
        status$status <- "fit"
        eligibility[[key]] <- status
    }
}

write_tsv(do.call(rbind, eligibility), file.path(out, "eligibility.tsv"))
if (!length(fits)) stop("No estimable chip-lot contrasts")
results <- do.call(rbind, fits)
results$q_family <- ave(results$p, results$cohort, FUN=function(p) p.adjust(p, "BH"))
conn <- gzfile(file.path(out, "effects.tsv.gz"), "wt")
write_tsv(results, conn)
close(conn)
write_tsv(do.call(rbind, membership), file.path(out, "membership.tsv"))
# Each label/cohort has its own set of lot columns.
for (key in names(designs)) write_tsv(designs[[key]], file.path(out, paste0("design_",key,".tsv")))
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
