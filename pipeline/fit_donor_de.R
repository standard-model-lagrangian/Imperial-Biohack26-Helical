#!/usr/bin/env Rscript
# TMM/voom fits on independent biopsies. Run from the repository root.
suppressPackageStartupMessages({ library(edgeR); library(limma) })
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: fit_donor_de.R COUNTS_DIR NEW_RESULTS_DIR")
inputs <- args[1]
out <- args[2]
if (dir.exists(out) || !dir.create(out, recursive=TRUE)) stop("Use a fresh output directory")
dir.create(file.path(out, "full"))
tsv <- function(d, path) write.table(d, path, sep="\t", row.names=FALSE, quote=FALSE, na="")
profiles <- read.delim(file.path(inputs, "profiles.tsv"), check.names=FALSE,
                       na.strings="", stringsAsFactors=FALSE)
if (!all(file.copy(file.path(inputs, c("counts_manifest.json", "profiles.tsv")), out)))
    stop("Cannot copy input provenance")
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))

scenarios <- data.frame(
    scenario=c("primary","released20","strict10","strict30","lineage20","all_donors20","known_chip20","shared_gem20","pre_doublet20"),
    mask=c("strict","released","strict","strict","lineage_sensitivity","strict","strict","strict","pre_doublet"),
    floor=c(20,20,10,30,20,20,20,20,20),
    chemistry=c("chip_g","chip_g","chip_g","chip_g","chip_g","all","known_adjusted","shared_gem","chip_g"))
contrasts <- list(inflamed_vs_healthy=c("CD_inflamed","Healthy"),
                  uninflamed_vs_healthy=c("CD_uninflamed","Healthy"),
                  inflamed_vs_uninflamed=c("CD_inflamed","CD_uninflamed"))
tsv(scenarios, file.path(out, "scenarios.tsv"))
all_status <- list()
sample_details <- list()
design_details <- list()
membership <- list()
donor_points <- list()
voom_trends <- list()
labels <- unique(profiles$label_code)

gene_notes <- function(symbol) {
    note <- rep("", length(symbol))
    note[grepl("^MT-", symbol)] <- "mitochondrial"
    note[grepl("^RP[SL]([0-9]+[AL]?|P[0-9]+)$", symbol)] <- "ribosomal"
    note[symbol %in% c("XIST","RPS4Y1","DDX3Y","KDM5D","UTY","EIF1AY")] <- "sex_marker"
    note[symbol %in% c("MALAT1","NEAT1")] <- "abundant_lncRNA"
    note[grepl("^IG[HKL][VDJC]|^IGHA[12]$|^IGHG[1-4]$|^IGH[EMD]$|^IGKC$|^JCHAIN$", symbol)] <- "immunoglobulin_or_JCHAIN"
    note[symbol %in% c("DEFA5","DEFA6","REG1A","REG1B","REG3A","OLFM4","PHGR1")] <- "intestinal_epithelial_marker"
    note
}

# Exact deletion identity for weighted least squares with the voom weights and
# normalization fixed. A singular leave-one-out design yields a missing range.
deletion_range <- function(expr, weights, design, beta) {
    ans <- matrix(NA_real_, nrow=nrow(expr), ncol=2)
    if (any(vapply(seq_len(nrow(design)), function(i) qr(design[-i,,drop=FALSE])$rank < ncol(design),
                   logical(1)))) return(ans)
    for (g in seq_len(nrow(expr))) {
        weighted <- design * sqrt(weights[g,])
        inv <- chol2inv(chol(crossprod(weighted)))
        leverage <- rowSums((weighted %*% inv) * weighted)
        residual <- expr[g,] - as.vector(design %*% beta[g,])
        change <- as.vector(design %*% inv[, match("conditiontest", colnames(design)), drop=FALSE]) * weights[g,] * residual / (1 - leverage)
        ans[g,] <- range(beta[g,"conditiontest"] - change)
    }
    ans
}

for (sc in seq_len(nrow(scenarios))) {
    plan <- scenarios[sc,]
    rows <- list()
    message("Fitting ", plan$scenario)
    for (label in labels) {
        m <- profiles[profiles$mask == plan$mask & profiles$label_code == label,]
        if (anyDuplicated(m$individual_id)) stop("Duplicate donor profile")
        feature_mask <- if (plan$mask %in% c("released","pre_doublet")) "released" else "strict"
        genes <- read.delim(file.path(inputs, paste0(feature_mask, "_genes.tsv")), na.strings="")
        conn <- gzfile(file.path(inputs, paste0(plan$mask,"_",label,".i32.gz")), "rb")
        values <- readBin(conn, "integer", nrow(genes)*nrow(m), size=4, endian="little")
        close(conn)
        stopifnot(length(values) == nrow(genes)*nrow(m))
        counts <- matrix(values, nrow=nrow(genes), dimnames=list(genes$gene_id, m$individual_id))
        stopifnot(all(colSums(counts) == m$library_umi), !anyDuplicated(genes$gene_id))
        for (co in c("Discovery","Replication")) for (contrast in names(contrasts)) {
            arms <- contrasts[[contrast]]
            arm <- m$condition %in% arms & m$cohort == co
            coverage <- m$n_cells >= plan$floor & m$library_umi >= 10000
            chemistry <- switch(plan$chemistry, chip_g=m$chip_version == "chip-g",
                                known_adjusted=m$chip_version %in% c("chip-b","chip-g"),
                                all=rep(TRUE,nrow(m)), shared_gem=m$chip_version == "chip-g" & m$gem_lot != "NA")
            if (plan$chemistry == "shared_gem") {
                pool <- m[arm & coverage & chemistry,]
                overlap <- table(pool$gem_lot, factor(pool$condition, levels=arms))
                shared <- rownames(overlap)[rowSums(overlap > 0) == 2L]
                chemistry <- chemistry & m$gem_lot %in% shared
            }
            ix <- which(arm & coverage & chemistry)
            d <- m[ix,]
            id <- data.frame(scenario=plan$scenario, label_code=label, cohort=co, contrast=contrast)
            key <- paste(plan$scenario, label, co, contrast, sep=".")
            status <- cbind(id, n_test=sum(d$condition==arms[1]), n_reference=sum(d$condition==arms[2]),
                            rank=NA_integer_, residual_df=NA_integer_, tested_genes=0L, formula="", status="insufficient_donors")
            if (min(status$n_test, status$n_reference) < 8L) { all_status[[key]] <- status; next }
            d$condition <- factor(ifelse(d$condition==arms[1],"test","reference"), c("reference","test"))
            d$age_decade <- (d$age_binned_10 - 40)/10
            d$sex <- factor(d$sex, levels=c("female","male"))
            adjust_chip <- plan$chemistry == "known_adjusted" && length(unique(d$chip_version)) > 1L
            terms <- c("age_decade","sex")
            if (adjust_chip) terms <- c(terms, "chip_version")
            if (plan$chemistry == "shared_gem" && length(unique(d$gem_lot)) > 1L) terms <- c(terms,"gem_lot")
            formula <- reformulate(c(terms,"condition"))
            status$formula <- deparse(formula)
            design <- model.matrix(formula, d)
            if (nrow(design) != nrow(d)) stop("Incomplete design")
            status$rank <- qr(design)$rank
            status$residual_df <- nrow(design) - status$rank
            if (status$rank < ncol(design)) {
                status$status <- "rank_deficient"; all_status[[key]] <- status; next
            }
            if (status$residual_df < 5) {
                status$status <- "low_residual_df"; all_status[[key]] <- status; next
            }
            membership[[key]] <- cbind(id, donor_id=d$individual_id, group=m$condition[ix],
                                        d[c("age_decade","sex","chip_version","gem_lot")])
            y <- DGEList(counts=counts[,ix,drop=FALSE])
            keep <- filterByExpr(y, group=d$condition)
            if (sum(keep)<2) stop("Insufficient expressed genes in eligible fit")
            y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE], method="TMM")
            v <- voom(y, design, plot=FALSE, save.plot=TRUE)
            fit <- eBayes(lmFit(v, design), robust=TRUE)
            tt <- topTable(fit, coef="conditiontest", number=Inf, sort.by="none", confint=TRUE)
            ids <- match(rownames(tt), genes$gene_id)
            if (anyNA(ids) || !all(is.finite(tt$P.Value))) stop("Incomplete fit")
            detail <- data.frame(gene_id=genes$gene_id[ids], symbol=genes$symbol[ids], log2FC=tt$logFC,
                                 CI_low=tt$CI.L, CI_high=tt$CI.R, mean_logCPM=tt$AveExpr,
                                 p=tt$P.Value, q_within_label=tt$adj.P.Val)
            detail$qc_note <- gene_notes(detail$symbol)
            if (plan$scenario=="primary") {
                r <- deletion_range(v$E, v$weights, design, fit$coefficients)
                detail$loo_low <- r[,1]; detail$loo_high <- r[,2]
                if (all(is.finite(r[1,]))) {
                    explicit <- vapply(seq_len(nrow(design)), function(i)
                        lm.wfit(design[-i,,drop=FALSE], v$E[1,-i], v$weights[1,-i])$coefficients["conditiontest"], numeric(1))
                    stopifnot(isTRUE(all.equal(unname(range(explicit)), unname(r[1,]), tolerance=1e-8)))
                }
                design_details[[key]] <- cbind(id, donor_id=d$individual_id, as.data.frame(design))
                pcs <- prcomp(t(v$E), rank.=2, scale.=FALSE)$x
                sample_details[[key]] <- cbind(id, donor_id=d$individual_id, group=m$condition[ix], d[c("sex","age_binned_10","chip_lot","gem_lot","n_cells","library_umi","median_mt_pct")],
                                               TMM_factor=y$samples$norm.factors, PC1=pcs[,1], PC2=pcs[,2])
                knots <- unique(round(seq(1, length(v$voom.line$x), length.out=100)))
                voom_trends[[key]] <- cbind(id, mean_log_count=v$voom.line$x[knots], sqrt_sd=v$voom.line$y[knots])
                # These include every possible pooled-family discovery (screened below at the nominal 0.05 level).
                hits <- which(detail$p < .05)
                if (length(hits)) donor_points[[key]] <- data.frame(label_code=label,cohort=co,contrast=contrast,
                    gene_id=rep(detail$gene_id[hits],times=nrow(d)), donor_id=rep(d$individual_id,each=length(hits)),
                    logCPM=as.vector(v$E[hits,,drop=FALSE]))
            }
            rows[[key]] <- cbind(id, n_test=status$n_test, n_reference=status$n_reference, detail)
            status$tested_genes <- nrow(detail); status$status <- "fit"
            all_status[[key]] <- status
        }
    }
    tab <- do.call(rbind, unname(rows))
    if (is.null(tab)) stop("No estimable contrasts")
    family <- interaction(tab$cohort, tab$contrast, drop=TRUE)
    tab$q_family <- ave(tab$p, family, FUN=function(x) p.adjust(x,"BH"))
    conn <- gzfile(file.path(out, "full", paste0(plan$scenario, ".tsv.gz")), "wt")
    tsv(tab, conn); close(conn)
    if (plan$scenario=="primary") {
        supported <- merge(tab[tab$cohort=="Discovery" & tab$q_family<.05,],
                           tab[tab$cohort=="Replication" & tab$q_family<.05,],
                           by=c("label_code","contrast","gene_id"),suffixes=c("_D","_R"))
        supported <- supported[sign(supported$log2FC_D)==sign(supported$log2FC_R),]
        points <- do.call(rbind, unname(donor_points))
        keys <- c("label_code","contrast","gene_id")
        if (is.null(points)) points <- data.frame(label_code=character(),cohort=character(),contrast=character(),
                                                  gene_id=character(),donor_id=character(),logCPM=numeric())
        conn <- gzfile(file.path(out,"replicated_donor_logCPM.tsv.gz"),"wt")
        tsv(merge(points, supported[keys], by=keys), conn); close(conn)
        rm(points, donor_points)
    }
}
conn <- gzfile(file.path(out,"fit_membership.tsv.gz"),"wt")
tsv(do.call(rbind, unname(membership)), conn); close(conn)
tsv(do.call(rbind, unname(all_status)), file.path(out,"eligibility.tsv"))
tsv(do.call(rbind, unname(sample_details)), file.path(out,"primary_sample_diagnostics.tsv"))
tsv(do.call(rbind, unname(design_details)), file.path(out,"primary_designs.tsv"))
tsv(do.call(rbind, unname(voom_trends)), file.path(out,"primary_voom_trends.tsv"))
