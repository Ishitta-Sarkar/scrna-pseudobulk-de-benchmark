#!/usr/bin/env Rscript
# Donor-level pseudobulk differential expression.
#
# For every job listed in jobs.tsv (columns: job, cell_type, design), read the
# pseudobulk count matrix <cell_type>.counts.tsv.gz (genes x samples) and the
# sample table <cell_type>.samples.tsv, then fit:
#   pb_edger_ql : edgeR negative-binomial quasi-likelihood GLM, TMM normalisation
#   pb_limma    : limma moderated t-test on TMM-normalised log2-CPM (trend prior)
# design is an R formula right-hand side, e.g. "group" or "donor + condition".
# The coefficient tested is named in the column coef.
#
# Usage: Rscript pseudobulk_de.R <input_dir> <output_dir>

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: pseudobulk_de.R <input_dir> <output_dir>")
in_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

jobs <- read.delim(file.path(in_dir, "jobs.tsv"), stringsAsFactors = FALSE)
cache <- new.env()

load_ct <- function(ct) {
  if (!exists(ct, envir = cache, inherits = FALSE)) {
    cnt <- read.delim(gzfile(file.path(in_dir, paste0(ct, ".counts.tsv.gz"))),
                      row.names = 1, check.names = FALSE)
    smp <- read.delim(file.path(in_dir, paste0(ct, ".samples.tsv")), stringsAsFactors = FALSE)
    rownames(smp) <- smp$sample
    assign(ct, list(counts = as.matrix(cnt), samples = smp), envir = cache)
  }
  get(ct, envir = cache, inherits = FALSE)
}

results <- vector("list", nrow(jobs))
for (i in seq_len(nrow(jobs))) {
  job <- jobs[i, ]
  dat <- load_ct(job$cell_type)
  samples <- strsplit(job$samples, ";")[[1]]
  groups <- strsplit(job$groups, ";")[[1]]
  donors <- strsplit(job$donors, ";")[[1]]
  y <- dat$counts[, samples, drop = FALSE]
  info <- data.frame(sample = samples, group = groups, donor = donors,
                     condition = dat$samples[samples, "condition"],
                     stringsAsFactors = FALSE)
  if (grepl("condition", job$design)) {
    info$condition <- factor(info$condition, levels = c("control", "stimulated"))
  }
  info$group <- factor(info$group, levels = c("B", "A"))
  info$donor <- factor(info$donor)
  design <- model.matrix(as.formula(paste("~", job$design)), data = info)
  coef_idx <- which(colnames(design) == job$coef)
  if (length(coef_idx) != 1) stop(paste("coefficient not found for job", job$job))
  if (qr(design)$rank < ncol(design)) stop(paste("rank-deficient design for job", job$job))

  dge <- DGEList(counts = y)
  dge <- calcNormFactors(dge, method = "TMM")
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  ql <- glmQLFTest(fit, coef = coef_idx)
  tab_ql <- ql$table

  logcpm <- cpm(dge, log = TRUE, prior.count = 0.5)
  lfit <- lmFit(logcpm, design)
  lfit <- eBayes(lfit, trend = TRUE)
  tab_lm <- topTable(lfit, coef = coef_idx, number = Inf, sort.by = "none")

  genes <- rownames(y)
  res <- rbind(
    data.frame(job = job$job, method = "pb_edger_ql", gene_id = genes,
               log2fc = tab_ql[genes, "logFC"], pvalue = tab_ql[genes, "PValue"]),
    data.frame(job = job$job, method = "pb_limma", gene_id = genes,
               log2fc = tab_lm[genes, "logFC"], pvalue = tab_lm[genes, "P.Value"])
  )
  results[[i]] <- res
}

out <- do.call(rbind, results)
out$pvalue[is.na(out$pvalue)] <- 1
write.table(out, gzfile(file.path(out_dir, "pseudobulk_de.tsv.gz")), sep = "\t",
            row.names = FALSE, quote = FALSE)
cat("edgeR", as.character(packageVersion("edgeR")), "limma",
    as.character(packageVersion("limma")), "R", as.character(getRversion()), "\n")
