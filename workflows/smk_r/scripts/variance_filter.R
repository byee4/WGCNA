#!/usr/bin/env Rscript
# variance_filter.R - Filter to top q% most-variable genes.
#
# Usage:
#   Rscript variance_filter.R \
#     --vsd results/smk_r/tumor/normalized_vsd.tsv \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(matrixStats)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--vsd", type = "character", help = "VST-normalized TSV (genes x samples)"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
variance_quantile <- cfg$filtering$variance_quantile
if (is.null(variance_quantile)) variance_quantile <- 0.95

vst_matrix <- read.table(opt$vsd, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
vst_matrix <- as.matrix(vst_matrix)
message(sprintf("Loaded VSD: %d genes x %d samples", nrow(vst_matrix), ncol(vst_matrix)))

# Compute row variances
rv <- rowVars(vst_matrix)
q_threshold <- quantile(rv, variance_quantile)

# AC-4: retain exactly ceil(0.05 * nrow) genes
n_genes <- nrow(vst_matrix)
n_keep <- ceiling(n_genes * (1.0 - variance_quantile))

# Sort by variance (desc), take top n_keep
sorted_idx <- order(rv, rownames(vst_matrix), decreasing = c(TRUE, FALSE))
top_idx <- sorted_idx[1:n_keep]
filtered <- vst_matrix[top_idx, ]

message(sprintf(
  "Variance filter: %d -> %d genes (q%.0f threshold=%.4f)",
  n_genes, nrow(filtered), variance_quantile * 100, q_threshold
))

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(
  filtered,
  file.path(opt$outdir, "filtered_q95.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)
message(sprintf("Written: %s/filtered_q95.tsv (%d genes)", opt$outdir, nrow(filtered)))
