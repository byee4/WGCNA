#!/usr/bin/env Rscript
# deseq2_vst.R - DESeq2 size factor estimation and VST normalization.
#
# Implements: DESeqDataSetFromMatrix -> DESeq -> varianceStabilizingTransformation
# Matches paper steps 2-4.
#
# Usage:
#   Rscript deseq2_vst.R \
#     --counts results/smk_r/tumor/counts_gene.tsv \
#     --condition tumor \
#     --outdir results/smk_r/tumor/

suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--counts", type = "character", help = "Gene-level counts TSV (genes x samples)"),
  make_option("--condition", type = "character", help = "Condition label (e.g., tumor)"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Load counts
counts_df <- read.table(opt$counts, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
counts_df <- round(counts_df)
storage.mode(counts_df) <- "integer"

message(sprintf("Loaded counts: %d genes x %d samples", nrow(counts_df), ncol(counts_df)))

# Build metadata
metadata <- data.frame(
  Sample = colnames(counts_df),
  Condition = rep(opt$condition, ncol(counts_df)),
  row.names = colnames(counts_df)
)

# DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = counts_df,
  colData = metadata,
  design = ~1
)

# Run DESeq (estimates size factors)
dds <- DESeq(dds, quiet = TRUE)

# VST
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
vst_matrix <- assay(vsd)

# AC-3: verify finite, no NA, rowMeans > 0
stopifnot(all(is.finite(vst_matrix)))
stopifnot(!any(is.na(vst_matrix)))
n_zero_mean <- sum(rowMeans(vst_matrix) <= 0)
if (n_zero_mean > 0) {
  warning(sprintf("%d genes have non-positive row mean after VST.", n_zero_mean))
}

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(
  vst_matrix,
  file.path(opt$outdir, "normalized_vsd.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)
message(sprintf("Written: %s/normalized_vsd.tsv (%d genes x %d samples)",
                opt$outdir, nrow(vst_matrix), ncol(vst_matrix)))
