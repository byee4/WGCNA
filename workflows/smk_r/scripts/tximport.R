#!/usr/bin/env Rscript
# tximport.R - Aggregate salmon quant.sf to gene-level counts via tximport.
#
# Usage:
#   Rscript tximport.R \
#     --samplesheet validated_samplesheet.tsv \
#     --condition tumor \
#     --tx2gene assets/tx2gene/GRCh38_v110.tsv.gz \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml \
#     --ensembl-version 110

suppressPackageStartupMessages({
  library(tximport)
  library(readr)
  library(dplyr)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--samplesheet", type = "character", help = "Validated samplesheet TSV"),
  make_option("--condition", type = "character", help = "Condition to process (e.g., tumor)"),
  make_option("--tx2gene", type = "character", help = "tx2gene TSV or TSV.gz path"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML"),
  make_option("--ensembl-version", type = "integer", default = 110, help = "Ensembl version to check")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Load config
cfg <- yaml::read_yaml(opt$config)

# AC-5: version check
expected_version <- cfg$annotation$ensembl_version
if (!is.null(opt[["ensembl-version"]])) {
  if (opt[["ensembl-version"]] != expected_version) {
    stop(sprintf(
      "tx2gene Ensembl version %d does not match config version %d (AC-5).",
      opt[["ensembl-version"]], expected_version
    ))
  }
}

# Load samplesheet
ss <- read_tsv(opt$samplesheet, col_types = cols(.default = "c"), show_col_types = FALSE)
ss <- ss %>% filter(condition == opt$condition)
if (nrow(ss) == 0) {
  stop(sprintf("No samples found for condition '%s'.", opt$condition))
}

# Use abs_quant_path if available
path_col <- if ("abs_quant_path" %in% names(ss)) "abs_quant_path" else "quant_path"
quant_paths <- ss[[path_col]]
names(quant_paths) <- ss$sample

# Load tx2gene
tx2gene <- read_tsv(opt$tx2gene, col_types = cols(.default = "c"), show_col_types = FALSE)
# Select tx_id and gene_id columns
tx2gene_mat <- tx2gene[, c("tx_id", "gene_id")]

counts_from_abundance <- cfg$filtering$tximport_counts_from_abundance
if (is.null(counts_from_abundance)) counts_from_abundance <- "lengthScaledTPM"

message(sprintf("Aggregating %d samples for condition '%s'...", length(quant_paths), opt$condition))

txi <- tximport(
  quant_paths,
  type = "salmon",
  tx2gene = tx2gene_mat,
  countsFromAbundance = counts_from_abundance,
  ignoreTxVersion = TRUE,
  ignoreAfterBar = TRUE
)

counts_df <- as.data.frame(txi$counts)
# AC-2: sort by gene_id (rownames) and by sample_id (columns)
counts_df <- counts_df[order(rownames(counts_df)), order(colnames(counts_df))]

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(
  counts_df,
  file.path(opt$outdir, "counts_gene.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)
message(sprintf("Written: %s/counts_gene.tsv (%d genes x %d samples)",
                opt$outdir, nrow(counts_df), ncol(counts_df)))
