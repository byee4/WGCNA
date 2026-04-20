#!/usr/bin/env Rscript
# blockwise_modules.R - WGCNA blockwise module detection.
#
# Parameters from paper: signed, deepSplit=2, minModuleSize=30,
# mergeCutHeight=0.25, numericLabels=TRUE, saveTOMs=TRUE.
#
# Usage:
#   Rscript blockwise_modules.R \
#     --filtered results/smk_r/tumor/filtered_q95.tsv \
#     --power 3 \
#     --condition tumor \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(WGCNA)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--filtered", type = "character", help = "Filtered q95 expression TSV"),
  make_option("--power", type = "integer", help = "Soft-thresholding power"),
  make_option("--condition", type = "character", help = "Condition name"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
wgcna_cfg <- cfg$wgcna
deep_split <- if (is.null(wgcna_cfg$deep_split)) 2L else as.integer(wgcna_cfg$deep_split)
min_module_size <- if (is.null(wgcna_cfg$min_module_size)) 30L else as.integer(wgcna_cfg$min_module_size)
merge_cut_height <- if (is.null(wgcna_cfg$merge_cut_height)) 0.25 else wgcna_cfg$merge_cut_height
network_type <- if (is.null(wgcna_cfg$network_type)) "signed" else wgcna_cfg$network_type
random_seed <- if (is.null(cfg$preservation$random_seed)) 12345L else as.integer(cfg$preservation$random_seed)
set.seed(random_seed)

filtered <- read.table(opt$filtered, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
expr_T <- t(as.matrix(filtered))  # samples x genes

message(sprintf("Running blockwiseModules (power=%d, %d genes, %d samples)...",
                opt$power, ncol(expr_T), nrow(expr_T)))
allowWGCNAThreads()

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
tom_file <- file.path(opt$outdir, "TOM.RData")

bwm <- blockwiseModules(
  expr_T,
  power = opt$power,
  networkType = network_type,
  deepSplit = deep_split,
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height,
  numericLabels = TRUE,
  saveTOMs = TRUE,
  saveTOMFileBase = file.path(opt$outdir, "TOM"),
  randomSeed = random_seed,
  verbose = 0
)

labels <- bwm$colors
colors <- labels2colors(labels)
gene_ids <- colnames(expr_T)

# AC-2: modules.tsv with gene_id, module_label, module_color
modules_df <- data.frame(
  gene_id = gene_ids,
  module_label = labels,
  module_color = colors,
  stringsAsFactors = FALSE
)
write.table(modules_df, file.path(opt$outdir, "modules.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Dendrogram plot (AC-4: >= 600x400 px)
png(file.path(opt$outdir, "dendro.png"), width = 900, height = 600)
plotDendroAndColors(
  bwm$dendrograms[[1]],
  colors[bwm$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = paste("Gene dendrogram and module colors -", opt$condition)
)
dev.off()

message(sprintf(
  "Modules detected: %d unique (excluding grey). Written to %s",
  length(unique(colors[colors != "grey"])), opt$outdir
))
