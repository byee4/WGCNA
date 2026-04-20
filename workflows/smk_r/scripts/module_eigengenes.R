#!/usr/bin/env Rscript
# module_eigengenes.R - Compute module eigengenes and eigengene correlation heatmap.
#
# Usage:
#   Rscript module_eigengenes.R \
#     --filtered results/smk_r/tumor/filtered_q95.tsv \
#     --modules results/smk_r/tumor/modules.tsv \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(WGCNA)
  library(gplots)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--filtered", type = "character", help = "Filtered expression TSV"),
  make_option("--modules", type = "character", help = "modules.tsv"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

filtered <- read.table(opt$filtered, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
expr_T <- t(as.matrix(filtered))  # samples x genes

modules_df <- read.table(opt$modules, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
gene_color_map <- setNames(modules_df$module_color, modules_df$gene_id)

# Align genes
common_genes <- intersect(colnames(expr_T), names(gene_color_map))
if (length(common_genes) == 0) stop("No common genes between expression and module assignments.")
expr_sub <- expr_T[, common_genes]
colors <- gene_color_map[common_genes]

# Compute module eigengenes
MEs <- moduleEigengenes(expr_sub, colors = colors)$eigengenes
MEs <- orderMEs(MEs)

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# AC-3: one row per sample, one column per unique module color prefixed ME
write.table(MEs, file.path(opt$outdir, "module_eigengenes.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Eigengene heatmap (AC-4: >= 600x400 px)
png(file.path(opt$outdir, "ME_heatmap.png"), width = max(800, ncol(MEs) * 40), height = 600)
tryCatch({
  heatmap.2(
    t(as.matrix(MEs)),
    col = colorRampPalette(c("blue", "white", "red"))(50),
    trace = "none",
    dendrogram = "row",
    main = "Module eigengene heatmap",
    margins = c(8, 12),
    cexRow = 0.8,
    cexCol = 0.6,
    key.title = "ME value"
  )
}, error = function(e) {
  message("Heatmap.2 failed (likely single module): ", conditionMessage(e))
  plot(as.matrix(MEs)[, 1], type = "l", main = "Module eigengene (single module)")
})
dev.off()

message(sprintf(
  "Module eigengenes: %d modules x %d samples. Written to %s",
  ncol(MEs), nrow(MEs), opt$outdir
))
