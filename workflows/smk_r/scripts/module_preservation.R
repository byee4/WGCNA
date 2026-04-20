#!/usr/bin/env Rscript
# module_preservation.R - Compute module preservation Zsummary via WGCNA::modulePreservation.
#
# Usage:
#   Rscript module_preservation.R \
#     --ref-filtered results/smk_r/tumor/filtered_q95.tsv \
#     --test-filtered results/smk_r/normal/filtered_q95.tsv \
#     --ref-modules results/smk_r/tumor/modules.tsv \
#     --outdir results/smk_r/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(WGCNA)
  library(yaml)
  library(ggplot2)
  library(optparse)
})

option_list <- list(
  make_option("--ref-filtered", type = "character", help = "Reference condition filtered TSV"),
  make_option("--test-filtered", type = "character", help = "Test condition filtered TSV"),
  make_option("--ref-modules", type = "character", help = "Reference modules.tsv"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
pres_cfg <- cfg$preservation
n_permutations <- if (is.null(pres_cfg$n_permutations)) 100L else as.integer(pres_cfg$n_permutations)
random_seed <- if (is.null(pres_cfg$random_seed)) 12345L else as.integer(pres_cfg$random_seed)
z_high <- if (is.null(pres_cfg$z_thresholds$high)) 10.0 else pres_cfg$z_thresholds$high
z_moderate <- if (is.null(pres_cfg$z_thresholds$moderate)) 2.0 else pres_cfg$z_thresholds$moderate

set.seed(random_seed)

ref_filtered <- read.table(opt[["ref-filtered"]], sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
test_filtered <- read.table(opt[["test-filtered"]], sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
ref_T <- t(as.matrix(ref_filtered))  # samples x genes
test_T <- t(as.matrix(test_filtered))

modules_df <- read.table(opt[["ref-modules"]], sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# AC-4: fail fast if any module has < 30 genes
module_sizes <- table(modules_df$module_color)
for (color in names(module_sizes)) {
  if (color == "grey") next
  if (module_sizes[[color]] < 30) {
    stop(sprintf("Module '%s' has only %d genes (minimum 30 required, AC-4).", color, module_sizes[[color]]))
  }
}

gene_color_map <- setNames(modules_df$module_color, modules_df$gene_id)
ref_genes <- colnames(ref_T)
colors_ref <- gene_color_map[ref_genes]
names(colors_ref) <- ref_genes

# Align genes between ref and test
common_genes <- intersect(ref_genes, colnames(test_T))
message(sprintf("Common genes between ref and test: %d", length(common_genes)))

multi_data <- list(
  Reference = list(data = ref_T[, common_genes]),
  Test = list(data = test_T[, common_genes])
)
multi_colors <- list(
  Reference = colors_ref[common_genes]
)

message(sprintf("Running modulePreservation (%d permutations, seed=%d)...",
                n_permutations, random_seed))
allowWGCNAThreads()

mp <- modulePreservation(
  multi_data,
  multi_colors,
  referenceNetworks = 1,
  testNetworks = 2,
  nPermutations = n_permutations,
  randomSeed = random_seed,
  quickCor = 0,
  verbose = 0
)

# Extract Zsummary.pres
stats_obs <- mp$preservation$observed[[1]][[2]]
zsummary <- stats_obs[, "Zsummary.pres"]
module_colors <- rownames(stats_obs)

# AC-2: drop "gold"
keep <- module_colors != "gold"
module_colors <- module_colors[keep]
zsummary <- zsummary[keep]

# Classify
classify_module <- function(z) {
  if (is.na(z)) return("Low")
  if (z >= z_high) "High"
  else if (z >= z_moderate) "Moderate"
  else "Low"
}
preservation_class <- sapply(zsummary, classify_module)

result_df <- data.frame(
  module_color = module_colors,
  Zsummary.pres = zsummary,
  preservation_class = preservation_class,
  stringsAsFactors = FALSE
)
result_df <- result_df[order(result_df$module_color), ]

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(result_df, file.path(opt$outdir, "preservation_zsummary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# AC-5: Bar plot with module colors, dashed lines at Z=2 (blue) and Z=10 (red)
png(file.path(opt$outdir, "preservation_bar.png"), width = max(800, nrow(result_df) * 50), height = 600)
barplot(
  result_df$Zsummary.pres,
  names.arg = result_df$module_color,
  col = result_df$module_color,
  las = 2, cex.names = 0.8,
  main = "Module Preservation Z-summary",
  ylab = "Zsummary.pres",
  border = "black"
)
abline(h = z_moderate, col = "blue", lty = 2, lwd = 2)
abline(h = z_high, col = "red", lty = 2, lwd = 2)
legend("topright", legend = c(paste("Z =", z_moderate), paste("Z =", z_high)),
       col = c("blue", "red"), lty = 2, lwd = 2)
dev.off()

# Point plot
png(file.path(opt$outdir, "preservation_point.png"), width = 800, height = 600)
plot(
  seq_along(result_df$module_color), result_df$Zsummary.pres,
  col = result_df$module_color, pch = 19, cex = 1.5,
  xlab = "Module", ylab = "Zsummary.pres",
  main = "Module Preservation", xaxt = "n"
)
abline(h = z_moderate, col = "blue", lty = 2, lwd = 2)
abline(h = z_high, col = "red", lty = 2, lwd = 2)
text(seq_along(result_df$module_color), result_df$Zsummary.pres,
     labels = result_df$module_color, pos = 3, cex = 0.7)
dev.off()

message("Preservation results:")
print(result_df)
message(sprintf("Written to %s", opt$outdir))
