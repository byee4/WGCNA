#!/usr/bin/env Rscript
# pick_soft_threshold.R - Choose WGCNA soft-thresholding power.
#
# Implements pickSoftThreshold with auto-pick rule:
# smallest power where -sign(slope)*R^2 >= r2_cutoff.
# Falls back to max power if none qualifies.
#
# Usage:
#   Rscript pick_soft_threshold.R \
#     --filtered results/smk_r/tumor/filtered_q95.tsv \
#     --condition tumor \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(WGCNA)
  library(yaml)
  library(ggplot2)
  library(optparse)
})

option_list <- list(
  make_option("--filtered", type = "character", help = "Filtered q95 expression TSV"),
  make_option("--condition", type = "character", help = "Condition name"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
wgcna_cfg <- cfg$wgcna
powers <- wgcna_cfg$powers
if (is.null(powers)) powers <- c(1:10, seq(12, 20, 2))
r2_cutoff <- if (is.null(wgcna_cfg$r2_cutoff)) 0.9 else wgcna_cfg$r2_cutoff
power_override <- wgcna_cfg$power_override
override_val <- power_override[[opt$condition]]

# Load filtered expression (genes x samples); transpose to samples x genes
filtered <- read.table(opt$filtered, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
expr_T <- t(as.matrix(filtered))  # samples x genes

message(sprintf("Running pickSoftThreshold (%d genes, %d samples)...",
                ncol(expr_T), nrow(expr_T)))
allowWGCNAThreads()

sft <- pickSoftThreshold(
  expr_T,
  powerVector = powers,
  networkType = "signed",
  verbose = 0
)

sft_df <- sft$fitIndices
colnames(sft_df) <- c("power", "SFT.R.sq", "slope", "truncated.R.sq", "mean.k.", "median.k.", "max.k.")

# Auto-pick: smallest power with -sign(slope)*R^2 >= r2_cutoff
auto_power <- NA
for (i in seq_len(nrow(sft_df))) {
  if (!is.na(sft_df$truncated.R.sq[i]) && sft_df$truncated.R.sq[i] >= r2_cutoff) {
    auto_power <- sft_df$power[i]
    break
  }
}

if (is.null(override_val) || is.na(override_val)) {
  if (is.na(auto_power)) {
    auto_power <- max(powers)
    warning_path <- file.path(opt$outdir, "sft_warning.txt")
    dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
    writeLines(
      sprintf(
        "WARNING: No power achieved R^2>=%.2f. Falling back to max power=%d. Consider overriding via config.wgcna.power_override.",
        r2_cutoff, auto_power
      ),
      warning_path
    )
    message(sprintf("WARNING: No power achieved R^2>=%.2f; falling back to %d.", r2_cutoff, auto_power))
  }
  chosen_power <- auto_power
} else {
  chosen_power <- as.integer(override_val)
  message(sprintf("Power override: using power=%d (auto was %s).", chosen_power,
                  ifelse(is.na(auto_power), "none", as.character(auto_power))))
}

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(sft_df, file.path(opt$outdir, "sft_fit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(as.character(chosen_power), file.path(opt$outdir, "chosen_power.txt"))

# SFT plot (AC-4: >= 600x400 px)
png(file.path(opt$outdir, "sft_plot.png"), width = 900, height = 600)
par(mfrow = c(1, 2))
plot(sft_df$power, sft_df$truncated.R.sq, type = "b",
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R²",
     main = "Scale independence", col = "blue")
abline(h = r2_cutoff, col = "red", lty = 2)
abline(v = chosen_power, col = "green", lty = 3)
plot(sft_df$power, sft_df$mean.k., type = "b",
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     main = "Mean connectivity", col = "red")
abline(v = chosen_power, col = "green", lty = 3)
dev.off()

message(sprintf("Chosen power: %d | Written to %s", chosen_power, opt$outdir))
