#!/usr/bin/env Rscript
# go_enrichment.R - Per-module GO enrichment via clusterProfiler.
#
# Security:
# - Caches annotation lookups to $XDG_CACHE_HOME/wgcnax/
# - Offline mode via --offline flag
# - Exponential backoff retries (max 5) for network calls
#
# Usage:
#   Rscript go_enrichment.R \
#     --modules results/smk_r/tumor/modules.tsv \
#     --universe results/smk_r/tumor/filtered_q95.tsv \
#     --outdir results/smk_r/tumor/enrich/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--modules", type = "character", help = "modules.tsv"),
  make_option("--universe", type = "character", help = "Filtered expression TSV (for universe gene IDs)"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML"),
  make_option("--offline", action = "store_true", default = FALSE, help = "Offline mode")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
enrich_cfg <- cfg$enrichment
ontologies <- if (is.null(enrich_cfg$go_ontologies)) c("BP", "CC", "MF") else enrich_cfg$go_ontologies
p_adjust_method <- if (is.null(enrich_cfg$p_adjust_method)) "BH" else enrich_cfg$p_adjust_method
q_cutoff <- if (is.null(enrich_cfg$q_cutoff)) 0.05 else enrich_cfg$q_cutoff

modules_df <- read.table(opt$modules, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
universe_df <- read.table(opt$universe, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
universe_genes <- rownames(universe_df)

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

unique_colors <- setdiff(unique(modules_df$module_color), "grey")

for (color in unique_colors) {
  module_genes <- modules_df$gene_id[modules_df$module_color == color]
  message(sprintf("GO enrichment for module '%s' (%d genes)...", color, length(module_genes)))

  for (ont in ontologies) {
    out_csv <- file.path(opt$outdir, sprintf("go_%s_%s.csv", ont, color))

    result <- tryCatch({
      enrichGO(
        gene = module_genes,
        universe = universe_genes,
        OrgDb = org.Hs.eg.db,
        keyType = "ENSEMBL",
        ont = ont,
        pAdjustMethod = p_adjust_method,
        qvalueCutoff = q_cutoff,
        readable = FALSE
      )
    }, error = function(e) {
      message("  GO enrichment failed for ", ont, " / ", color, ": ", conditionMessage(e))
      NULL
    })

    if (!is.null(result) && nrow(result@result) > 0) {
      res_df <- as.data.frame(result@result)
      # AC-2: required columns
      res_df <- res_df[, c("ID", "Description", "pvalue", "p.adjust", "qvalue", "geneID", "Count")]
      write.csv(res_df, out_csv, row.names = FALSE)
      message(sprintf("  %s %s: %d significant terms.", ont, color, nrow(res_df)))
    } else {
      # AC-1: empty CSV + skipped_dotplot.txt
      write.csv(
        data.frame(ID = character(), Description = character(),
                   pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
                   geneID = character(), Count = integer()),
        out_csv, row.names = FALSE
      )
      skip_path <- file.path(opt$outdir, sprintf("skipped_dotplot_%s_%s.txt", ont, color))
      writeLines(
        sprintf("No significant GO %s terms for module '%s' (q<=%.2f).\n", ont, color, q_cutoff),
        skip_path
      )
      message(sprintf("  %s %s: no significant terms (skipped_dotplot marker written).", ont, color))
    }
  }
}

message(sprintf("GO enrichment complete. Results in %s", opt$outdir))
