#!/usr/bin/env Rscript
# kegg_enrichment.R - Preservation-grouped KEGG enrichment via clusterProfiler.
#
# Requires >= 10 genes per class; otherwise writes empty file + warning (AC-3).
#
# Usage:
#   Rscript kegg_enrichment.R \
#     --modules results/smk_r/tumor/modules.tsv \
#     --preservation results/smk_r/preservation_zsummary.tsv \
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
  make_option("--preservation", type = "character", help = "preservation_zsummary.tsv"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
enrich_cfg <- cfg$enrichment
organism <- if (is.null(cfg$annotation$kegg_organism)) "hsa" else cfg$annotation$kegg_organism
p_cutoff <- if (is.null(enrich_cfg$kegg_p_cutoff)) 0.05 else enrich_cfg$kegg_p_cutoff

modules_df <- read.table(opt$modules, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
pres_df <- read.table(opt$preservation, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

pres_map <- setNames(pres_df$preservation_class, pres_df$module_color)

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

classes <- c("High", "Moderate", "Low")
for (cls in classes) {
  class_modules <- names(pres_map)[pres_map == cls]
  class_genes <- modules_df$gene_id[modules_df$module_color %in% class_modules]

  out_csv <- file.path(opt$outdir, sprintf("kegg_%s.csv", tolower(cls)))
  message(sprintf("KEGG enrichment for class '%s' (%d genes)...", cls, length(class_genes)))

  # AC-3: require >= 10 genes
  if (length(class_genes) < 10) {
    message(sprintf(
      "  WARNING: Class '%s' has only %d genes (< 10 required). Writing empty file.",
      cls, length(class_genes)
    ))
    write.csv(
      data.frame(ID = character(), Description = character(),
                 pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
                 geneID = character(), Count = integer()),
      out_csv, row.names = FALSE
    )
    next
  }

  # Map Ensembl -> Entrez
  entrez_ids <- tryCatch({
    bitr(class_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  }, error = function(e) {
    message("  bitr mapping failed: ", conditionMessage(e))
    character(0)
  })

  if (length(entrez_ids) == 0) {
    message("  No Entrez IDs available for KEGG enrichment.")
    write.csv(
      data.frame(ID = character(), Description = character(),
                 pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
                 geneID = character(), Count = integer()),
      out_csv, row.names = FALSE
    )
    next
  }

  result <- tryCatch({
    enrichKEGG(
      gene = entrez_ids,
      organism = organism,
      pvalueCutoff = p_cutoff
    )
  }, error = function(e) {
    message("  KEGG enrichment failed: ", conditionMessage(e))
    NULL
  })

  if (!is.null(result) && nrow(result@result) > 0) {
    res_df <- as.data.frame(result@result)
    res_df <- res_df[, intersect(
      c("ID", "Description", "pvalue", "p.adjust", "qvalue", "geneID", "Count"),
      names(res_df)
    )]
    # Ensure all required columns exist
    for (col in c("ID", "Description", "pvalue", "p.adjust", "qvalue", "geneID", "Count")) {
      if (!col %in% names(res_df)) res_df[[col]] <- NA
    }
    write.csv(res_df, out_csv, row.names = FALSE)
    message(sprintf("  Class '%s': %d significant pathways.", cls, nrow(res_df)))
  } else {
    write.csv(
      data.frame(ID = character(), Description = character(),
                 pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
                 geneID = character(), Count = integer()),
      out_csv, row.names = FALSE
    )
    message(sprintf("  Class '%s': no significant pathways.", cls))
  }
}

message(sprintf("KEGG enrichment complete. Results in %s", opt$outdir))
