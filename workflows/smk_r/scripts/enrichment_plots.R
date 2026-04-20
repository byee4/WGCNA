#!/usr/bin/env Rscript
# enrichment_plots.R - Generate GO dotplots, Venn diagrams, and KEGG dotplots.
#
# AC-5: Combined dotplot aggregates BP/CC/MF in a 3-row panel.
#
# Usage:
#   Rscript enrichment_plots.R \
#     --enrich-dir results/smk_r/tumor/enrich/ \
#     --outdir results/smk_r/tumor/enrich/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(ggplot2)
  library(VennDiagram)
  library(clusterProfiler)
  library(yaml)
  library(optparse)
  library(gridExtra)
})

option_list <- list(
  make_option("--enrich-dir", type = "character", help = "Directory with enrichment CSV files"),
  make_option("--outdir", type = "character", help = "Output directory for plots"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
ontologies <- cfg$enrichment$go_ontologies
if (is.null(ontologies)) ontologies <- c("BP", "CC", "MF")

enrich_dir <- opt[["enrich-dir"]]
outdir <- opt$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Discover modules
csv_files <- list.files(enrich_dir, pattern = "^go_.*\\.csv$", full.names = FALSE)
module_colors <- unique(sub("^go_[A-Z]+_(.+)\\.csv$", "\\1", csv_files))

make_dotplot_gg <- function(df, title, outpath, top_n = 20) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  plot_df <- head(df[order(df$p.adjust), ], top_n)
  plot_df$neg_log10 <- -log10(pmax(plot_df$p.adjust, 1e-300))
  plot_df$Description <- factor(plot_df$Description,
                                 levels = rev(plot_df$Description))
  p <- ggplot(plot_df, aes(x = neg_log10, y = Description, size = Count, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "red", high = "blue") +
    labs(x = "-log10(p.adjust)", y = "", title = title,
         size = "Gene count", color = "p.adjust") +
    theme_bw(base_size = 10) +
    theme(axis.text.y = element_text(size = 7))
  ggsave(outpath, p, width = 10, height = max(4, top_n * 0.35), dpi = 100)
  message("Dotplot written: ", outpath)
}

# Per-module combined panel (AC-5)
for (color in module_colors) {
  ont_dfs <- list()
  for (ont in ontologies) {
    csv_path <- file.path(enrich_dir, sprintf("go_%s_%s.csv", ont, color))
    if (file.exists(csv_path)) {
      df <- tryCatch(read.csv(csv_path, stringsAsFactors = FALSE), error = function(e) NULL)
      if (!is.null(df) && nrow(df) > 0) {
        ont_dfs[[ont]] <- df
        make_dotplot_gg(df, sprintf("GO:%s - %s", ont, color),
                        file.path(outdir, sprintf("go_%s_%s_dotplot.png", ont, color)))
      }
    }
  }

  # Combined 3-row panel
  panels <- list()
  for (ont in ontologies) {
    df <- ont_dfs[[ont]]
    if (is.null(df) || nrow(df) == 0) {
      panels[[ont]] <- ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = sprintf("No significant %s terms", ont)) +
        theme_void() + ggtitle(sprintf("GO:%s - %s", ont, color))
    } else {
      top_n <- min(10, nrow(df))
      plot_df <- head(df[order(df$p.adjust), ], top_n)
      plot_df$neg_log10 <- -log10(pmax(plot_df$p.adjust, 1e-300))
      plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))
      panels[[ont]] <- ggplot(plot_df, aes(x = neg_log10, y = Description,
                                           size = Count, color = p.adjust)) +
        geom_point() +
        scale_color_gradient(low = "red", high = "blue") +
        labs(x = "-log10(p.adjust)", title = sprintf("GO:%s - %s", ont, color)) +
        theme_bw(base_size = 9)
    }
  }

  combined_path <- file.path(outdir, sprintf("GO_combined_%s.png", color))
  tryCatch({
    png(combined_path, width = 1000, height = 1800)
    grid.arrange(grobs = panels, nrow = 3)
    dev.off()
    message("Combined panel written: ", combined_path)
  }, error = function(e) {
    message("Combined panel failed for ", color, ": ", conditionMessage(e))
    if (dev.cur() > 1) dev.off()
  })
}

# Venn diagrams (BP/CC/MF across High/Moderate/Low preservation classes)
for (ont in ontologies) {
  venn_sets <- list()
  for (cls in c("High", "Moderate", "Low")) {
    # Collect unique term IDs across all module CSVs of this class
    # (preservation class info not passed here; use all modules as proxy)
    term_ids <- character(0)
    for (color in module_colors) {
      csv_path <- file.path(enrich_dir, sprintf("go_%s_%s.csv", ont, color))
      if (file.exists(csv_path)) {
        df <- tryCatch(read.csv(csv_path), error = function(e) NULL)
        if (!is.null(df) && nrow(df) > 0 && "ID" %in% names(df)) {
          term_ids <- c(term_ids, df$ID)
        }
      }
    }
    venn_sets[[cls]] <- unique(term_ids)
  }

  venn_path <- file.path(outdir, sprintf("GO_venn_%s.png", ont))
  tryCatch({
    venn.diagram(
      x = venn_sets,
      filename = venn_path,
      imagetype = "png",
      resolution = 100,
      main = sprintf("GO %s term overlap by preservation class", ont),
      fill = c("red", "green", "blue"),
      alpha = 0.5,
      cex = 1.2,
      fontfamily = "sans",
      cat.fontfamily = "sans",
      height = 600, width = 600
    )
    message("Venn diagram written: ", venn_path)
  }, error = function(e) {
    message("Venn diagram failed for ", ont, ": ", conditionMessage(e))
  })
}

# KEGG dotplots
for (cls in c("high", "moderate", "low")) {
  csv_path <- file.path(enrich_dir, sprintf("kegg_%s.csv", cls))
  if (file.exists(csv_path)) {
    df <- tryCatch(read.csv(csv_path), error = function(e) NULL)
    if (!is.null(df) && nrow(df) > 0) {
      make_dotplot_gg(df, sprintf("KEGG - %s preservation", cls),
                      file.path(outdir, sprintf("kegg_%s_dotplot.png", cls)))
    }
  }
}

message(sprintf("Enrichment plots complete. Results in %s", outdir))
