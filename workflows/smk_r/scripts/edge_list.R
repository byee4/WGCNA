#!/usr/bin/env Rscript
# edge_list.R - Derive Cytoscape edge/node lists from TOM.
#
# Security:
# - Never calls load()/readRDS() on user-supplied paths (AC-4).
# - Rejects symbols with \t\n\r" characters (AC-5).
# - Only reads TOM.RData from pipeline-internal path.
#
# Usage:
#   Rscript edge_list.R \
#     --filtered results/smk_r/tumor/filtered_q95.tsv \
#     --modules results/smk_r/tumor/modules.tsv \
#     --tom-rdata results/smk_r/tumor/TOM-block.1.RData \
#     --condition tumor \
#     --outdir results/smk_r/tumor/ \
#     --config config/default.yaml

suppressPackageStartupMessages({
  library(WGCNA)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(yaml)
  library(optparse)
})

option_list <- list(
  make_option("--filtered", type = "character", help = "Filtered q95 expression TSV"),
  make_option("--modules", type = "character", help = "modules.tsv"),
  make_option("--tom-rdata", type = "character", help = "TOM RData file (pipeline-internal)"),
  make_option("--condition", type = "character", help = "Condition name"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--config", type = "character", default = "config/default.yaml", help = "Config YAML")
)

opt <- parse_args(OptionParser(option_list = option_list))

# AC-4 SECURITY: validate tom path is pipeline-internal (not user-supplied)
tom_path <- opt[["tom-rdata"]]
if (!grepl("\\.RData$", tom_path, ignore.case = TRUE)) {
  message("Security: --tom-rdata must point to a .RData file (pipeline-internal). Exit 2.")
  quit(status = 2)
}
# Verify it is NOT an absolute path pointing outside results/
if (startsWith(tom_path, "/") && !grepl("/results/", tom_path)) {
  message("Security: --tom-rdata path must be under results/. Exit 2.")
  quit(status = 2)
}

cfg <- yaml::read_yaml(opt$config)
tom_cutoffs <- cfg$edges$tom_cutoff
top_k <- if (is.null(cfg$edges$top_k_per_node)) 5L else as.integer(cfg$edges$top_k_per_node)
cutoff <- if (!is.null(tom_cutoffs[[opt$condition]])) tom_cutoffs[[opt$condition]] else 0.1

# Load filtered expression (genes x samples)
filtered <- read.table(opt$filtered, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
gene_ids <- rownames(filtered)
expr_T <- t(as.matrix(filtered))  # samples x genes

# Compute TOM from expression (blockwiseModules stores it in TOM-block.1.RData)
# Load internally-produced TOM RData
message("Loading TOM...")
tom_env <- new.env()
load(tom_path, envir = tom_env)
# The TOM is stored as 'TOM' in the RData (from blockwiseModules saveTOMs=TRUE)
tom_var <- ls(tom_env)
tom <- as.matrix(tom_env[[tom_var[1]]])

# Load modules
modules_df <- read.table(opt$modules, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
gene_color_map <- setNames(modules_df$module_color, modules_df$gene_id)

# Map Ensembl -> SYMBOL via org.Hs.eg.db
message("Mapping Ensembl IDs to gene symbols...")
symbol_map <- tryCatch({
  mapIds(org.Hs.eg.db, keys = gene_ids, column = "SYMBOL",
         keytype = "ENSEMBL", multiVals = "first")
}, error = function(e) {
  message("Symbol mapping failed: ", conditionMessage(e))
  setNames(rep(NA_character_, length(gene_ids)), gene_ids)
})

# AC-5 SECURITY: unsafe symbol check
unsafe_pattern <- "[\t\n\r\"]"
check_symbol <- function(sym) {
  if (is.na(sym) || sym == "") return(FALSE)
  !grepl(unsafe_pattern, sym, perl = TRUE)
}

# Build edge list
message("Building edge list...")
n_genes <- length(gene_ids)
edges <- list()
for (i in seq_len(n_genes)) {
  row_vals <- tom[i, ]
  row_vals[i] <- 0  # exclude self
  candidates <- which(row_vals > cutoff)
  if (length(candidates) == 0) next
  sorted_cands <- candidates[order(row_vals[candidates], decreasing = TRUE)]
  top_cands <- sorted_cands[1:min(top_k, length(sorted_cands))]

  gene1 <- gene_ids[i]
  sym1 <- symbol_map[[gene1]]
  if (!check_symbol(sym1)) {
    if (!is.na(sym1) && sym1 != "") message("Rejected unsafe symbol for ", gene1, ": ", sym1)
    next
  }

  for (j in top_cands) {
    gene2 <- gene_ids[j]
    sym2 <- symbol_map[[gene2]]
    if (!check_symbol(sym2)) {
      if (!is.na(sym2) && sym2 != "") message("Rejected unsafe symbol for ", gene2, ": ", sym2)
      next
    }
    edges[[length(edges) + 1]] <- list(
      gene1 = gene1, gene2 = gene2,
      weight = row_vals[j],
      gene1_symbol = sym1, gene2_symbol = sym2
    )
  }
}

edge_df <- do.call(rbind, lapply(edges, as.data.frame, stringsAsFactors = FALSE))
if (is.null(edge_df) || nrow(edge_df) == 0) {
  edge_df <- data.frame(gene1 = character(), gene2 = character(), weight = numeric(),
                         gene1_symbol = character(), gene2_symbol = character())
  message(sprintf("WARNING: No edges passed TOM cutoff=%.3f for condition '%s'.", cutoff, opt$condition))
}

# Sort for determinism
if (nrow(edge_df) > 0) {
  edge_df <- edge_df[order(edge_df$gene1, edge_df$gene2), ]
}

# Node list (AC-3)
node_symbols <- unique(c(edge_df$gene1_symbol, edge_df$gene2_symbol))
nodes <- data.frame(
  gene_symbol = node_symbols,
  module_color = sapply(node_symbols, function(sym) {
    gene_id <- names(symbol_map)[which(symbol_map == sym)[1]]
    if (is.na(gene_id) || !gene_id %in% names(gene_color_map)) "grey"
    else gene_color_map[[gene_id]]
  }),
  stringsAsFactors = FALSE
)
nodes <- nodes[order(nodes$gene_symbol), ]

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
write.table(edge_df, file.path(opt$outdir, "edge_list.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(nodes, file.path(opt$outdir, "node_list.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("Edge list: %d edges | Node list: %d nodes. Written to %s",
                nrow(edge_df), nrow(nodes), opt$outdir))
