#!/usr/bin/env Rscript
# Install all R/Bioconductor packages for WGCNA pipeline
# Versions pinned to Bioconductor 3.18 / R 4.3 release.
# Run inside the container during build; not for end users.

options(
  repos = c(
    BIOC = "https://bioconductor.org/packages/3.18/bioc",
    CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/2024-01-15"
  ),
  Ncpus = parallel::detectCores()
)

# Helper: install only if not already present (idempotent for rebuilds)
install_if_missing <- function(pkg, ...) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing ", pkg)
    install.packages(pkg, ...)
  } else {
    message("Already installed: ", pkg)
  }
}

bioc_install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing Bioc: ", pkg)
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  } else {
    message("Already installed: ", pkg)
  }
}

# 1. BiocManager
install_if_missing("BiocManager")
BiocManager::install(version = "3.18", update = FALSE, ask = FALSE)

# 2. CRAN packages
cran_pkgs <- c(
  "remotes",          # install_version
  "tidyverse",        # dplyr, ggplot2, readr, tidyr, purrr, stringr
  "dplyr",
  "ggplot2",
  "ggpubr",
  "gplots",
  "dendextend",
  "VennDiagram",
  "optparse",         # CLI argument parsing (replaces argparse)
  "jsonlite",
  "yaml"
)
for (pkg in cran_pkgs) {
  install_if_missing(pkg)
}

# 3. Bioconductor packages
bioc_pkgs <- c(
  "WGCNA",            # >= 1.72
  "DESeq2",
  "genefilter",
  "tximport",
  "GO.db",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "topGO",
  "impute",
  "preprocessCore"
)
for (pkg in bioc_pkgs) {
  bioc_install_if_missing(pkg)
}

# 4. Verify critical packages and versions
stopifnot(
  packageVersion("WGCNA") >= "1.72",
  packageVersion("DESeq2") >= "1.42",
  requireNamespace("clusterProfiler"),
  requireNamespace("org.Hs.eg.db"),
  requireNamespace("tximport")
)

message("R environment setup complete.")
