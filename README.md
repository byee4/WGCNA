# WGCNA and Module Preservation

R scripts for Weighted Gene Co-expression Network Analysis (WGCNA), including module preservation across datasets.

These scripts are copied from [biocoms/WGCNA](https://github.com/biocoms/WGCNA) for reference and local use.

---

## Scripts

- **`wgcna.R`** — Pre-processes expression matrix, builds WGCNA network, calculates module eigengenes, and performs module-preservation analysis
- **`Module_Preservation.R`** — Module preservation analysis
- **`R_4.2.0_compatibility_script.R`** — Compatibility fixes for R 4.2.0

## Dataset

Download `GeneExpression.zip` from [biocoms/WGCNA](https://github.com/biocoms/WGCNA) and unzip in the project root:

```
GeneExpression/
├── OSCC_TCGA_gene_expression_337.csv
└── OSCC_TCGA_gene_expression_32.csv
```

Place `wgcna.R` alongside the `GeneExpression/` folder and run in RStudio.

---

## Credit & Citation

Scripts originally authored by **Phuong Nguyen and Erliang Zeng** and published in:

> Nguyen, P. and Zeng, E. (2025). A Protocol for Weighted Gene Co-expression Network Analysis With Module Preservation and Functional Enrichment Analysis for Tumor and Normal Transcriptomic Data. *Bio-protocol*, 15(18): e5447. https://doi.org/10.21769/BioProtoc.5447

Original repository: https://github.com/biocoms/WGCNA
