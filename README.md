# WGCNA Pipelines

Weighted Gene Co-expression Network Analysis (WGCNA) pipelines implementing the protocol from Nguyen & Zeng (2025). Three workflow variants are provided — two Snakemake flavors and one Nextflow DSL2 — all running the same 12-step analysis.

---

## Pipelines

### 1. Snakemake + R (`workflows/smk_r/`)

Runs each step via containerized R scripts. Closest to the original biocoms reference implementation.

**Steps:**
1. `validate_samplesheet` — validates input CSV
2. `tximport_gene_counts` — Salmon → gene-level counts via tximport
3. `deseq2_vst` — DESeq2 size-factor normalization + VST
4. `variance_filter` — retain top 5% variance genes (q95)
5. `pick_soft_threshold` — pickSoftThreshold scan + power selection
6. `blockwise_modules` — blockwiseModules network construction
7. `module_eigengenes` — moduleEigengenes + heatmap
8. `edge_list` — TOM → Cytoscape edge/node lists
9. `module_preservation` — modulePreservation Zsummary across conditions
10. `go_enrichment` — GO BP/CC/MF enrichment per module
11. `kegg_enrichment` — KEGG enrichment by preservation class (high/moderate/low)
12. `report` — aggregate manifest + SHA-256 artifact table

**Run:**
```bash
snakemake --snakefile workflows/smk_r/Snakefile \
          --configfile config/default.yaml \
          --use-singularity -j 8
```

---

### 2. Snakemake + Python (`workflows/smk_py/`)

Mirrors `smk_r` step-for-step but calls `bin/*.py` scripts instead of R. Outputs are cross-validated against `smk_r` via `tests/cross_validate.py`.

**Run:**
```bash
snakemake --snakefile workflows/smk_py/Snakefile \
          --configfile config/default.yaml \
          --use-singularity -j 8
```

---

### 3. Nextflow DSL2 + Python (`workflows/nf_py/`)

Nextflow implementation reusing the same `bin/*.py` scripts as `smk_py`. Supports local, Docker, Singularity, SLURM, and AWS Batch profiles.

**Modules:** `validate_samplesheet`, `tximport`, `deseq2_vst`, `variance_filter`, `pick_soft_threshold`, `blockwise_modules`, `module_eigengenes`, `edge_list`, `module_preservation`, `go_enrichment`, `kegg_enrichment`, `enrichment_plots`

**Subworkflows:** `CONDITION_PIPELINE` (per-condition steps), `PRESERVATION` (cross-condition module preservation)

**Run:**
```bash
nextflow run workflows/nf_py/main.nf \
  -profile docker \
  --samplesheet samplesheet.csv \
  --tx2gene assets/tx2gene/GRCh38_v110.tsv.gz \
  --outdir results/nf_py
```

**Profiles:** `docker`, `singularity`, `slurm`, `awsbatch`, `test`

---

## Reference Scripts (`refs/`)

Original R scripts from [biocoms/WGCNA](https://github.com/biocoms/WGCNA), included here for reference. The pipelines above implement the same logic with workflow orchestration on top.

| Script | Description |
|--------|-------------|
| `refs/wgcna.R` | Standalone end-to-end WGCNA script |
| `refs/Module_Preservation.R` | Standalone module preservation script |
| `refs/R_4.2.0_compatibility_script.R` | Compatibility fixes for R 4.2.0 |

---

## Citation

If you use these pipelines, please cite the original protocol:

> Nguyen, P. and Zeng, E. (2025). A Protocol for Weighted Gene Co-expression Network Analysis With Module Preservation and Functional Enrichment Analysis for Tumor and Normal Transcriptomic Data. *Bio-protocol*, 15(18): e5447. https://doi.org/10.21769/BioProtoc.5447

Reference implementation: https://github.com/biocoms/WGCNA
