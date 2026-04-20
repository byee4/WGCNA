# WGCNA Pipelines

Weighted Gene Co-expression Network Analysis (WGCNA) pipelines implementing the protocol from Nguyen & Zeng (2025). Three workflow variants are provided — two Snakemake flavors and one Nextflow DSL2 — all running the same 12-step analysis.

---

## Quickstart (Singularity / HPC)

> For Docker or local runs see [docs/quickstart.md](docs/quickstart.md).

### 1. Pull Singularity images

```bash
singularity pull wgcna-r.sif  docker://wgcnax/r:0.1
singularity pull wgcna-py.sif docker://wgcnax/py:0.1
```

### 2. Prepare your samplesheet

Create a CSV with columns `sample`, `condition`, and `quant_path` (absolute path to each Salmon `quant.sf`). See [`config/example_samplesheet.csv`](config/example_samplesheet.csv) for the format:

```csv
sample,condition,quant_path
TCGA-CV-7090-01A,tumor,/data/salmon/TCGA-CV-7090-01A/quant.sf
TCGA-CV-7091-01A,tumor,/data/salmon/TCGA-CV-7091-01A/quant.sf
TCGA-CV-7406-11A,normal,/data/salmon/TCGA-CV-7406-11A/quant.sf
TCGA-CV-7407-11A,normal,/data/salmon/TCGA-CV-7407-11A/quant.sf
```

Validate it before running:

```bash
python bin/validate_samplesheet.py \
    --samplesheet config/example_samplesheet.csv \
    --input-root /data/salmon \
    --output validated_samplesheet.tsv
```

### 3. Review and adjust the config

Copy the annotated example config and edit as needed:

```bash
cp config/example_oscc.yaml config/my_run.yaml
```

Key parameters to check (full reference in [docs/configuration.md](docs/configuration.md)):

| Parameter | Default | Notes |
|-----------|---------|-------|
| `organism` | `hsa` | KEGG organism code (`hsa` = human, `mmu` = mouse) |
| `annotation.ensembl_version` | `110` | Must match your `tx2gene` file |
| `filtering.variance_quantile` | `0.95` | Top 5% most variable genes |
| `wgcna.min_module_size` | `30` | Lower for small datasets |
| `wgcna.power_override` | `null` | Set to an integer to skip auto-selection |
| `preservation.n_permutations` | `100` | Increase to `200` for publication |

### 4. Run with Singularity

#### Snakemake + R (HPC, Singularity)

```bash
snakemake \
    --snakefile workflows/smk_r/Snakefile \
    --configfile config/my_run.yaml \
    --config samplesheet=validated_samplesheet.tsv \
             tx2gene=assets/tx2gene/GRCh38_v110.tsv.gz \
    --use-singularity \
    --singularity-args "--bind /data:/data" \
    --cores 8 \
    --jobs 50 \
    --latency-wait 60
```

#### Snakemake + Python (HPC, Singularity)

```bash
snakemake \
    --snakefile workflows/smk_py/Snakefile \
    --configfile config/my_run.yaml \
    --config samplesheet=validated_samplesheet.tsv \
             tx2gene=assets/tx2gene/GRCh38_v110.tsv.gz \
    --use-singularity \
    --singularity-args "--bind /data:/data" \
    --cores 8 \
    --jobs 50 \
    --latency-wait 60
```

#### Nextflow DSL2 + Python (HPC, Singularity)

```bash
nextflow run workflows/nf_py/main.nf \
    -profile singularity \
    --samplesheet validated_samplesheet.tsv \
    --tx2gene assets/tx2gene/GRCh38_v110.tsv.gz \
    --config config/my_run.yaml \
    --outdir results/nf_py \
    -resume
```

Add `-profile singularity,slurm` to submit each process as a SLURM job.

### 5. Key outputs

| File | Description |
|------|-------------|
| `results/<impl>/<condition>/modules.tsv` | Gene-to-module assignments |
| `results/<impl>/<condition>/module_eigengenes.tsv` | Module eigengenes per sample |
| `results/<impl>/<condition>/edge_list.tsv` | Cytoscape-ready edge list |
| `results/<impl>/<condition>/node_list.tsv` | Cytoscape-ready node list |
| `results/<impl>/preservation_zsummary.tsv` | Module preservation Zsummary |
| `results/<impl>/<condition>/enrich/kegg_high.csv` | KEGG — highly preserved modules |
| `results/<impl>/<condition>/enrich/kegg_moderate.csv` | KEGG — moderately preserved modules |
| `results/<impl>/run_summary.json` | Manifest with SHA-256 checksums |

---

## Pipelines

### 1. Snakemake + R (`workflows/smk_r/`)

Runs each step via containerized R scripts (`workflows/smk_r/scripts/`). Closest to the original biocoms reference implementation.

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

---

### 2. Snakemake + Python (`workflows/smk_py/`)

Mirrors `smk_r` step-for-step but calls `bin/*.py` scripts instead of R. Outputs are cross-validated against `smk_r` via `tests/cross_validate.py`.

---

### 3. Nextflow DSL2 + Python (`workflows/nf_py/`)

Nextflow implementation reusing the same `bin/*.py` scripts as `smk_py`. Supports local, Docker, Singularity, SLURM, and AWS Batch profiles.

**Modules:** `validate_samplesheet`, `tximport`, `deseq2_vst`, `variance_filter`, `pick_soft_threshold`, `blockwise_modules`, `module_eigengenes`, `edge_list`, `module_preservation`, `go_enrichment`, `kegg_enrichment`, `enrichment_plots`

**Subworkflows:** `CONDITION_PIPELINE` (per-condition steps), `PRESERVATION` (cross-condition module preservation)

**Profiles:** `docker`, `singularity`, `slurm`, `awsbatch`, `test`

---

## Repository layout

```
bin/                        Python pipeline scripts (shared by smk_py and nf_py)
wgcnax/                     Python library (ingest, network, preservation, enrichment)
workflows/
  smk_r/                    Snakemake + R pipeline
    Snakefile
    scripts/                R scripts for each rule
  smk_py/                   Snakemake + Python pipeline
    Snakefile
  nf_py/                    Nextflow DSL2 + Python pipeline
    main.nf
    nextflow.config
    conf/                   base, test, slurm, awsbatch configs
    modules/local/          one .nf file per process
    subworkflows/           condition_pipeline, preservation
config/
  default.yaml              Default parameters (shared by all pipelines)
  example_oscc.yaml         Annotated example — OSCC TCGA dataset
  example_samplesheet.csv   Example samplesheet format
assets/tx2gene/             tx2gene build script
containers/                 Dockerfiles, environment files, digest lock
schemas/                    JSON schemas for samplesheet and Nextflow params
tests/                      Unit tests, cross-validation, fixture generator
docs/                       Quickstart, configuration reference, and more
refs/                       Original biocoms reference R scripts
```

---

## Reference Scripts (`refs/`)

Original R scripts from [biocoms/WGCNA](https://github.com/biocoms/WGCNA), included here for reference.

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
