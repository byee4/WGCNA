# Paper Reproduction: Nguyen & Zeng (2025) OSCC Dataset

This document walks through reproducing the WGCNA analysis from:

> Nguyen P., Zeng E. (2025). Bio-protocol 15(18):e5447. PMID 41000162.

## Dataset description

- Tumor: 337 OSCC (oral squamous cell carcinoma) samples from TCGA
- Normal: 32 matched GTEx or adjacent normal samples
- Input: salmon `quant.sf` files from nf-core/rnaseq v3.x

## Expected outputs

After running the pipeline on the full dataset, key results should include:

### Soft-threshold powers
- Tumor: power ~ 3 (matches paper; auto-picked at R^2 >= 0.9)
- Normal: power ~ 14 (matches paper)

### Module preservation
| Class | Expected Zsummary range |
|-------|------------------------|
| High | > 10 |
| Moderate | 2-10 |
| Low | < 2 |

The paper identifies several tumor-specific modules with Zsummary < 2 in normal tissue.

## Running the OSCC dataset

### 1. Prepare inputs

Obtain salmon quant.sf files from TCGA-HNSC and GTEx salivary gland samples. Build the sample sheet:

```csv
sample,condition,quant_path
TCGA-BA-4074,tumor,/data/nfcore/salmon/TCGA-BA-4074/quant.sf
...
GTEX-11NSD,normal,/data/nfcore/salmon/GTEX-11NSD/quant.sf
```

### 2. Validate

```bash
python bin/validate_samplesheet.py \
    --samplesheet oscc_samplesheet.csv \
    --input-root /data/nfcore \
    --min-samples 10
```

### 3. Run the Snakemake-R pipeline

```bash
snakemake -s workflows/smk_r/Snakefile \
    --configfile config/default.yaml \
    --config samplesheet=oscc_samplesheet.csv tx2gene=assets/tx2gene/GRCh38_v110.tsv.gz \
    --use-apptainer \
    --cores 8 \
    -j 50
```

### 4. Compare to paper

Check `results/smk_r/preservation_zsummary.tsv`. The paper classifies modules by preservation class; compare Zsummary values within tolerance of ADR-07 (see `docs/r-vs-python.md`).

### 5. Cytoscape visualization

Load `results/smk_r/tumor/edge_list.tsv` and `node_list.tsv` into Cytoscape. See [cytoscape.md](cytoscape.md) for import steps.

## Nightly CI validation

A nightly GitHub Actions job pulls the OSCC dataset from S3 cache, runs the full pipeline, and compares preservation Zsummary to a reference run. Differences are posted as GitHub issue comments on the tracking issue.
