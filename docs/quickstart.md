# Quickstart

This guide covers running the WGCNA pipeline on a laptop (local Docker) and on an HPC cluster (Apptainer/Slurm).

## Prerequisites

- Docker (laptop) or Apptainer (HPC)
- Python >= 3.11 (for `validate_samplesheet.py` and fixture generation)
- Snakemake >= 8.10 (for Snakemake-R or Snakemake-Python pipelines)
- Nextflow >= 24.04 (for the Nextflow-Python pipeline)

Optional for development/testing:
- `ruff`, `snakefmt`, `lintr` (for `make lint`)

## Laptop Quickstart (< 5 minutes on fixture)

### 1. Clone and set up

```bash
git clone https://github.com/wgcnax/wgcna-pipeline.git
cd wgcna-pipeline
```

### 2. Build containers

```bash
make build-containers
```

This builds `wgcnax/r:0.1` and `wgcnax/py:0.1` Docker images and records their digests in `containers/digests.lock`.

### 3. Generate the synthetic test fixture

```bash
make fixtures
# Output: tests/fixtures/synth/ (20 tumor + 20 normal samples, 200 genes)
```

### 4. Run all three pipelines on the fixture

```bash
make run-fixture
```

Or run each pipeline individually:

```bash
make run-fixture-smk-r   # Snakemake-R
make run-fixture-smk-py  # Snakemake-Python
make run-fixture-nf-py   # Nextflow-Python
```

Results land in `results/smk_r/`, `results/smk_py/`, and `results/nf_py/`.

### 5. Cross-validate

```bash
make cross-validate
# or:
pytest tests/cross_validate.py -v
```

## HPC Quickstart (Apptainer + Slurm)

### 1. Pull the Apptainer images

```bash
apptainer pull wgcna-r.sif docker://wgcnax/r:0.1
apptainer pull wgcna-py.sif docker://wgcnax/py:0.1
```

### 2. Prepare your sample sheet

Follow the schema in `schemas/samplesheet.schema.json`. Validate it:

```bash
python bin/validate_samplesheet.py \
    --samplesheet /path/to/my_samplesheet.csv \
    --input-root /path/to/nfcore/outputs \
    --min-samples 10 \
    --output validated_samplesheet.tsv
```

### 3. Run the Snakemake-R pipeline on Slurm

```bash
snakemake -s workflows/smk_r/Snakefile \
    --profile slurm \
    --use-apptainer \
    --config samplesheet=validated_samplesheet.tsv tx2gene=assets/tx2gene/GRCh38_v110.tsv.gz \
    --configfile config/default.yaml \
    --cores 8 \
    -j 50
```

### 4. Run the Nextflow-Python pipeline on Slurm

```bash
nextflow run workflows/nf_py/main.nf \
    -profile slurm,apptainer \
    --samplesheet validated_samplesheet.tsv \
    --tx2gene assets/tx2gene/GRCh38_v110.tsv.gz \
    --outdir results/nf_py \
    -resume
```

## Key outputs

| File | Description |
|------|-------------|
| `results/<impl>/<condition>/modules.tsv` | Gene-to-module assignments |
| `results/<impl>/<condition>/module_eigengenes.tsv` | Module eigengenes per sample |
| `results/<impl>/<condition>/edge_list.tsv` | Cytoscape-ready edge list |
| `results/<impl>/<condition>/node_list.tsv` | Cytoscape-ready node list |
| `results/<impl>/preservation_zsummary.tsv` | Module preservation Zsummary |
| `results/<impl>/<condition>/enrich/go_BP_*.csv` | GO enrichment per module |
| `results/<impl>/<condition>/enrich/kegg_*.csv` | KEGG enrichment by class |

See [configuration.md](configuration.md) for parameter tuning.
