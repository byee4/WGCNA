# Repository Layout

This document defines the canonical directory structure. The CI `make lint` target verifies this layout with `AC-5` of Task T-01.

```
wgcna-pipeline/
├── .editorconfig
├── .gitignore
├── .github/
│   └── workflows/
│       └── ci.yaml
├── Makefile
├── README.md
├── assets/
│   ├── enrichment/
│   │   ├── go-basic.obo
│   │   ├── gene2go_human.tsv
│   │   └── c2.cp.kegg.v2024.1.Hs.entrez.gmt
│   └── tx2gene/
│       ├── GRCh38_v110.tsv.gz
│       └── CHECKSUMS
├── bin/
│   ├── validate_samplesheet.py
│   ├── tximport.py
│   ├── deseq2_vst.py
│   ├── variance_filter.py
│   ├── pick_soft_threshold.py
│   ├── blockwise_modules.py
│   ├── module_eigengenes.py
│   ├── edge_list.py
│   ├── module_preservation.py
│   ├── go_enrichment.py
│   ├── kegg_enrichment.py
│   └── enrichment_plots.py
├── ci/
│   └── scripts/
│       └── check_digests.sh
├── config/
│   └── default.yaml
├── containers/
│   ├── Dockerfile.r
│   ├── Dockerfile.py
│   ├── environment-r.R
│   ├── environment-py.yml
│   ├── requirements-py.lock
│   └── digests.lock
├── docs/
│   ├── repo-layout.md           (this file)
│   ├── quickstart.md
│   ├── configuration.md
│   ├── r-vs-python.md
│   ├── paper-reproduction.md
│   ├── cytoscape.md
│   └── preservation-port.md
├── schemas/
│   ├── samplesheet.schema.json
│   └── nextflow_schema.json
├── tests/
│   ├── fixtures/
│   │   ├── make_fixture.py
│   │   ├── README.md
│   │   ├── synth/               (generated, git-ignored)
│   │   └── golden/
│   │       └── smk_r/
│   │           ├── tumor/
│   │           ├── normal/
│   │           └── MANIFEST.sha256
│   ├── unit/
│   │   ├── test_validate_samplesheet.py
│   │   ├── test_ingest.py
│   │   ├── test_network.py
│   │   ├── test_preservation.py
│   │   ├── test_enrichment.py
│   │   └── test_smk_r_e2e.py
│   ├── cross_validate/
│   └── cross_validate.py
├── wgcnax/
│   ├── __init__.py
│   ├── ingest.py
│   ├── network.py
│   ├── preservation.py
│   └── enrichment.py
└── workflows/
    ├── smk_r/
    │   ├── Snakefile
    │   └── scripts/
    │       ├── tximport.R
    │       ├── deseq2_vst.R
    │       ├── variance_filter.R
    │       ├── pick_soft_threshold.R
    │       ├── blockwise_modules.R
    │       ├── module_eigengenes.R
    │       ├── edge_list.R
    │       ├── module_preservation.R
    │       ├── go_enrichment.R
    │       ├── kegg_enrichment.R
    │       └── enrichment_plots.R
    ├── smk_py/
    │   ├── Snakefile
    │   └── scripts/          (symlinked or copied from bin/)
    └── nf_py/
        ├── main.nf
        ├── nextflow.config
        ├── conf/
        │   ├── base.config
        │   ├── slurm.config
        │   ├── awsbatch.config
        │   └── test.config
        ├── modules/
        │   └── local/
        │       ├── tximport.nf
        │       ├── deseq2_vst.nf
        │       ├── variance_filter.nf
        │       ├── pick_soft_threshold.nf
        │       ├── blockwise_modules.nf
        │       ├── module_eigengenes.nf
        │       ├── edge_list.nf
        │       ├── module_preservation.nf
        │       ├── go_enrichment.nf
        │       ├── kegg_enrichment.nf
        │       └── enrichment_plots.nf
        └── subworkflows/
            ├── condition_pipeline.nf
            └── preservation.nf
```
