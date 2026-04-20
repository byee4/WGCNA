# Configuration Reference

All three pipelines share `config/default.yaml`. This document explains every key.

## Top-level keys

```yaml
organism: hsa
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `organism` | string | `hsa` | KEGG organism code (e.g., `hsa` for Homo sapiens) |

## `annotation`

```yaml
annotation:
  ensembl_version: 110
  org_db: org.Hs.eg.db
  goatools_obo: go-basic.obo
  kegg_organism: hsa
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `ensembl_version` | int | `110` | Ensembl release used for `tx2gene.tsv`. Must match your GTF. |
| `org_db` | string | `org.Hs.eg.db` | Bioconductor OrgDb for R annotation. |
| `goatools_obo` | string | `go-basic.obo` | GO ontology OBO file for Python enrichment. |
| `kegg_organism` | string | `hsa` | KEGG organism code for pathway enrichment. |

## `filtering`

```yaml
filtering:
  variance_quantile: 0.95
  tximport_counts_from_abundance: lengthScaledTPM
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `variance_quantile` | float | `0.95` | Top-X% variance gene selection (paper q95 filter). |
| `tximport_counts_from_abundance` | string | `lengthScaledTPM` | Aggregation mode for tximport. Only `lengthScaledTPM` is supported. |

## `wgcna`

```yaml
wgcna:
  network_type: signed
  deep_split: 2
  min_module_size: 30
  merge_cut_height: 0.25
  powers: [1,2,3,4,5,6,7,8,9,10,12,14,16,18,20]
  r2_cutoff: 0.9
  power_override: {tumor: null, normal: null}
  python_backend: pywgcna
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `network_type` | string | `signed` | WGCNA network type. `signed` preserves correlation sign. |
| `deep_split` | int | `2` | dynamicTreeCut deepSplit parameter (0-4). |
| `min_module_size` | int | `30` | Minimum genes per module. |
| `merge_cut_height` | float | `0.25` | Eigengene correlation threshold for module merging. |
| `powers` | list[int] | `[1..20]` | Soft-thresholding power candidates. |
| `r2_cutoff` | float | `0.9` | Scale-free topology R^2 cutoff for power selection. |
| `power_override.tumor` | int or null | `null` | Override auto-selected power for tumor. |
| `power_override.normal` | int or null | `null` | Override auto-selected power for normal. |
| `python_backend` | string | `pywgcna` | Python network backend: `pywgcna` or `custom`. |

## `edges`

```yaml
edges:
  tom_cutoff: {tumor: 0.1, normal: 0.3}
  top_k_per_node: 5
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `tom_cutoff.tumor` | float | `0.1` | TOM weight cutoff for tumor edge list (see ADR-08). |
| `tom_cutoff.normal` | float | `0.3` | TOM weight cutoff for normal edge list (see ADR-08). |
| `top_k_per_node` | int | `5` | Maximum edges per source gene in Cytoscape output. |

## `preservation`

```yaml
preservation:
  reference: tumor
  n_permutations: 100
  random_seed: 12345
  z_thresholds: {high: 10, moderate: 2}
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `reference` | string | `tumor` | Condition used as module preservation reference. |
| `n_permutations` | int | `100` | Number of permutations for Zsummary null distribution. |
| `random_seed` | int | `12345` | RNG seed for reproducibility. |
| `z_thresholds.high` | float | `10` | Zsummary threshold for High preservation class. |
| `z_thresholds.moderate` | float | `2` | Zsummary threshold for Moderate preservation class (below = Low). |

## `enrichment`

```yaml
enrichment:
  go_ontologies: [BP, CC, MF]
  p_adjust_method: BH
  q_cutoff: 0.05
  kegg_p_cutoff: 0.05
```

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `go_ontologies` | list[str] | `[BP, CC, MF]` | GO ontologies to test. |
| `p_adjust_method` | string | `BH` | Multiple testing correction (Benjamini-Hochberg). |
| `q_cutoff` | float | `0.05` | Significance cutoff for GO enrichment q-values. |
| `kegg_p_cutoff` | float | `0.05` | Significance cutoff for KEGG enrichment p-values. |
