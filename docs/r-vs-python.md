# R vs Python Port: Known Divergences and Parity

This document describes the numerical equivalence between the Snakemake-R and Snakemake-Python pipelines, known divergences, and how to interpret parity reports.

## Cross-validation tolerances

| Step | Metric | Threshold |
|------|--------|-----------|
| VST normalization | `np.allclose(rtol=1e-3, atol=1e-4)` | Max relative diff < 0.1% |
| Soft-threshold power | Exact integer match | Must be identical |
| Module assignments | Adjusted Rand Index | >= 0.95 |
| TOM matrix | Frobenius relative error | < 1e-3 |
| Module preservation Zsummary | `|Z_R - Z_py| / max(1, |Z_R|)` | < 0.1 |
| GO top-20 term overlap | Jaccard index | >= 0.8 |

## Known numerical differences

### 1. VST normalization

`pyDESeq2` and R's `DESeq2` use the same algorithm but different floating-point accumulation order. Empirical differences on the synthetic fixture are typically `rtol < 5e-4`.

See ADR-04 for the analysis.

### 2. Soft-threshold power selection

Both implementations use the same linear regression on `log10(p(k)) ~ log10(k)`. Python uses `scipy.stats.linregress`; R uses `lm()`. Differences in binning may occasionally yield different SFT.R.sq values (within 1%), but the chosen power is expected to be identical because both use the same cutoff logic.

### 3. Module assignments (dynamicTreeCut)

R uses the compiled Fortran implementation of `cutreeDynamic`; Python uses either `PyWGCNA`'s port or the custom `wgcnax.network` implementation. These may assign different labels to small borderline clusters (explaining ARI < 1.0 but >= 0.95).

### 4. Gene symbol mapping

R uses `org.Hs.eg.db` (installed Bioconductor database); Python uses `mygene.info` (API with SQLite cache). Mapping for ~1-5% of genes may differ due to version mismatches. Both pipelines drop NA-symbol genes from edge lists.

### 5. GO enrichment

`clusterProfiler::enrichGO` (R) and `goatools.GOEnrichmentStudy` (Python) differ in:
- Background universe definition
- Hypergeometric test implementation details
- GO term propagation rules

Top-20 Jaccard >= 0.8 is the acceptance criterion. Differences beyond top-20 are expected and not reported as failures.

## Interpreting parity reports

Run `make cross-validate` to generate `tests/reports/port_parity.md`. Each step reports:
- Observed metric value
- Threshold
- PASS/FAIL verdict

Failures block the release pipeline. To investigate a FAIL:

1. Check the specific step's golden files in `tests/fixtures/golden/smk_r/`
2. Run the step in isolation with the fixture
3. Compare outputs manually

## ADR references

- ADR-04: VST numerical drift tolerance
- ADR-05: PyWGCNA vs custom port
- ADR-07: Cross-validation tolerance rationale
