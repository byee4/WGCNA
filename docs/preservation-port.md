# Module Preservation Port: Python Implementation

This document describes the Python implementation of `WGCNA::modulePreservation` in `wgcnax/preservation.py`, citing formulas from Langfelder et al. (2011).

## Reference

Langfelder P., Luo R., Oldham M.C., Horvath S. (2011). Is My Network Module Preserved and Reproducible? *PLOS Computational Biology* 7(1):e1001057. PMID 21283776.

## Overview

The `Zsummary.pres` statistic measures how well a module's network structure is preserved in a test dataset, relative to a reference dataset. It is computed as the median of multiple density and connectivity preservation Z-scores.

## Statistics computed

For each module `m`:

### Density preservation

**`cor.kIM`** (Table 1, row 1): Pearson correlation of intramodular connectivity (kIM) between reference and test.

```
kIM_ref[i] = sum_{j in m} A_ref[i,j]  (excluding self)
kIM_test[i] = sum_{j in m} A_test[i,j]

cor.kIM = pearsonr(kIM_ref, kIM_test)
```

**`cor.cor`** (Table 1, row 2): Pearson correlation of upper-triangular gene-gene correlations within the module.

```
cor_ref_flat = upper_tri(corrcoef(expr_ref[:, module_genes]))
cor_test_flat = upper_tri(corrcoef(expr_test[:, module_genes]))

cor.cor = pearsonr(cor_ref_flat, cor_test_flat)
```

### Connectivity preservation

**`cor.kME`** (Table 1, row 3): Pearson correlation of module membership (kME = gene-eigengene correlation) between reference and test.

```
ME_ref = PC1(expr_ref[:, module_genes])  # sign-aligned with mean expression
kME_ref[i] = pearsonr(expr_ref[:, i], ME_ref)
kME_test[i] = pearsonr(expr_test[:, i], ME_test)

cor.kME = pearsonr(kME_ref, kME_test)
```

**`avg.cor.kIM`** (Table 1, row 4): Mean of `cor.kIM` within the module (simplified to `cor.kIM` in this implementation).

### Z-score computation

For each statistic `s`:
1. Compute the observed value `obs_s` on the full dataset.
2. Generate `n_permutations` permuted test datasets (shuffle sample labels).
3. Compute `mean_perm_s` and `sd_perm_s` from the permuted distribution.
4. `Z_s = (obs_s - mean_perm_s) / max(sd_perm_s, 1e-10)`

### Zsummary

```
Zsummary.pres = median(Z_cor.kIM, Z_cor.cor, Z_cor.kME, Z_avg.cor.kIM)
```

### Preservation class

| Zsummary | Class |
|----------|-------|
| > 10 | High |
| 2-10 | Moderate |
| < 2 | Low |

## Implementation notes

1. **RNG isolation**: `numpy.random.default_rng(seed)` is used exclusively. The global `np.random` state is never modified. Tests verify this.

2. **"gold" module exclusion**: The gold module (a WGCNA placeholder for all genes) is excluded from output, matching R behavior.

3. **Signed adjacency**: `A[i,j] = ((1 + cor(i,j)) / 2)^power` using the chosen power from the reference condition.

4. **Tolerance vs R oracle**: On the synthetic fixture, `|Z_py - Z_R| / max(1, |Z_R|) < 0.1`. This is the CI gate (AC-1). Larger datasets typically achieve tighter agreement.

## Formula source mapping

| Statistic | Langfelder 2011 location |
|-----------|-------------------------|
| `cor.kIM` | Table 1, density row 1 |
| `cor.cor` | Table 1, density row 3 |
| `cor.kME` | Table 1, connectivity row 2 |
| `Zsummary` | Equation 5 (median of Z-scores) |

## Assumptions

- A-06: Module eigengene sign is aligned with mean expression (matches R's `moduleEigengenes()`).
- A-09: Permutation null uses sample-label shuffling (not gene shuffling).
