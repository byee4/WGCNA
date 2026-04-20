#!/usr/bin/env python3
"""variance_filter.py - Filter to top q% most-variable genes.

Implements: rowVars -> quantile(rv, q) filter, matching R's q95 variance filter.
Tie-breaking: by sorted gene_id (AC-5 of T-11).

Usage:
    python variance_filter.py \\
        --vsd results/smk_py/tumor/normalized_vsd.tsv \\
        --outdir results/smk_py/tumor/ \\
        --config config/default.yaml
"""
from __future__ import annotations

import argparse
import logging
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Filter to top variance quantile genes.")
    p.add_argument("--vsd", required=True, help="VST-normalized TSV (genes x samples).")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    p.add_argument("--condition", default=None,
                   help="Condition label (e.g., tumor). Used by Nextflow for logging/prefixing.")
    return p.parse_args()


def variance_filter(vsd_df: pd.DataFrame, quantile: float = 0.95) -> pd.DataFrame:
    """Filter to top (1-quantile) most-variable genes.

    Args:
        vsd_df: genes x samples float matrix.
        quantile: quantile threshold (default 0.95 = top 5%).

    Returns:
        Filtered DataFrame with ceil(n_genes * (1-quantile)) rows.
        Tie-breaking by sorted gene_id ensures determinism.
    """
    # Compute per-gene variance (ddof=1 to match R's var())
    rv = vsd_df.var(axis=1, ddof=1)
    threshold = float(np.quantile(rv.values, quantile))

    # AC-4: retain exactly ceil(0.05 * nrow) genes
    n_genes = len(vsd_df)
    n_keep = math.ceil(n_genes * (1.0 - quantile))

    # Filter: take genes with variance > threshold, then top n_keep by variance
    # Tie-breaking: sort by gene_id (AC-5)
    rv_sorted = rv.sort_values(ascending=False)
    # Re-sort ties by gene_id
    rv_sorted_df = rv_sorted.reset_index()
    rv_sorted_df.columns = ["gene_id", "variance"]
    rv_sorted_df = rv_sorted_df.sort_values(
        ["variance", "gene_id"], ascending=[False, True]
    )

    top_genes = rv_sorted_df["gene_id"].iloc[:n_keep].tolist()
    filtered = vsd_df.loc[top_genes].copy()
    logger.info(
        "Variance filter: %d -> %d genes (q%.0f threshold=%.4f)",
        n_genes, len(filtered), quantile * 100, threshold,
    )
    return filtered


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    quantile = cfg.get("filtering", {}).get("variance_quantile", 0.95)

    vsd_df = pd.read_csv(args.vsd, sep="\t", index_col=0)
    logger.info("Loaded VSD: %d genes x %d samples", *vsd_df.shape)

    filtered = variance_filter(vsd_df, quantile=quantile)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "filtered_q95.tsv"
    filtered.to_csv(out_path, sep="\t", float_format="%.10g")
    logger.info("Written: %s  (%d genes)", out_path, len(filtered))


if __name__ == "__main__":
    main()
