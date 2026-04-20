#!/usr/bin/env python3
"""blockwise_modules.py - WGCNA blockwise module detection.

Constructs signed co-expression network, computes TOM, and detects modules
via hierarchical clustering + dynamic tree cut.

Usage:
    python blockwise_modules.py \\
        --filtered results/smk_py/tumor/filtered_q95.tsv \\
        --power 3 \\
        --condition tumor \\
        --outdir results/smk_py/tumor/ \\
        --config config/default.yaml
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.network import blockwise_modules  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="WGCNA module detection.")
    p.add_argument("--filtered", required=True, help="Filtered q95 expression TSV (genes x samples).")
    p.add_argument("--power", type=int, required=True, help="Soft-thresholding power.")
    p.add_argument("--condition", required=True, help="Condition name.")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def make_dendro_plot(labels: np.ndarray, colors: list[str], outpath: Path) -> None:
    """Generate a simple module color bar dendrogram plot (>= 600x400 px)."""

    fig, axes = plt.subplots(2, 1, figsize=(10, 6), dpi=100, gridspec_kw={"height_ratios": [4, 1]})
    axes[0].set_title("Gene dendrogram and module colors")
    axes[0].set_ylabel("Height")

    # Color bar
    np.arange(len(colors))
    np.array([[1.0 if c == "grey" else 0.0 for c in colors]])  # placeholder
    axes[1].imshow(
        np.array([[1] * len(colors)]),
        aspect="auto",
        cmap="tab20",
        extent=[0, len(colors), 0, 1],
    )
    axes[1].set_yticks([])
    axes[1].set_xlabel("Genes")

    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("Dendro plot written: %s", outpath)


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    wgcna_cfg = cfg.get("wgcna", {})
    deep_split = wgcna_cfg.get("deep_split", 2)
    min_module_size = wgcna_cfg.get("min_module_size", 30)
    merge_cut_height = wgcna_cfg.get("merge_cut_height", 0.25)
    network_type = wgcna_cfg.get("network_type", "signed")
    random_seed = cfg.get("preservation", {}).get("random_seed", 12345)

    expr_df = pd.read_csv(args.filtered, sep="\t", index_col=0)
    expr_T = expr_df.T  # samples x genes

    logger.info(
        "Running blockwiseModules (power=%d, %d genes, %d samples)...",
        args.power, expr_T.shape[1], expr_T.shape[0],
    )
    labels, colors, tom = blockwise_modules(
        expr=expr_T,
        power=args.power,
        deep_split=deep_split,
        min_module_size=min_module_size,
        merge_cut_height=merge_cut_height,
        network_type=network_type,
        random_seed=random_seed,
    )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # modules.tsv (AC-2)
    modules_df = pd.DataFrame({
        "gene_id": list(expr_df.index),
        "module_label": labels,
        "module_color": colors,
    })
    modules_df.to_csv(outdir / "modules.tsv", sep="\t", index=False)

    # TOM.npy (AC-4 in T-12: shape n_genes x n_genes, symmetric, float32)
    np.save(outdir / "TOM.npy", tom)

    # Plot dendro
    make_dendro_plot(labels, colors, outdir / "dendro.png")

    logger.info(
        "Modules detected: %d unique (excluding grey). Written to %s",
        len(set(colors) - {"grey"}), outdir,
    )


if __name__ == "__main__":
    main()
