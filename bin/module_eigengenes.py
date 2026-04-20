#!/usr/bin/env python3
"""module_eigengenes.py - Compute module eigengenes (PC1 per module).

Usage:
    python module_eigengenes.py \\
        --filtered results/smk_py/tumor/filtered_q95.tsv \\
        --modules results/smk_py/tumor/modules.tsv \\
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
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.network import module_eigengenes  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute module eigengenes.")
    p.add_argument("--filtered", required=True, help="Filtered expression TSV (genes x samples).")
    p.add_argument("--modules", required=True, help="modules.tsv with gene_id, module_color.")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def make_me_heatmap(me_df: pd.DataFrame, outpath: Path) -> None:
    """Generate module eigengene heatmap (>= 600x400 px)."""
    fig, ax = plt.subplots(figsize=(max(8, me_df.shape[1] * 0.5), max(6, me_df.shape[0] * 0.3)), dpi=100)
    im = ax.imshow(me_df.values.T, aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(me_df.index)))
    ax.set_xticklabels(me_df.index, rotation=90, fontsize=6)
    ax.set_yticks(range(len(me_df.columns)))
    ax.set_yticklabels(me_df.columns, fontsize=8)
    ax.set_title("Module eigengene heatmap")
    fig.colorbar(im, ax=ax, label="Eigengene value")
    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("ME heatmap written: %s", outpath)


def main() -> None:
    args = parse_args()

    expr_df = pd.read_csv(args.filtered, sep="\t", index_col=0)  # genes x samples
    modules_df = pd.read_csv(args.modules, sep="\t")

    # Align genes
    gene_color_map = dict(zip(modules_df["gene_id"], modules_df["module_color"]))
    common_genes = [g for g in expr_df.index if g in gene_color_map]
    if not common_genes:
        logger.error("No common genes between expression and module assignments.")
        sys.exit(1)

    expr_subset = expr_df.loc[common_genes]
    colors = [gene_color_map[g] for g in common_genes]

    expr_T = expr_subset.T  # samples x genes
    me_df = module_eigengenes(expr_T, colors)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    me_df.to_csv(outdir / "module_eigengenes.tsv", sep="\t", float_format="%.10g")
    make_me_heatmap(me_df, outdir / "ME_heatmap.png")

    logger.info(
        "Module eigengenes: %d modules x %d samples. Written to %s",
        me_df.shape[1], me_df.shape[0], outdir,
    )


if __name__ == "__main__":
    main()
