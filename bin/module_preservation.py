#!/usr/bin/env python3
"""module_preservation.py - Compute WGCNA module preservation Zsummary.

Ports WGCNA::modulePreservation from R.
Reference: Langfelder et al. (2011) PLOS Comput Biol (PMID 21283776).

Uses numpy.random.default_rng(seed) only (no global RNG state, AC-5 of T-14).

Usage:
    python module_preservation.py \\
        --ref-filtered results/smk_py/tumor/filtered_q95.tsv \\
        --test-filtered results/smk_py/normal/filtered_q95.tsv \\
        --ref-modules results/smk_py/tumor/modules.tsv \\
        --ref-power 3 \\
        --outdir results/smk_py/ \\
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
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.preservation import compute_preservation  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute module preservation Zsummary.")
    p.add_argument("--ref-filtered", required=True, help="Reference condition filtered TSV.")
    p.add_argument("--test-filtered", required=True, help="Test condition filtered TSV.")
    p.add_argument("--ref-modules", required=True, help="Reference modules.tsv.")
    p.add_argument("--ref-power", type=int, required=True, help="Reference soft-threshold power.")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def make_preservation_bar(result_df: pd.DataFrame, outpath: Path) -> None:
    """Generate preservation bar plot with Z=2 and Z=10 dashed lines (>= 600x400 px).

    AC-5: Bar colors match module colors; dashed lines at Z=2 (blue) and Z=10 (red).
    """
    fig, ax = plt.subplots(figsize=(max(8, len(result_df) * 0.6), 6), dpi=100)

    colors = result_df["module_color"].tolist()
    z_vals = result_df["Zsummary.pres"].tolist()
    x = range(len(colors))

    ax.bar(x, z_vals, color=colors, edgecolor="black", linewidth=0.5)
    ax.axhline(2.0, color="blue", linestyle="--", linewidth=1.5, label="Z=2 (Moderate)")
    ax.axhline(10.0, color="red", linestyle="--", linewidth=1.5, label="Z=10 (High)")
    ax.set_xticks(list(x))
    ax.set_xticklabels(colors, rotation=45, ha="right")
    ax.set_ylabel("Zsummary.pres")
    ax.set_title("Module Preservation Z-summary")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)


def make_preservation_point(result_df: pd.DataFrame, outpath: Path) -> None:
    """Generate preservation scatter/point plot."""
    fig, ax = plt.subplots(figsize=(8, 6), dpi=100)
    colors = result_df["module_color"].tolist()
    z_vals = result_df["Zsummary.pres"].tolist()

    for i, (color, z) in enumerate(zip(colors, z_vals)):
        ax.scatter(i, z, color=color, s=80, edgecolors="black", zorder=3)
        ax.annotate(color, (i, z), textcoords="offset points", xytext=(0, 5), fontsize=7, ha="center")

    ax.axhline(2.0, color="blue", linestyle="--", linewidth=1.5, label="Z=2")
    ax.axhline(10.0, color="red", linestyle="--", linewidth=1.5, label="Z=10")
    ax.set_xlabel("Module")
    ax.set_ylabel("Zsummary.pres")
    ax.set_title("Module Preservation")
    ax.legend()
    ax.set_xticks([])
    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    pres_cfg = cfg.get("preservation", {})
    n_permutations = pres_cfg.get("n_permutations", 100)
    random_seed = pres_cfg.get("random_seed", 12345)
    z_thresholds = pres_cfg.get("z_thresholds", {"high": 10.0, "moderate": 2.0})

    # Load reference and test expression (genes x samples)
    ref_expr = pd.read_csv(args.ref_filtered, sep="\t", index_col=0)  # genes x samples
    test_expr = pd.read_csv(args.test_filtered, sep="\t", index_col=0)

    # Transpose to samples x genes for compute_preservation
    ref_expr_T = ref_expr.T  # samples x genes
    test_expr_T = test_expr.T

    # Load module assignments
    modules_df = pd.read_csv(args.ref_modules, sep="\t")

    # AC-4: fail fast if any module has < 30 genes
    for color, grp in modules_df.groupby("module_color"):
        if color == "grey":
            continue
        if len(grp) < 30:
            logger.error(
                "Module '%s' has only %d genes (minimum 30 required, AC-4).",
                color, len(grp),
            )
            sys.exit(1)

    # Build color list aligned to ref_expr columns
    gene_color_map = dict(zip(modules_df["gene_id"], modules_df["module_color"]))
    ref_genes = list(ref_expr.index)
    colors_ref = [gene_color_map.get(g, "grey") for g in ref_genes]

    logger.info(
        "Computing module preservation (%d permutations, seed=%d)...",
        n_permutations, random_seed,
    )
    gene_ids = list(ref_expr.index)  # ref_expr is genes x samples; genes are the index
    result_df = compute_preservation(
        ref_expr=ref_expr_T,
        test_expr=test_expr_T,
        ref_colors=colors_ref,
        gene_ids=gene_ids,
        power=args.ref_power,
        n_permutations=n_permutations,
        random_seed=random_seed,
        z_thresholds=z_thresholds,
    )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Reset index so module_color is a column for TSV output
    result_tsv = result_df.reset_index()
    result_tsv.to_csv(outdir / "preservation_zsummary.tsv", sep="\t", index=False, float_format="%.10g")
    make_preservation_bar(result_tsv, outdir / "preservation_bar.png")
    make_preservation_point(result_tsv, outdir / "preservation_point.png")

    logger.info(
        "Preservation results:\n%s",
        result_tsv.to_string(index=False),
    )
    logger.info("Written to %s", outdir)


if __name__ == "__main__":
    main()
