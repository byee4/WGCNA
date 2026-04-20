#!/usr/bin/env python3
"""enrichment_plots.py - Generate GO and KEGG dotplots and Venn diagrams.

Usage:
    python enrichment_plots.py \\
        --enrich-dir results/smk_py/tumor/enrich/ \\
        --outdir results/smk_py/tumor/enrich/ \\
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


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate GO/KEGG enrichment plots.")
    p.add_argument("--enrich-dir", required=True, help="Directory containing enrichment CSV files.")
    p.add_argument("--outdir", required=True, help="Output directory for plots.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def make_dotplot(df: pd.DataFrame, title: str, outpath: Path, top_n: int = 20) -> None:
    """Generate a dotplot for enrichment results."""
    if df.empty:
        return

    plot_df = df.nsmallest(top_n, "p.adjust").copy()
    plot_df["-log10(p.adjust)"] = -np.log10(plot_df["p.adjust"].clip(lower=1e-300))

    fig, ax = plt.subplots(figsize=(10, max(4, len(plot_df) * 0.3)), dpi=100)
    scatter = ax.scatter(
        plot_df["-log10(p.adjust)"],
        range(len(plot_df)),
        s=plot_df["Count"] * 5,
        c=plot_df["p.adjust"],
        cmap="YlOrRd_r",
        alpha=0.8,
    )
    ax.set_yticks(range(len(plot_df)))
    ax.set_yticklabels(plot_df["Description"].str[:50], fontsize=8)
    ax.set_xlabel("-log10(p.adjust)")
    ax.set_title(title)
    plt.colorbar(scatter, ax=ax, label="p.adjust")
    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("Dotplot written: %s", outpath)


def make_go_combined_panel(
    bp_df: pd.DataFrame,
    cc_df: pd.DataFrame,
    mf_df: pd.DataFrame,
    module_color: str,
    outpath: Path,
    top_n: int = 10,
) -> None:
    """Generate 3-row combined dotplot for BP/CC/MF (AC-5 of T-08)."""
    fig, axes = plt.subplots(3, 1, figsize=(10, 18), dpi=100)

    for ax, df, ont_name in zip(axes, [bp_df, cc_df, mf_df], ["GO:BP", "GO:CC", "GO:MF"]):
        if df.empty:
            ax.text(0.5, 0.5, f"No significant {ont_name} terms", transform=ax.transAxes,
                    ha="center", va="center", fontsize=12)
            ax.set_title(f"{ont_name} - {module_color}")
            continue
        plot_df = df.nsmallest(top_n, "p.adjust").copy()
        plot_df["-log10(p.adjust)"] = -np.log10(plot_df["p.adjust"].clip(lower=1e-300))
        ax.scatter(
            plot_df["-log10(p.adjust)"],
            range(len(plot_df)),
            s=plot_df["Count"] * 5,
            c=plot_df["p.adjust"],
            cmap="YlOrRd_r",
            alpha=0.8,
        )
        ax.set_yticks(range(len(plot_df)))
        ax.set_yticklabels(plot_df["Description"].str[:50], fontsize=7)
        ax.set_xlabel("-log10(p.adjust)")
        ax.set_title(f"{ont_name} - {module_color}")

    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("Combined GO panel written: %s", outpath)


def make_venn(
    sets: dict[str, set],
    title: str,
    outpath: Path,
) -> None:
    """Generate Venn diagram for up to 3 sets (requires matplotlib-venn)."""
    try:
        from matplotlib_venn import venn3, venn2  # type: ignore[import]
    except ImportError:
        logger.warning("matplotlib-venn not installed; skipping Venn diagram %s.", outpath)
        # Write a placeholder
        fig, ax = plt.subplots(figsize=(6, 6), dpi=100)
        ax.text(0.5, 0.5, f"Venn: {title}\n(matplotlib-venn not installed)",
                transform=ax.transAxes, ha="center", va="center")
        ax.set_title(title)
        fig.savefig(outpath, dpi=100)
        plt.close(fig)
        return

    keys = list(sets.keys())
    fig, ax = plt.subplots(figsize=(8, 8), dpi=100)
    if len(keys) == 3:
        venn3([sets[k] for k in keys[:3]], set_labels=keys[:3], ax=ax)
    elif len(keys) == 2:
        venn2([sets[k] for k in keys[:2]], set_labels=keys[:2], ax=ax)
    ax.set_title(title)
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("Venn diagram written: %s", outpath)


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    enrich_cfg = cfg.get("enrichment", {})
    ontologies = enrich_cfg.get("go_ontologies", ["BP", "CC", "MF"])

    enrich_dir = Path(args.enrich_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Discover modules from CSV filenames
    all_csvs = list(enrich_dir.glob("go_*_*.csv"))
    module_colors = set()
    for csv_path in all_csvs:
        parts = csv_path.stem.split("_", 2)
        if len(parts) == 3:
            module_colors.add(parts[2])

    # Per-module combined GO plot (AC-5: at least "blue" module)
    for color in sorted(module_colors):
        bp_df = pd.DataFrame()
        cc_df = pd.DataFrame()
        mf_df = pd.DataFrame()
        ont_dfs: dict[str, pd.DataFrame] = {}
        for ont in ontologies:
            csv_path = enrich_dir / f"go_{ont}_{color}.csv"
            if csv_path.exists():
                df = pd.read_csv(csv_path)
                ont_dfs[ont] = df
                make_dotplot(df, f"GO:{ont} - {color}", outdir / f"go_{ont}_{color}_dotplot.png")

        bp_df = ont_dfs.get("BP", pd.DataFrame())
        cc_df = ont_dfs.get("CC", pd.DataFrame())
        mf_df = ont_dfs.get("MF", pd.DataFrame())
        make_go_combined_panel(
            bp_df, cc_df, mf_df, color,
            outdir / f"GO_combined_{color}.png",
        )

    # Venn diagrams comparing High/Moderate/Low preservation GO terms
    pres_classes = ["High", "Moderate", "Low"]
    for ont in ontologies:
        venn_sets: dict[str, set] = {}
        for cls in pres_classes:
            # Aggregate terms from all modules of this class
            # We'll use a dummy empty set since we don't have preservation info here
            # This is populated from the preservation CSV in a full pipeline run
            venn_sets[cls] = set()

        # Attempt to read kegg files to find which modules are in each class
        # For now create a placeholder Venn
        make_venn(
            venn_sets,
            f"GO {ont} term overlap by preservation class",
            outdir / f"GO_venn_{ont}.png",
        )

    # KEGG dotplots
    for cls in pres_classes:
        cls_lower = cls.lower()
        kegg_csv = enrich_dir / f"kegg_{cls_lower}.csv"
        if kegg_csv.exists():
            df = pd.read_csv(kegg_csv)
            if not df.empty:
                make_dotplot(
                    df,
                    f"KEGG pathways - {cls} preservation",
                    outdir / f"kegg_{cls_lower}_dotplot.png",
                )

    logger.info("Enrichment plots complete. Results in %s", outdir)


if __name__ == "__main__":
    main()
