#!/usr/bin/env python3
"""pick_soft_threshold.py - Choose WGCNA soft-thresholding power.

Implements pickSoftThreshold: signed co-expression adjacency -> scale-free
topology R^2 analysis to select optimal power.

Usage:
    python pick_soft_threshold.py \\
        --filtered results/smk_py/tumor/filtered_q95.tsv \\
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
import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.network import pick_soft_threshold  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Pick WGCNA soft-thresholding power.")
    p.add_argument("--filtered", required=True, help="Filtered q95 expression TSV (genes x samples).")
    p.add_argument("--condition", required=True, help="Condition name (e.g., tumor).")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def make_sft_plot(sft_df: pd.DataFrame, chosen_power: int, outpath: Path) -> None:
    """Generate scale-free topology R^2 vs. power plot (>= 600x400 px)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), dpi=100)

    # R^2 plot
    axes[0].plot(sft_df["power"], sft_df["truncated.R.sq"], "bo-")
    axes[0].axhline(0.9, color="red", linestyle="--", label="R²=0.9")
    axes[0].axvline(chosen_power, color="green", linestyle=":", label=f"Power={chosen_power}")
    axes[0].set_xlabel("Soft Threshold (power)")
    axes[0].set_ylabel("Scale Free Topology Model Fit, signed R²")
    axes[0].set_title("Scale independence")
    axes[0].legend()

    # Mean connectivity plot
    axes[1].plot(sft_df["power"], sft_df["mean.k."], "ro-")
    axes[1].axvline(chosen_power, color="green", linestyle=":", label=f"Power={chosen_power}")
    axes[1].set_xlabel("Soft Threshold (power)")
    axes[1].set_ylabel("Mean Connectivity")
    axes[1].set_title("Mean connectivity")
    axes[1].legend()

    fig.tight_layout()
    fig.savefig(outpath, dpi=100, bbox_inches="tight")
    plt.close(fig)
    logger.info("SFT plot written: %s", outpath)


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    wgcna_cfg = cfg.get("wgcna", {})
    powers = wgcna_cfg.get("powers", list(range(1, 11)) + list(range(12, 21, 2)))
    r2_cutoff = wgcna_cfg.get("r2_cutoff", 0.9)
    network_type = wgcna_cfg.get("network_type", "signed")
    power_override = wgcna_cfg.get("power_override", {})
    override_power = power_override.get(args.condition)

    # Load filtered expression (genes x samples); transpose to samples x genes
    expr_df = pd.read_csv(args.filtered, sep="\t", index_col=0)
    expr_T = expr_df.T  # samples x genes

    logger.info("Running pickSoftThreshold (%d genes, %d samples)...", expr_T.shape[1], expr_T.shape[0])
    sft_df, auto_power = pick_soft_threshold(
        expr=expr_T,
        powers=powers,
        r2_cutoff=r2_cutoff,
        network_type=network_type,
    )

    # Respect power override (AC-5)
    if override_power is not None:
        chosen_power = int(override_power)
        logger.info("Power override: using power=%d (auto was %d).", chosen_power, auto_power)
        if auto_power == powers[-1]:
            Path(args.outdir).mkdir(parents=True, exist_ok=True)
            warning_path = Path(args.outdir) / "sft_warning.txt"
            warning_path.write_text(
                f"Auto-pick failed to find R²>={r2_cutoff}; using max power={auto_power}. "
                f"Override applied: {chosen_power}.\n"
            )
    else:
        chosen_power = auto_power
        # Check if we fell back to max power
        if chosen_power == powers[-1] and sft_df.iloc[-1]["truncated.R.sq"] < r2_cutoff:
            Path(args.outdir).mkdir(parents=True, exist_ok=True)
            warning_path = Path(args.outdir) / "sft_warning.txt"
            warning_path.write_text(
                f"WARNING: No power achieved R²>={r2_cutoff}. Falling back to max power={chosen_power}. "
                "Consider setting config.wgcna.power_override.\n"
            )
            logger.warning("No power achieved R²>=%.2f; falling back to %d.", r2_cutoff, chosen_power)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    sft_df.to_csv(outdir / "sft_fit.tsv", sep="\t", index=False, float_format="%.10g")
    (outdir / "chosen_power.txt").write_text(f"{chosen_power}\n")
    make_sft_plot(sft_df, chosen_power, outdir / "sft_plot.png")

    logger.info("Chosen power: %d | Written to %s", chosen_power, outdir)


if __name__ == "__main__":
    main()
