#!/usr/bin/env python3
"""tximport.py - Aggregate salmon quant.sf files to gene-level counts.

Implements lengthScaledTPM aggregation matching R tximport(type='salmon',
countsFromAbundance='lengthScaledTPM').

Usage:
    python tximport.py \\
        --samplesheet validated_samplesheet.tsv \\
        --condition tumor \\
        --tx2gene assets/tx2gene/GRCh38_v110.tsv.gz \\
        --outdir results/smk_py/tumor/ \\
        --config config/default.yaml
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

# Ensure project root is on path for wgcnax imports
sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.ingest import aggregate_to_gene_level, load_samplesheet  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="tximport: aggregate salmon to gene-level counts.")
    p.add_argument("--samplesheet", required=True, help="Validated samplesheet TSV.")
    p.add_argument("--condition", required=True, help="Condition to process (e.g., tumor).")
    p.add_argument("--tx2gene", required=True, help="tx2gene TSV or TSV.gz path.")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    # Load config
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    counts_from_abundance = cfg.get("filtering", {}).get(
        "tximport_counts_from_abundance", "lengthScaledTPM"
    )

    # Load samplesheet
    ss = load_samplesheet(args.samplesheet, condition=args.condition)
    if ss.empty:
        logger.error("No samples found for condition '%s' in %s", args.condition, args.samplesheet)
        sys.exit(1)

    # Use abs_quant_path if available, else quant_path
    path_col = "abs_quant_path" if "abs_quant_path" in ss.columns else "quant_path"
    quant_paths = ss[path_col].tolist()
    sample_ids = ss["sample"].tolist()

    logger.info("Aggregating %d samples for condition '%s'...", len(sample_ids), args.condition)
    counts_df = aggregate_to_gene_level(
        quant_paths=quant_paths,
        sample_ids=sample_ids,
        tx2gene_path=args.tx2gene,
        counts_from_abundance=counts_from_abundance,
    )

    # Write output
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "counts_gene.tsv"
    counts_df.to_csv(out_path, sep="\t")
    logger.info("Written: %s  (%d genes x %d samples)", out_path, *counts_df.shape)


if __name__ == "__main__":
    main()
