#!/usr/bin/env python3
"""kegg_enrichment.py - Preservation-grouped KEGG pathway enrichment.

Groups modules by preservation class and runs KEGG enrichment for each group.
Requires >= 10 genes per class (AC-3 of T-08); otherwise writes empty file + warning.

Usage:
    python kegg_enrichment.py \\
        --modules results/smk_py/tumor/modules.tsv \\
        --preservation results/smk_py/preservation_zsummary.tsv \\
        --outdir results/smk_py/tumor/enrich/ \\
        --config config/default.yaml \\
        [--gmt /path/to/kegg.gmt] \\
        [--offline]
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))
from wgcnax.enrichment import kegg_enrichment  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Preservation-grouped KEGG enrichment.")
    p.add_argument("--modules", required=True, help="modules.tsv with gene_id, module_color.")
    p.add_argument("--preservation", required=True, help="preservation_zsummary.tsv.")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    p.add_argument("--gmt", default=None, help="Path to KEGG GMT file.")
    p.add_argument("--offline", action="store_true", help="Use cached annotations only.")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    enrich_cfg = cfg.get("enrichment", {})
    kegg_p_cutoff = enrich_cfg.get("kegg_p_cutoff", 0.05)
    organism = cfg.get("annotation", {}).get("kegg_organism", "hsa")

    modules_df = pd.read_csv(args.modules, sep="\t")
    pres_df = pd.read_csv(args.preservation, sep="\t")

    # Build module -> preservation class mapping
    pres_map = dict(zip(pres_df["module_color"], pres_df["preservation_class"]))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    classes = ["High", "Moderate", "Low"]
    for cls in classes:
        # Get modules of this class
        class_modules = [color for color, pcls in pres_map.items() if pcls == cls]
        # Get all genes in these modules
        class_genes = modules_df.loc[
            modules_df["module_color"].isin(class_modules), "gene_id"
        ].tolist()

        out_csv = outdir / f"kegg_{cls.lower()}.csv"
        logger.info("KEGG enrichment for class '%s' (%d genes)...", cls, len(class_genes))

        result_df = kegg_enrichment(
            gene_ids=class_genes,
            organism=organism,
            p_cutoff=kegg_p_cutoff,
            gmt_path=args.gmt,
            offline=args.offline,
            min_genes=10,
        )

        result_df.to_csv(out_csv, index=False)

        if len(result_df) == 0:
            logger.warning(
                "KEGG class '%s': no significant pathways or < 10 genes. Empty file written.", cls
            )
        else:
            logger.info("  Class '%s': %d significant pathways.", cls, len(result_df))

    logger.info("KEGG enrichment complete. Results in %s", outdir)


if __name__ == "__main__":
    main()
