#!/usr/bin/env python3
"""go_enrichment.py - Per-module GO enrichment analysis via goatools.

Produces per-module GO CSV files for BP, CC, and MF ontologies.
Empty result sets produce an empty CSV plus skipped_dotplot.txt marker (AC-1).

Security:
- Annotation lookups cached to $XDG_CACHE_HOME/wgcnax/
- Supports offline mode (--offline)
- Retries with exponential backoff (max 5) for network calls

Usage:
    python go_enrichment.py \\
        --modules results/smk_py/tumor/modules.tsv \\
        --universe results/smk_py/tumor/filtered_q95.tsv \\
        --outdir results/smk_py/tumor/enrich/ \\
        --config config/default.yaml \\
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
from wgcnax.enrichment import go_enrichment  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Per-module GO enrichment.")
    p.add_argument("--modules", required=True, help="modules.tsv with gene_id, module_color.")
    p.add_argument("--universe", required=True, help="Filtered expression TSV (gene IDs as index).")
    p.add_argument("--outdir", required=True, help="Output directory for enrich/ files.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    p.add_argument("--offline", action="store_true", help="Use cached annotations only.")
    p.add_argument("--obo", default=None, help="Path to go-basic.obo file.")
    p.add_argument("--gene2go", default=None, help="Path to gene2go_human.tsv file.")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    enrich_cfg = cfg.get("enrichment", {})
    ontologies = enrich_cfg.get("go_ontologies", ["BP", "CC", "MF"])
    q_cutoff = enrich_cfg.get("q_cutoff", 0.05)

    modules_df = pd.read_csv(args.modules, sep="\t")
    universe_df = pd.read_csv(args.universe, sep="\t", index_col=0)
    universe_genes = list(universe_df.index)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    unique_colors = sorted(set(modules_df["module_color"]) - {"grey"})

    for color in unique_colors:
        module_genes = modules_df.loc[modules_df["module_color"] == color, "gene_id"].tolist()
        logger.info("GO enrichment for module '%s' (%d genes)...", color, len(module_genes))

        for ont in ontologies:
            out_csv = outdir / f"go_{ont}_{color}.csv"
            result_df = go_enrichment(
                gene_ids=module_genes,
                universe=universe_genes,
                ontology=ont,
                q_cutoff=q_cutoff,
                obo_path=args.obo,
                gene2go_path=args.gene2go,
                offline=args.offline,
            )

            result_df.to_csv(out_csv, index=False)

            # AC-1: mark empty results with skipped_dotplot.txt
            if len(result_df) == 0:
                skip_marker = outdir / f"skipped_dotplot_{ont}_{color}.txt"
                skip_marker.write_text(
                    f"No significant GO {ont} terms for module '{color}' (q<={q_cutoff}).\n"
                )
                logger.info("  %s %s: no significant terms (skipped_dotplot marker written).", ont, color)
            else:
                logger.info("  %s %s: %d significant terms.", ont, color, len(result_df))

    logger.info("GO enrichment complete. Results in %s", outdir)


if __name__ == "__main__":
    main()
