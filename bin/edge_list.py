#!/usr/bin/env python3
"""edge_list.py - Derive Cytoscape-ready edge and node lists from TOM.

Security:
- Rejects symbols matching [\t\n\r"] (AC-2/AC-5 of T-06/T-13).
- Never calls load()/readRDS() on user-supplied paths.
- Symbol lookup cached to SQLite; --offline mode supported.

Usage:
    python edge_list.py \\
        --tom results/smk_py/tumor/TOM.npy \\
        --modules results/smk_py/tumor/modules.tsv \\
        --condition tumor \\
        --outdir results/smk_py/tumor/ \\
        --config config/default.yaml
"""
from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent.parent))

_UNSAFE_SYMBOL_RE = re.compile(r'[\t\n\r"]')

ALLOWED_TOM_EXTENSIONS = {".npy"}  # AC-4: never load from user-supplied paths via RDS


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Derive edge and node lists from TOM.")
    p.add_argument("--tom", required=True, help="TOM.npy file (pipeline-internal only).")
    p.add_argument("--modules", required=True, help="modules.tsv with gene_id, module_color.")
    p.add_argument("--condition", required=True, help="Condition name (for TOM cutoff selection).")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--config", default="config/default.yaml", help="Pipeline config YAML.")
    p.add_argument("--offline", action="store_true", help="Use cached annotations only.")
    return p.parse_args()


def _validate_tom_path(tom_path: str) -> Path:
    """Security: reject paths with non-.npy extensions (AC-4).

    The pipeline writes TOM.npy internally; user-supplied paths are not supported.
    This guard prevents accidental use of RDS or other formats.
    """
    p = Path(tom_path)
    if p.suffix not in ALLOWED_TOM_EXTENSIONS:
        logger.error(
            "Security: --tom-path '%s' has unsupported extension '%s'. "
            "Only .npy files produced internally are allowed (AC-4).",
            tom_path, p.suffix,
        )
        sys.exit(2)
    return p


def _check_symbol(symbol: str) -> bool:
    """Return True if symbol is safe (no tabs, newlines, quotes)."""
    return not bool(_UNSAFE_SYMBOL_RE.search(symbol))


def map_ensembl_to_symbol(
    gene_ids: list[str],
    offline: bool = False,
) -> dict[str, str]:
    """Map Ensembl gene IDs to HGNC symbols via mygene.info cache."""
    import sqlite3
    import time
    from pathlib import Path
    import os

    cache_dir = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "wgcnax"
    cache_dir.mkdir(parents=True, exist_ok=True)
    db_path = cache_dir / "ensembl_symbol.sqlite"

    cached: dict[str, str] = {}
    try:
        with sqlite3.connect(str(db_path)) as conn:
            conn.execute(
                "CREATE TABLE IF NOT EXISTS ensembl_symbol_map "
                "(ensembl TEXT PRIMARY KEY, symbol TEXT)"
            )
            placeholders = ",".join("?" * len(gene_ids))
            rows = conn.execute(
                f"SELECT ensembl, symbol FROM ensembl_symbol_map WHERE ensembl IN ({placeholders})",
                gene_ids,
            ).fetchall()
            cached = {r[0]: r[1] for r in rows}
    except Exception as exc:
        logger.warning("Cache read failed: %s", exc)

    missing = [g for g in gene_ids if g not in cached]
    if not missing:
        return cached

    if offline:
        logger.warning("Offline mode: %d genes have no cached symbol mapping.", len(missing))
        return cached

    # Query mygene.info
    try:
        import mygene  # type: ignore[import]

        mg = mygene.MyGeneInfo()
        delay = 1.0
        result_map: dict[str, str] = {}
        max_retries = 5
        for attempt in range(max_retries):
            try:
                results = mg.querymany(
                    missing,
                    scopes="ensembl.gene",
                    fields="symbol",
                    species="human",
                    returnall=True,
                )
                for hit in results.get("out", []):
                    q = hit.get("query", "")
                    sym = hit.get("symbol", "")
                    if q and sym:
                        result_map[q] = sym
                break
            except Exception as exc:
                if attempt < max_retries - 1:
                    logger.warning("mygene attempt %d failed: %s; retrying in %.1fs", attempt + 1, exc, delay)
                    time.sleep(delay)
                    delay = min(delay * 2, 60.0)
                else:
                    logger.error("mygene failed after %d attempts.", max_retries)

        try:
            with sqlite3.connect(str(db_path)) as conn:
                conn.executemany(
                    "INSERT OR REPLACE INTO ensembl_symbol_map (ensembl, symbol) VALUES (?,?)",
                    result_map.items(),
                )
        except Exception as exc:
            logger.warning("Cache write failed: %s", exc)

        cached.update(result_map)
    except ImportError:
        logger.warning("mygene not installed; symbols will be missing.")

    return cached


def main() -> None:
    args = parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    tom_cutoffs = cfg.get("edges", {}).get("tom_cutoff", {"tumor": 0.1, "normal": 0.3})
    top_k = cfg.get("edges", {}).get("top_k_per_node", 5)
    cutoff = tom_cutoffs.get(args.condition, 0.1)

    # Security: validate tom path (AC-4)
    tom_path = _validate_tom_path(args.tom)

    # Load TOM
    logger.info("Loading TOM from %s...", tom_path)
    tom = np.load(str(tom_path))
    n_genes = tom.shape[0]

    # Load module assignments
    modules_df = pd.read_csv(args.modules, sep="\t")
    gene_ids = modules_df["gene_id"].tolist()
    gene_colors = dict(zip(modules_df["gene_id"], modules_df["module_color"]))

    if len(gene_ids) != n_genes:
        logger.error(
            "TOM shape %d does not match modules.tsv row count %d.",
            n_genes, len(gene_ids),
        )
        sys.exit(1)

    # Map Ensembl -> symbol
    logger.info("Mapping %d Ensembl IDs to symbols...", n_genes)
    symbol_map = map_ensembl_to_symbol(gene_ids, offline=args.offline)

    # Build edge list: weight > cutoff, top-k per gene1
    edges = []
    for i in range(n_genes):
        # Get TOM weights for gene i to all other genes
        row = tom[i, :].copy()
        row[i] = 0.0  # exclude self

        # Filter by cutoff
        candidates = np.where(row > cutoff)[0]
        if len(candidates) == 0:
            continue

        # Sort by weight (descending), take top-k
        sorted_cands = candidates[np.argsort(-row[candidates])]
        top_cands = sorted_cands[:top_k]

        gene1 = gene_ids[i]
        sym1 = symbol_map.get(gene1, "")

        for j in top_cands:
            gene2 = gene_ids[j]
            sym2 = symbol_map.get(gene2, "")

            # AC-2/AC-5: reject NA symbols
            if not sym1 or not sym2:
                continue

            # Security: reject symbols with unsafe characters
            if not _check_symbol(sym1):
                logger.warning("Rejected unsafe symbol for %s: %r", gene1, sym1)
                continue
            if not _check_symbol(sym2):
                logger.warning("Rejected unsafe symbol for %s: %r", gene2, sym2)
                continue

            edges.append({
                "gene1": gene1,
                "gene2": gene2,
                "weight": float(row[j]),
                "gene1_symbol": sym1,
                "gene2_symbol": sym2,
            })

    edge_df = pd.DataFrame(edges)
    if len(edge_df) == 0:
        logger.warning("No edges passed TOM cutoff=%.3f for condition '%s'.", cutoff, args.condition)
        edge_df = pd.DataFrame(columns=["gene1", "gene2", "weight", "gene1_symbol", "gene2_symbol"])

    # Sort for determinism (AC-5 of T-13)
    if len(edge_df) > 0:
        edge_df = edge_df.sort_values(["gene1", "gene2"]).reset_index(drop=True)

    # Node list: symbols present in edge list
    node_symbols = set()
    if len(edge_df) > 0:
        node_symbols = set(edge_df["gene1_symbol"]) | set(edge_df["gene2_symbol"])

    # Build node list with module colors
    nodes = []
    for gene_id, sym in symbol_map.items():
        if sym in node_symbols and _check_symbol(sym):
            nodes.append({"gene_symbol": sym, "module_color": gene_colors.get(gene_id, "grey")})
    node_df = pd.DataFrame(nodes).drop_duplicates("gene_symbol").sort_values("gene_symbol")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    edge_df.to_csv(outdir / "edge_list.tsv", sep="\t", index=False, float_format="%.10g")
    node_df.to_csv(outdir / "node_list.tsv", sep="\t", index=False)

    logger.info(
        "Edge list: %d edges | Node list: %d nodes. Written to %s",
        len(edge_df), len(node_df), outdir,
    )


if __name__ == "__main__":
    main()
