"""wgcnax.enrichment - GO and KEGG functional enrichment analysis.

Wraps goatools (GO enrichment) and gseapy (KEGG enrichment) with:
- BH multiple-testing correction
- q <= 0.05 cutoff
- Disk caching of annotation lookups
- Offline mode support

Reference: Ashburner et al. (2000) Nature Genetics 25:25; Kanehisa et al. (2000).
"""
from __future__ import annotations

import logging
import os
import sqlite3
import time
from pathlib import Path
from typing import Optional

import pandas as pd

logger = logging.getLogger(__name__)

# Cache directory
_DEFAULT_CACHE = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "wgcnax"

REQUIRED_GO_COLS = ["ID", "Description", "pvalue", "p.adjust", "qvalue", "geneID", "Count"]
REQUIRED_KEGG_COLS = ["ID", "Description", "pvalue", "p.adjust", "qvalue", "geneID", "Count"]


def _get_cache_dir() -> Path:
    cache = _DEFAULT_CACHE
    cache.mkdir(parents=True, exist_ok=True)
    return cache


def _bh_correction(pvalues: list[float]) -> tuple[list[float], list[float]]:
    """Benjamini-Hochberg FDR correction.

    Returns (p_adjust, q_values) as separate lists.
    q_values here are computed identically to p_adjust (conservative approach
    matching clusterProfiler's default).
    """
    n = len(pvalues)
    if n == 0:
        return [], []
    sorted_idx = sorted(range(n), key=lambda i: pvalues[i])
    adj = [0.0] * n
    for rank, orig_idx in enumerate(sorted_idx, 1):
        adj[orig_idx] = min(1.0, pvalues[orig_idx] * n / rank)
    # Enforce monotonicity (BH step-down)
    for i in range(n - 2, -1, -1):
        orig_idx = sorted_idx[i]
        next_idx = sorted_idx[i + 1]
        adj[orig_idx] = min(adj[orig_idx], adj[next_idx])
    q_values = adj[:]  # q == p.adjust in this simplified implementation
    return adj, q_values


def make_empty_go_result() -> pd.DataFrame:
    """Return an empty GO enrichment result DataFrame with required columns."""
    return pd.DataFrame(columns=REQUIRED_GO_COLS)


def make_empty_kegg_result() -> pd.DataFrame:
    """Return an empty KEGG enrichment result DataFrame with required columns."""
    return pd.DataFrame(columns=REQUIRED_KEGG_COLS)


def map_ensembl_to_entrez(
    gene_ids: list[str],
    offline: bool = False,
    species: str = "human",
    max_retries: int = 5,
) -> dict[str, str]:
    """Map Ensembl gene IDs to Entrez IDs using mygene.info (with cache).

    Args:
        gene_ids: List of Ensembl gene IDs.
        offline: If True, only use cache; skip network calls.
        species: Species for query.
        max_retries: Maximum retry attempts with exponential backoff.

    Returns:
        Dict mapping ensembl_id -> entrez_id (strings).
    """
    cache_dir = _get_cache_dir()
    db_path = cache_dir / "ensembl_symbol.sqlite"

    # Load from cache
    cached: dict[str, str] = {}
    try:
        with sqlite3.connect(str(db_path)) as conn:
            conn.execute(
                "CREATE TABLE IF NOT EXISTS ensembl_entrez "
                "(ensembl TEXT PRIMARY KEY, entrez TEXT)"
            )
            placeholders = ",".join("?" * len(gene_ids))
            rows = conn.execute(
                f"SELECT ensembl, entrez FROM ensembl_entrez WHERE ensembl IN ({placeholders})",
                gene_ids,
            ).fetchall()
            cached = {r[0]: r[1] for r in rows}
    except Exception as exc:
        logger.warning("Cache read failed: %s", exc)

    missing = [g for g in gene_ids if g not in cached]
    if not missing:
        return cached

    if offline:
        logger.warning("Offline mode: %d genes have no cached Entrez mapping.", len(missing))
        return cached

    # Query mygene.info with exponential backoff
    try:
        import mygene  # type: ignore[import]

        mg = mygene.MyGeneInfo()
        delay = 1.0
        result_map: dict[str, str] = {}
        for attempt in range(max_retries):
            try:
                results = mg.querymany(
                    missing,
                    scopes="ensembl.gene",
                    fields="entrezgene",
                    species=species,
                    returnall=True,
                )
                for hit in results.get("out", []):
                    q = hit.get("query", "")
                    entrez = str(hit.get("entrezgene", "")) if hit.get("entrezgene") else ""
                    if q and entrez:
                        result_map[q] = entrez
                break
            except Exception as exc:
                if attempt < max_retries - 1:
                    logger.warning("mygene query attempt %d failed: %s; retrying in %.1fs", attempt + 1, exc, delay)
                    time.sleep(delay)
                    delay = min(delay * 2, 60.0)
                else:
                    logger.error("mygene query failed after %d attempts: %s", max_retries, exc)

        # Update cache
        try:
            with sqlite3.connect(str(db_path)) as conn:
                conn.execute(
                    "CREATE TABLE IF NOT EXISTS ensembl_entrez "
                    "(ensembl TEXT PRIMARY KEY, entrez TEXT)"
                )
                conn.executemany(
                    "INSERT OR REPLACE INTO ensembl_entrez (ensembl, entrez) VALUES (?,?)",
                    result_map.items(),
                )
        except Exception as exc:
            logger.warning("Cache write failed: %s", exc)

        cached.update(result_map)
    except ImportError:
        logger.warning("mygene not installed; skipping Ensembl->Entrez mapping.")

    return cached


def go_enrichment(
    gene_ids: list[str],
    universe: list[str],
    ontology: str = "BP",
    p_adjust_method: str = "BH",
    q_cutoff: float = 0.05,
    obo_path: Optional[str] = None,
    gene2go_path: Optional[str] = None,
    offline: bool = False,
) -> pd.DataFrame:
    """Run GO enrichment analysis using goatools.

    Args:
        gene_ids: Module gene IDs (Ensembl).
        universe: Background gene IDs (all genes in analysis).
        ontology: GO namespace (BP, CC, MF).
        p_adjust_method: Multiple testing correction method.
        q_cutoff: Significance cutoff for q-value.
        obo_path: Path to go-basic.obo file.
        gene2go_path: Path to gene2go_human.tsv.
        offline: Use cached annotations only.

    Returns:
        DataFrame with columns: ID, Description, pvalue, p.adjust, qvalue, geneID, Count.
        Empty DataFrame if no significant terms.
    """
    ns_map = {"BP": "biological_process", "MF": "molecular_function", "CC": "cellular_component"}
    ns = ns_map.get(ontology, "biological_process")

    try:
        from goatools.obo_parser import GODag  # type: ignore[import]
        from goatools.go_enrichment import GOEnrichmentStudy  # type: ignore[import]
    except ImportError:
        logger.warning("goatools not installed; returning empty GO results.")
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    # Map Ensembl -> Entrez
    all_genes = list(set(gene_ids) | set(universe))
    entrez_map = map_ensembl_to_entrez(all_genes, offline=offline)

    study_genes = {entrez_map[g] for g in gene_ids if g in entrez_map and entrez_map[g]}
    pop_genes = {entrez_map[g] for g in universe if g in entrez_map and entrez_map[g]}

    if not study_genes or not pop_genes:
        logger.warning("No Entrez IDs available for GO enrichment.")
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    # Load OBO
    if obo_path is None:
        cache_dir = _get_cache_dir()
        obo_path = str(cache_dir / "go-basic.obo")

    try:
        godag = GODag(obo_path, optional_attrs={"relationship"})
    except Exception as exc:
        logger.error("Failed to load GO OBO: %s", exc)
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    # Load gene2go
    if gene2go_path is None:
        cache_dir = _get_cache_dir()
        gene2go_path = str(cache_dir / "gene2go_human.tsv")

    try:
        gene2go_df = pd.read_csv(gene2go_path, sep="\t", dtype=str)
        gene2go: dict[str, set[str]] = {}
        for _, row in gene2go_df.iterrows():
            entrez = str(row.get("entrez_id", row.get("GeneID", "")))
            go_id = str(row.get("go_id", row.get("GO_ID", "")))
            if entrez and go_id:
                gene2go.setdefault(entrez, set()).add(go_id)
    except Exception as exc:
        logger.error("Failed to load gene2go: %s", exc)
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    try:
        study = GOEnrichmentStudy(
            pop=pop_genes,
            associations=gene2go,
            godag=godag,
            propagate_counts=True,
            alpha=q_cutoff,
            methods=["fdr_bh"],
        )
        results = study.run_study(study_genes)
    except Exception as exc:
        logger.error("GO enrichment failed: %s", exc)
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    rows = []
    for r in results:
        if r.NS.replace(" ", "_") not in ns and r.NS != ns:
            continue
        p_adj = getattr(r, "p_fdr_bh", r.p_uncorrected)
        if p_adj > q_cutoff:
            continue
        gene_id_str = "/".join(sorted(str(g) for g in r.study_items))
        rows.append({
            "ID": r.GO,
            "Description": r.name,
            "pvalue": r.p_uncorrected,
            "p.adjust": p_adj,
            "qvalue": p_adj,
            "geneID": gene_id_str,
            "Count": r.study_count,
        })

    if not rows:
        return pd.DataFrame(columns=REQUIRED_GO_COLS)

    df = pd.DataFrame(rows)
    return df.sort_values("p.adjust").reset_index(drop=True)


def kegg_enrichment(
    gene_ids: list[str],
    organism: str = "hsa",
    p_cutoff: float = 0.05,
    gmt_path: Optional[str] = None,
    offline: bool = False,
    min_genes: int = 10,
) -> pd.DataFrame:
    """Run KEGG pathway enrichment using gseapy.

    Args:
        gene_ids: Gene IDs for the group (Ensembl, will be mapped to Entrez).
        organism: KEGG organism code (e.g., 'hsa').
        p_cutoff: Significance cutoff.
        gmt_path: Path to GMT file of KEGG gene sets.
        offline: Use only local GMT file.
        min_genes: Minimum number of genes required; returns empty if below.

    Returns:
        DataFrame with REQUIRED_KEGG_COLS.
    """
    if len(gene_ids) < min_genes:
        logger.warning("Fewer than %d genes for KEGG enrichment; skipping.", min_genes)
        return pd.DataFrame(columns=REQUIRED_KEGG_COLS)

    # Map to Entrez
    entrez_map = map_ensembl_to_entrez(gene_ids, offline=offline)
    entrez_ids = [entrez_map[g] for g in gene_ids if g in entrez_map and entrez_map[g]]

    if not entrez_ids:
        logger.warning("No Entrez IDs for KEGG enrichment.")
        return pd.DataFrame(columns=REQUIRED_KEGG_COLS)

    try:
        import gseapy as gp  # type: ignore[import]
    except ImportError:
        logger.warning("gseapy not installed; returning empty KEGG results.")
        return pd.DataFrame(columns=REQUIRED_KEGG_COLS)

    # Use local GMT if available/specified
    gene_sets = gmt_path
    if gene_sets is None:
        # Try to use a locally cached set
        cache_dir = _get_cache_dir()
        local_gmt = cache_dir / "c2.cp.kegg.v2024.1.Hs.entrez.gmt"
        if local_gmt.exists():
            gene_sets = str(local_gmt)
        elif offline:
            logger.error("Offline mode: no local KEGG GMT file found.")
            return pd.DataFrame(columns=REQUIRED_KEGG_COLS)
        else:
            gene_sets = "KEGG_2021_Human"  # gseapy Enrichr database name

    try:
        enr = gp.enrichr(
            gene_list=entrez_ids,
            gene_sets=gene_sets,
            outdir=None,
            cutoff=p_cutoff,
        )
        if enr.results is None or len(enr.results) == 0:
            return pd.DataFrame(columns=REQUIRED_KEGG_COLS)

        df = enr.results.copy()
        # Map gseapy columns to canonical format
        col_map = {
            "Term": "Description",
            "P-value": "pvalue",
            "Adjusted P-value": "p.adjust",
            "Genes": "geneID",
            "Gene_set": "ID",
        }
        df = df.rename(columns=col_map)

        # Set missing columns
        if "ID" not in df.columns:
            df["ID"] = df.get("Description", "")
        if "qvalue" not in df.columns:
            df["qvalue"] = df.get("p.adjust", df.get("pvalue", 1.0))
        if "Count" not in df.columns:
            df["Count"] = df["geneID"].apply(lambda x: len(str(x).split(";")))

        df = df[df["p.adjust"] <= p_cutoff]
        return df[REQUIRED_KEGG_COLS].sort_values("p.adjust").reset_index(drop=True)

    except Exception as exc:
        logger.error("KEGG enrichment failed: %s", exc)
        return pd.DataFrame(columns=REQUIRED_KEGG_COLS)
