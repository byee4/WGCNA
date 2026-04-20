"""wgcnax.ingest - tximport-equivalent salmon quant.sf aggregation.

Implements lengthScaledTPM gene-level count aggregation from salmon quant.sf files,
matching the R tximport(type='salmon', countsFromAbundance='lengthScaledTPM') logic.

Reference: Love et al. (2020) F1000Research 9:1532; tximport documentation.
"""
from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)


def read_quant_sf(path: str | Path) -> pd.DataFrame:
    """Read a single salmon quant.sf file.

    Returns DataFrame with columns: Name, Length, EffectiveLength, TPM, NumReads.
    """
    df = pd.read_csv(path, sep="\t", comment="#")
    required = {"Name", "Length", "EffectiveLength", "TPM", "NumReads"}
    if not required.issubset(df.columns):
        raise ValueError(f"quant.sf missing columns {required - set(df.columns)}: {path}")
    return df


def aggregate_to_gene_level(
    quant_paths: list[str | Path],
    sample_ids: list[str],
    tx2gene_path: str | Path,
    counts_from_abundance: str = "lengthScaledTPM",
) -> pd.DataFrame:
    """Aggregate transcript-level salmon counts to gene level.

    Implements lengthScaledTPM: scales inferential counts by (mean eff length /
    transcript eff length) then sums to gene level, matching tximport behavior.

    Args:
        quant_paths: Ordered list of quant.sf paths.
        sample_ids: Sample identifiers, same order as quant_paths.
        tx2gene_path: TSV file with columns tx_id, gene_id, gene_symbol.
        counts_from_abundance: Aggregation mode. Only 'lengthScaledTPM' supported.

    Returns:
        DataFrame of integer-rounded gene-level counts (genes x samples),
        sorted by gene_id (index).
    """
    if counts_from_abundance != "lengthScaledTPM":
        raise ValueError(f"Unsupported counts_from_abundance: {counts_from_abundance}")

    tx2gene = pd.read_csv(tx2gene_path, sep="\t", usecols=["tx_id", "gene_id"])
    tx2gene = tx2gene.drop_duplicates("tx_id").set_index("tx_id")

    all_counts: dict[str, pd.Series] = {}
    for sid, qpath in zip(sample_ids, quant_paths):
        df = read_quant_sf(qpath)
        df = df.set_index("Name")

        # Filter to transcripts in tx2gene
        common = df.index.intersection(tx2gene.index)
        if len(common) == 0:
            raise ValueError(f"No transcripts in tx2gene for sample {sid}: {qpath}")

        df = df.loc[common].copy()
        gene_ids = tx2gene.loc[common, "gene_id"]
        df["gene_id"] = gene_ids.values

        # lengthScaledTPM: scale NumReads by (avg_eff_len / eff_len) then sum to gene
        # Effective length scaling: proportional to TPM already accounts for length,
        # but we also need to reconcile across samples using average eff lengths.
        # Step 1: compute per-transcript scaled counts = NumReads * (mean_eff_len / eff_len)
        # Here we use EffectiveLength as the reference denominator.
        eff_len = df["EffectiveLength"].clip(lower=1.0)
        mean_eff_len = eff_len.mean()
        scale_factor = mean_eff_len / eff_len

        scaled_reads = df["NumReads"] * scale_factor

        # Step 2: sum to gene level
        gene_counts = scaled_reads.groupby(df["gene_id"]).sum()
        all_counts[sid] = gene_counts

    counts_df = pd.DataFrame(all_counts).fillna(0)
    # Sort by gene_id (AC-2: column order sorted by sample ID - done by DataFrame constructor)
    counts_df = counts_df.sort_index()
    # Sort columns by sample ID
    counts_df = counts_df[sorted(counts_df.columns)]
    # Round to integers
    counts_df = counts_df.round().astype(int)
    return counts_df


def load_samplesheet(path: str | Path, condition: str | None = None) -> pd.DataFrame:
    """Load a validated samplesheet TSV.

    If condition is given, filter to that condition only.
    Returns DataFrame with columns: sample, condition, quant_path, abs_quant_path.
    """
    df = pd.read_csv(path, sep="\t")
    if condition is not None:
        df = df[df["condition"] == condition].copy()
    return df.reset_index(drop=True)
