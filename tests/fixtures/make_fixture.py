#!/usr/bin/env python3
"""make_fixture.py - Generate deterministic synthetic salmon quant.sf fixtures.

Produces a tiny dataset for testing the WGCNA pipeline:
- 500 transcripts -> 200 genes (tx2gene.tsv)
- 20 tumor + 20 normal samples, each with quant.sf
- 4 planted co-expression modules (2 preserved tumor+normal, 2 tumor-specific)
- Background: uncorrelated genes

Usage:
    python make_fixture.py --seed 42 --out tests/fixtures/synth/

AC-1: byte-identical output on re-run with same seed.
AC-2: salmon v1.10 header + columns Name,Length,EffectiveLength,TPM,NumReads.
AC-3: after running R pipeline, preservation has >= 1 High and >= 1 Low module.
AC-4: total fixture <= 5 MB.
AC-5: --num-genes, --num-samples-per-condition, --num-modules supported.
"""
from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np

logging.basicConfig(
    level=logging.INFO,
    format="%(levelname)s: %(message)s",
    stream=sys.stderr,
)
logger = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate synthetic WGCNA fixtures.")
    p.add_argument("--seed", type=int, default=42, help="Random seed (default 42).")
    p.add_argument(
        "--out",
        required=True,
        help="Output directory (created if not exists).",
    )
    p.add_argument(
        "--num-genes", type=int, default=200, help="Number of genes (default 200)."
    )
    p.add_argument(
        "--num-samples-per-condition",
        type=int,
        default=20,
        help="Samples per condition (default 20).",
    )
    p.add_argument(
        "--num-modules", type=int, default=4, help="Number of planted modules (default 4)."
    )
    p.add_argument(
        "--tx-per-gene", type=int, default=2, help="Transcripts per gene (default 2->500 total)."
    )
    return p.parse_args()


def make_gene_module_assignments(
    num_genes: int,
    num_modules: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Assign genes to modules or background (-1).

    Module assignments:
    - Modules 0..num_modules-1: each gets ~10% of genes
    - Remaining genes: background (module = -1)
    """
    module_size = max(10, num_genes // (num_modules * 2))
    assignments = np.full(num_genes, -1, dtype=int)
    gene_order = rng.permutation(num_genes)
    for m in range(num_modules):
        start = m * module_size
        end = min(start + module_size, num_genes)
        if start < num_genes:
            assignments[gene_order[start:end]] = m
    return assignments


def generate_expression_matrix(
    num_genes: int,
    num_samples: int,
    module_assignments: np.ndarray,
    num_modules: int,
    condition: str,  # "tumor" or "normal"
    rng: np.random.Generator,
) -> np.ndarray:
    """Generate synthetic log-scale expression matrix (genes x samples).

    Modules 0 and 1: co-expressed in both tumor and normal (preserved).
    Modules 2 and 3: co-expressed only in tumor (tumor-specific, low/no preservation in normal).
    Background: uncorrelated.

    Returns raw count matrix (non-negative integers) for quant.sf.
    """
    # Base log-expression drawn from Gamma
    base_expr = rng.gamma(shape=2.0, scale=3.0, size=(num_genes, num_samples))
    expr = base_expr.copy()

    # Embed module correlations
    for m in range(num_modules):
        gene_mask = module_assignments == m

        if not gene_mask.any():
            continue

        # Modules 0+1: preserved in both conditions
        # Modules 2+3: only in tumor
        is_preserved = m in (0, 1)

        if condition == "tumor" or is_preserved:
            # Generate a shared latent factor for this module
            latent = rng.standard_normal(num_samples)
            strength = 0.85 if is_preserved else 0.80

            # Mix base expression with latent (creates high correlation)
            noise = rng.standard_normal((gene_mask.sum(), num_samples))
            expr[gene_mask, :] = (
                strength * latent[np.newaxis, :]
                + (1 - strength) * noise
                + base_expr[gene_mask, :].mean(axis=1, keepdims=True)
            )
        else:
            # Normal condition for non-preserved modules: break correlation
            expr[gene_mask, :] = base_expr[gene_mask, :] + rng.standard_normal(
                (gene_mask.sum(), num_samples)
            ) * 2

    # Convert to counts: exponentiate then Poisson-sample
    mean_counts = np.exp(expr) * 10  # scale factor -> realistic TPM range
    counts = rng.poisson(np.maximum(mean_counts, 0.01))

    return counts.astype(np.float64)


def write_quant_sf(path: Path, gene_id_to_tx: dict, counts_matrix: np.ndarray, gene_ids: list[str]) -> None:
    """Write a salmon quant.sf file for one sample.

    Distributes gene counts uniformly across transcripts.
    AC-2: salmon v1.10 format header + columns.
    """
    tx_rows = []
    for i, gene_id in enumerate(gene_ids):
        txs = gene_id_to_tx[gene_id]
        gene_count = counts_matrix[i]
        # Split count uniformly across transcripts
        per_tx_count = gene_count / len(txs)
        for tx in txs:
            length = 500  # synthetic transcript length
            eff_length = 450.0
            tpm = (per_tx_count / eff_length) * 1e6 / (gene_count + 1e-9) if gene_count > 0 else 0.0
            tx_rows.append({
                "Name": tx,
                "Length": length,
                "EffectiveLength": eff_length,
                "TPM": round(tpm, 6),
                "NumReads": round(per_tx_count, 3),
            })

    # Sort by Name for determinism
    tx_rows.sort(key=lambda r: r["Name"])

    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        # AC-2: salmon v1.10 header line
        f.write("# salmon v1.10 quant.sf (synthetic fixture)\n")
        writer = csv.DictWriter(
            f,
            fieldnames=["Name", "Length", "EffectiveLength", "TPM", "NumReads"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(tx_rows)


def generate_fixtures(
    seed: int,
    out_dir: str,
    num_genes: int = 200,
    num_samples_per_condition: int = 20,
    num_modules: int = 4,
    tx_per_gene: int = 2,
) -> None:
    """Main entry point for fixture generation.

    All randomness is derived from the single seed; output is deterministic.
    """
    rng = np.random.default_rng(seed)
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    logger.info("Generating fixtures in %s (seed=%d)", out_path, seed)

    # ── Gene and transcript IDs ──────────────────────────────────────────────
    num_transcripts = num_genes * tx_per_gene
    gene_ids = [f"ENSG{i:011d}" for i in range(1, num_genes + 1)]
    # Each gene gets tx_per_gene transcripts, e.g. ENST00000000001.1 etc.
    gene_id_to_tx: dict[str, list[str]] = {}
    tx_index = 1
    for gene_id in gene_ids:
        txs = [f"ENST{tx_index + j:011d}.1" for j in range(tx_per_gene)]
        gene_id_to_tx[gene_id] = txs
        tx_index += tx_per_gene

    # ── tx2gene.tsv ─────────────────────────────────────────────────────────
    tx2gene_path = out_path / "tx2gene.tsv"
    # Gene symbols: GENExxxx
    gene_symbols = {gid: f"GENE{i+1:04d}" for i, gid in enumerate(gene_ids)}

    with open(tx2gene_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["tx_id", "gene_id", "gene_symbol"])
        for gene_id in gene_ids:
            for tx in gene_id_to_tx[gene_id]:
                writer.writerow([tx, gene_id, gene_symbols[gene_id]])

    logger.info("tx2gene: %d rows -> %s", num_transcripts, tx2gene_path)

    # ── Module assignments ───────────────────────────────────────────────────
    module_assignments = make_gene_module_assignments(num_genes, num_modules, rng)

    # ── Expression matrices ──────────────────────────────────────────────────
    samplesheet_rows = []

    for condition, condition_rng_seed in [
        ("tumor", rng.integers(0, 2**32)),
        ("normal", rng.integers(0, 2**32)),
    ]:
        cond_rng = np.random.default_rng(condition_rng_seed)

        counts_matrix = generate_expression_matrix(
            num_genes=num_genes,
            num_samples=num_samples_per_condition,
            module_assignments=module_assignments,
            num_modules=num_modules,
            condition=condition,
            rng=cond_rng,
        )

        cond_dir = out_path / condition
        cond_dir.mkdir(exist_ok=True)

        for j in range(num_samples_per_condition):
            sample_id = f"SYNTH-{condition.upper()}-{j+1:03d}"
            sample_dir = cond_dir / sample_id
            sample_dir.mkdir(exist_ok=True)
            quant_path = sample_dir / "quant.sf"

            # Column j of counts_matrix (genes x samples)
            sample_counts = counts_matrix[:, j]
            write_quant_sf(quant_path, gene_id_to_tx, sample_counts, gene_ids)

            samplesheet_rows.append({
                "sample": sample_id,
                "condition": condition,
                "quant_path": str(quant_path),
            })

    # ── samplesheet.csv ──────────────────────────────────────────────────────
    samplesheet_path = out_path / "samplesheet.csv"
    samplesheet_rows.sort(key=lambda r: (r["condition"], r["sample"]))
    with open(samplesheet_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "condition", "quant_path"])
        writer.writeheader()
        writer.writerows(samplesheet_rows)

    logger.info("samplesheet.csv: %d samples -> %s", len(samplesheet_rows), samplesheet_path)

    # ── Size check ───────────────────────────────────────────────────────────
    total_size_mb = sum(
        f.stat().st_size for f in out_path.rglob("*") if f.is_file()
    ) / (1024 * 1024)
    logger.info("Total fixture size: %.1f MB (limit: 5 MB)", total_size_mb)
    if total_size_mb > 5:
        logger.warning("Fixture exceeds 5 MB limit!")

    logger.info("Fixture generation complete.")


def main() -> None:
    args = parse_args()
    generate_fixtures(
        seed=args.seed,
        out_dir=args.out,
        num_genes=args.num_genes,
        num_samples_per_condition=args.num_samples_per_condition,
        num_modules=args.num_modules,
        tx_per_gene=args.tx_per_gene,
    )


if __name__ == "__main__":
    main()
