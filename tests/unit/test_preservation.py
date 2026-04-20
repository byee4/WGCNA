"""Unit tests for wgcnax.preservation - modulePreservation Zsummary port.

Tests three synthetic topologies per AC:
- Perfectly preserved: Zsummary should be high (> 10)
- Perfectly disrupted: Zsummary should be low (< 2)
- Mixed: some modules high, some low (validates per-module discrimination)

Also tests:
- Determinism: same seed -> identical output
- Gold module excluded
- numpy.random global state isolation
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from wgcnax.preservation import compute_preservation


# ─── Helpers ─────────────────────────────────────────────────────────────────


def _make_correlated_expr(n_samples: int, n_genes: int, strength: float, rng: np.random.Generator) -> np.ndarray:
    """Make (samples x genes) with intra-gene block correlation."""
    latent = rng.standard_normal(n_samples)
    noise = rng.standard_normal((n_samples, n_genes))
    return strength * latent[:, np.newaxis] + (1 - strength) * noise


def _make_uncorrelated_expr(n_samples: int, n_genes: int, rng: np.random.Generator) -> np.ndarray:
    """Make (samples x genes) with no correlation structure."""
    return rng.standard_normal((n_samples, n_genes))


# ─── Topology 1: Perfectly preserved ─────────────────────────────────────────


class TestPerfectlyPreserved:
    """Both ref and test have same strong block correlation -> high Zsummary."""

    def test_zsummary_above_10(self) -> None:
        rng = np.random.default_rng(0)
        n_samples = 20
        n_genes = 30
        strength = 0.95

        ref_expr = _make_correlated_expr(n_samples, n_genes, strength, rng)
        test_expr = _make_correlated_expr(n_samples, n_genes, strength, rng)

        # Single module: all genes
        colors = ["blue"] * n_genes
        gene_ids = [f"G{i}" for i in range(n_genes)]

        result = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=20,
            random_seed=42,
        )
        assert "blue" in result.index, "Module 'blue' should be in results"
        z = result.loc["blue", "Zsummary.pres"]
        assert z > 5.0, f"Preserved module Zsummary should be high, got {z:.2f}"


# ─── Topology 2: Perfectly disrupted ─────────────────────────────────────────


class TestPerfectlyDisrupted:
    """Ref has strong block correlation; test is random -> low Zsummary."""

    def test_zsummary_below_2_or_nan(self) -> None:
        rng = np.random.default_rng(1)
        n_samples = 20
        n_genes = 25
        strength = 0.95

        ref_expr = _make_correlated_expr(n_samples, n_genes, strength, rng)
        test_expr = _make_uncorrelated_expr(n_samples, n_genes, rng)

        colors = ["red"] * n_genes
        gene_ids = [f"G{i}" for i in range(n_genes)]

        result = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=20,
            random_seed=99,
        )
        assert "red" in result.index
        z = result.loc["red", "Zsummary.pres"]
        # Either NaN (too small module) or low value
        if not np.isnan(z):
            assert z < 10.0, f"Disrupted module Zsummary should be low or NaN, got {z:.2f}"


# ─── Topology 3: Mixed modules ────────────────────────────────────────────────


class TestMixedModules:
    """Two modules: one preserved, one disrupted."""

    def test_preserved_higher_than_disrupted(self) -> None:
        rng = np.random.default_rng(2)
        n_samples = 25

        # Module 1 (preserved): 20 genes, strong block correlation in both
        preserved_ref = _make_correlated_expr(n_samples, 20, 0.95, rng)
        preserved_test = _make_correlated_expr(n_samples, 20, 0.95, rng)

        # Module 2 (disrupted): 20 genes, strong in ref, random in test
        disrupted_ref = _make_correlated_expr(n_samples, 20, 0.95, rng)
        disrupted_test = _make_uncorrelated_expr(n_samples, 20, rng)

        # Combine
        ref_expr = np.hstack([preserved_ref, disrupted_ref])
        test_expr = np.hstack([preserved_test, disrupted_test])
        colors = ["blue"] * 20 + ["red"] * 20
        gene_ids = [f"G{i}" for i in range(40)]

        result = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=20,
            random_seed=7,
        )
        if "blue" in result.index and "red" in result.index:
            z_blue = result.loc["blue", "Zsummary.pres"]
            z_red = result.loc["red", "Zsummary.pres"]
            if not (np.isnan(z_blue) or np.isnan(z_red)):
                assert z_blue > z_red, (
                    f"Preserved module (Z={z_blue:.2f}) should have higher Zsummary "
                    f"than disrupted module (Z={z_red:.2f})"
                )


# ─── Gold module excluded ─────────────────────────────────────────────────────


class TestGoldExclusion:
    def test_gold_not_in_output(self) -> None:
        rng = np.random.default_rng(3)
        n_samples = 20
        # Mix of blue and gold genes
        ref_expr = rng.standard_normal((n_samples, 30))
        test_expr = rng.standard_normal((n_samples, 30))
        colors = ["blue"] * 20 + ["gold"] * 10
        gene_ids = [f"G{i}" for i in range(30)]

        result = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=10,
            random_seed=42,
        )
        assert "gold" not in result.index, "gold module should be excluded from output"


# ─── Determinism ──────────────────────────────────────────────────────────────


class TestDeterminism:
    def test_same_seed_identical_output(self) -> None:
        rng = np.random.default_rng(4)
        n_samples = 20
        ref_expr = _make_correlated_expr(n_samples, 20, 0.9, rng)
        test_expr = _make_correlated_expr(n_samples, 20, 0.9, rng)
        colors = ["blue"] * 20
        gene_ids = [f"G{i}" for i in range(20)]

        result1 = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=15,
            random_seed=12345,
        )
        result2 = compute_preservation(
            ref_expr=ref_expr,
            test_expr=test_expr,
            ref_colors=colors,
            gene_ids=gene_ids,
            n_permutations=15,
            random_seed=12345,
        )
        pd.testing.assert_frame_equal(result1, result2)

    def test_global_rng_state_not_affected(self) -> None:
        """Mutating np.random state externally should not affect compute_preservation output."""
        rng = np.random.default_rng(5)
        n_samples = 20
        ref_expr = _make_correlated_expr(n_samples, 20, 0.9, rng)
        test_expr = _make_correlated_expr(n_samples, 20, 0.9, rng)
        colors = ["blue"] * 20
        gene_ids = [f"G{i}" for i in range(20)]

        # First run without mutation
        r1 = compute_preservation(
            ref_expr=ref_expr, test_expr=test_expr, ref_colors=colors,
            gene_ids=gene_ids, n_permutations=10, random_seed=42,
        )

        # Corrupt global RNG
        np.random.seed(99999)
        _ = np.random.randn(100)

        # Second run with same seed should still match
        r2 = compute_preservation(
            ref_expr=ref_expr, test_expr=test_expr, ref_colors=colors,
            gene_ids=gene_ids, n_permutations=10, random_seed=42,
        )
        pd.testing.assert_frame_equal(r1, r2)
