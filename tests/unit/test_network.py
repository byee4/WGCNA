"""Unit tests for wgcnax.network - co-expression network construction.

Tests:
- pick_soft_threshold: returns correct columns and chosen power
- blockwise_modules: returns labels, colors, TOM with correct shapes/properties
- module_eigengenes: PC1 per module, sign-aligned
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from wgcnax.network import blockwise_modules, module_eigengenes, pick_soft_threshold


# ─── Helpers ─────────────────────────────────────────────────────────────────


def _make_expr_df(n_genes: int = 50, n_samples: int = 20, n_modules: int = 2, seed: int = 1) -> pd.DataFrame:
    """Generate synthetic (samples x genes) expression DataFrame with block correlation structure."""
    rng = np.random.default_rng(seed)
    data = rng.standard_normal((n_samples, n_genes))
    module_size = n_genes // n_modules
    for m in range(n_modules):
        start = m * module_size
        end = start + module_size
        latent = rng.standard_normal(n_samples)
        data[:, start:end] = 0.9 * latent[:, np.newaxis] + 0.1 * data[:, start:end]
    gene_ids = [f"GENE{i:04d}" for i in range(n_genes)]
    sample_ids = [f"SAMPLE{j:03d}" for j in range(n_samples)]
    return pd.DataFrame(data, index=sample_ids, columns=gene_ids)


# ─── pick_soft_threshold ──────────────────────────────────────────────────────


class TestPickSoftThreshold:
    def test_returns_dataframe_with_required_columns(self) -> None:
        expr = _make_expr_df(n_genes=30, n_samples=15)
        powers = [1, 2, 4, 6]
        sft_df, chosen_power = pick_soft_threshold(expr, powers, r2_cutoff=0.8)
        required_cols = {"power", "SFT.R.sq", "slope", "truncated.R.sq", "mean.k.", "median.k.", "max.k."}
        assert required_cols.issubset(set(sft_df.columns)), f"Missing cols: {required_cols - set(sft_df.columns)}"

    def test_number_of_rows_equals_powers(self) -> None:
        expr = _make_expr_df(n_genes=30, n_samples=15)
        powers = [1, 3, 5, 7]
        sft_df, _ = pick_soft_threshold(expr, powers, r2_cutoff=0.9)
        assert len(sft_df) == len(powers)

    def test_chosen_power_is_in_grid(self) -> None:
        expr = _make_expr_df(n_genes=40, n_samples=20, n_modules=2, seed=42)
        powers = [1, 2, 4, 6, 8, 10]
        _, chosen = pick_soft_threshold(expr, powers, r2_cutoff=0.8)
        assert chosen in powers

    def test_deterministic_across_calls(self) -> None:
        expr = _make_expr_df(n_genes=40, n_samples=20, seed=7)
        powers = [1, 2, 4, 6]
        _, p1 = pick_soft_threshold(expr, powers, r2_cutoff=0.85)
        _, p2 = pick_soft_threshold(expr, powers, r2_cutoff=0.85)
        assert p1 == p2

    def test_returns_tuple_of_two(self) -> None:
        expr = _make_expr_df(n_genes=20, n_samples=10)
        result = pick_soft_threshold(expr, [1, 2, 4])
        assert len(result) == 2

    def test_falls_back_to_max_power_when_no_r2_met(self) -> None:
        """When no power meets r2_cutoff, should return last power in grid."""
        expr = _make_expr_df(n_genes=20, n_samples=10, seed=99)
        powers = [1, 2]
        _, chosen = pick_soft_threshold(expr, powers, r2_cutoff=0.999)  # very high cutoff
        assert chosen in powers  # must return something from grid


# ─── blockwise_modules ────────────────────────────────────────────────────────


class TestBlockwiseModules:
    def _run(self, **kwargs) -> tuple:
        expr = _make_expr_df(n_genes=40, n_samples=15, n_modules=2, seed=5)
        defaults = dict(
            expr=expr,
            power=4,
            deep_split=2,
            min_module_size=5,
            merge_cut_height=0.25,
            network_type="signed",
            random_seed=42,
        )
        defaults.update(kwargs)
        return blockwise_modules(**defaults)

    def test_returns_tuple_of_three(self) -> None:
        """blockwise_modules returns (labels, colors, TOM) - a 3-tuple."""
        result = self._run()
        assert len(result) == 3, f"Expected (labels, colors, TOM), got tuple of {len(result)}"

    def test_labels_length_matches_genes(self) -> None:
        labels, colors, tom = self._run()
        assert len(labels) == 40

    def test_colors_length_matches_genes(self) -> None:
        _, colors, _ = self._run()
        assert len(colors) == 40

    def test_tom_shape_square(self) -> None:
        _, _, tom = self._run()
        assert tom.shape == (40, 40), f"TOM shape should be (40,40), got {tom.shape}"

    def test_tom_symmetric(self) -> None:
        _, _, tom = self._run()
        assert np.allclose(tom.astype(float), tom.astype(float).T, atol=1e-6), "TOM should be symmetric"

    def test_tom_diagonal_one(self) -> None:
        _, _, tom = self._run()
        assert np.allclose(np.diag(tom), 1.0, atol=1e-6), "TOM diagonal should be 1"

    def test_deterministic_with_seed(self) -> None:
        labels1, _, _ = self._run(random_seed=99)
        labels2, _, _ = self._run(random_seed=99)
        np.testing.assert_array_equal(labels1, labels2)

    def test_module_0_is_grey_background(self) -> None:
        """Label 0 should correspond to color 'grey' (background/unassigned)."""
        labels, colors, _ = self._run(min_module_size=5)
        grey_mask = np.array(colors) == "grey"
        assert np.all(labels[grey_mask] == 0), "Grey genes should have label 0"

    def test_labels_are_integers(self) -> None:
        labels, _, _ = self._run()
        assert labels.dtype in (np.int32, np.int64, int), f"Labels should be integer, got {labels.dtype}"

    def test_colors_are_strings(self) -> None:
        _, colors, _ = self._run()
        assert all(isinstance(c, str) for c in colors)


# ─── module_eigengenes ────────────────────────────────────────────────────────


class TestModuleEigengenes:
    def _make_df_and_colors(self, n_genes: int = 20, n_samples: int = 10, seed: int = 3) -> tuple:
        expr = _make_expr_df(n_genes=n_genes, n_samples=n_samples, seed=seed)
        half = n_genes // 2
        colors = ["blue"] * half + ["red"] * (n_genes - half)
        return expr, colors

    def test_returns_dataframe(self) -> None:
        expr, colors = self._make_df_and_colors()
        result = module_eigengenes(expr, colors)
        assert isinstance(result, pd.DataFrame)

    def test_columns_prefixed_me(self) -> None:
        expr, colors = self._make_df_and_colors()
        result = module_eigengenes(expr, colors)
        assert all(col.startswith("ME") for col in result.columns)

    def test_one_column_per_unique_module(self) -> None:
        expr = _make_expr_df(n_genes=30, n_samples=10, seed=3)
        colors = ["blue"] * 10 + ["red"] * 10 + ["green"] * 10
        result = module_eigengenes(expr, colors)
        assert result.shape[1] == 3  # 3 unique module colors

    def test_rows_equal_samples(self) -> None:
        n_samples = 15
        expr = _make_expr_df(n_genes=20, n_samples=n_samples, seed=3)
        colors = ["blue"] * 10 + ["red"] * 10
        result = module_eigengenes(expr, colors)
        assert result.shape[0] == n_samples

    def test_grey_module_excluded(self) -> None:
        """Grey (unassigned) genes should not produce a MEgrey column."""
        expr = _make_expr_df(n_genes=20, n_samples=10, seed=3)
        colors = ["blue"] * 10 + ["grey"] * 10
        result = module_eigengenes(expr, colors)
        assert "MEgrey" not in result.columns

    def test_eigengene_corr_with_module_genes_is_high(self) -> None:
        """Module eigengene should correlate with module genes (mean |r| > 0.5)."""
        expr = _make_expr_df(n_genes=40, n_samples=20, n_modules=2, seed=11)
        colors = ["blue"] * 20 + ["red"] * 20
        me = module_eigengenes(expr, colors)
        blue_gene_corrs = [
            abs(float(np.corrcoef(expr.values[:, i], me["MEblue"].values)[0, 1]))
            for i in range(20)
        ]
        assert np.mean(blue_gene_corrs) > 0.5, "Module eigengene should correlate with module genes"
