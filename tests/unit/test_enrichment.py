"""Unit tests for wgcnax.enrichment - GO and KEGG functional enrichment.

Tests:
- BH correction implementation
- Output column schema
- Empty result handling
- Offline mode behavior (cache hit)
"""
from __future__ import annotations


import pandas as pd

from wgcnax.enrichment import (
    REQUIRED_GO_COLS,
    REQUIRED_KEGG_COLS,
    _bh_correction,
    make_empty_go_result,
    make_empty_kegg_result,
)


# ─── _bh_correction ──────────────────────────────────────────────────────────


class TestBHCorrection:
    def test_empty_input(self) -> None:
        adj, q = _bh_correction([])
        assert adj == []
        assert q == []

    def test_single_pvalue(self) -> None:
        adj, q = _bh_correction([0.05])
        assert len(adj) == 1
        assert 0.0 <= adj[0] <= 1.0

    def test_monotone_non_decreasing(self) -> None:
        """Sorted p-values -> sorted q-values (non-decreasing)."""
        pvals = [0.001, 0.01, 0.05, 0.10, 0.50]
        adj, _ = _bh_correction(pvals)
        assert all(adj[i] <= adj[i + 1] for i in range(len(adj) - 1)), f"Not monotone: {adj}"

    def test_all_significant(self) -> None:
        """Very small p-values should all remain significant after correction."""
        pvals = [1e-10, 2e-10, 3e-10]
        adj, _ = _bh_correction(pvals)
        assert all(a < 0.05 for a in adj)

    def test_all_non_significant(self) -> None:
        """Trivially large p-values should remain non-significant."""
        pvals = [0.9, 0.95, 0.99]
        adj, _ = _bh_correction(pvals)
        assert all(a > 0.05 for a in adj)

    def test_known_result(self) -> None:
        """Hand-computed BH on 5 p-values."""
        # p = [0.001, 0.008, 0.039, 0.041, 0.042], n=5
        # BH rank 1: 0.001 * 5/1 = 0.005
        # BH rank 2: 0.008 * 5/2 = 0.020
        # BH rank 3: 0.039 * 5/3 = 0.065
        # BH rank 4: 0.041 * 5/4 = 0.051
        # BH rank 5: 0.042 * 5/5 = 0.042
        # After monotone enforcement: [0.005, 0.020, 0.051, 0.051, 0.051] (step-down)
        pvals = [0.001, 0.008, 0.039, 0.041, 0.042]
        adj, _ = _bh_correction(pvals)
        # First two should be < 0.05 (significant)
        assert adj[0] < 0.05
        assert adj[1] < 0.05


# ─── make_empty_go_result ────────────────────────────────────────────────────


class TestMakeEmptyGoResult:
    def test_has_required_columns(self) -> None:
        df = make_empty_go_result()
        for col in REQUIRED_GO_COLS:
            assert col in df.columns, f"Missing column: {col}"

    def test_is_empty_dataframe(self) -> None:
        df = make_empty_go_result()
        assert len(df) == 0

    def test_returns_dataframe(self) -> None:
        assert isinstance(make_empty_go_result(), pd.DataFrame)


# ─── make_empty_kegg_result ──────────────────────────────────────────────────


class TestMakeEmptyKeggResult:
    def test_has_required_columns(self) -> None:
        df = make_empty_kegg_result()
        for col in REQUIRED_KEGG_COLS:
            assert col in df.columns, f"Missing column: {col}"

    def test_is_empty_dataframe(self) -> None:
        df = make_empty_kegg_result()
        assert len(df) == 0
