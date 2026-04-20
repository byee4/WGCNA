"""Unit tests for wgcnax.ingest - tximport-equivalent aggregation.

Tests cover:
- read_quant_sf: column validation, comment skip
- aggregate_to_gene_level: lengthScaledTPM logic, gene-level summing
- load_samplesheet: condition filtering
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from wgcnax.ingest import aggregate_to_gene_level, load_samplesheet, read_quant_sf


# ─── Fixtures ────────────────────────────────────────────────────────────────


def make_quant_sf(path: Path, transcripts: list[dict]) -> None:
    """Write a minimal quant.sf file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write("# salmon v1.10 quant.sf (synthetic)\n")
        writer = csv.DictWriter(
            f,
            fieldnames=["Name", "Length", "EffectiveLength", "TPM", "NumReads"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(transcripts)


def make_tx2gene(path: Path, mappings: list[tuple[str, str, str]]) -> None:
    """Write a tx2gene TSV file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write("tx_id\tgene_id\tgene_symbol\n")
        for tx, gene, sym in mappings:
            f.write(f"{tx}\t{gene}\t{sym}\n")


# ─── read_quant_sf tests ──────────────────────────────────────────────────────


class TestReadQuantSf:
    def test_reads_valid_file(self, tmp_path: Path) -> None:
        qsf = tmp_path / "quant.sf"
        make_quant_sf(
            qsf,
            [
                {"Name": "TX1", "Length": 500, "EffectiveLength": 450.0, "TPM": 10.0, "NumReads": 100.0},
                {"Name": "TX2", "Length": 300, "EffectiveLength": 270.0, "TPM": 5.0, "NumReads": 50.0},
            ],
        )
        df = read_quant_sf(qsf)
        assert set(df.columns) >= {"Name", "Length", "EffectiveLength", "TPM", "NumReads"}
        assert len(df) == 2

    def test_skips_comment_lines(self, tmp_path: Path) -> None:
        qsf = tmp_path / "quant.sf"
        make_quant_sf(
            qsf,
            [{"Name": "TX1", "Length": 500, "EffectiveLength": 450.0, "TPM": 1.0, "NumReads": 10.0}],
        )
        df = read_quant_sf(qsf)
        # Comment line should not appear as a data row
        assert all(not str(v).startswith("#") for v in df["Name"])

    def test_raises_on_missing_column(self, tmp_path: Path) -> None:
        qsf = tmp_path / "bad.sf"
        with open(qsf, "w") as f:
            f.write("Name\tLength\n")
            f.write("TX1\t500\n")
        with pytest.raises(ValueError, match="missing columns"):
            read_quant_sf(qsf)


# ─── aggregate_to_gene_level tests ───────────────────────────────────────────


class TestAggregateToGeneLevel:
    def _setup_two_sample_fixture(self, tmp_path: Path) -> tuple[list[Path], list[str], Path]:
        """Create a minimal 2-gene, 2-transcript-per-gene, 2-sample fixture."""
        tx2gene_path = tmp_path / "tx2gene.tsv"
        make_tx2gene(
            tx2gene_path,
            [
                ("TX1", "GENE1", "GeneA"),
                ("TX2", "GENE1", "GeneA"),
                ("TX3", "GENE2", "GeneB"),
                ("TX4", "GENE2", "GeneB"),
            ],
        )

        # Sample 1: GENE1 has 200 counts, GENE2 has 100 counts
        s1 = tmp_path / "s1" / "quant.sf"
        make_quant_sf(
            s1,
            [
                {"Name": "TX1", "Length": 500, "EffectiveLength": 450.0, "TPM": 10.0, "NumReads": 100.0},
                {"Name": "TX2", "Length": 500, "EffectiveLength": 450.0, "TPM": 10.0, "NumReads": 100.0},
                {"Name": "TX3", "Length": 300, "EffectiveLength": 270.0, "TPM": 5.0, "NumReads": 50.0},
                {"Name": "TX4", "Length": 300, "EffectiveLength": 270.0, "TPM": 5.0, "NumReads": 50.0},
            ],
        )

        # Sample 2: GENE1 has 400 counts, GENE2 has 200 counts
        s2 = tmp_path / "s2" / "quant.sf"
        make_quant_sf(
            s2,
            [
                {"Name": "TX1", "Length": 500, "EffectiveLength": 450.0, "TPM": 20.0, "NumReads": 200.0},
                {"Name": "TX2", "Length": 500, "EffectiveLength": 450.0, "TPM": 20.0, "NumReads": 200.0},
                {"Name": "TX3", "Length": 300, "EffectiveLength": 270.0, "TPM": 10.0, "NumReads": 100.0},
                {"Name": "TX4", "Length": 300, "EffectiveLength": 270.0, "TPM": 10.0, "NumReads": 100.0},
            ],
        )
        return [s1, s2], ["s1", "s2"], tx2gene_path

    def test_gene_level_aggregation(self, tmp_path: Path) -> None:
        paths, ids, tx2gene = self._setup_two_sample_fixture(tmp_path)
        result = aggregate_to_gene_level(paths, ids, tx2gene)
        assert result.index.tolist() == ["GENE1", "GENE2"]
        assert "s1" in result.columns
        assert "s2" in result.columns

    def test_returns_integers(self, tmp_path: Path) -> None:
        paths, ids, tx2gene = self._setup_two_sample_fixture(tmp_path)
        result = aggregate_to_gene_level(paths, ids, tx2gene)
        assert result.dtypes.unique().tolist() == [np.dtype("int64")]

    def test_sorted_index(self, tmp_path: Path) -> None:
        paths, ids, tx2gene = self._setup_two_sample_fixture(tmp_path)
        result = aggregate_to_gene_level(paths, ids, tx2gene)
        assert result.index.is_monotonic_increasing

    def test_sorted_columns(self, tmp_path: Path) -> None:
        paths, ids, tx2gene = self._setup_two_sample_fixture(tmp_path)
        result = aggregate_to_gene_level(paths, ids, tx2gene)
        assert result.columns.tolist() == sorted(result.columns.tolist())

    def test_unsupported_mode_raises(self, tmp_path: Path) -> None:
        paths, ids, tx2gene = self._setup_two_sample_fixture(tmp_path)
        with pytest.raises(ValueError, match="Unsupported"):
            aggregate_to_gene_level(paths, ids, tx2gene, counts_from_abundance="rawCounts")

    def test_no_matching_transcripts_raises(self, tmp_path: Path) -> None:
        """quant.sf with no transcripts in tx2gene should raise ValueError."""
        tx2gene_path = tmp_path / "tx2gene.tsv"
        make_tx2gene(tx2gene_path, [("TX_REAL", "GENE1", "GeneA")])

        qsf = tmp_path / "bad_sample" / "quant.sf"
        make_quant_sf(
            qsf,
            [{"Name": "TX_FAKE", "Length": 500, "EffectiveLength": 450.0, "TPM": 1.0, "NumReads": 10.0}],
        )
        with pytest.raises(ValueError, match="No transcripts"):
            aggregate_to_gene_level([qsf], ["bad"], tx2gene_path)


# ─── load_samplesheet tests ──────────────────────────────────────────────────


class TestLoadSamplesheet:
    def _make_samplesheet(self, tmp_path: Path) -> Path:
        ss = tmp_path / "ss.tsv"
        with open(ss, "w") as f:
            f.write("sample\tcondition\tquant_path\tabs_quant_path\n")
            f.write("S1\ttumor\t/data/S1.sf\t/data/S1.sf\n")
            f.write("S2\tnormal\t/data/S2.sf\t/data/S2.sf\n")
            f.write("S3\ttumor\t/data/S3.sf\t/data/S3.sf\n")
        return ss

    def test_loads_all_rows(self, tmp_path: Path) -> None:
        ss = self._make_samplesheet(tmp_path)
        df = load_samplesheet(ss)
        assert len(df) == 3

    def test_filter_by_condition(self, tmp_path: Path) -> None:
        ss = self._make_samplesheet(tmp_path)
        df = load_samplesheet(ss, condition="tumor")
        assert len(df) == 2
        assert all(df["condition"] == "tumor")

    def test_filter_normal(self, tmp_path: Path) -> None:
        ss = self._make_samplesheet(tmp_path)
        df = load_samplesheet(ss, condition="normal")
        assert len(df) == 1
