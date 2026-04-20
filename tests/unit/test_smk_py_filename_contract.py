"""Tests that bin scripts invoked without --condition (Snakemake default for
variance_filter) write to <outdir>/<filename> matching Snakefile output declarations.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN = Path(__file__).parents[2] / "bin"
CFG = Path(__file__).parents[2] / "config" / "default.yaml"

# Snakemake output declarations from workflows/smk_py/Snakefile
SMK_OUTPUTS = {
    "variance_filter": "filtered_q95.tsv",
}


def make_vsd(path: Path, n_genes: int = 200, n_samples: int = 6, seed: int = 42) -> None:
    rng = np.random.default_rng(seed)
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    samples = [f"S{i}" for i in range(n_samples)]
    df = pd.DataFrame(rng.normal(8, 2, (n_genes, n_samples)), index=genes, columns=samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t")


class TestSmkVarianceFilterContract:
    def test_no_condition_arg_accepted(self, tmp_path: Path) -> None:
        """variance_filter.py accepts invocation without --condition (Snakemake style)."""
        vsd = tmp_path / "normalized_vsd.tsv"
        make_vsd(vsd)
        outdir = tmp_path / "results" / "smk_py" / "tumor"

        result = subprocess.run(
            [
                sys.executable, str(BIN / "variance_filter.py"),
                "--vsd", str(vsd),
                "--outdir", str(outdir),
                "--config", str(CFG),
            ],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, result.stderr

    def test_output_filename_matches_snakefile_declaration(self, tmp_path: Path) -> None:
        """Output filename matches Snakefile output: filtered=.../filtered_q95.tsv."""
        vsd = tmp_path / "normalized_vsd.tsv"
        make_vsd(vsd)
        outdir = tmp_path / "results" / "smk_py" / "tumor"

        subprocess.run(
            [
                sys.executable, str(BIN / "variance_filter.py"),
                "--vsd", str(vsd),
                "--outdir", str(outdir),
                "--config", str(CFG),
            ],
            capture_output=True, text=True, check=True,
        )

        expected = outdir / SMK_OUTPUTS["variance_filter"]
        assert expected.exists(), f"Expected Snakemake output missing: {expected}"

    def test_output_is_valid_tsv_with_gene_index(self, tmp_path: Path) -> None:
        """Output TSV has a gene_id index and sample columns (genes x samples)."""
        vsd = tmp_path / "normalized_vsd.tsv"
        make_vsd(vsd, n_genes=200)
        outdir = tmp_path / "results" / "smk_py" / "tumor"

        subprocess.run(
            [
                sys.executable, str(BIN / "variance_filter.py"),
                "--vsd", str(vsd),
                "--outdir", str(outdir),
                "--config", str(CFG),
            ],
            capture_output=True, text=True, check=True,
        )

        df = pd.read_csv(outdir / "filtered_q95.tsv", sep="\t", index_col=0)
        assert df.shape[0] > 0, "Output has no genes"
        assert df.shape[1] == 6, "Output column count should match input sample count"
        assert df.shape[0] < 200, "Variance filter should reduce gene count"

    def test_condition_as_optional_does_not_break_smk(self, tmp_path: Path) -> None:
        """Passing --condition (as Snakemake does for pick_soft_threshold) still writes
        to outdir/<filename> without creating an extra nested subdir."""
        vsd = tmp_path / "normalized_vsd.tsv"
        make_vsd(vsd)
        outdir = tmp_path / "results" / "smk_py" / "tumor"

        result = subprocess.run(
            [
                sys.executable, str(BIN / "variance_filter.py"),
                "--vsd", str(vsd),
                "--condition", "tumor",
                "--outdir", str(outdir),
                "--config", str(CFG),
            ],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, result.stderr
        assert (outdir / "filtered_q95.tsv").exists()
