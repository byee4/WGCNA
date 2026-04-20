"""Tests that bin scripts invoked with NF-style --outdir {condition} write to
the correct subdirectory, and that two conditions don't collide.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN = Path(__file__).parents[2] / "bin"
CFG = Path(__file__).parents[2] / "config" / "default.yaml"


def make_vsd(path: Path, n_genes: int = 200, n_samples: int = 6, seed: int = 0) -> None:
    rng = np.random.default_rng(seed)
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    samples = [f"S{i}" for i in range(n_samples)]
    df = pd.DataFrame(rng.normal(8, 2, (n_genes, n_samples)), index=genes, columns=samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t")


class TestNfConditionArgAccepted:
    def test_variance_filter_accepts_condition(self) -> None:
        result = subprocess.run(
            [sys.executable, str(BIN / "variance_filter.py"), "--help"],
            capture_output=True, text=True,
        )
        assert "--condition" in result.stdout, "variance_filter.py missing --condition in --help"

    def test_pick_soft_threshold_has_condition_arg(self) -> None:
        # Inspect source directly — script imports matplotlib which may be absent in test env.
        src = (BIN / "pick_soft_threshold.py").read_text()
        assert '"--condition"' in src or "'--condition'" in src

    def test_blockwise_modules_has_condition_arg(self) -> None:
        src = (BIN / "blockwise_modules.py").read_text()
        assert '"--condition"' in src or "'--condition'" in src


class TestNfOutputSubdirectoryLayout:
    def test_variance_filter_nf_layout(self, tmp_path: Path) -> None:
        vsd = tmp_path / "normalized_vsd.tsv"
        make_vsd(vsd)
        outdir = tmp_path / "tumor"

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

    def test_two_conditions_no_collision(self, tmp_path: Path) -> None:
        for cond, seed in [("tumor", 0), ("normal", 1)]:
            vsd = tmp_path / f"{cond}_vsd.tsv"
            make_vsd(vsd, seed=seed)
            outdir = tmp_path / cond
            result = subprocess.run(
                [
                    sys.executable, str(BIN / "variance_filter.py"),
                    "--vsd", str(vsd),
                    "--condition", cond,
                    "--outdir", str(outdir),
                    "--config", str(CFG),
                ],
                capture_output=True, text=True,
            )
            assert result.returncode == 0, f"{cond}: {result.stderr}"

        tumor_out = tmp_path / "tumor" / "filtered_q95.tsv"
        normal_out = tmp_path / "normal" / "filtered_q95.tsv"
        assert tumor_out.exists()
        assert normal_out.exists()

        tumor_df = pd.read_csv(tumor_out, sep="\t", index_col=0)
        normal_df = pd.read_csv(normal_out, sep="\t", index_col=0)
        assert not tumor_df.equals(normal_df), "tumor and normal outputs should differ"
