"""cross_validate.py - Three-way pipeline equivalence validation.

Compares outputs from:
  smk_r  (Snakemake-R)
  smk_py (Snakemake-Python)
  nf_py  (Nextflow-Python)

Usage:
    pytest tests/cross_validate.py
    pytest tests/cross_validate.py -k "test_vst"
    python tests/cross_validate.py --impl-a smk_r --impl-b smk_py

Tolerances (Architecture Plan Section 8.2):
  VST matrix:     rtol=1e-3
  Module ARI:     >= 0.95
  TOM Frobenius:  rel error < 1e-3
  Zsummary:       |Z_a - Z_b| / max(1, |Z_a|) < 0.1
  GO top-20 Jaccard: >= 0.8

"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).parent.parent
RESULTS_ROOT = REPO_ROOT / "results"

CONDITIONS = ["tumor", "normal"]

# ─── Tolerances ───────────────────────────────────────────────────────────────

VST_RTOL = 1e-3
VST_ATOL = 1e-4
MODULE_ARI_THRESHOLD = 0.95
TOM_FROBENIUS_REL_TOL = 1e-3
ZSUMMARY_TOL = 0.1
GO_JACCARD_THRESHOLD = 0.8


# ─── Helpers ─────────────────────────────────────────────────────────────────


def results_path(impl: str, *parts: str) -> Path:
    return RESULTS_ROOT / impl / Path(*parts)


def load_tsv(path: Path) -> pd.DataFrame:
    if not path.exists():
        pytest.skip(f"Results file not found: {path}. Run pipeline first.")
    return pd.read_csv(path, sep="\t", index_col=0)


def adjusted_rand_index(labels_a: np.ndarray, labels_b: np.ndarray) -> float:
    """Compute Adjusted Rand Index between two label vectors."""
    try:
        from sklearn.metrics import adjusted_rand_score  # type: ignore[import]
        return float(adjusted_rand_score(labels_a, labels_b))
    except ImportError:
        # Fallback: manual ARI calculation
        from collections import Counter
        n = len(labels_a)
        if n == 0:
            return 1.0
        # Build contingency table
        contingency: dict[tuple, int] = Counter(zip(labels_a.tolist(), labels_b.tolist()))
        # Sum of C(n_ij, 2) for contingency
        sum_comb = sum(v * (v - 1) // 2 for v in contingency.values())
        # Marginal sums
        a_counts = Counter(labels_a.tolist())
        b_counts = Counter(labels_b.tolist())
        sum_a = sum(v * (v - 1) // 2 for v in a_counts.values())
        sum_b = sum(v * (v - 1) // 2 for v in b_counts.values())
        total_pairs = n * (n - 1) // 2
        expected = (sum_a * sum_b) / max(total_pairs, 1)
        max_val = (sum_a + sum_b) / 2
        if max_val - expected == 0:
            return 1.0 if sum_comb == expected else 0.0
        return (sum_comb - expected) / (max_val - expected)


def jaccard(set_a: set, set_b: set) -> float:
    union = set_a | set_b
    if not union:
        return 1.0
    return len(set_a & set_b) / len(union)


def get_module_labels(impl: str, condition: str) -> Optional[np.ndarray]:
    """Load module labels from modules.tsv."""
    path = results_path(impl, condition, "modules.tsv")
    if not path.exists():
        return None
    df = pd.read_csv(path, sep="\t")
    if "module_label" not in df.columns:
        return None
    return df["module_label"].values


# ─── VST equivalence tests ────────────────────────────────────────────────────


@pytest.mark.parametrize("condition", CONDITIONS)
def test_vst_smk_r_vs_smk_py(condition: str) -> None:
    """VST matrices: smk_r vs smk_py within rtol=1e-3."""
    path_r = results_path("smk_r", condition, "normalized_vsd.tsv")
    path_py = results_path("smk_py", condition, "normalized_vsd.tsv")

    if not path_r.exists() or not path_py.exists():
        pytest.skip(f"VST results not found for condition={condition}. Run pipelines first.")

    df_r = pd.read_csv(path_r, sep="\t", index_col=0)
    df_py = pd.read_csv(path_py, sep="\t", index_col=0)

    # Align on common genes and samples
    common_genes = df_r.index.intersection(df_py.index)
    common_samples = df_r.columns.intersection(df_py.columns)
    assert len(common_genes) > 0, "No common genes between smk_r and smk_py VST outputs"

    r_arr = df_r.loc[common_genes, common_samples].values
    py_arr = df_py.loc[common_genes, common_samples].values

    assert np.allclose(r_arr, py_arr, rtol=VST_RTOL, atol=VST_ATOL), (
        f"VST mismatch (condition={condition}): "
        f"max_rel_diff={np.max(np.abs(r_arr - py_arr) / (np.abs(r_arr) + 1e-10)):.4e} > {VST_RTOL}"
    )


# ─── Module ARI tests ────────────────────────────────────────────────────────


@pytest.mark.parametrize("condition", CONDITIONS)
def test_module_ari_smk_r_vs_smk_py(condition: str) -> None:
    """Module assignments ARI >= 0.95 between smk_r and smk_py."""
    labels_r = get_module_labels("smk_r", condition)
    labels_py = get_module_labels("smk_py", condition)

    if labels_r is None or labels_py is None:
        pytest.skip(f"Module labels not found for condition={condition}.")

    ari = adjusted_rand_index(labels_r, labels_py)
    assert ari >= MODULE_ARI_THRESHOLD, (
        f"Module ARI too low (condition={condition}): {ari:.3f} < {MODULE_ARI_THRESHOLD}"
    )


# ─── Soft-threshold power tests ──────────────────────────────────────────────


@pytest.mark.parametrize("condition", CONDITIONS)
def test_chosen_power_smk_r_vs_smk_py(condition: str) -> None:
    """Chosen soft-threshold power must be identical between smk_r and smk_py."""
    path_r = results_path("smk_r", condition, "chosen_power.txt")
    path_py = results_path("smk_py", condition, "chosen_power.txt")

    if not path_r.exists() or not path_py.exists():
        pytest.skip(f"chosen_power.txt not found for condition={condition}.")

    power_r = int(path_r.read_text().strip())
    power_py = int(path_py.read_text().strip())

    assert power_r == power_py, (
        f"Chosen power differs (condition={condition}): smk_r={power_r}, smk_py={power_py}"
    )


# ─── TOM Frobenius distance tests ────────────────────────────────────────────


@pytest.mark.parametrize("condition", CONDITIONS)
def test_tom_frobenius_smk_r_vs_smk_py(condition: str) -> None:
    """TOM Frobenius relative error < 1e-3 between smk_r and smk_py."""
    # R saves TOM.RData; Python saves TOM.npy
    tom_r_path = results_path("smk_r", condition, "TOM.npy")  # converted to npy for comparison
    tom_py_path = results_path("smk_py", condition, "TOM.npy")

    if not tom_r_path.exists() or not tom_py_path.exists():
        pytest.skip(f"TOM.npy not found for condition={condition}. Run pipelines and convert TOM.RData first.")

    tom_r = np.load(str(tom_r_path))
    tom_py = np.load(str(tom_py_path))

    assert tom_r.shape == tom_py.shape, (
        f"TOM shape mismatch: smk_r={tom_r.shape}, smk_py={tom_py.shape}"
    )

    frob_r = np.linalg.norm(tom_r)
    frob_diff = np.linalg.norm(tom_r - tom_py)
    rel_error = frob_diff / max(frob_r, 1e-10)

    assert rel_error < TOM_FROBENIUS_REL_TOL, (
        f"TOM Frobenius rel error too large (condition={condition}): {rel_error:.4e} >= {TOM_FROBENIUS_REL_TOL}"
    )


# ─── Zsummary tolerance tests ────────────────────────────────────────────────


def test_zsummary_smk_r_vs_smk_py() -> None:
    """Per-module |Z_R - Z_py| / max(1, |Z_R|) < 0.1."""
    path_r = results_path("smk_r", "preservation_zsummary.tsv")
    path_py = results_path("smk_py", "preservation_zsummary.tsv")

    if not path_r.exists() or not path_py.exists():
        pytest.skip("preservation_zsummary.tsv not found. Run pipelines first.")

    df_r = pd.read_csv(path_r, sep="\t").set_index("module_color")
    df_py = pd.read_csv(path_py, sep="\t").set_index("module_color")

    common_modules = df_r.index.intersection(df_py.index)
    failures = []
    for mod in common_modules:
        z_r = df_r.loc[mod, "Zsummary.pres"]
        z_py = df_py.loc[mod, "Zsummary.pres"]
        if pd.isna(z_r) or pd.isna(z_py):
            continue
        rel_diff = abs(z_r - z_py) / max(1.0, abs(z_r))
        if rel_diff >= ZSUMMARY_TOL:
            failures.append(f"  {mod}: Z_R={z_r:.3f}, Z_py={z_py:.3f}, rel_diff={rel_diff:.3f}")

    if failures:
        pytest.fail("Zsummary tolerance exceeded:\n" + "\n".join(failures))


# ─── GO Jaccard tests ─────────────────────────────────────────────────────────


def test_go_jaccard_smk_r_vs_smk_py() -> None:
    """Top-20 GO BP terms: Jaccard >= 0.8 for each module."""
    enrich_r = results_path("smk_r", "tumor", "enrich")
    enrich_py = results_path("smk_py", "tumor", "enrich")

    if not enrich_r.exists() or not enrich_py.exists():
        pytest.skip("Enrichment results not found. Run pipelines first.")

    # Find matching go_BP_*.csv files
    r_files = {p.name: p for p in enrich_r.glob("go_BP_*.csv")}
    py_files = {p.name: p for p in enrich_py.glob("go_BP_*.csv")}
    common = set(r_files.keys()) & set(py_files.keys())

    if not common:
        pytest.skip("No matching GO BP CSV files found.")

    failures = []
    for fname in sorted(common):
        try:
            df_r = pd.read_csv(r_files[fname])
            df_py = pd.read_csv(py_files[fname])
        except Exception:
            continue

        if len(df_r) == 0 and len(df_py) == 0:
            continue  # Both empty -> trivially ok

        top20_r = set(df_r.head(20)["ID"].tolist()) if "ID" in df_r.columns else set()
        top20_py = set(df_py.head(20)["ID"].tolist()) if "ID" in df_py.columns else set()

        j = jaccard(top20_r, top20_py)
        if j < GO_JACCARD_THRESHOLD:
            failures.append(f"  {fname}: Jaccard={j:.3f} < {GO_JACCARD_THRESHOLD}")

    if failures:
        pytest.fail("GO Jaccard below threshold:\n" + "\n".join(failures))


# ─── Nextflow-Python vs Snakemake-Python byte-identity ───────────────────────


@pytest.mark.parametrize("condition", CONDITIONS)
@pytest.mark.parametrize("artifact", [
    "counts_gene.tsv",
    "normalized_vsd.tsv",
    "filtered_q95.tsv",
    "modules.tsv",
])
def test_nf_py_vs_smk_py_byte_identical(condition: str, artifact: str) -> None:
    """nf_py and smk_py outputs should be byte-identical (same scripts)."""
    path_nf = results_path("nf_py", condition, artifact)
    path_smk = results_path("smk_py", condition, artifact)

    if not path_nf.exists() or not path_smk.exists():
        pytest.skip(f"{artifact} not found for condition={condition}. Run pipelines first.")

    content_nf = path_nf.read_bytes()
    content_smk = path_smk.read_bytes()
    assert content_nf == content_smk, (
        f"nf_py vs smk_py: {artifact} ({condition}) differs. "
        "Both pipelines use the same bin/*.py scripts; any diff is a wiring bug."
    )


# ─── Three-way parity report generation ──────────────────────────────────────


def generate_parity_report(impl_a: str, impl_b: str, output: Path) -> None:
    """Generate a markdown parity report comparing two implementations."""
    lines = [
        f"# Three-Way Parity Report: {impl_a} vs {impl_b}",
        "",
        "Generated by `tests/cross_validate.py`",
        "",
        "## VST",
    ]

    for condition in CONDITIONS:
        path_a = results_path(impl_a, condition, "normalized_vsd.tsv")
        path_b = results_path(impl_b, condition, "normalized_vsd.tsv")
        if path_a.exists() and path_b.exists():
            try:
                df_a = pd.read_csv(path_a, sep="\t", index_col=0)
                df_b = pd.read_csv(path_b, sep="\t", index_col=0)
                common = df_a.index.intersection(df_b.index)
                if len(common) > 0:
                    a_arr = df_a.loc[common].values
                    b_arr = df_b.loc[common].values
                    max_rel = float(np.max(np.abs(a_arr - b_arr) / (np.abs(a_arr) + 1e-10)))
                    lines.append(f"- {condition}: max_rel_diff={max_rel:.3e} (threshold {VST_RTOL})")
            except Exception as exc:
                lines.append(f"- {condition}: ERROR - {exc}")
        else:
            lines.append(f"- {condition}: MISSING")

    lines.extend(["", "## Module ARI"])
    for condition in CONDITIONS:
        la = get_module_labels(impl_a, condition)
        lb = get_module_labels(impl_b, condition)
        if la is not None and lb is not None:
            ari = adjusted_rand_index(la, lb)
            status = "PASS" if ari >= MODULE_ARI_THRESHOLD else "FAIL"
            lines.append(f"- {condition}: ARI={ari:.3f} [{status}]")
        else:
            lines.append(f"- {condition}: MISSING")

    lines.extend(["", "## Zsummary"])
    path_a = results_path(impl_a, "preservation_zsummary.tsv")
    path_b = results_path(impl_b, "preservation_zsummary.tsv")
    if path_a.exists() and path_b.exists():
        try:
            df_a = pd.read_csv(path_a, sep="\t").set_index("module_color")
            df_b = pd.read_csv(path_b, sep="\t").set_index("module_color")
            for mod in df_a.index.intersection(df_b.index):
                z_a = df_a.loc[mod, "Zsummary.pres"]
                z_b = df_b.loc[mod, "Zsummary.pres"]
                if pd.notna(z_a) and pd.notna(z_b):
                    rel = abs(z_a - z_b) / max(1.0, abs(z_a))
                    status = "PASS" if rel < ZSUMMARY_TOL else "FAIL"
                    lines.append(f"- {mod}: Z_a={z_a:.2f}, Z_b={z_b:.2f}, rel={rel:.3f} [{status}]")
        except Exception as exc:
            lines.append(f"- ERROR: {exc}")
    else:
        lines.append("- MISSING")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n")
    print(f"Parity report written to {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate cross-validation parity report.")
    parser.add_argument("--impl-a", default="smk_r", help="Implementation A (default: smk_r)")
    parser.add_argument("--impl-b", default="smk_py", help="Implementation B (default: smk_py)")
    parser.add_argument(
        "--report-out",
        default="tests/reports/port_parity.md",
        help="Output markdown report path.",
    )
    args = parser.parse_args()
    generate_parity_report(
        impl_a=args.impl_a,
        impl_b=args.impl_b,
        output=REPO_ROOT / args.report_out,
    )
