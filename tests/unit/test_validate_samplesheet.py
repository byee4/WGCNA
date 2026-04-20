"""Unit tests for bin/validate_samplesheet.py.

Tests:
    - AC-1: Path traversal rejected (exit code 2, message 'path escapes input-root')
    - AC-2: < 10 samples per condition rejected
    - AC-3: Output sorted by (condition, sample) with abs_quant_path column
    - AC-5: Invalid condition rejected
    - Happy path: valid sheet passes
"""
import csv
import subprocess
import sys
from pathlib import Path


VALIDATOR = Path(__file__).parent.parent.parent / "bin" / "validate_samplesheet.py"


def write_samplesheet(tmp_path: Path, rows: list[dict]) -> Path:
    """Write a CSV sample sheet to tmp_path/samplesheet.csv."""
    ss = tmp_path / "samplesheet.csv"
    fieldnames = ["sample", "condition", "quant_path"]
    with open(ss, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return ss


def make_quant_dirs(root: Path, samples: list[str]) -> dict[str, str]:
    """Create quant.sf directories under root and return sample -> path map."""
    paths = {}
    for s in samples:
        d = root / s
        d.mkdir(parents=True, exist_ok=True)
        qsf = d / "quant.sf"
        qsf.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        paths[s] = str(qsf)
    return paths


def run_validator(
    samplesheet: Path,
    input_root: Path,
    extra_args: list[str] | None = None,
) -> subprocess.CompletedProcess:
    cmd = [
        sys.executable,
        str(VALIDATOR),
        "--samplesheet",
        str(samplesheet),
        "--input-root",
        str(input_root),
    ]
    if extra_args:
        cmd.extend(extra_args)
    return subprocess.run(cmd, capture_output=True, text=True)


class TestHappyPath:
    def test_valid_sheet(self, tmp_path):
        """AC-3 (happy path): valid sheet passes and output is sorted TSV."""
        input_root = tmp_path / "data"
        input_root.mkdir()
        # 10 tumor + 10 normal samples
        tumor_samples = [f"T{i:02d}" for i in range(10)]
        normal_samples = [f"N{i:02d}" for i in range(10)]
        paths = make_quant_dirs(input_root, tumor_samples + normal_samples)

        rows = []
        for s in tumor_samples:
            rows.append({"sample": s, "condition": "tumor", "quant_path": paths[s]})
        for s in normal_samples:
            rows.append({"sample": s, "condition": "normal", "quant_path": paths[s]})

        ss = write_samplesheet(tmp_path, rows)
        out_tsv = tmp_path / "out.tsv"
        result = run_validator(ss, input_root, ["--output", str(out_tsv)])

        assert result.returncode == 0, result.stderr

        # Verify output TSV has abs_quant_path column
        with open(out_tsv) as f:
            reader = csv.DictReader(f, delimiter="\t")
            out_rows = list(reader)

        assert "abs_quant_path" in reader.fieldnames
        assert len(out_rows) == 20

        # Verify sorted by (condition, sample)
        conditions = [r["condition"] for r in out_rows]
        samples = [r["sample"] for r in out_rows]
        assert conditions == sorted(conditions) or all(
            (a, b) <= (c, d)
            for (a, b), (c, d) in zip(
                zip(conditions, samples), zip(conditions[1:], samples[1:])
            )
        )


class TestPathTraversal:
    def test_path_traversal_rejected(self, tmp_path):
        """AC-1: Path traversal attempt returns exit code 2 and 'path escapes input-root'."""
        input_root = tmp_path / "data"
        input_root.mkdir()

        rows = [
            {
                "sample": "EVIL",
                "condition": "tumor",
                "quant_path": "../../etc/passwd",
            }
        ]
        # Add enough normal samples to avoid the min-samples check
        normal_root = tmp_path / "data" / "normals"
        normal_root.mkdir()
        for i in range(10):
            s = f"N{i:02d}"
            d = normal_root / s
            d.mkdir(parents=True, exist_ok=True)
            (d / "quant.sf").write_text("Name\n")
            rows.append({"sample": s, "condition": "normal", "quant_path": str(d / "quant.sf")})

        ss = write_samplesheet(tmp_path, rows)
        result = run_validator(ss, input_root)

        assert result.returncode == 2, f"Expected 2, got {result.returncode}: {result.stderr}"
        assert "path escapes input-root" in result.stderr


class TestMinSamples:
    def test_too_few_samples_rejected(self, tmp_path):
        """AC-2: < 10 samples per condition is rejected with counts printed."""
        input_root = tmp_path / "data"
        input_root.mkdir()
        # Only 5 tumor, 5 normal
        tumor_samples = [f"T{i:02d}" for i in range(5)]
        normal_samples = [f"N{i:02d}" for i in range(5)]
        paths = make_quant_dirs(input_root, tumor_samples + normal_samples)

        rows = []
        for s in tumor_samples:
            rows.append({"sample": s, "condition": "tumor", "quant_path": paths[s]})
        for s in normal_samples:
            rows.append({"sample": s, "condition": "normal", "quant_path": paths[s]})

        ss = write_samplesheet(tmp_path, rows)
        result = run_validator(ss, input_root)

        assert result.returncode == 1, result.stderr
        # Counts should appear in stderr
        assert "5" in result.stderr


class TestMissingColumn:
    def test_missing_condition_column(self, tmp_path):
        """Missing condition column: exit code 1."""
        input_root = tmp_path / "data"
        input_root.mkdir()

        ss = tmp_path / "no_condition.csv"
        ss.write_text("sample,quant_path\nS1,/data/S1/quant.sf\n")

        result = run_validator(ss, input_root)
        assert result.returncode == 1


class TestInvalidCondition:
    def test_invalid_condition_rejected(self, tmp_path):
        """AC-5: Condition not in allowed set returns exit code 1."""
        input_root = tmp_path / "data"
        input_root.mkdir()
        tumor_samples = [f"T{i:02d}" for i in range(10)]
        paths = make_quant_dirs(input_root, tumor_samples)

        rows = [
            {"sample": s, "condition": "BADCONDITION", "quant_path": paths[s]}
            for s in tumor_samples
        ]
        ss = write_samplesheet(tmp_path, rows)
        result = run_validator(ss, input_root)
        assert result.returncode == 1
        assert "BADCONDITION" in result.stderr or "Invalid" in result.stderr


class TestDuplicateSample:
    def test_duplicate_sample_rejected(self, tmp_path):
        """Duplicate sample ID: exit code 1."""
        input_root = tmp_path / "data"
        input_root.mkdir()
        paths = make_quant_dirs(input_root, ["S1"])

        rows = [
            {"sample": "S1", "condition": "tumor", "quant_path": paths["S1"]},
            {"sample": "S1", "condition": "normal", "quant_path": paths["S1"]},
        ]
        ss = write_samplesheet(tmp_path, rows)
        result = run_validator(ss, input_root)
        assert result.returncode == 1
