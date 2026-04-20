#!/usr/bin/env python3
"""validate_samplesheet.py - Validate and normalize a WGCNA pipeline sample sheet.

Usage:
    python validate_samplesheet.py --samplesheet samplesheet.csv \
        --input-root /data/nfcore \
        --min-samples 10 \
        --conditions tumor,normal \
        --output validated_samplesheet.tsv

Exit codes:
    0  Validation passed, output written.
    1  Validation error (conditions, columns, samples count).
    2  Security error (path traversal, invalid path).
"""
from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(levelname)s: %(message)s",
    stream=sys.stderr,
)
logger = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Validate and normalize WGCNA pipeline sample sheet."
    )
    p.add_argument("--samplesheet", required=True, help="Input CSV sample sheet.")
    p.add_argument(
        "--input-root",
        required=True,
        help="All quant_path values must resolve under this root directory.",
    )
    p.add_argument(
        "--min-samples",
        type=int,
        default=10,
        help="Minimum samples required per condition (default: 10).",
    )
    p.add_argument(
        "--conditions",
        default="tumor,normal",
        help="Comma-separated list of allowed conditions (default: tumor,normal).",
    )
    p.add_argument(
        "--output",
        default=None,
        help="Output TSV path. Defaults to stdout if not specified.",
    )
    return p.parse_args()


def resolve_path_safely(quant_path: str, input_root: Path) -> Path:
    """Resolve quant_path under input_root; raise ValueError on traversal.

    AC-1: Validator rejects a path that does not resolve under input_root.
    """
    try:
        resolved = Path(quant_path).resolve()
    except Exception as e:
        raise ValueError(f"Cannot resolve path '{quant_path}': {e}") from e

    input_root_resolved = input_root.resolve()
    try:
        resolved.relative_to(input_root_resolved)
    except ValueError:
        raise ValueError(
            f"path escapes input-root: '{resolved}' is not under '{input_root_resolved}'"
        )

    return resolved


def validate_samplesheet(
    samplesheet_path: str,
    input_root: str,
    min_samples: int,
    allowed_conditions: list[str],
) -> list[dict]:
    """Validate sample sheet and return sorted, normalized rows.

    Returns list of dicts with keys: sample, condition, quant_path, abs_quant_path.
    Exits with code 1 or 2 on validation failure.
    """
    input_root_path = Path(input_root)

    # Check samplesheet exists
    ss_path = Path(samplesheet_path)
    if not ss_path.exists():
        logger.error("Sample sheet not found: %s", samplesheet_path)
        sys.exit(1)

    # Parse CSV
    rows = []
    with open(ss_path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            logger.error("Empty sample sheet.")
            sys.exit(1)

        # AC-2 implied: check required columns
        required_cols = {"sample", "condition", "quant_path"}
        missing_cols = required_cols - set(reader.fieldnames)
        if missing_cols:
            logger.error("Missing required columns: %s", ", ".join(sorted(missing_cols)))
            sys.exit(1)

        for i, row in enumerate(reader, start=2):
            rows.append(row)

    if not rows:
        logger.error("Sample sheet has no data rows.")
        sys.exit(1)

    # Check for duplicate samples
    samples = [r["sample"] for r in rows]
    seen = set()
    for s in samples:
        if s in seen:
            logger.error("Duplicate sample ID: %s", s)
            sys.exit(1)
        seen.add(s)

    # AC-5: Check conditions are in the allowed set
    invalid_conditions = {r["condition"] for r in rows} - set(allowed_conditions)
    if invalid_conditions:
        logger.error(
            "Invalid condition(s): %s. Allowed: %s",
            ", ".join(sorted(invalid_conditions)),
            ", ".join(allowed_conditions),
        )
        sys.exit(1)

    # AC-1: Path traversal check and abs_quant_path resolution
    for row in rows:
        qp = row["quant_path"]
        try:
            abs_path = resolve_path_safely(qp, input_root_path)
            row["abs_quant_path"] = str(abs_path)
        except ValueError as e:
            logger.error("%s", e)
            sys.exit(2)

    # AC-2: Check minimum samples per condition
    condition_counts: dict[str, int] = {}
    for row in rows:
        c = row["condition"]
        condition_counts[c] = condition_counts.get(c, 0) + 1

    failed = False
    for cond in allowed_conditions:
        count = condition_counts.get(cond, 0)
        logger.info("Condition '%s': %d samples", cond, count)
        if count < min_samples:
            logger.error(
                "Condition '%s' has only %d sample(s); minimum required is %d.",
                cond,
                count,
                min_samples,
            )
            failed = True

    if failed:
        sys.exit(1)

    # AC-3: Sort by (condition, sample)
    rows.sort(key=lambda r: (r["condition"], r["sample"]))

    return rows


def write_output(rows: list[dict], output_path: str | None) -> None:
    """Write validated, normalized TSV to output_path or stdout."""
    fieldnames = ["sample", "condition", "quant_path", "abs_quant_path"]

    if output_path:
        out = open(output_path, "w", newline="")
    else:
        out = sys.stdout

    try:
        writer = csv.DictWriter(
            out,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)
    finally:
        if output_path:
            out.close()


def main() -> None:
    args = parse_args()
    allowed_conditions = [c.strip() for c in args.conditions.split(",")]

    rows = validate_samplesheet(
        samplesheet_path=args.samplesheet,
        input_root=args.input_root,
        min_samples=args.min_samples,
        allowed_conditions=allowed_conditions,
    )

    write_output(rows, args.output)
    logger.info("Validation passed. %d samples written.", len(rows))


if __name__ == "__main__":
    main()
