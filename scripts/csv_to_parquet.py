#!/usr/bin/env python3
"""Convert project CSV tables into parquet, failing closed on bad output.

Changes from the upstream script:
- output paths are derived relative to the project folder (no brittle
  ``str(path).split("/")[3]``);
- every parquet is written to a temporary file, read back and checked for
  readability, non-zero size, and identical row/column counts before an atomic
  rename;
- conversion errors are never swallowed, and the caller may require specific
  parquet files (the rule's declared output) to be present and valid.

Usage:
    csv_to_parquet.py <project_folder> [output_folder] [--require REL ...]
"""

import argparse
import logging
import os
import sys
import uuid
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

log_format = "%(levelname)-8s %(asctime)s   %(message)s"
date_format = "%d/%m %H:%M:%S"
logging.basicConfig(format=log_format, datefmt=date_format, level=logging.INFO)

SKIP_PARTS = {"docs", "dbt", "assets", "notebooks", "ipynb_checkpoints"}


def validate_parquet(path, expected_rows=None, expected_columns=None):
    """Validate a parquet file and return (num_rows, num_columns)."""
    parquet_path = Path(path)
    if not parquet_path.is_file():
        raise FileNotFoundError(f"parquet output is missing: {parquet_path}")
    if parquet_path.stat().st_size == 0:
        raise ValueError(f"parquet output is empty: {parquet_path}")
    metadata = pq.read_metadata(parquet_path)
    if metadata.num_rows <= 0 and expected_rows not in (None, 0):
        raise ValueError(
            f"parquet has 0 rows but CSV had {expected_rows}: {parquet_path}"
        )
    table = pq.read_table(parquet_path)
    frame = pd.read_parquet(parquet_path)
    if table.num_rows != metadata.num_rows or len(frame) != metadata.num_rows:
        raise ValueError(
            f"parquet row count mismatch for {parquet_path}: "
            f"metadata={metadata.num_rows}, table={table.num_rows}, "
            f"pandas={len(frame)}"
        )
    if frame.shape[1] != metadata.num_columns:
        raise ValueError(
            f"parquet column count mismatch for {parquet_path}: "
            f"metadata={metadata.num_columns}, pandas={frame.shape[1]}"
        )
    if expected_rows is not None and len(frame) != expected_rows:
        raise ValueError(
            f"parquet row count {len(frame)} does not match CSV row count "
            f"{expected_rows}: {parquet_path}"
        )
    if expected_columns is not None and list(frame.columns) != list(
        expected_columns
    ):
        raise ValueError(
            f"parquet columns {list(frame.columns)} do not match CSV columns "
            f"{list(expected_columns)}: {parquet_path}"
        )
    return len(frame), frame.shape[1]


def _write_validated(df, csv_path, output_parquet, expected_rows):
    output_parquet.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = output_parquet.with_name(
        f".{output_parquet.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}"
    )
    try:
        df.to_parquet(tmp_path)
        rows, columns = validate_parquet(
            tmp_path,
            expected_rows=expected_rows,
            expected_columns=list(df.columns),
        )
        os.replace(tmp_path, output_parquet)
        logging.info(
            "Converted %s to %s (%d rows, %d columns)",
            csv_path,
            output_parquet,
            rows,
            columns,
        )
        return rows, columns
    except BaseException:
        try:
            tmp_path.unlink()
        except OSError:
            pass
        raise


def csv_to_parquet(project_folder, output_folder=".", required=None):
    """Convert every CSV under project_folder into validated parquet files."""
    project_root = Path(project_folder)
    if not project_root.is_dir():
        raise FileNotFoundError(f"project folder does not exist: {project_root}")
    output_root = (
        project_root / "data_warehouse"
        if output_folder == "."
        else Path(output_folder)
    )
    output_root.mkdir(parents=True, exist_ok=True)

    logging.info(
        "Grabbing all csv from folder %s and saving parquets in %s",
        project_root,
        output_root,
    )
    converted = {}
    csv_files = sorted(project_root.rglob("*.csv"))
    for csv_path in csv_files:
        rel = csv_path.relative_to(project_root)
        if any(part in SKIP_PARTS for part in rel.parts[:-1]):
            logging.info("Skipping excluded CSV: %s", csv_path)
            continue
        rel_parquet = rel.parent / f"{rel.stem}.parquet"
        output_parquet = output_root / rel_parquet
        output_parquet.parent.mkdir(parents=True, exist_ok=True)
        logging.info("Converting %s to %s", csv_path, output_parquet)
        try:
            df = pd.read_csv(csv_path)
            _write_validated(df, csv_path, output_parquet, len(df))
        except Exception as first_error:
            logging.error(
                "Error converting %s (first attempt): %s", csv_path, first_error
            )
            logging.info("Retrying %s with all columns as strings", csv_path)
            df = pd.read_csv(csv_path, dtype=str)
            _write_validated(df, csv_path, output_parquet, len(df))
        converted[str(rel_parquet)] = output_parquet

    for requirement in required or []:
        rel_required = Path(requirement)
        if rel_required.is_absolute() or ".." in rel_required.parts:
            raise ValueError(f"required parquet path must be relative: {requirement}")
        required_path = output_root / rel_required
        rows, columns = validate_parquet(required_path)
        logging.info(
            "Required parquet verified: %s (%d rows, %d columns)",
            required_path,
            rows,
            columns,
        )
    return converted


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project_folder")
    parser.add_argument("output_folder", nargs="?", default=".")
    parser.add_argument(
        "--require",
        action="append",
        default=[],
        metavar="REL",
        help="relative parquet path that must exist and be valid",
    )
    args = parser.parse_args(argv)
    try:
        converted = csv_to_parquet(
            args.project_folder, args.output_folder, required=args.require
        )
    except Exception as exc:  # noqa: BLE001 - non-zero exit is the contract
        logging.error("csv_to_parquet failed: %s", exc)
        return 1
    logging.info("Converted %d CSV table(s)", len(converted))
    return 0


if __name__ == "__main__":
    sys.exit(main())
