#!/usr/bin/env python3
"""Validate antiSMASH outputs for the antismash rule.

Usage:
    validate_antismash_outputs.py json <json_path>
    validate_antismash_outputs.py full <gbk_path> <json_path> <zip_path>

The script exits 0 only when the requested outputs are present, non-empty,
parseable, and structurally plausible. This is deliberately separate from the
producer command so a zero exit from antiSMASH can never stand in for valid
outputs after a partial/stale run.

Zero-region runs are valid: antiSMASH 7.1.0 still writes the GBK, JSON and ZIP
for a record with no detected regions (the JSON record has an empty ``areas``
list and no region features/modules). All three declared files are therefore
still required; a missing GBK/JSON/ZIP is always an error.
"""

import json
import sys
import zipfile
from pathlib import Path


def _require_nonempty(path: Path, label: str) -> None:
    if not path.is_file():
        raise ValueError(f"{label} is missing: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"{label} is empty: {path}")


def validate_json(path: Path) -> int:
    """Validate an antiSMASH JSON result and return its record count."""
    _require_nonempty(path, "antiSMASH JSON")
    with path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"antiSMASH JSON must be an object: {path}")
    records = data.get("records")
    if not isinstance(records, list) or not records:
        raise ValueError(f"antiSMASH JSON has no records: {path}")
    for index, record in enumerate(records):
        if not isinstance(record, dict) or not record.get("id"):
            raise ValueError(
                f"antiSMASH JSON record {index} lacks an id: {path}"
            )
        if "areas" in record and not isinstance(record["areas"], list):
            raise ValueError(
                f"antiSMASH JSON record {index} has non-list areas: {path}"
            )
    return len(records)


def validate_gbk(path: Path) -> None:
    _require_nonempty(path, "antiSMASH GBK")
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        head = handle.read(4096)
    if "LOCUS" not in head:
        raise ValueError(f"antiSMASH GBK lacks a LOCUS line: {path}")


def validate_zip(path: Path) -> int:
    _require_nonempty(path, "antiSMASH ZIP")
    if not zipfile.is_zipfile(path):
        raise ValueError(f"antiSMASH ZIP is not a readable zip archive: {path}")
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
    if not names:
        raise ValueError(f"antiSMASH ZIP is empty: {path}")
    return len(names)


def validate_full(gbk: Path, json_path: Path, zip_path: Path) -> tuple:
    validate_gbk(gbk)
    records = validate_json(json_path)
    members = validate_zip(zip_path)
    return records, members


def main(argv: list) -> int:
    if len(argv) < 3:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    mode = argv[1]
    try:
        if mode == "json":
            records = validate_json(Path(argv[2]))
            print(f"valid antiSMASH JSON: {records} record(s)")
        elif mode == "full":
            if len(argv) != 5:
                print(
                    "usage: validate_antismash_outputs.py full <gbk> <json> <zip>",
                    file=sys.stderr,
                )
                return 2
            records, members = validate_full(
                Path(argv[2]), Path(argv[3]), Path(argv[4])
            )
            print(
                f"valid antiSMASH outputs: {records} record(s), "
                f"{members} zip member(s)"
            )
        else:
            print(f"unknown mode: {mode}", file=sys.stderr)
            return 2
    except Exception as exc:  # noqa: BLE001 - surface every validation failure
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
