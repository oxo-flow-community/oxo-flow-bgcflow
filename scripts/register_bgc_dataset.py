#!/usr/bin/env python3
"""Idempotently register a BGC dataset row in the shared datasets.tsv.

The registry is shared across projects, but each project/antiSMASH-version
dataset must appear exactly once. This script is serialized with an exclusive
lock, replaces rows keyed by the dataset name, collapses legacy duplicate
rows, and publishes the result atomically.

Usage:
    register_bgc_dataset.py <registry> <dataset> <folder> <taxonomy> <description>
"""

import fcntl
import os
import sys
import tempfile
from collections import OrderedDict
from pathlib import Path

HEADER = "# Dataset name\tPath to folder\tPath to taxonomy\tDescription"


def _validate_field(label: str, value: str) -> str:
    if not value or "\t" in value or "\n" in value or "\r" in value:
        raise ValueError(f"invalid {label}: {value!r}")
    return value


def register_dataset(
    registry_path, dataset_name, folder, taxonomy, description
) -> int:
    dataset_name = _validate_field("dataset name", dataset_name)
    folder = _validate_field("folder", folder)
    taxonomy = _validate_field("taxonomy path", taxonomy)
    description = _validate_field("description", description)

    registry = Path(registry_path)
    registry.parent.mkdir(parents=True, exist_ok=True)
    lock_path = registry.with_name(f".{registry.name}.lock")

    new_row = "\t".join([dataset_name, folder, taxonomy, description])

    with lock_path.open("a+") as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            rows = OrderedDict()
            if registry.is_file() and registry.stat().st_size > 0:
                with registry.open("r", encoding="utf-8") as handle:
                    for line_no, raw in enumerate(handle, start=1):
                        line = raw.rstrip("\n\r")
                        if not line.strip():
                            continue
                        if line.startswith("#"):
                            if not line.startswith("# Dataset name"):
                                raise ValueError(
                                    f"unexpected comment in {registry}:"
                                    f"{line_no}: {line}"
                                )
                            continue
                        fields = line.split("\t")
                        if len(fields) != 4:
                            raise ValueError(
                                f"malformed registry row in {registry}:"
                                f"{line_no}: expected 4 tab fields, got "
                                f"{len(fields)}"
                            )
                        # Collapse legacy duplicates (last value wins, first
                        # position retained) while replacing this dataset key.
                        rows[fields[0]] = line
            rows[dataset_name] = new_row

            content = [HEADER]
            content.extend(rows.values())
            fd, tmp_name = tempfile.mkstemp(
                prefix=f".{registry.name}.tmp.", dir=str(registry.parent)
            )
            try:
                with os.fdopen(fd, "w", encoding="utf-8") as handle:
                    handle.write("\n".join(content) + "\n")
                    handle.flush()
                    os.fsync(handle.fileno())
                os.replace(tmp_name, registry)
            except BaseException:
                try:
                    os.unlink(tmp_name)
                except OSError:
                    pass
                raise
            return len(rows)
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


def main(argv: list) -> int:
    if len(argv) != 6:
        print(
            "usage: register_bgc_dataset.py <registry> <dataset> <folder> "
            "<taxonomy> <description>",
            file=sys.stderr,
        )
        return 2
    try:
        rows = register_dataset(argv[1], argv[2], argv[3], argv[4], argv[5])
        print(f"registered {argv[2]} in {argv[1]} ({rows} data row(s))")
        return 0
    except Exception as exc:  # noqa: BLE001 - fail closed with diagnostics
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
