#!/usr/bin/env python3
"""Download and stage the GTDB metadata fallback table safely.

All per-sample gtdb_prep rules may fall back to the same metadata table. This
script serializes that fallback with an exclusive file lock, downloads into a
process-private temporary file, validates the gzip stream and extracted TSV,
and atomically renames the result into place. Concurrent samples therefore
never observe a partial or half-extracted table.

Usage:
    download_gtdb_table.py <url> <gz_path> <tsv_path>
"""

import fcntl
import gzip
import os
import shutil
import sys
import urllib.request
import uuid
from pathlib import Path


def _valid_table(path: Path) -> bool:
    """Return True if the TSV looks complete and usable."""
    try:
        if not path.is_file() or path.stat().st_size == 0:
            return False
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            header = handle.readline().rstrip("\n\r")
            if not header:
                return False
            fields = header.split("\t")
            if fields[0] != "accession" or len(fields) < 2:
                return False
            row = handle.readline()
            return bool(row.strip())
    except OSError:
        return False


def _extract_valid_gz(gz_path: Path, tsv_path: Path) -> bool:
    """Decompress gz_path into tsv_path and validate; return success."""
    tmp_tsv = tsv_path.with_name(
        f"{tsv_path.name}.part.{os.getpid()}.{uuid.uuid4().hex[:8]}"
    )
    try:
        with gzip.open(gz_path, "rb") as gz_handle, tmp_tsv.open("wb") as out:
            shutil.copyfileobj(gz_handle, out)
        if not _valid_table(tmp_tsv):
            raise ValueError("extracted GTDB table is empty or malformed")
        os.replace(tmp_tsv, tsv_path)
        return True
    except Exception:
        try:
            tmp_tsv.unlink()
        except OSError:
            pass
        return False


def _cleanup_partials(directory: Path, stem_prefixes: tuple) -> None:
    if not directory.is_dir():
        return
    for child in directory.iterdir():
        name = child.name
        if any(
            name.startswith(prefix) and ".part." in name
            for prefix in stem_prefixes
        ):
            try:
                child.unlink()
            except OSError:
                pass


def download_table(url: str, gz_path, tsv_path) -> int:
    gz = Path(gz_path)
    tsv = Path(tsv_path)
    lock_dir = tsv.parent
    lock_dir.mkdir(parents=True, exist_ok=True)
    gz.parent.mkdir(parents=True, exist_ok=True)
    lock_path = lock_dir / f".{tsv.name}.lock"

    with lock_path.open("a+") as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            _cleanup_partials(tsv.parent, (tsv.name, gz.name))
            if _valid_table(tsv):
                print(f"GTDB table already staged: {tsv}")
                return 0

            # An old truncated table must never be reused.
            if tsv.exists():
                tsv.unlink()

            # Reuse a valid cached archive without hitting the network.
            if gz.is_file() and gz.stat().st_size > 0:
                if _extract_valid_gz(gz, tsv):
                    print(f"Re-extracted GTDB table from cached archive: {gz}")
                    return 0
                print(f"Discarding invalid cached archive: {gz}", file=sys.stderr)
                gz.unlink()

            suffix = f"{os.getpid()}.{uuid.uuid4().hex[:8]}"
            tmp_gz = gz.with_name(f"{gz.name}.part.{suffix}")
            tmp_tsv = tsv.with_name(f"{tsv.name}.part.{suffix}")
            try:
                with urllib.request.urlopen(url) as response, tmp_gz.open(
                    "wb"
                ) as out:
                    shutil.copyfileobj(response, out)
                if tmp_gz.stat().st_size == 0:
                    raise ValueError(f"downloaded archive is empty: {url}")
                with gzip.open(tmp_gz, "rb") as gz_handle, tmp_tsv.open(
                    "wb"
                ) as out:
                    shutil.copyfileobj(gz_handle, out)
                if not _valid_table(tmp_tsv):
                    raise ValueError(
                        "downloaded GTDB table is empty or malformed "
                        "(expected accession header and at least one row)"
                    )
                os.replace(tmp_gz, gz)
                os.replace(tmp_tsv, tsv)
                print(f"Downloaded and staged GTDB table: {tsv}")
                return 0
            finally:
                for leftover in (tmp_gz, tmp_tsv):
                    try:
                        leftover.unlink()
                    except OSError:
                        pass
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


def main(argv: list) -> int:
    if len(argv) != 4:
        print(
            "usage: download_gtdb_table.py <url> <gz_path> <tsv_path>",
            file=sys.stderr,
        )
        return 2
    try:
        return download_table(argv[1], argv[2], argv[3])
    except Exception as exc:  # noqa: BLE001 - fail closed with diagnostics
        print(f"ERROR: GTDB table download failed: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
