import json
import logging
import os
import shutil
import sys
import tempfile
from pathlib import Path

from alive_progress import alive_bar
from Bio import SeqIO

log_format = "%(levelname)-8s %(asctime)s   %(message)s"
date_format = "%d/%m %H:%M:%S"
logging.basicConfig(format=log_format, datefmt=date_format, level=logging.DEBUG)


def _atomic_write_json(path, payload):
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{target.name}.tmp.", dir=str(target.parent)
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=4)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, target)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _record_output_name(filename, record_id, original_id, used_names):
    """Pick a collision-free output filename for a GenBank record."""
    candidate = filename.replace(record_id, original_id)
    if candidate in used_names:
        suffix = Path(candidate).suffix
        stem = Path(candidate).stem
        tag = (record_id or "record").replace(os.sep, "_")
        base = f"{stem}__{tag}"
        candidate = f"{base}{suffix}"
        counter = 2
        while candidate in used_names:
            candidate = f"{base}_{counter}{suffix}"
            counter += 1
    return candidate


def _append_record_log(change_log, filename, record_log):
    """Accumulate every record's log instead of overwriting the last one."""
    existing = change_log.get(filename)
    if existing is None:
        change_log[filename] = record_log
    elif isinstance(existing, list):
        existing.append(record_log)
    else:
        change_log[filename] = [existing, record_log]


def generate_symlink(selected_bgcs, genome_id, output_dir, recorded_output_dir=None):
    """
    Given an antiSMASH region GenBank, generate one link/file per record and
    return a change log preserving every record (single-record logs keep the
    upstream ``{filename: record_log}`` shape for compatibility).

    Parameters:
    selected_bgcs (str): Path to the selected BGC GenBank.
    genome_id (str): ID of the genome.
    output_dir (str): Path to the output directory where links are created.
    recorded_output_dir (str, optional): Final destination recorded in
        ``symlink_path`` when the caller stages into a temporary directory and
        moves it afterwards (defaults to ``output_dir``).

    Returns:
    dict: A dictionary containing the change log.
    """
    outpath = Path(output_dir) / genome_id
    record_root = (
        Path(recorded_output_dir) if recorded_output_dir is not None else Path(output_dir)
    )
    record_outpath = record_root / genome_id
    outpath.mkdir(parents=True, exist_ok=True)
    change_log = {}
    gbk = Path(selected_bgcs)
    filename = gbk.name
    used_names = set()
    record_count = 0
    logging.info(f"{genome_id} - Parsing file: {gbk.name}")
    region = SeqIO.parse(str(gbk), "genbank")
    for record in region:
        record_count += 1
        if "structured_comment" in record.annotations:
            try:
                original_id = record.annotations["structured_comment"][
                    "antiSMASH-Data"
                ]["Original ID"].split()[0]
            except KeyError:
                original_id = record.id
                logging.warning(
                    f" - Found shortened record.id: {record.id} <- {original_id}."
                )
        else:
            raise ValueError(f"No Structured Comments in record: {gbk.name}")

        if (":" in str(record.description)) or (":" in original_id):
            logging.warning(
                f" - Illegal character ':' found in genbank description, removing: {record.description}"
            )
            record.description = record.description.replace(":", "")
            original_id = original_id.replace(":", "")

            # Rename antiSMASH comment
            if "structured_comment" in record.annotations:
                if (
                    "Original ID"
                    in record.annotations["structured_comment"]["antiSMASH-Data"]
                ):
                    record.annotations["structured_comment"]["antiSMASH-Data"][
                        "Original ID"
                    ] = original_id

            new_filename = _record_output_name(
                filename, record.id, original_id, used_names
            )
            link = outpath / new_filename
            if link.is_symlink() or link.exists():
                if link.is_dir() and not link.is_symlink():
                    shutil.rmtree(link)
                else:
                    link.unlink()
            with open(link, "w", encoding="utf-8") as output_handle:
                SeqIO.write(record, output_handle, "genbank")
        else:
            new_filename = _record_output_name(
                filename, record.id, original_id, used_names
            )
            target_path = Path.cwd() / gbk  # target for symlink
            link = outpath / new_filename
            logging.info(f" - Generating symlink: {link}")
            if link.is_symlink() or link.exists():
                logging.warning(
                    f" - Previous symlink exist, updating target: {link} -> {target_path}"
                )
                if link.is_dir() and not link.is_symlink():
                    shutil.rmtree(link)
                else:
                    link.unlink()
            link.symlink_to(target_path)

            # Assert that the symlink was correctly generated
            assert link.is_symlink(), f" - Failed to create symlink: {link}"
            assert (
                link.resolve() == target_path.resolve()
            ), f" - Symlink {link} does not point to the correct target: {target_path}"

        used_names.add(new_filename)
        record_log = {
            "record_id": record.id,
            "original_id": original_id,
            "target_path": str(gbk),
            "symlink_path": str(record_outpath / new_filename),
        }
        _append_record_log(change_log, filename, record_log)
    if record_count == 0:
        raise ValueError(f"GenBank file contains no records: {gbk}")
    return change_log


def _load_input_paths(input_file, input_dir):
    original_input_dir = Path(input_dir)
    with open(input_file, "r", encoding="utf-8") as file:
        raw_paths = [line.strip() for line in file.read().splitlines()]
    paths = []
    seen = set()
    for raw in raw_paths:
        if not raw:
            continue
        candidate = Path(raw)
        if not candidate.is_absolute():
            candidate = original_input_dir / candidate
        key = str(candidate)
        if key in seen:
            continue
        seen.add(key)
        if not candidate.is_file():
            raise FileNotFoundError(f"Input file does not exist: {candidate}")
        paths.append(candidate)
    if not paths:
        raise ValueError(f"Input list is empty: {input_file}")
    return paths


def _reset_output_dir(output_dir, genome_ids):
    output_root = Path(output_dir)
    resolved = output_root.resolve() if output_root.exists() else None
    if resolved in (Path("/"), Path.cwd().resolve()):
        raise ValueError(f"Refusing to clear unsafe output directory: {output_dir}")
    output_root.mkdir(parents=True, exist_ok=True)
    for child in sorted(output_root.iterdir()):
        if child.name in genome_ids:
            continue
        if child.is_dir() and not child.is_symlink():
            shutil.rmtree(child)
        else:
            child.unlink()


def bgc_downstream_prep(input_file, output_dir, input_dir=".", final_output_dir=None):
    """
    Prepare one directory per configured genome, with exact genome matching,
    no stale links, and per-record change logs written atomically.

    Parameters:
    input_file (str): Path to the input list file.
    output_dir (str): Path to the output directory (staging dir allowed).
    input_dir (str, optional): Base directory for relative input paths.
    final_output_dir (str, optional): Final destination after the caller's
        staging move; recorded as ``symlink_path`` in change logs so published
        paths point at the installed links rather than the removed staging dir
        (defaults to ``output_dir`` for direct callers).

    Returns:
    dict: The change logs keyed by genome id.
    """
    logging.info(f"Reading input file: {input_file} from {input_dir}")
    recorded_output_dir = (
        final_output_dir if final_output_dir is not None else output_dir
    )
    file_paths = _load_input_paths(input_file, input_dir)
    change_log_containers = []
    input_dirs = sorted({path.parent for path in file_paths}, key=lambda p: str(p))
    genome_ids = {path.name for path in input_dirs}

    # Validate every genome directory before touching the output tree, so an
    # incomplete input set cannot leave a partially refreshed output behind.
    validated = []
    for path in input_dirs:
        if not path.is_dir():
            raise FileNotFoundError(f"No such file or directory: {path}")
        genome_id = path.name
        json_path = path / f"{genome_id}.json"
        if not json_path.is_file():
            raise FileNotFoundError(
                f"Incomplete antiSMASH results for {genome_id}: missing {json_path}"
            )
        # Exact identifier selection: only files whose parent directory is
        # exactly this genome directory belong to the genome (so S1 never
        # matches S10).
        genbanks_list = sorted(
            [g for g in file_paths if g.parent == path],
            key=lambda item: item.name,
        )
        if not genbanks_list:
            raise FileNotFoundError(
                f"No GenBank inputs selected for genome directory: {path}"
            )
        validated.append((path, genome_id, genbanks_list))

    _reset_output_dir(output_dir, genome_ids)

    with alive_bar(len(validated), title="Downstream prepping genomes:") as bar:
        for num, (path, genome_id, genbanks_list) in enumerate(validated):
            logging.info(
                f"{num} - Processing {path.name}: Reading input directory: {path}"
            )
            outpath = Path(output_dir) / genome_id
            if outpath.is_dir() and not outpath.is_symlink():
                shutil.rmtree(outpath)
            elif outpath.exists() or outpath.is_symlink():
                outpath.unlink()
            outpath.mkdir(parents=True, exist_ok=True)
            gbk_ctr = 0
            for selected_bgcs in genbanks_list:
                region_change_log = generate_symlink(
                    selected_bgcs, genome_id, output_dir, recorded_output_dir
                )
                change_log_containers.append(
                    {"genome_id": genome_id, "value": region_change_log}
                )
                gbk_ctr += 1
            logging.debug(
                f"Finished creating {gbk_ctr}/{len(genbanks_list)} symlinks for {genome_id}\n"
            )
            bar()

    logging.info("Writing change logs...")
    change_logs = {}
    for container in change_log_containers:
        genome_id = container["genome_id"]
        change_log = change_logs.setdefault(genome_id, {})
        for entry_name, entry_value in container["value"].items():
            if entry_name in change_log:
                existing = change_log[entry_name]
                if isinstance(existing, list):
                    if isinstance(entry_value, list):
                        existing.extend(entry_value)
                    else:
                        existing.append(entry_value)
                elif isinstance(entry_value, list):
                    change_log[entry_name] = [existing] + entry_value
                else:
                    change_log[entry_name] = [existing, entry_value]
            else:
                change_log[entry_name] = entry_value

    with alive_bar(len(change_logs), title="Writing changelogs:") as bar:
        for genome_id in sorted(change_logs):
            outpath = Path(output_dir) / genome_id
            _atomic_write_json(
                outpath / f"{genome_id}-change_log.json",
                {genome_id: change_logs[genome_id]},
            )
            logging.info(f"{genome_id}: Job done!\n")
            bar()
    return change_logs


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_file")
    parser.add_argument("output_dir")
    parser.add_argument(
        "final_output_dir",
        nargs="?",
        default=None,
        help="final destination recorded in change-log symlink_path values",
    )
    cli = parser.parse_args()
    bgc_downstream_prep(
        cli.input_file, cli.output_dir, final_output_dir=cli.final_output_dir
    )
