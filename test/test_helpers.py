import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import REPO, python_bin

SCRIPT_DIR = REPO / "scripts"


def run_script(*args, check=False):
    proc = subprocess.run(
        [python_bin(), *map(str, args)],
        capture_output=True,
        text=True,
        timeout=60,
    )
    if check and proc.returncode != 0:
        raise AssertionError(
            f"script failed rc={proc.returncode}: {args}\n"
            f"stdout={proc.stdout}\nstderr={proc.stderr}"
        )
    return proc


class EnvPinAuditTests(unittest.TestCase):
    def test_all_direct_dependencies_are_exactly_pinned(self):
        unpinned = []
        for env_path in sorted((REPO / "envs").glob("*.yaml")):
            if env_path.name.startswith("._"):
                continue  # macOS AppleDouble metadata, not an env spec
            in_deps = False
            in_pip = False
            pip_indent = None
            for raw in env_path.read_text(encoding="utf-8").splitlines():
                line = raw.rstrip()
                strip = line.lstrip()
                if not strip or strip.startswith("#"):
                    continue
                indent = len(line) - len(strip)
                if not strip.startswith("- ") and ":" in strip:
                    in_deps = strip.split(":", 1)[0] == "dependencies"
                    continue
                if not in_deps:
                    continue
                if pip_indent is not None and strip.startswith("- ") and indent <= pip_indent:
                    pip_indent = None
                    in_pip = False
                if strip.startswith("- pip:"):
                    in_pip = True
                    pip_indent = indent
                    continue
                if not strip.startswith("- "):
                    continue
                spec = strip[2:].strip()
                is_pip = in_pip and indent > pip_indent
                if is_pip:
                    if spec.startswith("git+"):
                        if "@" not in spec.split("git+", 1)[1]:
                            unpinned.append((env_path.name, spec))
                        continue
                    if not re.match(r"^[A-Za-z0-9_.-]+==[A-Za-z0-9_.+-]+$", spec):
                        unpinned.append((env_path.name, spec))
                else:
                    body = spec.split("::")[-1]
                    if not re.match(
                        r"^[A-Za-z0-9_.-]+={1,2}[0-9][A-Za-z0-9_.+!-]*(=[A-Za-z0-9_.+!-]+)?$",
                        body,
                    ):
                        unpinned.append((env_path.name, spec))
        self.assertEqual(unpinned, [], f"unpinned direct env specs: {unpinned}")


class RegisterDatasetTests(unittest.TestCase):
    def test_register_is_idempotent_dedupes_and_preserves_other_projects(self):
        with tempfile.TemporaryDirectory() as tmp:
            registry = Path(tmp) / "datasets.tsv"
            registry.write_text(
                "# Dataset name\tPath to folder\tPath to taxonomy\tDescription\n"
                "other_antismash_6.0\tother_antismash_6.0\ttaxonomy/other.tsv\tother\n"
                "genomes_antismash_7.1.0\told\told.tsv\told\n"
                "genomes_antismash_7.1.0\told2\told2.tsv\told2\n"
            )
            args = (
                str(SCRIPT_DIR / "register_bgc_dataset.py"),
                str(registry),
                "genomes_antismash_7.1.0",
                "genomes_antismash_7.1.0",
                "taxonomy/taxonomy_genomes_antismash_7.1.0.tsv",
                "genomes",
            )
            run_script(*args, check=True)
            run_script(*args, check=True)
            lines = registry.read_text().splitlines()
            self.assertEqual(len(lines), 3)
            self.assertEqual(
                lines[0],
                "# Dataset name\tPath to folder\tPath to taxonomy\tDescription",
            )
            self.assertIn(
                "other_antismash_6.0\tother_antismash_6.0\ttaxonomy/other.tsv\tother",
                lines,
            )
            matches = [line for line in lines if line.startswith("genomes_antismash_7.1.0\t")]
            self.assertEqual(len(matches), 1)
            self.assertIn("taxonomy/taxonomy_genomes_antismash_7.1.0.tsv", matches[0])
            leftovers = list(Path(tmp).glob("*.tmp.*"))
            self.assertEqual(leftovers, [])

    def test_register_rejects_malformed_registry_and_bad_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            registry = Path(tmp) / "datasets.tsv"
            registry.write_text("bad header\n")
            proc = run_script(
                SCRIPT_DIR / "register_bgc_dataset.py",
                registry,
                "d",
                "f",
                "t",
                "desc",
            )
            self.assertNotEqual(proc.returncode, 0)
            registry.write_text("")
            proc = run_script(
                SCRIPT_DIR / "register_bgc_dataset.py",
                registry,
                "bad\tname",
                "f",
                "t",
                "desc",
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertEqual(registry.read_text(), "")


class AntismashValidatorTests(unittest.TestCase):
    def _write_valid(self, root):
        gbk = Path(root) / "S1.gbk"
        gbk.write_text("LOCUS       S1 10 bp DNA linear UNK 01-JAN-1980\n//\n")
        js = Path(root) / "S1.json"
        js.write_text(json.dumps({"records": [{"id": "CM002275", "areas": [], "features": [{"type": "source"}]}]}))
        zp = Path(root) / "S1.zip"
        with zipfile.ZipFile(zp, "w") as handle:
            handle.writestr("S1.gbk", "x")
        return gbk, js, zp

    def test_full_validation_success_and_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            gbk, js, zp = self._write_valid(tmp)
            proc = run_script(
                SCRIPT_DIR / "validate_antismash_outputs.py", "full", gbk, js, zp
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("1 record(s)", proc.stdout)

            bad_js = Path(tmp) / "bad.json"
            bad_js.write_text('{"records": []}')
            proc = run_script(
                SCRIPT_DIR / "validate_antismash_outputs.py", "full", gbk, bad_js, zp
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no records", proc.stderr)

            bad_areas = Path(tmp) / "bad_areas.json"
            bad_areas.write_text('{"records": [{"id": "X", "areas": "not-a-list"}]}')
            proc = run_script(
                SCRIPT_DIR / "validate_antismash_outputs.py",
                "full",
                gbk,
                bad_areas,
                zp,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("non-list areas", proc.stderr)

            empty_gbk = Path(tmp) / "empty.gbk"
            empty_gbk.write_text("")
            proc = run_script(
                SCRIPT_DIR / "validate_antismash_outputs.py", "full", empty_gbk, js, zp
            )
            self.assertNotEqual(proc.returncode, 0)

            bad_zip = Path(tmp) / "bad.zip"
            bad_zip.write_text("not a zip")
            proc = run_script(
                SCRIPT_DIR / "validate_antismash_outputs.py", "full", gbk, js, bad_zip
            )
            self.assertNotEqual(proc.returncode, 0)

    def test_json_only_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, js, _ = self._write_valid(tmp)
            self.assertEqual(
                run_script(
                    SCRIPT_DIR / "validate_antismash_outputs.py", "json", js
                ).returncode,
                0,
            )
            bad = Path(tmp) / "broken.json"
            bad.write_text("{not-json")
            self.assertNotEqual(
                run_script(
                    SCRIPT_DIR / "validate_antismash_outputs.py", "json", bad
                ).returncode,
                0,
            )


class _TableHandler(BaseHTTPRequestHandler):
    payload = b""
    delay = 0.0
    table_requests = 0
    status = 200
    lock = threading.Lock()

    def do_GET(self):
        if self.path.endswith("table.tsv.gz"):
            with self.lock:
                type(self).table_requests += 1
            if self.delay:
                time.sleep(self.delay)
            if self.status != 200:
                self.send_response(self.status)
                self.end_headers()
                self.wfile.write(b"error")
                return
            self.send_response(200)
            self.send_header("Content-Type", "application/gzip")
            self.send_header("Content-Length", str(len(self.payload)))
            self.end_headers()
            self.wfile.write(self.payload)
        else:
            # GTDB API calls fail with non-JSON content so gtdb_prep.py
            # takes the table fallback path.
            self.send_response(503)
            self.send_header("Content-Type", "text/html")
            self.end_headers()
            self.wfile.write(b"<html>unavailable</html>")

    def log_message(self, format, *args):
        return


class GtdbDownloadTests(unittest.TestCase):
    def _start_server(self, payload, delay=0.0, status=200):
        handler = type(
            "Handler",
            (_TableHandler,),
            {
                "payload": payload,
                "delay": delay,
                "table_requests": 0,
                "status": status,
                "lock": threading.Lock(),
            },
        )
        server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(server.shutdown)
        self.addCleanup(server.server_close)
        return server, handler

    def _table_payload(self, rows=2):
        text = "accession\tgtdb_taxonomy\tgenome_size\n"
        for i in range(rows):
            text += f"RS_GCF_{i:09d}.1\td__Bacteria;p__Test;c__Test\t{i + 1000}\n"
        return gzip.compress(text.encode())

    def _script(self):
        return SCRIPT_DIR / "download_gtdb_table.py"

    def test_concurrent_downloads_are_serialized_and_atomic(self):
        server, handler = self._start_server(self._table_payload(rows=3), delay=0.5)
        with tempfile.TemporaryDirectory() as tmp:
            gz = Path(tmp) / "bac120.tsv.gz"
            tsv = Path(tmp) / "bac120.tsv"
            url = f"http://127.0.0.1:{server.server_port}/table.tsv.gz"
            procs = [
                subprocess.Popen(
                    [python_bin(), str(self._script()), url, str(gz), str(tsv)],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                for _ in range(2)
            ]
            results = [p.communicate(timeout=30) for p in procs]
            self.assertEqual([p.returncode for p in procs], [0, 0], results)
            self.assertEqual(handler.table_requests, 1)
            self.assertTrue(tsv.is_file())
            lines = tsv.read_text().splitlines()
            self.assertEqual(len(lines), 4)  # header + 3 rows
            self.assertTrue(gz.is_file() and gz.stat().st_size > 0)
            self.assertEqual(list(Path(tmp).glob("*.part.*")), [])

            # Cached archive is reused without a network request when the
            # extracted table is removed.
            tsv.unlink()
            run_script(self._script(), url, gz, tsv, check=True)
            self.assertTrue(tsv.is_file())
            self.assertEqual(len(tsv.read_text().splitlines()), 4)
            self.assertEqual(handler.table_requests, 1)

            # A corrupt extracted table is replaced from the valid cache.
            tsv.write_text("corrupt\n")
            run_script(self._script(), url, gz, tsv, check=True)
            self.assertEqual(len(tsv.read_text().splitlines()), 4)
            self.assertEqual(handler.table_requests, 1)

    def test_failed_download_leaves_no_partial_or_stale_table(self):
        server, handler = self._start_server(self._table_payload(rows=2), status=404)
        with tempfile.TemporaryDirectory() as tmp:
            gz = Path(tmp) / "bac120.tsv.gz"
            tsv = Path(tmp) / "bac120.tsv"
            tsv.write_text("stale\n")
            stale_part = Path(tmp) / f"{tsv.name}.part.999.deadbeef"
            stale_part.write_text("partial")
            url = f"http://127.0.0.1:{server.server_port}/table.tsv.gz"
            proc = run_script(self._script(), url, gz, tsv)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(tsv.exists())
            self.assertFalse(gz.exists())
            self.assertEqual(list(Path(tmp).glob("*.part.*")), [])
            self.assertEqual(handler.table_requests, 1)

    def test_malformed_payload_fails_closed(self):
        server, _ = self._start_server(gzip.compress(b"not_a_gtdb_table\n"))
        with tempfile.TemporaryDirectory() as tmp:
            gz = Path(tmp) / "bac120.tsv.gz"
            tsv = Path(tmp) / "bac120.tsv"
            url = f"http://127.0.0.1:{server.server_port}/table.tsv.gz"
            proc = run_script(self._script(), url, gz, tsv)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(tsv.exists())
            self.assertFalse(gz.exists())
            self.assertEqual(list(Path(tmp).glob("*.part.*")), [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
