import gzip
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (
    REPO,
    install_python_wrapper,
    make_workdir,
    python_bin,
    python_has_modules,
    render_command,
    run_rule,
)

SCRIPT_DIR = REPO / "scripts"

HAS_DOWNSTREAM_DEPS = python_has_modules("Bio", "alive_progress", "pandas")
HAS_GTDB_DEPS = python_has_modules("pandas", "requests")

GBK_WRITER = r"""
import json, sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

records = json.load(open(sys.argv[1]))
out = []
for item in records:
    rec = SeqRecord(Seq(item.get("seq", "ACGTACGTACGT")), id=item["id"],
                    description="synthetic region")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["structured_comment"] = {
        "antiSMASH-Data": {"Original ID": item["original"]}
    }
    out.append(rec)
SeqIO.write(out, sys.argv[2], "genbank")
"""


def write_gbk(path, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = path.with_suffix(".json.tmp")
    payload.write_text(json.dumps(records))
    try:
        proc = subprocess.run(
            [python_bin(), "-c", GBK_WRITER, str(payload), str(path)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(proc.stderr)
    finally:
        payload.unlink(missing_ok=True)
    return path


def make_sample_dir(root, sample, region_records=1):
    sample_dir = Path(root) / f"data/interim/antismash/7.1.0/{sample}"
    sample_dir.mkdir(parents=True, exist_ok=True)
    (sample_dir / f"{sample}.json").write_text("{}")
    write_gbk(
        sample_dir / f"{sample}.gbk",
        [{"id": f"{sample}_contig", "original": f"ORIGF_{sample}"}],
    )
    for idx in range(1, region_records + 1):
        write_gbk(
            sample_dir / f"{sample}.region{idx:03d}.gbk",
            [
                {
                    "id": f"{sample}.region{idx:03d}",
                    "original": f"ORIG_{sample}.region{idx:03d}",
                }
            ],
        )
    return sample_dir


def run_script(script, *args):
    return subprocess.run(
        [python_bin(), str(script), *map(str, args)],
        capture_output=True,
        text=True,
        timeout=120,
    )


@unittest.skipUnless(HAS_DOWNSTREAM_DEPS, "requires Bio, alive_progress and pandas")
class DownstreamSelectionScriptTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name).resolve()
        self.root.mkdir(exist_ok=True)
        self.s1 = make_sample_dir(self.root, "S1")
        self.s10 = make_sample_dir(self.root, "S10")
        self.list_file = self.root / "input_list.txt"
        paths = []
        for sample_dir in (self.s1, self.s10):
            paths.extend(sorted(sample_dir.glob("*.gbk")))
        self.list_file.write_text("\n".join(str(p) for p in paths) + "\n")
        self.out = self.root / "out"

    def tearDown(self):
        self.tmp.cleanup()

    def test_exact_genome_matching_no_s1_s10_collision(self):
        proc = run_script(
            SCRIPT_DIR / "bgc_downstream_prep_selection.py",
            self.list_file,
            self.out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        s1_dir = self.out / "S1"
        s10_dir = self.out / "S10"
        self.assertEqual(
            sorted(p.name for p in s1_dir.iterdir()),
            [
                "ORIG_S1.region001.gbk",
                "S1-change_log.json",
                "S1.gbk",
            ],
        )
        self.assertEqual(
            sorted(p.name for p in s10_dir.iterdir()),
            [
                "ORIG_S10.region001.gbk",
                "S10-change_log.json",
                "S10.gbk",
            ],
        )
        s1_targets = {p.resolve() for p in s1_dir.iterdir() if p.is_symlink()}
        self.assertEqual(len(s1_targets), 2)
        for target in s1_targets:
            self.assertEqual(target.parent, self.s1)
        log = json.loads((s1_dir / "S1-change_log.json").read_text())
        self.assertEqual(set(log["S1"].keys()), {"S1.gbk", "S1.region001.gbk"})
        self.assertEqual(len(log["S1"]), 2)

    def test_rerun_clears_stale_links_and_stale_genome_dirs(self):
        proc = run_script(
            SCRIPT_DIR / "bgc_downstream_prep_selection.py",
            self.list_file,
            self.out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        stale_target = self.root / "elsewhere.gbk"
        stale_target.write_text("stale")
        (self.out / "S1/stale.region999.gbk").symlink_to(stale_target)
        (self.out / "SOLD").mkdir()
        (self.out / "SOLD/old.gbk").write_text("old")
        proc = run_script(
            SCRIPT_DIR / "bgc_downstream_prep_selection.py",
            self.list_file,
            self.out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in (self.out / "S1").iterdir()),
            [
                "ORIG_S1.region001.gbk",
                "S1-change_log.json",
                "S1.gbk",
            ],
        )
        self.assertFalse((self.out / "SOLD").exists())
        self.assertEqual(list(self.out.glob(".*.tmp.*")), [])

    def test_multi_record_gbk_preserves_all_records_and_consumer_maps_both(self):
        multi_dir = self.root / "data/interim/antismash/7.1.0/MULTI"
        multi_dir.mkdir(parents=True)
        (multi_dir / "MULTI.json").write_text("{}")
        write_gbk(
            multi_dir / "MULTI.gbk",
            [{"id": "MULTI_contig", "original": "ORIGF_MULTI"}],
        )
        write_gbk(
            multi_dir / "MULTI.region002.gbk",
            [
                {"id": "MULTI.region002a", "original": "ORIG_A"},
                {"id": "MULTI.region002b", "original": "ORIG_B"},
            ],
        )
        list_file = self.root / "multi_list.txt"
        list_file.write_text(
            "\n".join(
                str(p)
                for p in sorted(multi_dir.glob("*.gbk"))
            )
            + "\n"
        )
        out = self.root / "multi_out"
        proc = run_script(
            SCRIPT_DIR / "bgc_downstream_prep_selection.py", list_file, out
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        multi_out = out / "MULTI"
        self.assertEqual(len(list(multi_out.iterdir())), 4)
        change_log_path = multi_out / "MULTI-change_log.json"
        change_log = json.loads(change_log_path.read_text())
        entries = change_log["MULTI"]["MULTI.region002.gbk"]
        self.assertIsInstance(entries, list)
        self.assertEqual(len(entries), 2)
        self.assertEqual(
            {e["record_id"] for e in entries},
            {"MULTI.region002a", "MULTI.region002b"},
        )
        self.assertNotEqual(entries[0]["symlink_path"], entries[1]["symlink_path"])
        for entry in entries:
            self.assertTrue(Path(entry["symlink_path"]).is_symlink())
            self.assertTrue(Path(entry["symlink_path"]).exists())

        overview = self.root / "MULTI_bgc_overview.json"
        overview.write_text(
            json.dumps(
                {
                    "MULTI.region002a.region001": {"product": ["a"]},
                    "MULTI.region002b.region001": {"product": ["b"]},
                }
            )
        )
        code = (
            "import json,sys; sys.path.insert(0, sys.argv[1]); "
            "from get_antismash_overview_gather import correct_bgc_id_overview; "
            "print(json.dumps(correct_bgc_id_overview(sys.argv[2], sys.argv[3], 'MULTI')))"
        )
        proc = subprocess.run(
            [
                python_bin(),
                "-c",
                code,
                str(SCRIPT_DIR),
                str(overview),
                str(change_log_path),
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        corrected = json.loads(proc.stdout)
        self.assertEqual(len(corrected), 2)
        self.assertEqual(proc.stdout.count("ORIG_A"), 1)
        self.assertEqual(proc.stdout.count("ORIG_B"), 1)

    def test_missing_json_fails_before_writing_outputs(self):
        bad_dir = self.root / "data/interim/antismash/7.1.0/BAD"
        bad_dir.mkdir(parents=True)
        write_gbk(bad_dir / "BAD.gbk", [{"id": "B", "original": "OB"}])
        list_file = self.root / "bad_list.txt"
        list_file.write_text(str(bad_dir / "BAD.gbk") + "\n")
        out = self.root / "bad_out"
        proc = run_script(
            SCRIPT_DIR / "bgc_downstream_prep_selection.py", list_file, out
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


@unittest.skipUnless(HAS_DOWNSTREAM_DEPS, "requires Bio, alive_progress and pandas")
class DownstreamRuleShellTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        install_python_wrapper(self.work)
        # Default workflow config has S1/S2; S10 is an unconfigured stale dir.
        for sample in ("S1", "S2"):
            make_sample_dir(self.work, sample)
        make_sample_dir(self.work, "S10")
        tables = self.work / "data/processed/genomes/tables"
        tables.mkdir(parents=True)
        (tables / "df_gtdb_meta.csv").write_text(
            "genome_id,gtdb_taxonomy\nS1,d__Bacteria;p__Test\nS2,d__Bacteria;p__Test\n"
        )
        registry = self.work / "data/interim/bgcs/datasets.tsv"
        registry.parent.mkdir(parents=True)
        registry.write_text(
            "# Dataset name\tPath to folder\tPath to taxonomy\tDescription\n"
            "other_antismash_6.0\tother_antismash_6.0\ttaxonomy/other.tsv\tother\n"
            "genomes_antismash_7.1.0\told\told.tsv\told\n"
            "genomes_antismash_7.1.0\told2\told2.tsv\told2\n"
        )
        stale_ver = self.work / "data/interim/bgcs/genomes/7.1.0"
        (stale_ver / "OLD").mkdir(parents=True)
        (stale_ver / "OLD/old.gbk").write_text("old")
        (stale_ver / "input_list.txt").write_text("duplicate\n" * 9)
        self.cmd, _ = render_command("downstream_bgc_prep")
        self.input_list = stale_ver / "input_list.txt"
        self.tax = (
            self.work
            / "data/interim/bgcs/taxonomy/taxonomy_genomes_antismash_7.1.0.tsv"
        )
        self.map_csv = (
            self.work / "data/interim/bgcs/genomes/genomes_antismash_7.1.0.csv"
        )
        self.registry = registry

    def tearDown(self):
        self.tmp.cleanup()

    def test_prep_is_idempotent_restricts_samples_and_dedupes_registry(self):
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = self.input_list.read_text().splitlines()
        self.assertEqual(len(lines), 4)
        self.assertEqual(len(set(lines)), 4)
        self.assertEqual(lines, sorted(lines))
        self.assertEqual(
            lines,
            [
                "data/interim/antismash/7.1.0/S1/S1.gbk",
                "data/interim/antismash/7.1.0/S1/S1.region001.gbk",
                "data/interim/antismash/7.1.0/S2/S2.gbk",
                "data/interim/antismash/7.1.0/S2/S2.region001.gbk",
            ],
        )
        self.assertFalse(any("S10" in line for line in lines))
        ver_dir = self.work / "data/interim/bgcs/genomes/7.1.0"
        self.assertEqual(
            sorted(p.name for p in ver_dir.iterdir()),
            ["S1", "S2", "input_list.txt"],
        )
        self.assertEqual(len(list((ver_dir / "S1").iterdir())), 3)
        self.assertEqual(len(list((ver_dir / "S2").iterdir())), 3)

        tax_lines = self.tax.read_text().splitlines()
        self.assertEqual(len(tax_lines), 3)  # header + 2 genomes
        map_lines = self.map_csv.read_text().splitlines()
        self.assertEqual(map_lines[0], "bgc_id,genome_id")
        self.assertEqual(len(map_lines), 3)  # header + 2 region rows
        self.assertEqual(
            {line.split(",")[1] for line in map_lines[1:]}, {"S1", "S2"}
        )
        reg_lines = self.registry.read_text().splitlines()
        self.assertEqual(len(reg_lines), 3)
        self.assertEqual(
            sum(line.startswith("genomes_antismash_7.1.0\t") for line in reg_lines),
            1,
        )
        self.assertIn(
            "other_antismash_6.0\tother_antismash_6.0\ttaxonomy/other.tsv\tother",
            reg_lines,
        )
        self.assertEqual(
            list((self.work / "data/interim/bgcs/genomes").glob(".*.staging.*")),
            [],
        )
        self.assertEqual(list(self.work.glob("data/interim/bgcs/genomes/.*.txt")), [])

        # Second run must produce identical counts and no duplicate rows.
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(self.input_list.read_text().splitlines()), 4)
        self.assertEqual(len(self.registry.read_text().splitlines()), 3)
        self.assertEqual(len(self.tax.read_text().splitlines()), 3)
        self.assertEqual(len(self.map_csv.read_text().splitlines()), 3)
        self.assertEqual(len(list((ver_dir / "S1").iterdir())), 3)

    def test_zero_region_antismash_outputs_flow_through_downstream_prep(self):
        for sample in ("S1", "S2"):
            sample_dir = self.work / f"data/interim/antismash/7.1.0/{sample}"
            (sample_dir / f"{sample}.region001.gbk").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = self.input_list.read_text().splitlines()
        self.assertEqual(
            lines,
            [
                "data/interim/antismash/7.1.0/S1/S1.gbk",
                "data/interim/antismash/7.1.0/S2/S2.gbk",
            ],
        )
        ver_dir = self.work / "data/interim/bgcs/genomes/7.1.0"
        self.assertEqual(
            sorted(p.name for p in ver_dir.iterdir()),
            ["S1", "S2", "input_list.txt"],
        )
        for sample in ("S1", "S2"):
            self.assertEqual(
                sorted(p.name for p in (ver_dir / sample).iterdir()),
                [f"{sample}-change_log.json", f"{sample}.gbk"],
            )
        # Zero regions: mapping has only the header, taxonomy still has rows.
        self.assertEqual(self.map_csv.read_text().splitlines(), ["bgc_id,genome_id"])
        self.assertEqual(len(self.tax.read_text().splitlines()), 3)
        self.assertEqual(len(self.registry.read_text().splitlines()), 3)

    def test_failure_after_clearing_removes_declared_outputs(self):
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        (self.work / "data/interim/antismash/7.1.0/S2/S2.json").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / "data/interim/bgcs/genomes/7.1.0").exists())
        self.assertFalse(self.tax.exists())
        self.assertFalse(self.map_csv.exists())
        self.assertEqual(
            list((self.work / "data/interim/bgcs/genomes").glob(".*.staging.*")),
            [],
        )


class _GtdbHandler(BaseHTTPRequestHandler):
    payload = b""
    delay = 0.0
    table_requests = 0
    lock = threading.Lock()

    def do_GET(self):
        if self.path.endswith("table.tsv.gz"):
            with self.lock:
                type(self).table_requests += 1
            if self.delay:
                time.sleep(self.delay)
            self.send_response(200)
            self.send_header("Content-Type", "application/gzip")
            self.send_header("Content-Length", str(len(self.payload)))
            self.end_headers()
            self.wfile.write(self.payload)
        else:
            self.send_response(503)
            self.send_header("Content-Type", "text/html")
            self.end_headers()
            self.wfile.write(b"<html>unavailable</html>")

    def log_message(self, format, *args):
        return


@unittest.skipUnless(HAS_GTDB_DEPS, "requires pandas and requests")
class GtdbRuleShellTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        install_python_wrapper(self.work)

    def tearDown(self):
        self.tmp.cleanup()

    def _start_server(self, delay=0.0):
        text = (
            "accession\tgtdb_taxonomy\tgenome_size\n"
            "RS_GCF_000000001.1\td__Bacteria;p__Test;c__Test\t1234\n"
        )
        handler = type(
            "Handler",
            (_GtdbHandler,),
            {
                "payload": gzip.compress(text.encode()),
                "delay": delay,
                "table_requests": 0,
                "lock": threading.Lock(),
            },
        )
        server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(server.shutdown)
        self.addCleanup(server.server_close)
        return server, handler

    def test_user_taxonomy_path_writes_valid_json_atomically(self):
        tax = Path(self.tmp.name) / "user_tax.tsv"
        tax.write_text(
            "user_genome\tclassification\n"
            "S1\td__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;"
            "f__Bacillaceae;g__Bacillus;s__Bacillus sp.\n"
        )
        cmd, _ = render_command(
            "gtdb_prep_genomes_S1",
            {"gtdb_tax_paths": str(tax), "gtdb_offline": "true"},
        )
        proc = run_rule(self.work, cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / "data/interim/gtdb/S1.json"
        data = json.loads(out.read_text())
        self.assertEqual(data["genome_id"], "S1")
        self.assertEqual(data["gtdb_url"], "user provided classification")
        self.assertEqual(data["gtdb_taxonomy"]["domain"], "d__Bacteria")
        self.assertEqual(list(out.parent.glob("*.tmp.*")), [])
        log = self.work / "logs/gtdb/gtdb_prep/gtdb_prep-S1.log"
        self.assertIn("executed successfully", log.read_text())

    def test_concurrent_fallback_downloads_table_once(self):
        server, handler = self._start_server(delay=0.5)
        base = f"http://127.0.0.1:{server.server_port}"
        args = {
            "gtdb_offline": "false",
            "gtdb_tax_paths": "[]",
            "gtdb_api_base": base,
            "gtdb_table_url": f"{base}/table.tsv.gz",
        }
        cmd1, _ = render_command("gtdb_prep_genomes_S1", args)
        cmd2, _ = render_command("gtdb_prep_genomes_S2", args)
        script1 = self.work / "s1.sh"
        script2 = self.work / "s2.sh"
        script1.write_text(cmd1)
        script2.write_text(cmd2)
        env = os.environ.copy()
        env["PATH"] = f"{self.work / 'bin'}:{env.get('PATH', '')}"
        procs = [
            subprocess.Popen(
                ["bash", str(script)],
                cwd=str(self.work),
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            for script in (script1, script2)
        ]
        results = [p.communicate(timeout=120) for p in procs]
        self.assertEqual([p.returncode for p in procs], [0, 0], results)
        self.assertEqual(handler.table_requests, 1)
        for sample in ("S1", "S2"):
            out = self.work / f"data/interim/gtdb/{sample}.json"
            data = json.loads(out.read_text())
            self.assertEqual(data["genome_id"], sample)
            self.assertEqual(data["gtdb_taxonomy"]["domain"], "d__")
        table = self.work / "resources/gtdb_download/bac120_metadata_r220.tsv"
        self.assertTrue(table.is_file())
        self.assertEqual(len(table.read_text().splitlines()), 2)
        self.assertEqual(list((self.work / "data/interim/gtdb").glob("*.tmp.*")), [])

    def test_failed_fallback_download_fails_closed(self):
        cmd, _ = render_command(
            "gtdb_prep_genomes_S1",
            {
                "gtdb_offline": "false",
                "gtdb_tax_paths": "[]",
                "gtdb_api_base": "http://127.0.0.1:1",
                "gtdb_table_url": "http://127.0.0.1:1/table.tsv.gz",
            },
        )
        out = self.work / "data/interim/gtdb/S1.json"
        out.parent.mkdir(parents=True)
        out.write_text("stale\n")
        proc = run_rule(self.work, cmd, timeout=60)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        self.assertFalse(
            (self.work / "resources/gtdb_download/bac120_metadata_r220.tsv").exists()
        )
        self.assertEqual(list(out.parent.glob("*.tmp.*")), [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
