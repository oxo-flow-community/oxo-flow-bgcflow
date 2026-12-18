import json
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (
    install_python_wrapper,
    make_workdir,
    python_bin,
    python_has_modules,
    render_command,
    run_rule,
    write_executable,
)


def parquet_shape(path):
    code = (
        "import json,sys,pandas as pd,pyarrow.parquet as pq; "
        "p=sys.argv[1]; f=pd.read_parquet(p); m=pq.read_metadata(p); "
        "print(json.dumps({'rows': len(f), 'cols': f.shape[1], "
        "'meta_rows': m.num_rows, 'size': __import__('os').path.getsize(p)}))"
    )
    proc = subprocess.run(
        [python_bin(), "-c", code, str(path)],
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(proc.stdout)


@unittest.skipUnless(
    python_has_modules("pandas", "pyarrow"),
    "requires pandas and pyarrow in BGC_TEST_PYTHON",
)
class CsvToParquetRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        install_python_wrapper(self.work)
        self.tables = self.work / "data/processed/genomes/tables"
        self.tables.mkdir(parents=True)
        (self.tables / "df_mibig_bgcs.csv").write_text(
            "mibig_id,biosyn_class\n"
            "BGC000001,NRPS\nBGC000002,PKS\nBGC000003,terpene\nBGC000004,other\n"
        )
        (self.tables / "df_gtdb_meta.csv").write_text(
            "genome_id,gtdb_taxonomy\nS1,d__Bacteria\nS2,d__Bacteria\n"
        )
        (self.tables / "df_antismash_7.1.0_summary.csv").write_text(
            "genome_id,region_count\nS1,2\nS2,1\nS1,0\n"
        )
        self.warehouse = self.work / "data/processed/genomes/data_warehouse"
        self.cmd, _ = render_command("csv_to_parquet")

    def tearDown(self):
        self.tmp.cleanup()

    def parquet_files(self):
        return sorted(self.warehouse.rglob("*.parquet"))

    def test_success_validates_parquet_counts_and_clears_stale(self):
        stale_dir = self.warehouse / "tables"
        stale_dir.mkdir(parents=True)
        (stale_dir / "df_stale.parquet").write_bytes(b"not parquet")
        (stale_dir / "df_mibig_bgcs.parquet").write_bytes(b"old")
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        files = self.parquet_files()
        self.assertEqual(
            [p.relative_to(self.warehouse).as_posix() for p in files],
            [
                "tables/df_antismash_7.1.0_summary.parquet",
                "tables/df_gtdb_meta.parquet",
                "tables/df_mibig_bgcs.parquet",
            ],
        )
        self.assertFalse((stale_dir / "df_stale.parquet").exists())
        shapes = {p.name: parquet_shape(p) for p in files}
        self.assertEqual(shapes["df_mibig_bgcs.parquet"]["rows"], 4)
        self.assertEqual(shapes["df_mibig_bgcs.parquet"]["cols"], 2)
        self.assertEqual(shapes["df_mibig_bgcs.parquet"]["meta_rows"], 4)
        self.assertGreater(shapes["df_mibig_bgcs.parquet"]["size"], 0)
        self.assertEqual(shapes["df_gtdb_meta.parquet"]["rows"], 2)
        self.assertEqual(shapes["df_antismash_7.1.0_summary.parquet"]["rows"], 3)
        self.assertEqual(
            list((self.work / "data/processed/genomes").glob(".data_warehouse.staging.*")),
            [],
        )

        # Rerun after removing one table and shrinking another: stale parquet
        # from the previous run must disappear.
        (self.tables / "df_gtdb_meta.csv").unlink()
        (self.tables / "df_mibig_bgcs.csv").write_text(
            "mibig_id,biosyn_class\nBGC000009,NRPS\nBGC000010,PKS\n"
        )
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        files = self.parquet_files()
        self.assertEqual(
            [p.name for p in files],
            ["df_antismash_7.1.0_summary.parquet", "df_mibig_bgcs.parquet"],
        )
        self.assertEqual(parquet_shape(files[1])["rows"], 2)

    def test_invalid_csv_fails_and_leaves_no_stale_warehouse(self):
        stale_dir = self.warehouse / "tables"
        stale_dir.mkdir(parents=True)
        (stale_dir / "df_mibig_bgcs.parquet").write_bytes(b"old")
        (self.tables / "df_bad.csv").write_text("")
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.warehouse.exists())
        self.assertEqual(
            list((self.work / "data/processed/genomes").glob(".data_warehouse.staging.*")),
            [],
        )
        log = self.work / "logs/data_warehouse/genomes/convert_to_parquet.log"
        self.assertIn("csv_to_parquet failed", log.read_text())

    def test_missing_declared_parquet_fails_required_check(self):
        (self.tables / "df_mibig_bgcs.csv").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.warehouse.exists())


class MarkerRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.calls = self.work / "calls.log"

    def tearDown(self):
        self.tmp.cleanup()

    def test_amrfinder_marker_depends_on_command_success(self):
        write_executable(
            self.work / "bin/amrfinder",
            """#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "$STUB_CALLS"
if [ "${STUB_RC:-0}" != "0" ]; then
  echo "amrfinder failed" >&2
  exit "${STUB_RC}"
fi
echo "updated"
""",
        )
        cmd, _ = render_command("install_amrfinder", {"run_amrfinderplus": True})
        marker = self.work / "resources/amrfinder_db_installed.marker"
        marker.parent.mkdir(parents=True)
        marker.write_text("stale\n")
        proc = run_rule(
            self.work, cmd, env={"STUB_CALLS": str(self.calls), "STUB_RC": "0"}
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(marker.is_file())
        self.assertIn("amrfinder -u completed", marker.read_text())
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)

        marker.write_text("stale again\n")
        proc = run_rule(
            self.work, cmd, env={"STUB_CALLS": str(self.calls), "STUB_RC": "3"}
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists(), "stale marker must be removed on failure")
        self.assertIn("amrfinder failed", (self.work / "logs/amrfinderplus/amrfinderplus/install.log").read_text())

    def test_ncbi_genome_download_marker_requires_fresh_nonempty_files(self):
        write_executable(
            self.work / "bin/ncbi-genome-download",
            """#!/usr/bin/env bash
set -euo pipefail
out=""
while [ "$#" -gt 0 ]; do
  if [ "$1" = "-o" ]; then out="$2"; shift 2; else shift; fi
done
if [ "${STUB_RC:-0}" != "0" ]; then exit "${STUB_RC}"; fi
if [ "${STUB_WRITE:-1}" = "1" ]; then
  printf '>contig\\nACGT\\n' > "$out/genome.fna"
fi
""",
        )
        cmd, _ = render_command(
            "ncbi_genome_download",
            {"project_source": "ncbi", "ncbi_genera": "Bacillus"},
        )
        marker = self.work / "data/raw/ncbi_download.done"
        marker.parent.mkdir(parents=True)
        marker.write_text("stale\n")
        (self.work / "data/raw/ncbi").mkdir(parents=True)
        (self.work / "data/raw/ncbi/old.fna").write_text("old\n")
        proc = run_rule(self.work, cmd, env={"STUB_RC": "0", "STUB_WRITE": "1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in (self.work / "data/raw/ncbi").iterdir()),
            ["genome.fna"],
        )
        self.assertIn("1 non-empty file(s)", marker.read_text())

        proc = run_rule(self.work, cmd, env={"STUB_RC": "4", "STUB_WRITE": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())
        proc = run_rule(self.work, cmd, env={"STUB_RC": "0", "STUB_WRITE": "0"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())

    def test_bigslice_marker_depends_on_download_tar_and_version(self):
        tarball = Path(self.tmp.name) / "models.tar.gz"
        src = Path(self.tmp.name) / "src/bigslice-models"
        src.mkdir(parents=True)
        (src / "model.bin").write_text("model\n")
        with tarfile.open(tarball, "w:gz") as archive:
            archive.add(src / "model.bin", arcname="model.bin")
        write_executable(
            self.work / "bin/wget",
            """#!/usr/bin/env bash
set -euo pipefail
out=""
while [ "$#" -gt 0 ]; do
  case "$1" in -O) out="$2"; shift 2 ;; *) shift ;; esac
done
if [ "${STUB_RC:-0}" != "0" ]; then exit "${STUB_RC}"; fi
cp "$STUB_TARBALL" "$out"
""",
        )
        write_executable(
            self.work / "bin/bigslice",
            "#!/usr/bin/env bash\necho 'bigslice 1.0.0-test'\n",
        )
        cmd, _ = render_command("install_bigslice", {"run_bigslice": True})
        marker = self.work / "resources/bigslice_models.marker"
        conda_prefix = self.work / "envprefix"
        (conda_prefix / "bin/bigslice-models").mkdir(parents=True)
        (conda_prefix / "bin/bigslice-models/old").write_text("old\n")
        marker.parent.mkdir(parents=True)
        marker.write_text("stale\n")
        env = {
            "STUB_TARBALL": str(tarball),
            "STUB_RC": "0",
            "CONDA_PREFIX": str(conda_prefix),
        }
        proc = run_rule(self.work, cmd, env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(marker.is_file())
        self.assertIn("1 entries", marker.read_text())
        self.assertIn("bigslice 1.0.0-test", marker.read_text())
        self.assertEqual(
            [p.name for p in (conda_prefix / "bin/bigslice-models").iterdir()],
            ["model.bin"],
        )
        self.assertFalse((self.work / "resources/bigslice_models.tar.gz").exists())

        marker.write_text("stale2\n")
        proc = run_rule(self.work, cmd, env={**env, "STUB_RC": "5"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())
        self.assertFalse((conda_prefix / "bin/bigslice-models").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
