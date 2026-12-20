"""Executed regression tests for the 2026-12-20 scientific audit fixes."""

import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (  # noqa: E402
    REPO,
    install_python_wrapper,
    make_workdir,
    oxo_bin,
    python_bin,
    python_has_modules,
    render_command,
    run_rule,
    write_executable,
)


def dry_plan(options=None):
    cmd = [
        oxo_bin(),
        "dry-run",
        str(REPO / "main.oxoflow"),
        "--samples",
        "first:1",
        "--json",
    ]
    for key, value in (options or {}).items():
        cmd.extend(["--arg", f"{key}={value}"])
    proc = subprocess.run(
        cmd, cwd=str(REPO), capture_output=True, text=True, timeout=120
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"dry-run failed rc={proc.returncode}\n{proc.stderr[-3000:]}"
        )
    return json.loads(proc.stdout)


def plan_item(plan, name):
    for item in plan["plan"]:
        if item["name"] == name:
            return item
    raise AssertionError(f"rule not in plan: {name}")


def make_tar(path, files, mode="w"):
    with tarfile.open(path, mode) as archive:
        for name, data in files.items():
            payload = data.encode() if isinstance(data, str) else data
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    return path


class CheckmInstallTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        self.archive = make_tar(
            self.root / "checkm.tar",
            {"checkm_marker.txt": "checkm-data\n"},
        )
        self.wget_log = self.work / "wget.log"
        self.checkm_log = self.work / "checkm.log"
        write_executable(
            self.work / "bin/wget",
            """#!/usr/bin/env bash
set -euo pipefail
out=""
url=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -O) out="$2"; shift 2 ;;
    *) url="$1"; shift ;;
  esac
done
printf '%s\\n' "$url" >> "$STUB_WGET_LOG"
cp "$STUB_ARCHIVE" "$out"
""",
        )
        write_executable(
            self.work / "bin/checkm",
            """#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "$STUB_CHECKM_LOG"
if [ "${STUB_CHECKM_FAIL:-0}" = "1" ]; then
  exit 7
fi
""",
        )
        self.cmd, _ = render_command("install_checkm", {"run_checkm": True})

    def tearDown(self):
        self.tmp.cleanup()

    def run_checkm_install(self, fail_setroot=False):
        return run_rule(
            self.work,
            self.cmd,
            env={
                "STUB_ARCHIVE": self.archive,
                "STUB_WGET_LOG": self.wget_log,
                "STUB_CHECKM_LOG": self.checkm_log,
                "STUB_CHECKM_FAIL": "1" if fail_setroot else "0",
            },
        )

    def test_declared_directory_is_created_and_consumed_by_checkm(self):
        plan = dry_plan({"run_checkm": True})
        install = plan_item(plan, "install_checkm")
        checkm = plan_item(plan, "checkm")
        self.assertEqual(install["outputs"], ["resources/checkm"])
        self.assertIn("resources/checkm", checkm["inputs"])

        proc = self.run_checkm_install()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        db = self.work / "resources/checkm"
        self.assertTrue(db.is_dir())
        self.assertEqual((db / "checkm_marker.txt").read_text(), "checkm-data\n")
        self.assertFalse((self.work / "resources/checkm_data_2015_01_16.tar.gz").exists())
        self.assertEqual(list((self.work / "resources").glob(".checkm.staging.*")), [])
        self.assertIn(
            "data setRoot resources/checkm",
            self.checkm_log.read_text(),
        )
        self.assertIn(
            "checkm_data_2015_01_16.tar.gz",
            self.wget_log.read_text(),
        )

    def test_setroot_failure_removes_stale_output_and_fails_closed(self):
        db = self.work / "resources/checkm"
        db.mkdir(parents=True)
        (db / "stale").write_text("old\n")
        proc = self.run_checkm_install(fail_setroot=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(db.exists(), "failed install must not leave an output dir")
        self.assertEqual(list((self.work / "resources").glob(".checkm.staging.*")), [])


class CheckmRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        (self.work / "resources/checkm").mkdir(parents=True)
        (self.work / "resources/checkm/VERSION").write_text("checkm\n")
        (self.work / "data/interim/fasta").mkdir(parents=True)
        (self.work / "data/interim/fasta/S1.fna").write_text("S1_OLD\n")
        (self.work / "data/interim/fasta/S2.fna").write_text("S2_KEEP\n")
        self.log = self.work / "checkm.log"
        write_executable(
            self.work / "bin/checkm",
            """#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "$STUB_CHECKM_LOG"
mode="${STUB_CHECKM_MODE:-ok}"
if [ "$mode" = "fail" ]; then exit 9; fi
if [ "$mode" = "zero" ]; then exit 0; fi
args=("$@")
n=${#args[@]}
fna="${args[$((n-2))]}"
proj="${args[$((n-1))]}"
if [ "${STUB_FAIL_IF_PROJECT:-0}" = "1" ] && [ -d "$proj" ]; then
  echo "stale CheckM project dir present: $proj" >&2
  exit 10
fi
mkdir -p "$proj/storage"
summary="$proj/storage/bin_stats_ext.tsv"
printf 'genome\\tstats\\n' > "$summary"
for f in "$fna"/*.fna; do
  [ -f "$f" ] || continue
  name="$(basename "$f" .fna)"
  : > "$proj/$name.marker"
  printf '%s\\t%s\\n' "$name" "$(tr '\\n' ' ' < "$f")" >> "$summary"
done
""",
        )
        self.cmd, _ = render_command("checkm", {"run_checkm": True})
        self.out = self.work / "data/interim/checkm/genomes/storage/bin_stats_ext.tsv"
        self.fna_dir = self.work / "data/interim/checkm/genomes_fna"
        self.project_dir = self.work / "data/interim/checkm/genomes"

    def tearDown(self):
        self.tmp.cleanup()

    def test_rerun_removes_stale_inputs_and_project_cache(self):
        first = run_rule(
            self.work,
            self.cmd,
            env={"STUB_CHECKM_LOG": self.log},
        )
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertIn("S1_OLD", self.out.read_text())
        self.assertIn("S2_KEEP", self.out.read_text())
        self.assertEqual(
            sorted(p.name for p in self.fna_dir.iterdir()), ["S1.fna", "S2.fna"]
        )
        self.assertTrue((self.project_dir / "S2.marker").exists())

        (self.work / "data/interim/fasta/S2.fna").unlink()
        (self.work / "data/interim/fasta/S1.fna").write_text("S1_NEW\n")
        second = run_rule(
            self.work,
            self.cmd,
            env={
                "STUB_CHECKM_LOG": self.log,
                "STUB_FAIL_IF_PROJECT": "1",
            },
        )
        self.assertEqual(second.returncode, 0, second.stderr)
        summary = self.out.read_text()
        self.assertIn("S1_NEW", summary)
        self.assertNotIn("S2", summary)
        self.assertEqual(
            sorted(p.name for p in self.fna_dir.iterdir()), ["S1.fna"]
        )
        self.assertFalse((self.project_dir / "S2.marker").exists())
        self.assertTrue((self.project_dir / "S1.marker").exists())

    def test_zero_output_exit_0_fails_closed_and_removes_stale_dirs(self):
        first = run_rule(
            self.work,
            self.cmd,
            env={"STUB_CHECKM_LOG": self.log},
        )
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertTrue(self.out.is_file())
        proc = run_rule(
            self.work,
            self.cmd,
            env={"STUB_CHECKM_LOG": self.log, "STUB_CHECKM_MODE": "zero"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertFalse(self.project_dir.exists())
        self.assertFalse(self.fna_dir.exists())

    def test_nonzero_tool_failure_removes_outputs(self):
        proc = run_rule(
            self.work,
            self.cmd,
            env={"STUB_CHECKM_LOG": self.log, "STUB_CHECKM_MODE": "fail"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertFalse(self.project_dir.exists())
        self.assertFalse(self.fna_dir.exists())
        self.assertTrue(self.log.exists())


class GtdbtkTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        self.tar220 = make_tar(
            self.root / "gtdb220.tar.gz",
            {
                "gtdbtk_r220_data/VERSION": "r220\n",
                "gtdbtk_r220_data/marker.txt": "gtdb220\n",
            },
            mode="w:gz",
        )
        self.tar214 = make_tar(
            self.root / "gtdb214.tar.gz",
            {
                "gtdbtk_r214_data/VERSION": "r214\n",
                "gtdbtk_r214_data/marker.txt": "gtdb214\n",
            },
            mode="w:gz",
        )
        self.wget_log = self.work / "wget.log"
        write_executable(
            self.work / "bin/wget",
            """#!/usr/bin/env bash
set -euo pipefail
out=""
url=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -O) out="$2"; shift 2 ;;
    *) url="$1"; shift ;;
  esac
done
printf '%s\\n' "$url" >> "$STUB_WGET_LOG"
if [[ "$url" == *"/gtdbtk_package/split_package/"* ]]; then
  case "$out" in
    *part_aa) cp "$STUB_ARCHIVE" "$out" ;;
    *) : > "$out" ;;
  esac
elif [ "${STUB_REQUIRE_SPLIT:-0}" = "1" ]; then
  echo "unexpected unsplit GTDB package URL: $url" >&2
  exit 8
else
  cp "$STUB_ARCHIVE" "$out"
fi
""",
        )
        self.gtdb_log = self.work / "gtdbtk.log"
        write_executable(
            self.work / "bin/gtdbtk",
            """#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "$STUB_GTDB_LOG"
printf 'GTDBTK_DATA_PATH=%s\\n' "${GTDBTK_DATA_PATH:-}" >> "$STUB_GTDB_LOG"
mode="${STUB_GTDB_MODE:-ok}"
if [ "$mode" = "fail" ]; then exit 9; fi
if [ "$mode" = "zero" ]; then exit 0; fi
out=""
gdir=""
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
  case "${args[$i]}" in
    --out_dir) out="${args[$((i+1))]}" ;;
    --genome_dir) gdir="${args[$((i+1))]}" ;;
  esac
done
if [ "${STUB_FAIL_IF_CACHED:-0}" = "1" ] && [ -e "$out/marker_genes" ]; then
  echo "stale GTDB-Tk marker cache present: $out/marker_genes" >&2
  exit 10
fi
mkdir -p "$out/classify" "$out/marker_genes"
summary="$out/classify/gtdbtk.bac120.summary.tsv"
printf 'user_genome\\tclassification\\n' > "$summary"
for f in "$gdir"/*.fna; do
  [ -f "$f" ] || continue
  name="$(basename "$f" .fna)"
  : > "$out/marker_genes/$name"
  printf '%s\\t%s\\n' "$name" "$(tr '\\n' ' ' < "$f")" >> "$summary"
done
""",
        )

    def tearDown(self):
        self.tmp.cleanup()

    def _run_install(self, overrides=None, archive=None, require_split="1"):
        args = {"run_gtdbtk": True}
        args.update(overrides or {})
        cmd, _ = render_command("install_gtdbtk", args)
        return run_rule(
            self.work,
            cmd,
            env={
                "STUB_ARCHIVE": archive or self.tar220,
                "STUB_WGET_LOG": self.wget_log,
                "STUB_REQUIRE_SPLIT": require_split,
            },
        )

    def test_default_release_uses_split_package_and_creates_directory_output(self):
        plan = dry_plan({"run_gtdbtk": True})
        install = plan_item(plan, "install_gtdbtk")
        gtdb = plan_item(plan, "gtdbtk")
        self.assertEqual(install["outputs"], ["resources/gtdbtk"])
        self.assertIn("resources/gtdbtk", gtdb["inputs"])

        proc = self._run_install()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        db = self.work / "resources/gtdbtk"
        self.assertTrue(db.is_dir())
        self.assertEqual((db / "VERSION").read_text(), "r220\n")
        self.assertEqual((db / "marker.txt").read_text(), "gtdb220\n")
        self.assertEqual(list((self.work / "resources").glob(".gtdbtk.staging.*")), [])

        urls = self.wget_log.read_text().splitlines()
        self.assertEqual(len(urls), 11, urls)
        self.assertTrue(all("/gtdbtk_package/split_package/" in u for u in urls), urls)
        self.assertTrue(all(".part_" in u for u in urls), urls)
        self.assertTrue(
            all(
                "releases/release220/220.0/auxillary_files/" in u for u in urls
            ),
            urls,
        )

    def test_release_below_220_uses_single_tarball(self):
        proc = self._run_install(
            {
                "gtdb_release_major": "214",
                "gtdb_release": "214.1",
                "gtdb_release_version": "r214",
            },
            archive=self.tar214,
            require_split="0",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            (self.work / "resources/gtdbtk/VERSION").read_text(), "r214\n"
        )
        urls = self.wget_log.read_text().splitlines()
        self.assertEqual(
            urls,
            [
                "https://data.gtdb.ecogenomic.org/releases/release214/214.1/"
                "auxillary_files/gtdbtk_r214_data.tar.gz"
            ],
        )

    def test_classify_consumes_db_edge_and_exports_gtdbtk_data_path(self):
        (self.work / "resources/gtdbtk").mkdir(parents=True)
        (self.work / "resources/gtdbtk/VERSION").write_text("r220\n")
        (self.work / "data/interim/fasta").mkdir(parents=True)
        (self.work / "data/interim/fasta/S1.fna").write_text(">S1\nACGT\n")
        cmd, _ = render_command("gtdbtk", {"run_gtdbtk": True})
        proc = run_rule(
            self.work,
            cmd,
            env={"STUB_GTDB_LOG": self.gtdb_log},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / "data/interim/gtdbtk/genomes/gtdbtk.bac120.summary.tsv"
        self.assertTrue(out.is_file())
        self.assertIn("user_genome", out.read_text())
        self.assertTrue(
            (self.work / "data/interim/gtdbtk/genomes/input/S1.fna").is_file()
        )
        logged = self.gtdb_log.read_text()
        self.assertIn("classify_wf", logged)
        expected_db = str((self.work / "resources/gtdbtk").resolve())
        self.assertIn(f"GTDBTK_DATA_PATH={expected_db}", logged)

    def test_classify_fails_closed_when_db_is_missing(self):
        cmd, _ = render_command("gtdbtk", {"run_gtdbtk": True})
        proc = run_rule(self.work, cmd, env={"STUB_GTDB_LOG": self.gtdb_log})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(
            (self.work / "data/interim/gtdbtk/genomes/gtdbtk.bac120.summary.tsv").exists()
        )
        self.assertFalse(
            self.gtdb_log.exists(),
            "gtdbtk must fail on the missing DB before invoking classify_wf",
        )

    def _setup_classify_inputs(self):
        (self.work / "resources/gtdbtk").mkdir(parents=True)
        (self.work / "resources/gtdbtk/VERSION").write_text("r220\n")
        (self.work / "data/interim/fasta").mkdir(parents=True)
        (self.work / "data/interim/fasta/S1.fna").write_text("S1_OLD\n")
        (self.work / "data/interim/fasta/S2.fna").write_text("S2_KEEP\n")
        return render_command("gtdbtk", {"run_gtdbtk": True})[0]

    def test_classify_rerun_removes_stale_inputs_outputs_and_prodigal_cache(self):
        cmd = self._setup_classify_inputs()
        out = self.work / "data/interim/gtdbtk/genomes/gtdbtk.bac120.summary.tsv"
        input_dir = self.work / "data/interim/gtdbtk/genomes/input"
        marker_dir = self.work / "data/interim/gtdbtk/genomes/out/marker_genes"
        first = run_rule(self.work, cmd, env={"STUB_GTDB_LOG": self.gtdb_log})
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertIn("S1_OLD", out.read_text())
        self.assertIn("S2_KEEP", out.read_text())
        self.assertEqual(sorted(p.name for p in input_dir.iterdir()),
                         ["S1.fna", "S2.fna"])
        self.assertTrue(marker_dir.is_dir())

        (self.work / "data/interim/fasta/S2.fna").unlink()
        (self.work / "data/interim/fasta/S1.fna").write_text("S1_NEW\n")
        second = run_rule(
            self.work,
            cmd,
            env={
                "STUB_GTDB_LOG": self.gtdb_log,
                "STUB_FAIL_IF_CACHED": "1",
            },
        )
        self.assertEqual(second.returncode, 0, second.stderr)
        summary = out.read_text()
        self.assertIn("S1_NEW", summary)
        self.assertNotIn("S2", summary)
        self.assertEqual(sorted(p.name for p in input_dir.iterdir()), ["S1.fna"])
        self.assertFalse((marker_dir / "S2").exists())

    def test_zero_output_exit_0_fails_closed_and_clears_stale(self):
        cmd = self._setup_classify_inputs()
        out = self.work / "data/interim/gtdbtk/genomes/gtdbtk.bac120.summary.tsv"
        first = run_rule(self.work, cmd, env={"STUB_GTDB_LOG": self.gtdb_log})
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertTrue(out.is_file())
        proc = run_rule(
            self.work,
            cmd,
            env={"STUB_GTDB_LOG": self.gtdb_log, "STUB_GTDB_MODE": "zero"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        self.assertFalse((self.work / "data/interim/gtdbtk/genomes").exists())

    def test_nonzero_tool_failure_removes_rule_dirs(self):
        cmd = self._setup_classify_inputs()
        proc = run_rule(
            self.work,
            cmd,
            env={"STUB_GTDB_LOG": self.gtdb_log, "STUB_GTDB_MODE": "fail"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / "data/interim/gtdbtk/genomes").exists())
        self.assertTrue(self.gtdb_log.exists())


class AntismashV6Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        self.log = self.work / "calls.log"
        write_executable(
            self.work / "bin/download-antismash-databases",
            """#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "$STUB_CALLS"
dir=""
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
  if [ "${args[$i]}" = "--database-dir" ]; then
    dir="${args[$((i+1))]}"
  fi
done
mkdir -p "$dir/clusterblast" "$dir/clustercompare/mibig" "$dir/pfam/34.0" "$dir/resfam" "$dir/tigrfam"
""",
        )
        write_executable(
            self.work / "bin/antismash",
            "#!" + python_bin() + "\n" + r'''
import json, os, pathlib, sys, zipfile
args = sys.argv[1:]
def value(flag):
    if flag in args:
        return args[args.index(flag) + 1]
    return None
calls = os.environ.get("STUB_CALLS")
if calls:
    with open(calls, "a") as handle:
        handle.write(" ".join(args) + "\n")
if os.environ.get("STUB_FAIL", "0") == "1":
    sys.exit(7)
if "--output-dir" not in args:
    sys.exit(0)
out = pathlib.Path(value("--output-dir"))
out.mkdir(parents=True, exist_ok=True)
inputs = [a for a in args if not a.startswith("-") and a.endswith((".gbk", ".gb"))]
stem = pathlib.Path(inputs[-1]).stem if inputs else "S1"
(out / f"{stem}.gbk").write_text(
    f"LOCUS       {stem} 10 bp DNA linear UNK 01-JAN-2020\n//\n"
)
(out / f"{stem}.json").write_text(json.dumps({"records": [{"id": stem, "areas": []}]}))
with zipfile.ZipFile(out / f"{stem}.zip", "w") as handle:
    handle.write(out / f"{stem}.gbk", f"{stem}.gbk")
''',
        )
        self.work.joinpath("data/interim/processed-genbank").mkdir(parents=True)
        (self.work / "data/interim/processed-genbank/S1.gbk").write_text(
            "LOCUS       S1 10 bp DNA linear UNK 01-JAN-2020\n//\n"
        )

    def tearDown(self):
        self.tmp.cleanup()

    def test_v6_plan_has_v6_db_and_consumer_edges_not_unreachable(self):
        plan = dry_plan({"antismash_major": "6", "antismash_version": "6.1.1"})
        self.assertEqual(plan_item(plan, "antismash_db_setup")["status"], "skip")
        self.assertEqual(plan_item(plan, "antismash_db_setup_v6")["status"], "run")
        self.assertEqual(plan_item(plan, "antismash_genomes_S1")["status"], "skip")
        self.assertEqual(plan_item(plan, "antismash_v6_genomes_S1")["status"], "run")
        self.assertEqual(plan_item(plan, "copy_antismash_genomes_S1")["status"], "run")

    def test_v7_db_setup_failure_is_strict(self):
        write_executable(
            self.work / "bin/download-antismash-databases",
            "#!/usr/bin/env bash\nexit 9\n",
        )
        cmd, _ = render_command("antismash_db_setup", {"skip_antismash_db_setup": False})
        proc = run_rule(self.work, cmd, env={"STUB_CALLS": self.log})
        self.assertNotEqual(proc.returncode, 0)

    def test_v6_db_setup_command_and_outputs(self):
        db = self.work / "db"
        cmd, _ = render_command(
            "antismash_db_setup_v6",
            {"antismash_major": "6", "antismash_db_path": str(db)},
        )
        proc = run_rule(self.work, cmd, env={"STUB_CALLS": self.log})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel in (
            "clusterblast",
            "clustercompare/mibig",
            "pfam/34.0",
            "resfam",
            "tigrfam",
        ):
            self.assertTrue((db / rel).is_dir(), rel)
        calls = self.log.read_text()
        self.assertIn("--database-dir " + str(db), calls)
        self.assertIn("--check-prereqs --databases " + str(db), calls)
        self.assertNotIn("--prepare-data", calls)

    def test_v6_antismash_uses_processed_gbk_none_genefinding_and_declares_all_outputs(self):
        cmd, _ = render_command(
            "antismash_v6_genomes_S1",
            {
                "antismash_major": "6",
                "antismash_version": "6.1.1",
                "antismash_db_path": str(self.work / "db"),
            },
        )
        proc = run_rule(self.work, cmd, env={"STUB_CALLS": self.log})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.work / "data/interim/antismash/6.1.1/S1"
        self.assertEqual(
            sorted(p.name for p in out.iterdir()), ["S1.gbk", "S1.json", "S1.zip"]
        )
        args = self.log.read_text()
        self.assertIn("--genefinding-tool none", args)
        self.assertIn("--cb-general", args)
        self.assertIn("--cb-subclusters", args)
        self.assertIn("--cb-knownclusters", args)
        self.assertIn("data/interim/processed-genbank/S1.gbk", args)
        self.assertNotIn("prodigal", args)
        self.assertNotIn("--genefinding-gff3", args)
        self.assertEqual(list(out.parent.glob(".staging.*")), [])
        self.assertEqual(list(out.parent.glob("S1.staging.*")), [])

    def test_v6_failure_removes_stale_output(self):
        out = self.work / "data/interim/antismash/6.1.1/S1"
        out.mkdir(parents=True)
        (out / "stale.txt").write_text("stale\n")
        cmd, _ = render_command(
            "antismash_v6_genomes_S1",
            {
                "antismash_major": "6",
                "antismash_version": "6.1.1",
                "antismash_db_path": str(self.work / "db"),
            },
        )
        proc = run_rule(self.work, cmd, env={"STUB_CALLS": self.log, "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


class CopyCustomFastaTests(unittest.TestCase):
    def _run_for_ext(self, ext, content=">S1\nACGT\n"):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = make_workdir(Path(tmp.name) / "work")
        raw = work / "raw/fasta"
        raw.mkdir(parents=True)
        (raw / f"S1.{ext}").write_text(content)
        # Keep the second default sample resolvable so the dry-run plan checks
        # only the extension behavior under test.
        (raw / "S2.fna").write_text(">S2\nACGT\n")
        cmd, _ = render_command(
            "copy_custom_fasta_genomes_S1", {"raw_dir": str(work / "raw")}
        )
        proc = run_rule(work, cmd)
        return proc, work / "data/interim/fasta/S1.fna", work

    def test_accepts_documented_fasta_extensions(self):
        for ext in ("fna", "fasta", "fa"):
            with self.subTest(ext=ext):
                proc, out, _ = self._run_for_ext(ext, f">S1\n{ext}\n")
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(out.read_text(), f">S1\n{ext}\n")

    def test_missing_and_ambiguous_inputs_fail_closed(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = make_workdir(Path(tmp.name) / "work")
        raw = work / "raw/fasta"
        raw.mkdir(parents=True)
        (raw / "S2.fna").write_text(">S2\nACGT\n")
        cmd, _ = render_command(
            "copy_custom_fasta_genomes_S1", {"raw_dir": str(work / "raw")}
        )
        proc = run_rule(work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((work / "data/interim/fasta/S1.fna").exists())
        (raw / "S1.fna").write_text(">S1\nA\n")
        (raw / "S1.fasta").write_text(">S1\nB\n")
        proc = run_rule(work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((work / "data/interim/fasta/S1.fna").exists())


@unittest.skipUnless(
    python_has_modules("pandas", "Bio"),
    "requires pandas and biopython in BGC_TEST_PYTHON",
)
class FormatGenbankMetaTests(unittest.TestCase):
    SCRIPT = REPO / "scripts/format_genbank_meta.py"

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.tax = self.root / "S1.json"
        self.tax.write_text(
            json.dumps(
                {
                    "genome_id": "S1",
                    "gtdb_url": "test",
                    "gtdb_taxonomy": {
                        "domain": "d__Bacteria",
                        "phylum": "p__P",
                        "class": "c__C",
                        "order": "o__O",
                        "family": "f__F",
                        "genus": "g__G",
                        "species": "s__S",
                    },
                }
            )
        )

    def tearDown(self):
        self.tmp.cleanup()

    @staticmethod
    def standard_gbk():
        return (
            "LOCUS       TEST0001                  10 bp    DNA     linear   UNK 01-JAN-2020\n"
            "DEFINITION  test.\n"
            "ACCESSION   TEST0001\n"
            "VERSION     TEST0001.1\n"
            "FEATURES             Location/Qualifiers\n"
            "     source          1..10\n"
            '                     /organism="Test bacterium"\n'
            "ORIGIN\n"
            "        1 acgtacgtac\n"
            "//\n"
        )

    @staticmethod
    def collision_gbk():
        n = 7777
        return (
            f"LOCUS       NZ_JABAQG030000001.1{n} bp    DNA     linear   04-FEB-2022\n"
            "DEFINITION  test.\n"
            "ACCESSION   NZ_JABAQG030000001\n"
            "VERSION     NZ_JABAQG030000001.1\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{n}\n"
            '                     /organism="Test bacterium"\n'
            "ORIGIN\n"
            f"        1 {'a' * n}\n"
            "//\n"
        )

    def run_format(self, text, name="input.gbk", epoch="0", mtime=None):
        gbk = self.root / name
        gbk.write_text(text)
        if mtime is not None:
            os.utime(gbk, (mtime, mtime))
        out = self.root / f"{name}.out.gbk"
        env = os.environ.copy()
        if epoch is not None:
            env["SOURCE_DATE_EPOCH"] = str(epoch)
        else:
            env.pop("SOURCE_DATE_EPOCH", None)
        proc = subprocess.run(
            [
                python_bin(),
                str(self.SCRIPT),
                str(gbk),
                "1.1.2",
                str(self.tax),
                "S1",
                str(out),
            ],
            cwd=str(self.root),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        return proc, out, gbk

    def test_standard_output_is_complete_and_deterministic(self):
        proc, out, _ = self.run_format(self.standard_gbk(), "std.gbk")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        text = out.read_text()
        self.assertIn("BGCflow-Data-START", text)
        self.assertIn("Version      :: 1.1.2", text)
        self.assertIn("Run date     :: 1970-01-01 00:00:00", text)
        self.assertIn("Bacteria; P; C; O; F; G; S", text)
        self.assertFalse((self.root / "S1-change_log.gbk").exists())

        proc2, out2, _ = self.run_format(self.standard_gbk(), "std2.gbk")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(text, out2.read_text())
        proc3, out3, _ = self.run_format(self.standard_gbk(), "std3.gbk", epoch="86400")
        self.assertEqual(proc3.returncode, 0, proc3.stderr)
        self.assertNotEqual(text, out3.read_text())

    def test_default_run_date_is_input_mtime_deterministic(self):
        proc, out, _ = self.run_format(
            self.standard_gbk(), "mtime.gbk", epoch=None, mtime=1234567890
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        text = out.read_text()
        self.assertIn("Run date     :: 2009-02-13 23:31:30", text)
        proc2, out2, _ = self.run_format(
            self.standard_gbk(), "mtime2.gbk", epoch=None, mtime=1234567890
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(text, out2.read_text())

    def test_definition_containing_source_word_does_not_break_repair(self):
        n = 7777
        text = (
            f"LOCUS       NZ_JABAQG030000001.1{n} bp    DNA     linear   04-FEB-2022\n"
            "DEFINITION  source metadata test.\n"
            "ACCESSION   NZ_JABAQG030000001\n"
            "VERSION     NZ_JABAQG030000001.1\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{n}\n"
            '                     /organism="Test bacterium"\n'
            "ORIGIN\n"
            f"        1 {'a' * n}\n"
            "//\n"
        )
        proc, out, _ = self.run_format(text, "defsource.gbk")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Original ID  :: NZ_JABAQG030000001.1", out.read_text())
        change_log = json.loads((self.root / "S1-change_log.json").read_text())
        self.assertEqual(int(change_log["0"]["length"]), n)

    def test_collision_repair_parses_and_records_original_id(self):
        proc, out, _ = self.run_format(self.collision_gbk(), "col.gbk")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        text = out.read_text()
        self.assertIn("Original ID  :: NZ_JABAQG030000001.1", text)
        change_log = self.root / "S1-change_log.json"
        self.assertTrue(change_log.is_file())
        data = json.loads(change_log.read_text())
        self.assertFalse(data["0"]["accept_format"])
        self.assertEqual(data["0"]["original_id"], "NZ_JABAQG030000001.1")
        self.assertFalse((self.root / "S1-change_log.gbk").exists())

        from Bio import SeqIO

        records = list(SeqIO.parse(out, "genbank"))
        self.assertEqual(len(records), 1)
        self.assertEqual(str(records[0].seq).lower(), "a" * 7777)

    def test_stale_repair_file_is_ignored(self):
        (self.root / "S1-change_log.gbk").write_text("not a genbank file\n")
        (self.root / "S1-change_log.json").write_text('{"stale": true}\n')
        proc, out, _ = self.run_format(self.standard_gbk(), "stale.gbk")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(out.is_file())
        self.assertGreater(out.stat().st_size, 0)
        self.assertIn("BGCflow-Data-START", out.read_text())
        self.assertFalse((self.root / "S1-change_log.gbk").exists())
        self.assertFalse((self.root / "S1-change_log.json").exists())

    def test_malformed_locus_does_not_keyerror(self):
        malformed = (
            "LOCUS       BADLOCUS1234 bp    DNA     linear   04-FEB-2022\n"
            "DEFINITION  test.\n"
            "ACCESSION   BADLOCUS\n"
            "VERSION     BADLOCUS.1\n"
            "FEATURES             Location/Qualifiers\n"
            "     source          1..7777\n"
            '                     /organism="Test bacterium"\n'
            "ORIGIN\n"
            f"        1 {'a' * 7777}\n"
            "//\n"
        )
        proc, out, _ = self.run_format(malformed, "bad.gbk")
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("KeyError", proc.stderr)
        self.assertNotIn("IndexError", proc.stderr)
        self.assertFalse(out.exists())

    def test_failed_run_removes_stale_output(self):
        out = self.root / "bad.gbk.out.gbk"
        out.write_text("stale output\n")
        proc, out, _ = self.run_format("broken\n", "bad.gbk")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


class FormatGbkRuleTests(unittest.TestCase):
    @unittest.skipUnless(
        python_has_modules("pandas", "Bio"),
        "requires pandas and biopython in BGC_TEST_PYTHON",
    )
    def test_rule_strict_failure_and_success(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = make_workdir(Path(tmp.name) / "work")
        install_python_wrapper(work)
        prokka = work / "data/interim/prokka/S1"
        prokka.mkdir(parents=True)
        (prokka / "S1.gbk").write_text(FormatGenbankMetaTests.standard_gbk())
        (work / "data/interim/gtdb").mkdir(parents=True)
        (work / "data/interim/gtdb/S1.json").write_text(
            json.dumps(
                {
                    "genome_id": "S1",
                    "gtdb_taxonomy": {
                        "domain": "d__Bacteria",
                        "phylum": "p__P",
                        "class": "c__C",
                        "order": "o__O",
                        "family": "f__F",
                        "genus": "g__G",
                        "species": "s__S",
                    },
                }
            )
        )
        cmd, _ = render_command("format_gbk_genomes_S1")
        proc = run_rule(work, cmd, env={"SOURCE_DATE_EPOCH": "0"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = work / "data/interim/processed-genbank/S1.gbk"
        self.assertTrue(out.is_file())
        self.assertIn("BGCflow-Data-START", out.read_text())

        # A failed rerun must remove the previous declared output.
        (prokka / "S1.gbk").write_text("broken\n")
        proc = run_rule(work, cmd, env={"SOURCE_DATE_EPOCH": "0"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
