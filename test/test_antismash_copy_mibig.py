import json
import os
import shlex
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (
    install_python_wrapper,
    make_workdir,
    python_bin,
    render_command,
    run_rule,
    write_executable,
)

ANTISMASH_STUB = r"""
import json, os, pathlib, sys, zipfile

args = sys.argv[1:]
def value(flag):
    if flag in args:
        idx = args.index(flag)
        return args[idx + 1]
    return None

out = pathlib.Path(value("--output-dir"))
logfile = value("--logfile")
reuse = value("--reuse-result")
mode = os.environ.get("STUB_MODE", "success")
calls = os.environ.get("STUB_CALLS")
if calls:
    with open(calls, "a") as handle:
        handle.write(" ".join(args) + "\n")

# antiSMASH 7.1.0 derives default output basenames from the input file stem,
# or from the --reuse-result file stem when reusing a previous JSON.
source = reuse if reuse else args[-1]
stem = pathlib.Path(source).stem

def write_valid(zero_regions=False):
    out.mkdir(parents=True, exist_ok=True)
    payload = {
        "records": [
            {
                "id": "CM002275",
                "areas": [],
                "features": [{"type": "source"}, {"type": "CDS"}],
            }
        ],
        "reused": bool(reuse),
    }
    if zero_regions:
        payload["zero_regions"] = True
    (out / f"{stem}.gbk").write_text(
        "LOCUS       CM002275 12 bp DNA linear UNK 01-JAN-1980\n//\n"
    )
    (out / f"{stem}.json").write_text(json.dumps(payload))
    with zipfile.ZipFile(out / f"{stem}.zip", "w") as handle:
        handle.write(out / f"{stem}.gbk", f"{stem}.gbk")
        handle.writestr("index.html", "<html></html>")
        handle.writestr("css/style.css", "body{}")
    if logfile:
        with open(logfile, "a") as handle:
            handle.write("attempt complete\n")

if mode in ("success", "zero_regions"):
    write_valid(zero_regions=(mode == "zero_regions"))
    sys.exit(0)
if mode in ("reuse_error_then_success", "reuse_error_then_fail"):
    if reuse:
        msg = (
            "ValueError: Detection results have changed. "
            "No results can be reused\n"
        )
        if logfile:
            with open(logfile, "a") as handle:
                handle.write(msg)
        sys.stderr.write(msg)
        out.mkdir(parents=True, exist_ok=True)
        (out / "partial.tmp").write_text("partial")
        sys.exit(1)
    if mode == "reuse_error_then_fail":
        sys.stderr.write("retry failed unexpectedly\n")
        sys.exit(9)
    write_valid()
    sys.exit(0)
if mode == "unexpected_fail":
    sys.stderr.write("unexpected antismash failure\n")
    sys.exit(7)
if mode == "invalid_outputs":
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{stem}.gbk").write_text(
        "LOCUS       CM002275 12 bp DNA linear UNK 01-JAN-1980\n//\n"
    )
    (out / f"{stem}.json").write_text(json.dumps({"records": []}))
    with zipfile.ZipFile(out / f"{stem}.zip", "w") as handle:
        pass
    sys.exit(0)
sys.stderr.write("unknown stub mode\n")
sys.exit(99)
"""


def write_valid_prior(out):
    out.mkdir(parents=True, exist_ok=True)
    (out / "S1.gbk").write_text("LOCUS       OLD 10 bp DNA linear UNK 01-JAN-1980\n//\n")
    (out / "S1.json").write_text(
        json.dumps(
            {
                "records": [{"id": "CM002275", "areas": [], "features": []}],
                "reused": False,
                "prior": True,
            }
        )
    )
    with zipfile.ZipFile(out / "S1.zip", "w") as handle:
        handle.write(out / "S1.gbk", "S1.gbk")


class AntismashRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        install_python_wrapper(self.work)
        self.calls = self.work / "calls.log"
        write_executable(
            self.work / "bin" / "antismash",
            f"#!{python_bin()}\n" + ANTISMASH_STUB,
        )
        self.cmd, _ = render_command(
            "antismash_genomes_S1",
            {"skip_antismash_db_setup": True, "antismash_db_path": str(self.work / "db")},
        )
        self.work.joinpath("data/interim/processed-genbank").mkdir(parents=True)
        self.work.joinpath("data/interim/processed-genbank/S1.gbk").write_text(
            "LOCUS       S1 10 bp DNA linear UNK 01-JAN-1980\n//\n"
        )
        self.out = self.work / "data/interim/antismash/7.1.0/S1"
        self.parent = self.out.parent
        self.log = self.work / "logs/antismash/antismash/7.1.0/antismash_7.1.0-S1.log"

    def tearDown(self):
        self.tmp.cleanup()

    def run_antismash(self, mode):
        return run_rule(
            self.work,
            self.cmd,
            env={"STUB_MODE": mode, "STUB_CALLS": str(self.calls)},
        )

    def assert_no_temp_leftovers(self):
        for pattern in (".S1.reuse.*", ".S1.work.*", "S1.staging.*"):
            self.assertEqual(list(self.parent.glob(pattern)), [], pattern)

    def test_success_then_reuse_rerun_clears_stale_outputs(self):
        proc = self.run_antismash("success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1.gbk", "S1.json", "S1.zip"],
        )
        self.assertFalse(json.loads((self.out / "S1.json").read_text())["reused"])
        self.assert_no_temp_leftovers()

        # A stale extra file in the previous output must not survive a rerun;
        # the valid prior JSON is copied and offered via --reuse-result.
        (self.out / "stale_extra.txt").write_text("stale")
        proc = self.run_antismash("success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1.gbk", "S1.json", "S1.zip"],
        )
        self.assertTrue(json.loads((self.out / "S1.json").read_text())["reused"])
        calls = self.calls.read_text().splitlines()
        self.assertEqual(len(calls), 2)
        self.assertIn("--reuse-result", calls[1])
        self.assert_no_temp_leftovers()

    def test_zero_region_outputs_and_reuse_preserves_sample_basename(self):
        proc = self.run_antismash("zero_regions")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1.gbk", "S1.json", "S1.zip"],
        )
        data = json.loads((self.out / "S1.json").read_text())
        self.assertTrue(data["zero_regions"])
        self.assertEqual(data["records"][0]["areas"], [])
        self.assertFalse(data["reused"])
        self.assertIn(
            "valid antiSMASH outputs: 1 record(s), 3 zip member(s)",
            self.log.read_text(),
        )
        self.assert_no_temp_leftovers()

        # Rerun reuses the zero-region JSON. antiSMASH names outputs from the
        # --reuse-result basename, so the private copy must still be S1.json
        # and the declared S1.gbk/S1.json/S1.zip outputs must be produced.
        proc = self.run_antismash("zero_regions")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1.gbk", "S1.json", "S1.zip"],
        )
        data = json.loads((self.out / "S1.json").read_text())
        self.assertTrue(data["zero_regions"])
        self.assertTrue(data["reused"])
        self.assertEqual(data["records"][0]["areas"], [])
        calls = self.calls.read_text().splitlines()
        self.assertEqual(len(calls), 2)
        reuse_args = shlex.split(calls[1])
        reuse_path = Path(reuse_args[reuse_args.index("--reuse-result") + 1])
        self.assertEqual(reuse_path.name, "S1.json")
        self.assertEqual(list(self.parent.glob(".*reuse*")), [])
        self.assert_no_temp_leftovers()

    def test_documented_reuse_error_retries_from_input_and_succeeds(self):
        write_valid_prior(self.out)
        proc = self.run_antismash("reuse_error_then_success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        calls = self.calls.read_text().splitlines()
        self.assertEqual(len(calls), 2)
        self.assertIn("--reuse-result", calls[0])
        self.assertNotIn("--reuse-result", calls[1])
        self.assertIn("data/interim/processed-genbank/S1.gbk", calls[1])
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1.gbk", "S1.json", "S1.zip"],
        )
        data = json.loads((self.out / "S1.json").read_text())
        self.assertFalse(data.get("reused", False))
        self.assertFalse(data.get("prior", False))
        self.assertIn("Previous JSON result is invalid", self.log.read_text())
        self.assert_no_temp_leftovers()

    def test_unexpected_failure_does_not_accept_stale_outputs(self):
        write_valid_prior(self.out)
        self.log.parent.mkdir(parents=True, exist_ok=True)
        self.log.write_text(
            "ValueError: Detection results have changed. No results can be reused\n"
        )
        proc = self.run_antismash("unexpected_fail")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists(), "stale output must be removed on failure")
        calls = self.calls.read_text().splitlines()
        self.assertEqual(len(calls), 1, "stale logged error must not trigger retry")
        log = self.log.read_text()
        self.assertIn("unexpected antismash failure", log)
        self.assertIn("no documented reuse error", log)
        self.assert_no_temp_leftovers()

    def test_documented_error_with_failed_retry_stays_failed(self):
        write_valid_prior(self.out)
        proc = self.run_antismash("reuse_error_then_fail")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertEqual(len(self.calls.read_text().splitlines()), 2)
        self.assertIn("retry failed unexpectedly", self.log.read_text())
        self.assert_no_temp_leftovers()

    def test_zero_exit_with_invalid_outputs_fails_validation(self):
        proc = self.run_antismash("invalid_outputs")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertIn("antiSMASH JSON has no records", self.log.read_text())
        self.assert_no_temp_leftovers()


class CopyAntismashTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.src = self.work / "data/interim/antismash/7.1.0/S1"
        self.src.mkdir(parents=True)
        for name in ("S1.gbk", "S1.json", "S1.zip", "index.html", "regions.js"):
            (self.src / name).write_text(name)
        (self.src / "css").mkdir()
        (self.src / "css/style.css").write_text("body{}")
        self.out = self.work / "data/processed/genomes/antismash/7.1.0/S1"
        self.cmd, _ = render_command("copy_antismash_genomes_S1")

    def tearDown(self):
        self.tmp.cleanup()

    def test_rerun_replaces_output_and_validates_links(self):
        self.out.mkdir(parents=True)
        (self.out / "stale.txt").write_text("stale")
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        src_names = sorted(p.name for p in self.src.iterdir())
        self.assertEqual(sorted(p.name for p in self.out.iterdir()), src_names)
        self.assertEqual(len(src_names), 6)
        for entry in self.out.iterdir():
            self.assertTrue(entry.is_symlink(), entry)
            self.assertTrue(entry.exists(), entry)
        self.assertFalse((self.out / "stale.txt").exists())

        # Rerun when the output directory already exists must be idempotent.
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(sorted(p.name for p in self.out.iterdir()), src_names)
        self.assertEqual(list(self.out.parent.glob(".S1.staging.*")), [])

    def test_dangling_source_link_fails_closed(self):
        self.out.mkdir(parents=True)
        (self.out / "old.txt").write_text("old")
        (self.src / "broken.link").symlink_to(self.work / "does-not-exist")
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertEqual(list(self.out.parent.glob(".S1.staging.*")), [])

    def test_missing_required_output_link_fails_closed(self):
        (self.src / "S1.zip").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())


MIBIG_PYTHON_STUB = r"""#!/usr/bin/env bash
set -euo pipefail
[ "$1" = "scripts/get_mibig_data.py" ]
ls "$2" | sort > "$3"
"""


def make_mibig_tar(path, files, top="mibig_json_3.1"):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / top
        root.mkdir(parents=True)
        for name, content in files.items():
            (root / name).write_text(content)
        with tarfile.open(path, "w:gz") as archive:
            archive.add(root, arcname=top)
    return path


class MibigDownloadBranchTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        (self.work / "bin").mkdir(exist_ok=True)
        write_executable(self.work / "bin/python", MIBIG_PYTHON_STUB)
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
printf '%s %s\\n' "$out" "$url" >> "$STUB_WGET_LOG"
if [ "${STUB_WGET_RC:-0}" != "0" ]; then
  exit "${STUB_WGET_RC}"
fi
cp "$STUB_TARBALL" "$out"
""",
        )
        self.tar1 = make_mibig_tar(
            self.root / "mibig1.tar.gz",
            {
                "BGC000001.json": '{"id":"BGC000001"}\n',
                "BGC000002.json": '{"id":"BGC000002"}\n',
            },
        )
        self.tar2 = make_mibig_tar(
            self.root / "mibig2.tar.gz",
            {"BGC000003.json": '{"id":"BGC000003"}\n'},
        )
        self.cmd, _ = render_command("get_mibig_table")
        self.json_dir = self.work / "resources/mibig/json"
        self.csv = self.work / "resources/mibig/df_mibig_bgcs.csv"

    def tearDown(self):
        self.tmp.cleanup()

    def run_mibig(self, tarball, wget_rc=0):
        return run_rule(
            self.work,
            self.cmd,
            env={
                "STUB_TARBALL": str(tarball),
                "STUB_WGET_LOG": str(self.wget_log),
                "STUB_WGET_RC": str(wget_rc),
            },
        )

    def test_download_branch_is_rerun_safe_and_stale_free(self):
        self.json_dir.mkdir(parents=True)
        (self.json_dir / "STALE.json").write_text('{"id":"STALE"}\n')
        self.csv.parent.mkdir(parents=True, exist_ok=True)
        self.csv.write_text("stale\n")
        proc = self.run_mibig(self.tar1)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.json_dir.iterdir()),
            ["BGC000001.json", "BGC000002.json"],
        )
        self.assertEqual(
            self.csv.read_text().splitlines(),
            ["BGC000001.json", "BGC000002.json"],
        )
        self.assertFalse((self.work / "resources/mibig_json_3.1.tar.gz").exists())
        self.assertEqual(list((self.work / "resources/mibig").glob(".download.staging.*")), [])

        # Rerun with a different release: stale JSON and nesting must not occur.
        proc = self.run_mibig(self.tar2)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual([p.name for p in self.json_dir.iterdir()], ["BGC000003.json"])
        self.assertFalse((self.json_dir / "mibig_json_3.1").exists())
        self.assertEqual(self.csv.read_text().splitlines(), ["BGC000003.json"])
        self.assertEqual(len(self.wget_log.read_text().splitlines()), 2)

    def test_download_failure_removes_stale_outputs(self):
        self.json_dir.mkdir(parents=True)
        (self.json_dir / "STALE.json").write_text('{"id":"STALE"}\n')
        self.csv.parent.mkdir(parents=True, exist_ok=True)
        self.csv.write_text("stale\n")
        proc = self.run_mibig(self.tar1, wget_rc=42)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.json_dir.exists())
        self.assertFalse(self.csv.exists())
        self.assertFalse((self.work / "resources/mibig_json_3.1.tar.gz").exists())
        self.assertEqual(list((self.work / "resources/mibig").glob(".download.staging.*")), [])

    def test_wrong_archive_layout_and_python_failure_fail_closed(self):
        bad_tar = make_mibig_tar(
            self.root / "bad.tar.gz", {"BGC1.json": "{}\n"}, top="wrong_dir"
        )
        proc = self.run_mibig(bad_tar)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.json_dir.exists())
        self.assertFalse(self.csv.exists())
        self.assertFalse((self.work / "resources/mibig_json_3.1.tar.gz").exists())

        write_executable(
            self.work / "bin/python",
            "#!/usr/bin/env bash\necho boom >&2\nexit 7\n",
        )
        proc = self.run_mibig(self.tar1)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.json_dir.exists(), "partial JSON dir must be removed")
        self.assertFalse(self.csv.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
