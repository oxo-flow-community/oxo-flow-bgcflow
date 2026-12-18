import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (
    make_workdir,
    render_command,
    run_rule,
    write_executable,
)

ROARY_STUB = r"""#!/usr/bin/env bash
set -euo pipefail
out=""
while [ "$#" -gt 0 ]; do
  if [ "$1" = "-f" ]; then out="$2"; shift 2; else shift; fi
done
printf '%s\n' "$*" >> "$STUB_CALLS"
mode="${STUB_MODE:-success}"
case "$mode" in
  success)
    printf 'Gene\tAnnotation\nG1\talpha\nG2\tbeta\n' > "$out/summary_statistics.txt"
    echo "real" > "$out/roary_extra.txt"
    ;;
  degenerate)
    echo "Got a sequence without letters" >&2
    ;;
  degenerate_unrelated)
    echo "some unrelated degenerate message" >&2
    ;;
  fail)
    echo "BOOM roary failure" >&2
    exit 2
    ;;
  *)
    echo "unknown mode" >&2
    exit 99
    ;;
esac
"""


class RoaryRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.calls = self.work / "calls.log"
        write_executable(self.work / "bin/roary", ROARY_STUB)
        self.out = self.work / "data/interim/roary/genomes"
        self.log = self.work / "logs/roary/roary-genomes.log"

    def tearDown(self):
        self.tmp.cleanup()

    def cmd(self, fallback=False):
        command, _ = render_command(
            "roary",
            {
                "run_roary": True,
                "roary_allow_degenerate_fallback": fallback,
            },
        )
        return command

    def run_roary(self, mode, fallback=False):
        return run_rule(
            self.work,
            self.cmd(fallback),
            env={"STUB_MODE": mode, "STUB_CALLS": str(self.calls)},
        )

    def test_real_success_replaces_stale_outputs_and_roary_out_copies_fresh(self):
        self.out.mkdir(parents=True)
        (self.out / "summary_statistics.txt").write_text("stale\n")
        (self.out / "summary_statistics.txt.mini_fallback_note").write_text("stale\n")
        (self.out / "stale.txt").write_text("stale\n")
        proc = self.run_roary("success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["roary_extra.txt", "summary_statistics.txt"],
        )
        self.assertEqual(
            len((self.out / "summary_statistics.txt").read_text().splitlines()), 3
        )
        self.assertFalse((self.out / "summary_statistics.txt.mini_fallback_note").exists())
        self.assertEqual(list((self.work / "data/interim/roary").glob("*.staging.*")), [])
        self.assertEqual(list((self.work / "data/interim/roary").glob("*.work.*")), [])

        processed = self.work / "data/processed/genomes/roary"
        processed.mkdir(parents=True)
        (processed / "stale.txt").write_text("stale\n")
        out_cmd, _ = render_command("roary_out", {"run_roary": True})
        proc = run_rule(
            self.work,
            out_cmd,
            env={
                "STUB_MODE": "success",
                "STUB_CALLS": str(self.calls),
            },
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in processed.iterdir()),
            ["roary_extra.txt", "summary_statistics.txt"],
        )
        self.assertEqual(
            len((processed / "summary_statistics.txt").read_text().splitlines()), 3
        )

    def test_degenerate_fallback_is_gated_and_provenanced(self):
        self.out.mkdir(parents=True)
        (self.out / "summary_statistics.txt").write_text("stale\n")
        proc = self.run_roary("degenerate", fallback=False)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists(), "stale summary must be removed")
        log = self.log.read_text()
        self.assertIn("refusing placeholder success", log)
        self.assertIn("Got a sequence without letters", log)

        self.out.mkdir(parents=True)
        (self.out / "stale.txt").write_text("stale\n")
        proc = self.run_roary("degenerate", fallback=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        summary = self.out / "summary_statistics.txt"
        self.assertTrue(summary.is_file())
        self.assertEqual(len(summary.read_text().splitlines()), 1)
        note = self.out / "summary_statistics.txt.mini_fallback_note"
        self.assertTrue(note.is_file())
        text = note.read_text()
        self.assertIn("Got a sequence without letters", text)
        self.assertIn("fallback=header_only", text)
        self.assertIn("HONESTY:", text)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["summary_statistics.txt", "summary_statistics.txt.mini_fallback_note"],
        )

    def test_fallback_rejects_unrelated_messages_and_stale_log_history(self):
        self.out.mkdir(parents=True)
        (self.out / "summary_statistics.txt").write_text("stale\n")
        self.log.parent.mkdir(parents=True)
        self.log.write_text("Got a sequence without letters\n")
        proc = self.run_roary("degenerate_unrelated", fallback=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())

    def test_real_failure_is_never_hidden_even_with_fallback_flag(self):
        self.out.mkdir(parents=True)
        (self.out / "summary_statistics.txt").write_text("stale\n")
        proc = self.run_roary("fail", fallback=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())
        log = self.log.read_text()
        self.assertIn("BOOM roary failure", log)
        self.assertIn("fail-closed", log)

    def test_roary_out_fails_and_clears_stale_when_source_missing(self):
        processed = self.work / "data/processed/genomes/roary"
        processed.mkdir(parents=True)
        (processed / "stale.txt").write_text("stale\n")
        self.out.mkdir(parents=True)
        (self.out / "other.txt").write_text("no summary")
        out_cmd, _ = render_command("roary_out", {"run_roary": True})
        proc = run_rule(self.work, out_cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(processed.exists())


MASH_STUB = r"""#!/usr/bin/env bash
set -euo pipefail
list=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -l) list="$2"; shift 2 ;;
    -s|-p) shift 2 ;;
    *) shift ;;
  esac
done
printf '%s\n' "$*" >> "$STUB_CALLS"
if [ "${STUB_RC:-0}" != "0" ]; then echo "mash failed" >&2; exit "${STUB_RC}"; fi
echo "matrix genomes=$(wc -l < "$list" | tr -d ' ')"
echo "row"
"""

FASTANI_STUB = r"""#!/usr/bin/env bash
set -euo pipefail
out=""
list=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -o) out="$2"; shift 2 ;;
    --ql|--rl) list="$2"; shift 2 ;;
    -t) shift 2 ;;
    *) shift ;;
  esac
done
printf '%s\n' "$*" >> "$STUB_CALLS"
if [ "${STUB_RC:-0}" != "0" ]; then echo "fastANI failed" >&2; exit "${STUB_RC}"; fi
n=$(wc -l < "$list" | tr -d ' ')
echo "query" > "$out"
for i in $(seq 1 "$n"); do echo "row$i" >> "$out"; done
echo "matrix $n" > "${out}.matrix"
"""


class MashFastaniTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.calls = self.work / "calls.log"
        for sample in ("S1", "S2"):
            p = self.work / f"data/interim/fasta/{sample}.fna"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(">c\nACGT\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_mash_rerun_is_idempotent_and_fail_closed(self):
        write_executable(self.work / "bin/mash", MASH_STUB)
        cmd, _ = render_command("mash", {"run_mash": True})
        list_file = self.work / "data/interim/mash/genomes/mash_in.txt"
        matrix = self.work / "data/interim/mash/genomes/triangle_distance_matrix.tsv"
        list_file.parent.mkdir(parents=True)
        list_file.write_text("\n".join(["old"] * 7) + "\n")
        matrix.write_text("stale\n")
        for _ in range(2):
            proc = run_rule(
                self.work,
                cmd,
                env={"STUB_CALLS": str(self.calls), "STUB_RC": "0"},
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            lines = list_file.read_text().splitlines()
            self.assertEqual(lines, ["data/interim/fasta/S1.fna", "data/interim/fasta/S2.fna"])
            self.assertEqual(
                matrix.read_text().splitlines(),
                ["matrix genomes=2", "row"],
            )
        self.assertEqual(list(list_file.parent.glob("*.tmp.*")), [])

        matrix.write_text("stale\n")
        proc = run_rule(
            self.work,
            cmd,
            env={"STUB_CALLS": str(self.calls), "STUB_RC": "5"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(list_file.exists())
        self.assertFalse(matrix.exists())

    def test_fastani_rerun_is_idempotent_and_fail_closed(self):
        write_executable(self.work / "bin/fastANI", FASTANI_STUB)
        cmd, _ = render_command("fastani", {"run_fastani": True})
        list_file = self.work / "data/interim/fastani/genomes/fastani_in.txt"
        out = self.work / "data/interim/fastani/genomes/fastani_out.tsv"
        matrix = self.work / "data/interim/fastani/genomes/fastani_out.tsv.matrix"
        list_file.parent.mkdir(parents=True)
        list_file.write_text("old\n" * 4)
        out.write_text("stale\n")
        matrix.write_text("stale\n")
        for _ in range(2):
            proc = run_rule(
                self.work,
                cmd,
                env={"STUB_CALLS": str(self.calls), "STUB_RC": "0"},
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                list_file.read_text().splitlines(),
                ["data/interim/fasta/S1.fna", "data/interim/fasta/S2.fna"],
            )
            self.assertEqual(out.read_text().splitlines(), ["query", "row1", "row2"])
            self.assertEqual(matrix.read_text().splitlines(), ["matrix 2"])
        self.assertEqual(list(list_file.parent.glob("*.tmp.*")), [])

        out.write_text("stale\n")
        matrix.write_text("stale\n")
        proc = run_rule(
            self.work,
            cmd,
            env={"STUB_CALLS": str(self.calls), "STUB_RC": "6"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(list_file.exists())
        self.assertFalse(out.exists())
        self.assertFalse(matrix.exists())


class GetphyloPrepTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.src = self.work / "data/interim/bgcs/genomes/7.1.0"
        self.src.mkdir(parents=True)
        for name in ("A.region001.gbk", "B.region001.gbk"):
            (self.src / name).write_text(name)
        self.out = self.work / "data/interim/getphylo/tmp/genomes_7.1.0"
        self.cmd, _ = render_command("getphylo_prep", {"run_getphylo": True})

    def tearDown(self):
        self.tmp.cleanup()

    def test_fresh_copy_and_rerun_clears_stale(self):
        self.out.mkdir(parents=True)
        (self.out / "stale.gbk").write_text("stale")
        for _ in range(2):
            proc = run_rule(self.work, self.cmd)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                sorted(p.name for p in self.out.iterdir()),
                ["A.region001.gbk", "B.region001.gbk"],
            )
        self.assertEqual(list(self.out.parent.glob("*.staging.*")), [])

    def test_empty_input_fails_and_clears_stale(self):
        self.out.mkdir(parents=True)
        (self.out / "stale.gbk").write_text("stale")
        (self.src / "A.region001.gbk").unlink()
        (self.src / "B.region001.gbk").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
