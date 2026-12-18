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

SUCCESS_PYTHON = r"""#!/usr/bin/env bash
set -euo pipefail
last=""
for arg in "$@"; do last="$arg"; done
mkdir -p "$(dirname "$last")"
printf 'ok-from-stub\n' > "$last"
"""

FAIL_PYTHON = r"""#!/usr/bin/env bash
echo "stub python failure" >&2
exit 7
"""


class StrictGatherRuleTests(unittest.TestCase):
    CASES = [
        ("fix_gtdb_taxonomy", {}, "data/processed/genomes/tables/df_gtdb_meta.csv", "data/interim/tmp/genomes"),
        (
            "antismash_overview_gather",
            {},
            "data/processed/genomes/tables/df_regions_antismash_7.1.0.csv",
            "data/interim/bgcs/genomes/tmp/7.1.0",
        ),
        (
            "antismash_summary",
            {},
            "data/processed/genomes/tables/df_antismash_7.1.0_summary.csv",
            "data/interim/tmp/genomes/7.1.0",
        ),
        (
            "seqfu_combine",
            {"run_seqfu": True},
            "data/processed/genomes/tables/df_seqfu_stats.csv",
            "data/interim/tmp/genomes",
        ),
        (
            "amrfinder_gather",
            {"run_amrfinderplus": True},
            "data/processed/genomes/tables/df_amrfinderplus.csv",
            "data/interim/tmp/genomes",
        ),
        (
            "deeptfactor_summary",
            {"run_deeptfactor": True},
            "data/processed/genomes/tables/df_deeptfactor.csv",
            "data/interim/tmp/genomes",
        ),
    ]

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")

    def tearDown(self):
        self.tmp.cleanup()

    def test_success_and_failure_paths_are_strict_and_atomic(self):
        for rule, args, output_rel, work_tmp_rel in self.CASES:
            with self.subTest(rule=rule):
                output = self.work / output_rel
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("stale\n")
                cmd, _ = render_command(rule, args)
                write_executable(self.work / "bin/python", SUCCESS_PYTHON)
                proc = run_rule(self.work, cmd, script_name=f".{rule}.ok.sh")
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(output.is_file())
                self.assertEqual(output.read_text(), "ok-from-stub\n")
                work_tmp = self.work / work_tmp_rel
                if work_tmp.exists():
                    self.assertEqual(
                        [p.name for p in work_tmp.iterdir() if p.name.startswith("df_")],
                        [],
                    )
                self.assertEqual(list(output.parent.glob("*.tmp.*")), [])

                output.write_text("stale-again\n")
                write_executable(self.work / "bin/python", FAIL_PYTHON)
                proc = run_rule(self.work, cmd, script_name=f".{rule}.fail.sh")
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(output.exists(), "stale output must not survive failure")
                self.assertEqual(list(output.parent.glob("*.tmp.*")), [])
                if work_tmp.exists():
                    self.assertEqual(
                        [p.name for p in work_tmp.iterdir() if p.name.startswith("df_")],
                        [],
                    )


class StrictInstallRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")

    def tearDown(self):
        self.tmp.cleanup()

    def test_automlst_install_failure_is_not_masked_by_cleanup_rm(self):
        write_executable(
            self.work / "bin/wget",
            """#!/usr/bin/env bash
set -euo pipefail
out=""
while [ "$#" -gt 0 ]; do
  case "$1" in -O) out="$2"; shift 2 ;; *) shift ;; esac
done
echo "not a zip" > "$out"
""",
        )
        cmd, _ = render_command("install_automlst_wrapper", {"run_automlst": True})
        output = self.work / "resources/automlst-simplified-wrapper-main/reducedcore.hmm"
        output.parent.mkdir(parents=True)
        output.write_text("stale\n")
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(output.exists())

    def test_fetch_bigslice_db_failure_is_not_masked_by_cleanup_rm(self):
        write_executable(
            self.work / "bin/wget",
            """#!/usr/bin/env bash
set -euo pipefail
printf 'not a zip' > full_run_result.zip
""",
        )
        cmd, _ = render_command("fetch_bigslice_db", {"run_query_bigslice": True})
        output = self.work / "resources/bigslice/full_run_result"
        output.mkdir(parents=True)
        (output / "old.txt").write_text("stale\n")
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(output.exists())

    def test_install_checkm_stops_at_failed_download(self):
        marker = self.work / "checkm-called"
        write_executable(self.work / "bin/wget", "#!/usr/bin/env bash\nexit 9\n")
        write_executable(
            self.work / "bin/checkm",
            f"#!/usr/bin/env bash\ntouch '{marker}'\n",
        )
        cmd, _ = render_command("install_checkm", {"run_checkm": True})
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())

    def test_install_gtdbtk_stops_at_failed_download(self):
        marker = self.work / "tar-called"
        write_executable(self.work / "bin/wget", "#!/usr/bin/env bash\nexit 9\n")
        write_executable(
            self.work / "bin/tar",
            f"#!/usr/bin/env bash\ntouch '{marker}'\n",
        )
        cmd, _ = render_command("install_gtdbtk", {"run_gtdbtk": True})
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())

    def test_install_eggnog_stops_at_failed_download(self):
        marker = self.work / "create-dbs-called"
        write_executable(
            self.work / "bin/download_eggnog_data.py",
            "#!/usr/bin/env bash\nexit 9\n",
        )
        write_executable(
            self.work / "bin/create_dbs.py",
            f"#!/usr/bin/env bash\ntouch '{marker}'\n",
        )
        cmd, _ = render_command("install_eggnog", {"run_eggnog": True})
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())

    def test_install_lsabgc_stops_at_failed_download(self):
        marker = self.work / "setup-called"
        write_executable(self.work / "bin/wget", "#!/usr/bin/env bash\nexit 9\n")
        write_executable(self.work / "bin/pip", "#!/usr/bin/env bash\nexit 0\n")
        write_executable(
            self.work / "bin/setup_annotation_dbs.py",
            f"#!/usr/bin/env bash\ntouch '{marker}'\n",
        )
        cmd, _ = render_command("install_lsabgc_db", {"run_lsabgc": True})
        proc = run_rule(self.work, cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(marker.exists())


class CopyLogChangesRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = make_workdir(Path(self.tmp.name) / "work")
        self.src = self.work / "data/interim/bgcs/genomes/7.1.0"
        self.out = self.work / "data/processed/genomes/log_changes/7.1.0"
        self.cmd, _ = render_command("copy_log_changes")

    def tearDown(self):
        self.tmp.cleanup()

    def test_atomic_rerun_and_failure_when_no_logs(self):
        for sample in ("S1", "S2"):
            d = self.src / sample
            d.mkdir(parents=True)
            (d / f"{sample}-change_log.json").write_text(
                '{"%s": {"%s.gbk": {}}}\n' % (sample, sample)
            )
        self.out.mkdir(parents=True)
        (self.out / "stale-change_log.json").write_text("stale\n")
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1-change_log.json", "S2-change_log.json"],
        )
        proc = run_rule(self.work, self.cmd)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            sorted(p.name for p in self.out.iterdir()),
            ["S1-change_log.json", "S2-change_log.json"],
        )

        for sample in ("S1", "S2"):
            (self.src / sample / f"{sample}-change_log.json").unlink()
        proc = run_rule(self.work, self.cmd)
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
