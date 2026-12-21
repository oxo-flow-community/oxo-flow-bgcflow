#!/usr/bin/env python3
"""Executed + static regression tests for the 2026-12-21 audit findings.

- data warehouse ordering: every branch rule writing under the project
  processed directory is a depends_on of csv_to_parquet; a run_seqfu target
  plan pulls seqfu_combine before csv_to_parquet; the rendered csv_to_parquet
  rule shell converts tables/df_seqfu_stats.csv into a parquet with matching
  rows (parquet backend stubbed with JSON because pyarrow is not installed on
  the audit host; pandas reads the real CSV).
- downstream_bgc_prep change logs: the rendered rule shell stages then moves
  the directory; every published symlink_path resolves to the installed
  link (not the removed staging path). Real rule shell + real
  bgc_downstream_prep_selection.py; Bio.SeqIO/alive_progress are minimal
  stubs and the non-target helper scripts are stubs.
- bgc_count / antismash_overview shells: strict mode, stale-output removal,
  atomic temp output, fail-closed empty output (stubbed python tool).
- README/metadata coverage drift: metadata scope equals the rule manifest;
  ported branches are not listed as not ported.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest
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

HAS_PANDAS = python_has_modules("pandas")


def load_rules(path):
    with open(path, "rb") as handle:
        doc = tomllib.load(handle)
    return {r["name"]: r for r in doc.get("rules", [])}


def all_rules():
    rules = {}
    for path in (REPO / "main.oxoflow", REPO / "rules" / "branches.oxoflow"):
        rules.update(load_rules(path))
    return rules


def dry_plan(options=None, target=None):
    cmd = [
        oxo_bin(), "dry-run", str(REPO / "main.oxoflow"),
        "--samples", "first:1", "--json",
    ]
    for key, value in (options or {}).items():
        cmd.extend(["--arg", f"{key}={value}"])
    if target:
        cmd.extend(["--target", target])
    proc = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        raise AssertionError(f"dry-run failed rc={proc.returncode}\n{proc.stderr[-3000:]}")
    return json.loads(proc.stdout)


def render_rule(name, options=None):
    plan = dry_plan(options)
    for item in plan["plan"]:
        if item["name"] == name:
            return item["command"], item["status"]
    raise AssertionError(f"rule not found in plan: {name}")


class WarehouseDependencyContract(unittest.TestCase):
    def test_every_project_processed_producer_is_depended_on(self):
        rules = all_rules()
        warehouse = rules["csv_to_parquet"]
        deps = set(warehouse.get("depends_on", []))
        expected = set()
        for name, rule in rules.items():
            outputs = rule.get("output", [])
            if isinstance(outputs, str):
                outputs = [outputs]
            if any(str(o).startswith("data/processed/{config.project}/") for o in outputs):
                expected.add(name)
        expected.discard("csv_to_parquet")
        self.assertTrue(expected)
        missing = sorted(expected - deps)
        self.assertEqual(missing, [], f"processed producers missing from depends_on: {missing}")
        # The audit examples and other CSV-table producers are explicit.
        for name in (
            "seqfu_combine", "amrfinder_gather", "mash_convert", "fastani_convert",
            "deeptfactor_summary", "clinker_extract", "prepare_alleleome", "alleleome",
            "mmseqs2_extract_cog", "mmseqs2_annotate_cog", "summarize_bigslice_query",
            "annotate_bigfam_hits",
        ):
            self.assertIn(name, deps)
        # Unknown dependency names would be a typo.
        self.assertEqual(sorted(deps - set(rules)), [])

    def test_run_seqfu_target_plan_orders_seqfu_before_warehouse(self):
        plan = dry_plan({"run_seqfu": True}, target="csv_to_parquet")
        names = [p["name"] for p in plan["plan"]]
        self.assertIn("seqfu_combine", names)
        self.assertIn("seqfu_stats_genomes_S1", names)
        self.assertIn("csv_to_parquet", names)
        order = plan["execution_order"]
        self.assertLess(order.index("seqfu_combine"), order.index("csv_to_parquet"))
        self.assertEqual(plan["plan"][-1]["name"], "csv_to_parquet")
        item = next(p for p in plan["plan"] if p["name"] == "csv_to_parquet")
        self.assertEqual(item["status"], "run")

    def test_run_amrfinder_target_plan_includes_gather_before_warehouse(self):
        plan = dry_plan({"run_amrfinderplus": True}, target="csv_to_parquet")
        names = [p["name"] for p in plan["plan"]]
        self.assertIn("amrfinder_gather", names)
        order = plan["execution_order"]
        self.assertLess(order.index("amrfinder_gather"), order.index("csv_to_parquet"))

    def test_default_plan_unchanged_rule_count(self):
        plan = dry_plan()
        active = [p["name"] for p in plan["plan"] if p["status"] == "run"]
        self.assertIn("csv_to_parquet", active)
        self.assertNotIn("seqfu_combine", active)
        self.assertEqual(plan["summary"]["would_execute"], 18)


@unittest.skipUnless(HAS_PANDAS, "requires pandas in BGC_TEST_PYTHON for csv_to_parquet.py")
class CsvToParquetBranchSeqfuTest(unittest.TestCase):
    SITECUSTOMIZE = r'''
import json
import sys
import types
import pandas as pd


class _FakeFrame:
    def __init__(self, payload):
        self.columns = list(payload["columns"])
        self._rows = payload["rows"]
        self.shape = (len(self._rows), len(self.columns))

    def __len__(self):
        return len(self._rows)


def _write_parquet(self, path, *args, **kwargs):
    split = json.loads(self.to_json(orient="split", date_format="iso"))
    payload = {"columns": [str(c) for c in self.columns], "rows": split["data"]}
    with open(path, "w") as handle:
        json.dump(payload, handle)


def _read_parquet(path, *args, **kwargs):
    with open(path) as handle:
        return _FakeFrame(json.load(handle))


pd.DataFrame.to_parquet = _write_parquet
pd.read_parquet = _read_parquet

pq = types.ModuleType("pyarrow.parquet")


def _read_metadata(path):
    with open(path) as handle:
        data = json.load(handle)
    return types.SimpleNamespace(num_rows=len(data["rows"]),
                                 num_columns=len(data["columns"]))


def _read_table(path):
    with open(path) as handle:
        data = json.load(handle)
    return types.SimpleNamespace(num_rows=len(data["rows"]))


pq.read_metadata = _read_metadata
pq.read_table = _read_table
pa = types.ModuleType("pyarrow")
pa.parquet = pq
sys.modules["pyarrow"] = pa
sys.modules["pyarrow.parquet"] = pq
'''

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = make_workdir(self.root / "work")
        install_python_wrapper(self.work)
        self.site = self.root / "site"
        self.site.mkdir()
        (self.site / "sitecustomize.py").write_text(self.SITECUSTOMIZE)
        self.tables = self.work / "data/processed/genomes/tables"
        self.tables.mkdir(parents=True)
        self.write_tables()

    def tearDown(self):
        self.tmp.cleanup()

    def write_tables(self):
        (self.tables / "df_mibig_bgcs.csv").write_text(
            "mibig_id,biosyn_class\nBGC000001,NRPS\nBGC000002,PKS\n"
        )
        (self.tables / "df_gtdb_meta.csv").write_text(
            "genome_id,gtdb_taxonomy\nS1,d__Bacteria\n"
        )
        (self.tables / "df_antismash_7.1.0_summary.csv").write_text(
            "genome_id,region_count\nS1,2\n"
        )
        (self.tables / "df_seqfu_stats.csv").write_text(
            "genome_id,seqfu_count\nS1,3\nS2,4\n"
        )
        mash = self.work / "data/processed/genomes/mash"
        mash.mkdir(parents=True, exist_ok=True)
        (mash / "df_mash.csv").write_text("genome_id,mash\nS1,0.1\nS2,0.2\n")

    def read_fake_parquet(self, path):
        payload = json.loads(Path(path).read_text())
        return payload["columns"], payload["rows"]

    def test_seqfu_and_nested_branch_csv_become_parquet_rows(self):
        cmd, status = render_command("csv_to_parquet", {"run_seqfu": True})
        self.assertEqual(status, "run")
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        warehouse = self.work / "data/processed/genomes/data_warehouse"
        seqfu = warehouse / "tables/df_seqfu_stats.parquet"
        mash = warehouse / "mash/df_mash.parquet"
        self.assertTrue(seqfu.is_file())
        self.assertTrue(mash.is_file())
        cols, rows = self.read_fake_parquet(seqfu)
        self.assertEqual(cols, ["genome_id", "seqfu_count"])
        self.assertEqual(rows, [["S1", 3], ["S2", 4]])
        cols, rows = self.read_fake_parquet(mash)
        self.assertEqual(cols, ["genome_id", "mash"])
        self.assertEqual(len(rows), 2)
        self.assertTrue((warehouse / "tables/df_mibig_bgcs.parquet").is_file())

    def test_rerun_converts_updated_seqfu_rows(self):
        cmd, _ = render_command("csv_to_parquet", {"run_seqfu": True})
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        (self.tables / "df_seqfu_stats.csv").write_text(
            "genome_id,seqfu_count\nS1,3\nS2,4\nS3,5\n"
        )
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        seqfu = self.work / "data/processed/genomes/data_warehouse/tables/df_seqfu_stats.parquet"
        _, rows = self.read_fake_parquet(seqfu)
        self.assertEqual(rows, [["S1", 3], ["S2", 4], ["S3", 5]])

    def test_bad_branch_csv_fails_closed_and_removes_warehouse(self):
        cmd, _ = render_command("csv_to_parquet", {"run_seqfu": True})
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        (self.tables / "df_bad.csv").write_text("")
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse((self.work / "data/processed/genomes/data_warehouse").exists())


class DownstreamBgcPrepRuleTest(unittest.TestCase):
    """Real rule shell + real bgc_downstream_prep_selection.py.

    Bio.SeqIO and alive_progress are minimal stubs; bigslice_prep.py,
    get_bigscape_mapping.py and register_bgc_dataset.py are stubbed helpers.
    """

    SITECUSTOMIZE = r'''
import os
import sys
import types


class _Record:
    def __init__(self, path):
        self.id = os.path.splitext(os.path.basename(path))[0]
        original = "ORIG_" + os.path.basename(path)
        try:
            first = open(path).readline().strip()
            if first.startswith("ORIGINAL:"):
                original = first.split(":", 1)[1].strip()
        except OSError:
            pass
        self.description = "synthetic region"
        self.annotations = {
            "structured_comment": {
                "antiSMASH-Data": {"Original ID": original}
            }
        }


bio = types.ModuleType("Bio")
seqio = types.ModuleType("Bio.SeqIO")
seqio.parse = lambda path, fmt="genbank": iter([_Record(path)])
bio.SeqIO = seqio
sys.modules["Bio"] = bio
sys.modules["Bio.SeqIO"] = seqio

alive = types.ModuleType("alive_progress")


class _Bar:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def __call__(self, *args, **kwargs):
        pass


alive.alive_bar = lambda *a, **k: _Bar()
sys.modules["alive_progress"] = alive
'''

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.work = self.root / "work"
        (self.work / "scripts").mkdir(parents=True)
        (self.work / "bin").mkdir()
        shutil.copy2(
            REPO / "scripts" / "bgc_downstream_prep_selection.py",
            self.work / "scripts" / "bgc_downstream_prep_selection.py",
        )
        self.write_helper("bigslice_prep.py", (
            "import sys, pathlib\n"
            "out = pathlib.Path(sys.argv[-1])\n"
            "out.parent.mkdir(parents=True, exist_ok=True)\n"
            "out.write_text('genome_id\\ttaxonomy\\nS1\\td__Bacteria\\n')\n"
        ))
        self.write_helper("get_bigscape_mapping.py", (
            "import sys, pathlib\n"
            "out = pathlib.Path(sys.argv[2])\n"
            "out.write_text('genome_id\\tbgc_id\\nS1\\tS1.region001\\n')\n"
        ))
        self.write_helper("register_bgc_dataset.py", "import sys\nsys.exit(0)\n")
        install_python_wrapper(self.work)
        self.site = self.root / "site"
        self.site.mkdir()
        (self.site / "sitecustomize.py").write_text(self.SITECUSTOMIZE)
        for sample in ("S1", "S2"):
            sample_dir = self.work / "data/interim/antismash/7.1.0" / sample
            sample_dir.mkdir(parents=True)
            (sample_dir / f"{sample}.json").write_text("{}\n")
            (sample_dir / f"{sample}.gbk").write_text(f"ORIGINAL: ORIGF_{sample}\n")
            (sample_dir / f"{sample}.region001.gbk").write_text(
                f"ORIGINAL: ORIG_{sample}.region001\n"
            )
        tables = self.work / "data/processed/genomes/tables"
        tables.mkdir(parents=True)
        (tables / "df_gtdb_meta.csv").write_text("genome_id,gtdb_taxonomy\nS1,d__Bacteria\n")

    def tearDown(self):
        self.tmp.cleanup()

    def write_helper(self, name, text):
        path = self.work / "scripts" / name
        path.write_text(text)

    def assert_change_logs_final(self):
        version_dir = self.work / "data/interim/bgcs/genomes/7.1.0"
        self.assertTrue(version_dir.is_dir())
        self.assertEqual(
            list((self.work / "data/interim/bgcs/genomes").glob(".7.1.0.staging.*")), []
        )
        logs = sorted(version_dir.glob("*/*-change_log.json"))
        self.assertEqual([p.parent.name for p in logs], ["S1"])
        seen = 0
        for log_path in logs:
            payload = json.loads(log_path.read_text())
            for mapping in payload.values():
                for value in mapping.values():
                    entries = value if isinstance(value, list) else [value]
                    for entry in entries:
                        seen += 1
                        symlink_path = Path(entry["symlink_path"])
                        self.assertNotIn(".staging", str(symlink_path))
                        target = symlink_path if symlink_path.is_absolute() else self.work / symlink_path
                        self.assertTrue(target.is_symlink(), f"not a symlink: {target}")
                        self.assertTrue(target.exists(), f"dangling symlink_path: {target}")
                        self.assertEqual(
                            target.resolve(),
                            (self.work / entry["target_path"]).resolve(),
                        )
        self.assertEqual(seen, 2)

    def test_rule_shell_publishes_existing_final_symlink_paths(self):
        cmd, status = render_rule("downstream_bgc_prep")
        self.assertEqual(status, "run")
        self.assertIn(
            'bgc_downstream_prep_selection.py "$LIST_TMP" "$STAGE_DIR" "$VERSION_DIR"',
            cmd,
        )
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assert_change_logs_final()
        # Rerun is idempotent and still points at installed links.
        proc = run_rule(self.work, cmd, env={"PYTHONPATH": str(self.site)})
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assert_change_logs_final()

    def test_direct_two_arg_cli_keeps_output_dir_paths(self):
        # Backward-compatible direct invocation (no staging move): symlink_path
        # stays inside the given output dir.
        list_file = self.work / "direct_list.txt"
        list_file.write_text(
            "data/interim/antismash/7.1.0/S1/S1.gbk\n"
            "data/interim/antismash/7.1.0/S1/S1.region001.gbk\n"
        )
        out = self.work / "direct_out"
        env = dict(
            os.environ,
            PATH=f"{self.work / 'bin'}:{os.environ.get('PATH', '')}",
            PYTHONPATH=str(self.site),
        )
        proc = subprocess.run(
            [python_bin(), "scripts/bgc_downstream_prep_selection.py", str(list_file), str(out)],
            cwd=str(self.work), env=env, capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        log = json.loads((out / "S1" / "S1-change_log.json").read_text())
        entries = []
        for value in log["S1"].values():
            entries.extend(value if isinstance(value, list) else [value])
        self.assertEqual(len(entries), 2)
        for entry in entries:
            path = Path(entry["symlink_path"])
            self.assertTrue(path.is_symlink())
            self.assertTrue(path.exists())
            self.assertEqual(path.parent, out / "S1")


class HardenedShellsTest(unittest.TestCase):
    def test_bgc_count_and_overview_shells_are_strict_and_atomic(self):
        rules = load_rules(REPO / "main.oxoflow")
        for name in ("bgc_count", "antismash_overview"):
            shell = rules[name]["shell"]
            for token in (
                "set -euo pipefail\n",
                'OUT_TMP="${OUT}.tmp.$$"',
                "trap 'rm -f \"$OUT_TMP\"' EXIT",
                'rm -f "$OUT" "$OUT_TMP"',
                '[ -s "$OUT_TMP" ]',
                'mv "$OUT_TMP" "$OUT"',
            ):
                self.assertIn(token, shell, f"{name}: missing {token!r}")

    def run_hardened(self, rule_name, out_rel, env):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = make_workdir(Path(tmp.name) / "work")
        write_executable(
            work / "bin" / "python",
            """#!/usr/bin/env bash
set -euo pipefail
args=("$@")
script="${args[0]:-}"
case "$script" in
  *get_bgc_counts.py) out="${args[3]}" ;;
  *get_antismash_overview.py) out="${args[2]}" ;;
  *) echo "unexpected script $script" >&2; exit 2 ;;
esac
if [ "${STUB_FAIL:-0}" = "1" ]; then exit 7; fi
if [ "${STUB_EMPTY:-0}" = "1" ]; then : > "$out"; exit 0; fi
printf '{"ok":true}\\n' > "$out"
""",
        )
        cmd, status = render_rule(rule_name)
        self.assertEqual(status, "run")
        out = work / out_rel
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale\n")
        proc = run_rule(work, cmd, env=env)
        return proc, out

    def test_failure_removes_stale_output(self):
        for rule, rel in (
            ("bgc_count_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_counts.json"),
            ("antismash_overview_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_overview.json"),
        ):
            with self.subTest(rule=rule):
                proc, out = self.run_hardened(rule, rel, {"STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())

    def test_empty_output_fails_closed(self):
        for rule, rel in (
            ("bgc_count_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_counts.json"),
            ("antismash_overview_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_overview.json"),
        ):
            with self.subTest(rule=rule):
                proc, out = self.run_hardened(rule, rel, {"STUB_EMPTY": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())

    def test_success_writes_output_without_temp_debris(self):
        for rule, rel in (
            ("bgc_count_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_counts.json"),
            ("antismash_overview_genomes_S1", "data/interim/antismash/7.1.0/S1_bgc_overview.json"),
        ):
            with self.subTest(rule=rule):
                proc, out = self.run_hardened(rule, rel, {})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(json.loads(out.read_text()), {"ok": True})
                self.assertEqual(list(out.parent.glob(out.name + ".tmp.*")), [])


class DocsMetadataCoverageTest(unittest.TestCase):
    def test_metadata_scope_matches_rule_manifest(self):
        names = sorted(all_rules())
        meta = json.loads((REPO / "metadata.json").read_text())
        self.assertEqual(meta["rule_count"], len(names))
        self.assertEqual(sorted(meta["scope"]), names)

    def test_portable_branches_are_not_listed_as_not_ported(self):
        readme = (REPO / "README.md").read_text()
        not_ported = readme.split("## Not ported", 1)[1].split("## Test", 1)[0]
        for branch in ("PPanGGOLiN", "LsABGC", "Alleleome", "BGC comparison"):
            self.assertNotIn(branch, not_ported)
        meta = json.loads((REPO / "metadata.json").read_text())
        excluded = " ".join(meta.get("excluded", []))
        for branch in ("PPanGGOLiN", "LsABGC", "Alleleome", "BGC comparison"):
            self.assertNotIn(branch, excluded)
        # They are documented as ported in the fidelity table instead.
        fidelity = readme.split("## Not ported", 1)[0]
        for branch in ("PPanGGOLiN", "lsaBGC", "Alleleome", "BGC comparison"):
            self.assertIn(branch, fidelity)
        for token in (
            "ppanggolin_genome_spot_modules",
            "lsabgc_autoanalyze",
            "prepare_alleleome_fasta",
            "mmseqs2_annotate_cog",
        ):
            self.assertIn(token, meta["scope"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
