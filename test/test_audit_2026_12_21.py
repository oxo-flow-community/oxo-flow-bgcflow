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
  complete upstream v1.1.2 rule-name sweep (171 declarations in
  test/fixtures/upstream-v1.1.2-rules.txt) classifies every upstream rule as
  ported or explicit-unported, asserts all 50 unported rules are disclosed
  exactly once in README Not ported and metadata excluded, intersects both
  inventories with the manifest, and mutation-tests those guards.
- Python 3.9/3.10 compatibility: tomllib/tomli when available plus a built-in
  [[rules]] fallback parser (no unconditional tomllib import; AST-checked).
"""

import ast
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:  # Python >= 3.11
    import tomllib
except ModuleNotFoundError:  # Python 3.9 / 3.10
    try:
        import tomli as tomllib  # type: ignore[no-redef]
    except ModuleNotFoundError:
        tomllib = None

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


def _parse_rules_fallback(path):
    """Minimal [[rules]] parser for Python 3.9/3.10 when no TOML library is
    installed (stdlib tomllib starts at 3.11). Extracts the fields this test
    suite consumes (name, output, depends_on, shell); the full TOML parser is
    used whenever available."""
    text = Path(path).read_text()
    rules = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
        name_m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if not name_m:
            continue
        rule = {"name": name_m.group(1)}
        shell_m = re.search(r'(?ms)^shell\s*=\s*"""(.*?)"""', block)
        if shell_m is None:
            shell_m = re.search(r"(?ms)^shell\s*=\s*'''(.*?)'''", block)
        if shell_m is not None:
            rule["shell"] = shell_m.group(1)
        for key in ("output", "depends_on"):
            array_m = re.search(r"(?ms)^" + key + r"\s*=\s*\[(.*?)\]", block)
            if array_m is not None:
                rule[key] = re.findall(r'"([^"]*)"', array_m.group(1))
        rules[rule["name"]] = rule
    return rules


def load_rules(path):
    if tomllib is not None:
        with open(path, "rb") as handle:
            doc = tomllib.load(handle)
        return {r["name"]: r for r in doc.get("rules", [])}
    return _parse_rules_fallback(path)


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


UPSTREAM_RULES_FIXTURE = REPO / "test" / "fixtures" / "upstream-v1.1.2-rules.txt"
# Port-only rules have no same-named upstream declaration: the v6 antiSMASH
# twins split upstream's conditional duplicate declarations, install_* are
# port installers replacing upstream env post-deploy steps, and prokka_gbk is
# a port-only GBK-input branch (upstream's processed-GenBank copy is the
# unported copy_prokka_gbk).
PORT_ONLY_RULES = {
    "antismash_v6": "v6 twin of upstream antismash",
    "antismash_db_setup_v6": "v6 twin of upstream antismash_db_setup",
    "install_amrfinder": "port installer for upstream amrfinderplus",
    "install_bigslice": "port installer for upstream bigslice",
    "prokka_gbk": "port-only GBK-input Prokka branch",
}


def upstream_rules_v112():
    lines = [line.strip() for line in UPSTREAM_RULES_FIXTURE.read_text().splitlines()]
    return [line for line in lines if line and not line.startswith("#")]


def _strip_paths(text):
    """Blank path-like tokens so referenced workflow files (e.g.
    workflow/rules/prokka.smk) are not misread as unported rule claims."""
    text = re.sub(r"[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)+", " ", text)
    return re.sub(r"[A-Za-z0-9_-]+\.[A-Za-z0-9_]+", " ", text)


def _claimed_rule_names(text):
    cleaned = _strip_paths(text)
    return set(
        re.findall(r"(?<![A-Za-z0-9_])[a-z][a-z0-9_]*(?![A-Za-z0-9_])", cleaned)
    )


def _name_count(text, name):
    cleaned = _strip_paths(text)
    return len(
        re.findall(
            r"(?<![A-Za-z0-9_])" + re.escape(name) + r"(?![A-Za-z0-9_])",
            cleaned,
        )
    )


def _disclosure_errors(readme_text, excluded_entries, manifest, upstream_rules):
    errors = []
    if "## Not ported" not in readme_text:
        return ["README missing '## Not ported' section"]
    after = readme_text.split("## Not ported", 1)[1]
    if "## Test" not in after:
        return ["README Not ported section has no following '## Test' boundary"]
    not_ported = after.split("## Test", 1)[0]
    if not excluded_entries:
        errors.append("metadata excluded list is empty")
    excluded_text = " ".join(excluded_entries)
    unported = set(upstream_rules) - set(manifest)
    if len(upstream_rules) != 171 or len(set(upstream_rules)) != 171:
        errors.append(f"upstream fixture must list 171 unique rules, got {len(upstream_rules)}")
    if len(unported) != 50:
        errors.append(f"upstream sweep expected 50 unported rules, got {len(unported)}")
    port_only = set(manifest) - set(upstream_rules)
    if port_only != set(PORT_ONLY_RULES):
        errors.append(
            "port-only rule classification drift: "
            f"unclassified={sorted(port_only - set(PORT_ONLY_RULES))}, "
            f"stale={sorted(set(PORT_ONLY_RULES) - port_only)}"
        )
    for name in PORT_ONLY_RULES:
        if name not in readme_text:
            errors.append(f"README missing port-only rule classification entry {name}")
    readme_claims = _claimed_rule_names(not_ported)
    meta_claims = _claimed_rule_names(excluded_text)
    missing_readme = sorted(unported - readme_claims)
    missing_meta = sorted(unported - meta_claims)
    if missing_readme:
        errors.append(f"README Not ported missing upstream rules: {missing_readme}")
    if missing_meta:
        errors.append(f"metadata excluded missing upstream rules: {missing_meta}")
    ported_in_readme = sorted(set(manifest) & readme_claims)
    ported_in_meta = sorted(set(manifest) & meta_claims)
    if ported_in_readme:
        errors.append(f"README Not ported claims ported manifest rules: {ported_in_readme}")
    if ported_in_meta:
        errors.append(f"metadata excluded claims ported manifest rules: {ported_in_meta}")
    for label, text in (("README Not ported", not_ported), ("metadata excluded", excluded_text)):
        wrong_counts = sorted(
            (name, _name_count(text, name))
            for name in unported
            if _name_count(text, name) != 1
        )
        if wrong_counts:
            errors.append(f"{label} unported rule counts != 1: {wrong_counts}")
    return errors


class DocsMetadataCoverageTest(unittest.TestCase):
    def test_metadata_scope_matches_rule_manifest(self):
        names = sorted(all_rules())
        meta = json.loads((REPO / "metadata.json").read_text())
        self.assertEqual(meta["rule_count"], len(names))
        self.assertEqual(sorted(meta["scope"]), names)

    def test_upstream_rule_sweep_classification(self):
        manifest = set(all_rules())
        upstream = upstream_rules_v112()
        self.assertEqual(len(upstream), 171)
        self.assertEqual(len(set(upstream)), 171)
        unported = set(upstream) - manifest
        self.assertEqual(len(unported), 50)
        # Every upstream name is either a same-named port rule or unported;
        # every port rule not declared upstream is an explained port-only rule.
        self.assertEqual(sorted(manifest & set(upstream)), sorted(manifest - set(PORT_ONLY_RULES)))
        self.assertEqual(set(manifest) - set(upstream), set(PORT_ONLY_RULES))
        for name in (
            "downstream_bgc_prep_selection", "copy_prokka_gbk", "rnammer_setup",
            "copy_bigscape_zip", "extract_ncbi_information", "copy_converted_gbk",
            "genbank_to_faa", "genbank_to_gff", "extract_meta_genbank",
            "summarize_converted_gbk",
        ):
            self.assertIn(name, unported)
        readme = (REPO / "README.md").read_text()
        for name in PORT_ONLY_RULES:
            self.assertIn(name, readme)

    def test_unported_upstream_rules_stay_disclosed(self):
        readme = (REPO / "README.md").read_text()
        meta = json.loads((REPO / "metadata.json").read_text())
        errors = _disclosure_errors(
            readme, meta.get("excluded", []), set(all_rules()), upstream_rules_v112()
        )
        self.assertEqual(errors, [])

    def test_unported_guard_mutations_caught(self):
        readme = (REPO / "README.md").read_text()
        meta = json.loads((REPO / "metadata.json").read_text())
        excluded = list(meta.get("excluded", []))
        manifest = set(all_rules())
        upstream = upstream_rules_v112()
        self.assertEqual(_disclosure_errors(readme, excluded, manifest, upstream), [])

        # 1. Ported rule name appended to metadata excluded must fail.
        errs = _disclosure_errors(
            readme, excluded + ["bogus: prokka is not ported"], manifest, upstream
        )
        self.assertTrue(
            any("metadata excluded claims ported manifest rules" in e and "prokka" in e for e in errs),
            errs,
        )
        # 2. Removing explicitly unported README names must fail.
        for name in ("copy_bigscape_zip", "extract_ncbi_information"):
            mutated = readme.replace(f"`{name}`, ", "")
            section = mutated.split("## Not ported", 1)[1].split("## Test", 1)[0]
            self.assertNotIn(name, section)
            errs = _disclosure_errors(mutated, excluded, manifest, upstream)
            self.assertTrue(
                any("README Not ported missing" in e and name in e for e in errs),
                errs,
            )
        # 3. Removing unported Prokka rules from metadata must fail.
        for name in ("copy_prokka_gbk", "rnammer_setup"):
            mutated_ex = [e.replace(name, "redacted_rule") for e in excluded]
            errs = _disclosure_errors(readme, mutated_ex, manifest, upstream)
            self.assertTrue(
                any("metadata excluded missing" in e and name in e for e in errs),
                errs,
            )
        # 4. Duplicate build_warehouse in metadata must fail the single-count guard.
        errs = _disclosure_errors(
            readme, excluded + ["extra: build_warehouse"], manifest, upstream
        )
        self.assertTrue(
            any("metadata excluded" in e and "build_warehouse" in e for e in errs),
            errs,
        )
        # 5. Backticked ported rule in README Not ported must fail.
        mutated = readme.replace(
            "## Not ported (per-rule, upstream v1.1.2)\n",
            "## Not ported (per-rule, upstream v1.1.2)\n\n- `prokka`\n",
            1,
        )
        errs = _disclosure_errors(mutated, excluded, manifest, upstream)
        self.assertTrue(
            any("README Not ported claims ported manifest rules" in e and "prokka" in e for e in errs),
            errs,
        )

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

    def test_python39_compatible_toml_loading(self):
        source = Path(__file__).read_text()
        # The new test file and the shipped test/script helpers must stay
        # Python 3.9-parseable (envs/bgc_analytics pins python=3.9.18;
        # Ubuntu 22.04 ships 3.10).
        ast.parse(source, feature_version=9)
        for py in sorted(Path(REPO / "test").glob("*.py")) + sorted(
            Path(REPO / "scripts").glob("*.py")
        ):
            ast.parse(py.read_text(), feature_version=9)
        # No unconditional top-level `import tomllib` (3.11+ only).
        tree = ast.parse(source)
        for node in tree.body:
            if isinstance(node, ast.Import):
                self.assertNotIn("tomllib", [a.name for a in node.names])
            if isinstance(node, ast.ImportFrom):
                self.assertNotEqual(node.module, "tomllib")
        # Fallback parser must agree with the full TOML parser on the fields
        # used by the suite.
        if tomllib is not None:
            for path in (REPO / "main.oxoflow", REPO / "rules" / "branches.oxoflow"):
                canonical = load_rules(path)
                fallback = _parse_rules_fallback(path)
                self.assertEqual(sorted(canonical), sorted(fallback))
                for name, rule in canonical.items():
                    self.assertEqual(
                        sorted(rule.get("output", [])),
                        sorted(fallback[name].get("output", [])),
                        f"{name}: output mismatch",
                    )
                    self.assertEqual(
                        sorted(rule.get("depends_on", [])),
                        sorted(fallback[name].get("depends_on", [])),
                        f"{name}: depends_on mismatch",
                    )
                    if "shell" in rule:
                        self.assertTrue(fallback[name].get("shell", "").strip(), name)
        # Simulate Python 3.9/3.10 with neither tomllib nor tomli importable:
        # importing the test module and loading the full rule manifest must
        # still work through the built-in fallback parser.
        code = (
            "import importlib.util, sys\n"
            "sys.modules['tomllib'] = None\n"
            "sys.modules['tomli'] = None\n"
            "spec = importlib.util.spec_from_file_location('audit_new', sys.argv[1])\n"
            "mod = importlib.util.module_from_spec(spec)\n"
            "spec.loader.exec_module(mod)\n"
            "rules = mod.all_rules()\n"
            "assert len(rules) == 126, len(rules)\n"
            "assert len(rules['csv_to_parquet']['depends_on']) == 63\n"
            "assert 'set -euo pipefail' in rules['bgc_count']['shell']\n"
            "print('fallback-ok')\n"
        )
        proc = subprocess.run(
            [python_bin(), "-c", code, str(Path(__file__).resolve())],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("fallback-ok", proc.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
