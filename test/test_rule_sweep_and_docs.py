#!/usr/bin/env python3
"""Executed + static regression tests for rule-manifest, README and metadata contracts.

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
  inventories with the manifest, validates every manifest rule description's
  upstream claims (port-only rules never claimed as upstream, mapped rules not
  misnamed), validates README sweep/NOT-ported prose against the exact rule
  counts/list and the accurate separate workflow/Report entrypoint wording, and
  mutation-tests those guards.
- Python 3.8/3.9/3.10 compatibility: tomllib/tomli when available plus a
  built-in [[rules]] fallback parser (no unconditional tomllib import;
  AST-checked).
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
    """Minimal [[rules]] parser for Python 3.8/3.9/3.10 when no TOML library is
    installed (stdlib tomllib starts at 3.11). Extracts the fields this test
    suite consumes (name, description, output, depends_on, shell); the full
    TOML parser is used whenever available."""
    text = Path(path).read_text()
    rules = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
        name_m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if not name_m:
            continue
        rule = {"name": name_m.group(1)}
        desc_m = re.search(r'(?m)^description\s*=\s*"([^"]*)"', block)
        if desc_m is not None:
            rule["description"] = desc_m.group(1)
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
# Upstream counterpart each port-only rule is derived from (all present in the
# v1.1.2 fixture). prokka_gbk is a port-only GBK-input wrapper; its upstream
# counterpart copy_prokka_gbk is itself unported.
PORT_ONLY_UPSTREAM_COUNTERPART = {
    "antismash_v6": "antismash",
    "antismash_db_setup_v6": "antismash_db_setup",
    "install_amrfinder": "amrfinderplus",
    "install_bigslice": "bigslice",
    "prokka_gbk": "copy_prokka_gbk",
}
# Snake-case tokens that are prose/tooling terms, not rule names.
NON_RULE_SNAKE_TOKENS = {"database_file"}
# The sweep paragraph may cite the upstream processed-GenBank copy chain when
# explaining why prokka_gbk is port-only: format_gbk is mapped/ported and
# copy_prokka_gbk is the unported counterpart (must stay disclosed as unported).
SWEEP_RELATED_UPSTREAM_RULES = {"format_gbk"}
SWEEP_ALLOWED_UNPORTED = {"copy_prokka_gbk"}
NUMBER_WORDS = {
    0: "zero", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five",
    6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten",
}
WORD_NUMBERS = {word: number for number, word in NUMBER_WORDS.items()}
UPSTREAM_CLAIM_RE = re.compile(
    r"(?i)\bupstream(?:'s)?\s+(?:rules?\s+)?(`?)([A-Za-z_][A-Za-z0-9_]*)\1"
)
STALE_REPORT_CLAIM_PATTERNS = (
    r"(?i)\bno\s+(?:Snakemake\s+|workflow\s+)?entrypoint\s+include\b",
    r"(?i)\bno\s+(?:Snakemake\s+|workflow\s+)?entrypoint\s+includes?\b",
    r"(?i)\bnot\s+included\s+by\s+any\s+(?:Snakemake\s+)?entrypoint\b",
    r"(?i)\breport\.smk\b[^\n]{0,80}\bno\s+(?:Snakemake\s+)?entrypoint\b",
    r"(?i)\breport\s+upstream\s+rules\b[^\n]{0,160}\bno\s+(?:Snakemake\s+)?entrypoint\b",
)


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


def _disclosure_near(text, name, keywords=("unported", "not ported", "excluded")):
    """True if any occurrence of `name` has an unported/excluded disclosure
    within a local window of the normalized prose."""
    for match in re.finditer(
        r"(?<![A-Za-z0-9_])" + re.escape(name) + r"(?![A-Za-z0-9_])", text
    ):
        window = text[max(0, match.start() - 120):match.end() + 120].lower()
        if any(keyword in window for keyword in keywords):
            return True
    return False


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


def _upstream_claim_errors(text, manifest, upstream_rules, rule_name=None):
    """Check every `upstream <name>` claim against the upstream v1.1.2 fixture.

    Port-only rules must never be claimed as upstream rules, mapped rules must
    not misname their upstream counterpart, and unported upstream rules may
    only be mentioned with an explicit unported/not-ported disclosure.
    """
    manifest = set(manifest)
    upstream = set(upstream_rules)
    port_only = manifest - upstream
    unported = upstream - manifest
    label = rule_name if rule_name is not None else "prose"
    errors = []
    for match in UPSTREAM_CLAIM_RE.finditer(text):
        backticked = bool(match.group(1))
        candidate = match.group(2)
        if candidate in port_only:
            errors.append(
                f"{label}: falsely claims port-only rule {candidate} is upstream"
            )
        elif candidate in upstream:
            if rule_name is not None:
                if rule_name in port_only:
                    expected = PORT_ONLY_UPSTREAM_COUNTERPART.get(rule_name)
                    if candidate != expected:
                        errors.append(
                            f"{rule_name}: claims upstream rule {candidate}, "
                            f"expected port-only counterpart {expected}"
                        )
                elif candidate != rule_name:
                    errors.append(
                        f"{rule_name}: misleading upstream rule name {candidate} "
                        f"(rule name is {rule_name})"
                    )
            if candidate in unported and not re.search(
                r"(?i)\b(?:unported|not\s+ported)\b", text
            ):
                errors.append(
                    f"{label}: mentions unported upstream rule {candidate} "
                    "without disclosing it is unported"
                )
        elif "_" in candidate or backticked:
            errors.append(f"{label}: unknown upstream rule name {candidate!r}")
    return errors


ABSENCE_GENERIC_PATTERNS = (
    r"(?i)\bupstream\s+(?:has|have|defines?|contains?|provides?|implements?)\s+no\b"
    r"[^.!?\n]{0,60}\b(?:counterpart|equivalent)\b",
    r"(?i)\bno\s+upstream\s+(?:counterpart|equivalent)\b",
    r"(?i)\bupstream\s+(?:has|have|defines?|contains?|provides?|implements?)\s+no\b"
    r"[^.!?\n]{0,60}\b(?:processed[- ]?genbank|annotated\s+genbank)\b",
    r"(?i)\bupstream\s+lacks?\b[^.!?\n]{0,60}\b"
    r"(?:counterpart|equivalent|processed[- ]?genbank|annotated\s+genbank)\b",
    r"(?i)\b(?:missing|absent)\s+(?:from|in)\s+upstream\b[^.!?\n]{0,40}\b"
    r"(?:rule|branch|step|counterpart|processed[- ]?genbank|annotated\s+genbank)\b",
)
ABSENCE_RULE_PATTERNS = (
    r"(?i)\bupstream\s+(?:has|have|defines?|contains?|provides?|implements?)\s+no\s+"
    r"(?:upstream\s+)?(?:rules?\s+|branches?\s+|steps?\s+|workflows?\s+|counterparts?\s+)?"
    r"(?:for\s+|named\s+|called\s+|to\s+)?`?([A-Za-z_][A-Za-z0-9_]*)`?\b",
    r"(?i)\bupstream\s+(?:does|do|did)\s+not\s+"
    r"(?:have|define|contain|provide|implement|include)\s+"
    r"(?:a\s+|the\s+|an\s+)?(?:rule\s+|branch\s+|step\s+|workflow\s+)?"
    r"(?:for\s+|named\s+|called\s+|to\s+)?`?([A-Za-z_][A-Za-z0-9_]*)`?\b",
    r"(?i)`?([A-Za-z_][A-Za-z0-9_]*)`?\s+(?:is|are|was|were)\s+(?:not|never)\s+"
    r"(?:present|defined|exists?|found|available|included?|in)\s+(?:in\s+)?upstream\b",
    r"(?i)`?([A-Za-z_][A-Za-z0-9_]*)`?\s+(?:is|was)\s+(?:not|never)\s+an?\s+upstream\s+rule\b",
    r"(?i)`?([A-Za-z_][A-Za-z0-9_]*)`?\s+(?:is|are)\s+(?:missing|absent)\s+(?:from|in)\s+upstream\b",
    r"(?i)\b(?:missing|absent)\s+(?:from|in)\s+upstream\b[^.!?\n]{0,40}`?([A-Za-z_][A-Za-z0-9_]*)`?\b",
)


def _absence_claim_errors(text, manifest, upstream_rules, label="prose"):
    """Catch false claims that upstream lacks a known rule/counterpart.

    Focused on explicit absence wording (`upstream has no counterpart`,
    `upstream has no <rule>`, `<rule> is not an upstream rule`, etc.) so
    legitimate statements such as "upstream has no rules.yaml gate" and
    "upstream rules with no ported counterpart: ..." remain valid. Rule-name
    patterns capture a candidate and only flag names present in the upstream
    v1.1.2 fixture, so unknown words/prose never trip the guard.
    """
    upstream = set(upstream_rules)
    errors = []
    for pattern in ABSENCE_GENERIC_PATTERNS:
        match = re.search(pattern, text)
        if match:
            errors.append(
                f"{label}: false upstream absence/counterpart claim {match.group(0)!r}"
            )
    seen_rules = set()
    for pattern in ABSENCE_RULE_PATTERNS:
        for match in re.finditer(pattern, text):
            name = match.group(1)
            if name in upstream and name not in seen_rules:
                seen_rules.add(name)
                errors.append(
                    f"{label}: falsely claims known upstream rule {name} is absent upstream "
                    f"({match.group(0)!r})"
                )
    return errors


def _port_only_upstream_claim_errors(text, port_only, label):
    errors = []
    for name in sorted(port_only):
        patterns = (
            r"(?i)\bupstream(?:\s+rule)?\s+`?" + re.escape(name) + r"`?\b",
            r"(?i)`?" + re.escape(name)
            + r"`?\s+(?:is|was)\s+(?:the\s+|a\s+|an\s+)?"
            r"(?:ported\s+)?upstream\s+rule\b",
        )
        if any(re.search(pattern, text) for pattern in patterns):
            errors.append(
                f"{label}: falsely claims port-only rule {name} is an upstream rule"
            )
    return errors


def _description_errors(rules, upstream_rules):
    """Validate every ported rule description against the upstream fixture."""
    upstream = set(upstream_rules)
    manifest = set(rules)
    unported = upstream - manifest
    port_only = manifest - upstream
    errors = []
    for name in sorted(rules):
        value = rules[name]
        desc = value.get("description") if isinstance(value, dict) else value
        if not isinstance(desc, str) or not desc.strip():
            errors.append(f"{name}: missing rule description")
            continue
        errors.extend(
            _upstream_claim_errors(desc, manifest, upstream_rules, rule_name=name)
        )
        errors.extend(_absence_claim_errors(desc, manifest, upstream_rules, label=name))
        tokens = _claimed_rule_names(desc)
        lowered = desc.lower()
        mentions_unported = sorted(tokens & unported)
        if mentions_unported and "unported" not in lowered and "not ported" not in lowered:
            errors.append(
                f"{name}: description mentions unported upstream rule(s) "
                f"{mentions_unported} without disclosure"
            )
        for bad in sorted((tokens & port_only) - {name}):
            if not re.search(r"(?i)\b(port[- ]only|port installer|models from)\b", desc):
                errors.append(
                    f"{name}: description mentions port-only rule {bad} "
                    "without port-only wording"
                )
    for name, counterpart in sorted(PORT_ONLY_UPSTREAM_COUNTERPART.items()):
        if name not in rules:
            continue
        value = rules[name]
        desc = value.get("description") if isinstance(value, dict) else value
        if not isinstance(desc, str):
            continue
        if counterpart not in desc:
            errors.append(
                f"{name}: description must name its upstream counterpart {counterpart}"
            )
        if name == "prokka_gbk":
            if not re.search(r"(?i)\bport[- ]only\b", desc):
                errors.append(
                    "prokka_gbk: description must keep the port-only GBK-wrapper wording"
                )
            if not re.search(r"(?i)\b(?:unported|not\s+ported)\b", desc):
                errors.append(
                    "prokka_gbk: description must disclose that upstream "
                    "copy_prokka_gbk is unported"
                )
            if re.search(r"(?i)\bupstream\s+`?prokka_gbk\b", desc):
                errors.append(
                    "prokka_gbk: must not claim upstream prokka_gbk as its source"
                )
    return errors


def _report_entrypoint_errors(readme_text, excluded_entries):
    errors = []
    excluded_text = " ".join(excluded_entries)
    combined = readme_text + "\n" + excluded_text
    for pattern in STALE_REPORT_CLAIM_PATTERNS:
        if re.search(pattern, combined):
            errors.append(
                f"stale/false report-entrypoint claim matching {pattern!r}"
            )
    include_re = r"(?i)\binclude[s]?:?\s+`?rules/report\.smk`?"
    report_meta = [e for e in excluded_entries if "copy_readme" in e]
    if len(report_meta) != 1:
        errors.append(
            f"metadata excluded must have exactly one Report entry, got {len(report_meta)}"
        )
    else:
        entry = report_meta[0]
        if "workflow/Report" not in entry:
            errors.append("metadata Report entry must name separate workflow/Report entrypoint")
        if not re.search(include_re, entry):
            errors.append("metadata Report entry must state it includes rules/report.smk")
        if not re.search(r"(?i)\bseparate\b", entry):
            errors.append("metadata Report entry must state the entrypoint is separate")
    not_ported = ""
    if "## Not ported" in readme_text:
        not_ported = readme_text.split("## Not ported", 1)[1].split("## Test", 1)[0]
    report_bullets = [line for line in not_ported.splitlines() if "**Report" in line]
    if len(report_bullets) != 1:
        errors.append(
            f"README Not ported must have exactly one Report bullet, got {len(report_bullets)}"
        )
    else:
        bullet = report_bullets[0]
        if "workflow/Report" not in bullet:
            errors.append("README Report bullet must name separate workflow/Report entrypoint")
        if not re.search(include_re, bullet):
            errors.append("README Report bullet must state it includes rules/report.smk")
        if not re.search(r"(?i)\bseparate\b", bullet):
            errors.append("README Report bullet must state the entrypoint is separate")
    fidelity = readme_text.split("## Not ported", 1)[0]
    report_rows = [
        line for line in fidelity.splitlines()
        if line.lstrip().lower().startswith("| report rules")
    ]
    if len(report_rows) != 1:
        errors.append(
            f"README fidelity table must have one report rules row, got {len(report_rows)}"
        )
    else:
        row = report_rows[0]
        if "workflow/Report" not in row:
            errors.append("README fidelity report row must name workflow/Report entrypoint")
        if not re.search(include_re, row):
            errors.append("README fidelity report row must state it includes rules/report.smk")
    return errors


def _sweep_errors(readme_text, manifest, upstream_rules):
    """Check README sweep prose against exact counts and port-only claims."""
    upstream = set(upstream_rules)
    manifest = set(manifest)
    unported = upstream - manifest
    mapped = upstream & manifest
    port_only = manifest - upstream
    errors = []
    marker = "## Upstream v1.1.2 rule-name sweep"
    if marker not in readme_text:
        return ["README missing upstream rule-name sweep section"]
    after_sweep = readme_text.split(marker, 1)[1]
    if "## Not ported" not in after_sweep:
        errors.append("README sweep section has no '## Not ported' boundary")
        sweep = after_sweep
    else:
        sweep = after_sweep.split("## Not ported", 1)[0]
    sweep_norm = re.sub(r"\s+", " ", sweep)
    expected = (
        (f"{len(set(upstream_rules))} unique non-`all` rule declarations",
         "README sweep total count"),
        (f"{len(manifest)}-rule port manifest", "README sweep manifest count"),
        (f"{len(mapped)} upstream rule names map directly", "README sweep mapped count"),
        (f"{len(unported)} are unported", "README sweep unported count"),
    )
    for needle, label in expected:
        if needle not in sweep_norm:
            errors.append(f"{label} must state {needle!r}")
    numword = NUMBER_WORDS.get(len(port_only), str(len(port_only)))
    if not re.search(
        r"(?i)\b(?:" + str(len(port_only)) + r"|" + numword + r")\s+port-only rules\b",
        sweep_norm,
    ):
        errors.append(f"README sweep port-only count must state {numword} port-only rules")
    mapped_nums = [
        int(n) for n in re.findall(r"\b(\d+)\s+upstream rule names map directly\b", sweep_norm)
    ]
    if mapped_nums and mapped_nums != [len(mapped)]:
        errors.append(f"README sweep mapped count claims {mapped_nums}, expected {len(mapped)}")
    unported_nums = [int(n) for n in re.findall(r"\b(\d+)\s+are unported\b", sweep_norm)]
    if unported_nums != [len(unported)]:
        errors.append(
            f"README sweep unported count claims {unported_nums}, expected [{len(unported)}]"
        )
    port_only_nums = []
    for token in re.findall(
        r"(?i)\b(\d+|one|two|three|four|five|six|seven|eight|nine|ten)\s+port-only rules?\b",
        sweep_norm,
    ):
        port_only_nums.append(int(token) if token.isdigit() else WORD_NUMBERS[token.lower()])
    if port_only_nums != [len(port_only)]:
        errors.append(
            f"README sweep port-only count claims {port_only_nums}, expected [{len(port_only)}]"
        )
    if "test/fixtures/upstream-v1.1.2-rules.txt" not in sweep_norm:
        errors.append("README sweep must reference test/fixtures/upstream-v1.1.2-rules.txt")
    allowed_sweep_names = (
        set(port_only)
        | {name for name in PORT_ONLY_UPSTREAM_COUNTERPART.values() if name not in unported}
        | SWEEP_RELATED_UPSTREAM_RULES
        | SWEEP_ALLOWED_UNPORTED
    )
    sweep_claims = _claimed_rule_names(sweep)
    unexpected = sorted((sweep_claims & (manifest | upstream)) - allowed_sweep_names)
    if unexpected:
        errors.append(
            f"README sweep paragraph claims rule names outside the port-only list: {unexpected}"
        )
    inserted_unported = sorted((sweep_claims & unported) - SWEEP_ALLOWED_UNPORTED)
    if inserted_unported:
        errors.append(
            f"README sweep paragraph lists unported rules (belong in Not ported): {inserted_unported}"
        )
    for name in sorted(SWEEP_ALLOWED_UNPORTED & (sweep_claims & unported)):
        if _name_count(sweep, name) != 1:
            errors.append(
                f"README sweep must mention unported counterpart {name} exactly once "
                f"(got {_name_count(sweep, name)})"
            )
        if not _disclosure_near(sweep_norm, name):
            errors.append(
                f"README sweep must disclose unported counterpart {name} "
                "as unported/excluded"
            )
    for name in sorted(SWEEP_RELATED_UPSTREAM_RULES | SWEEP_ALLOWED_UNPORTED):
        if _name_count(sweep, name) != 1:
            errors.append(
                f"README sweep must mention upstream processed-GenBank copy rule "
                f"{name} exactly once (got {_name_count(sweep, name)})"
            )
    for name in sorted(port_only):
        if _name_count(sweep, name) != 1:
            errors.append(
                f"README sweep must mention port-only rule {name} exactly once "
                f"(got {_name_count(sweep, name)})"
            )
    if "prokka_gbk" in port_only and not re.search(
        r"(?i)not\s+an\s+upstream\s+rule", sweep_norm
    ):
        errors.append("README sweep must state prokka_gbk is not an upstream rule")
    errors.extend(_upstream_claim_errors(sweep, manifest, upstream_rules))
    errors.extend(_port_only_upstream_claim_errors(sweep, port_only, "README sweep"))
    for token in re.findall(r"`([^`]+)`", sweep):
        if token == "all":
            continue
        if re.match(r"^[a-z][a-z0-9_]*$", token) and token not in allowed_sweep_names:
            errors.append(
                f"README sweep backticked rule-like token {token} is not a "
                "port-only rule or upstream counterpart"
            )
    return errors


def _prose_errors(readme_text, excluded_entries, manifest, upstream_rules):
    """Check README sweep/NOT-ported prose, metadata excluded prose, and the
    Report entrypoint disclosure against the exact manifest/upstream sweep."""
    manifest = set(manifest)
    upstream = set(upstream_rules)
    unported = upstream - manifest
    port_only = manifest - upstream
    errors = _sweep_errors(readme_text, manifest, upstream_rules)
    errors.extend(_absence_claim_errors(readme_text, manifest, upstream_rules, "README prose"))
    if "## Not ported" not in readme_text:
        errors.append("README missing '## Not ported' section")
        return errors
    after = readme_text.split("## Not ported", 1)[1]
    if "## Test" not in after:
        errors.append("README Not ported section has no '## Test' boundary")
        return errors
    not_ported = after.split("## Test", 1)[0]
    not_ported_norm = re.sub(r"\s+", " ", not_ported)
    if f"all {len(unported)} upstream v1.1.2 rules/modules" not in not_ported_norm:
        errors.append(
            f"README Not ported intro must state all {len(unported)} "
            "upstream v1.1.2 rules/modules"
        )
    not_ported_claims = _claimed_rule_names(not_ported)
    bad_snake = sorted(
        token for token in not_ported_claims
        if "_" in token and token not in unported
    )
    if bad_snake:
        errors.append(
            f"README Not ported prose names non-unported snake-case tokens: {bad_snake}"
        )
    for token in re.findall(r"`([^`]+)`", not_ported):
        if re.match(r"^[a-z][a-z0-9_]*$", token) and token not in unported:
            errors.append(
                f"README Not ported backticks non-unported rule-like token {token}"
            )
    errors.extend(_upstream_claim_errors(not_ported, manifest, upstream_rules))
    errors.extend(_port_only_upstream_claim_errors(not_ported, port_only, "README Not ported"))
    excluded_text = " ".join(excluded_entries)
    meta_snake = sorted(
        token for token in _claimed_rule_names(excluded_text) if "_" in token
    )
    bad_meta_snake = sorted(set(meta_snake) - set(unported) - NON_RULE_SNAKE_TOKENS)
    if bad_meta_snake:
        errors.append(
            f"metadata excluded prose names non-unported snake-case tokens: {bad_meta_snake}"
        )
    errors.extend(
        _upstream_claim_errors(excluded_text, manifest, upstream_rules, rule_name=None)
    )
    errors.extend(_port_only_upstream_claim_errors(excluded_text, port_only, "metadata excluded"))
    errors.extend(
        _absence_claim_errors(excluded_text, manifest, upstream_rules, "metadata excluded prose")
    )
    errors.extend(_report_entrypoint_errors(readme_text, excluded_entries))
    return errors


class DocsMetadataCoverageTest(unittest.TestCase):
    def test_metadata_scope_matches_rule_manifest(self):
        names = sorted(all_rules())
        meta = json.loads((REPO / "metadata.json").read_text())
        self.assertEqual(meta["rule_count"], len(names))
        self.assertEqual(sorted(meta["scope"]), names)
        # Ports declare the UPSTREAM workflow engine (workflow-repo-spec:
        # nextflow|snakemake for ports; oxo-flow is only for originals).
        # The oxo-flow runtime requirement lives in installation.engine.
        self.assertEqual(meta.get("origin"), "port")
        self.assertEqual(meta.get("engine"), "snakemake")
        self.assertEqual(meta.get("source", {}).get("repo"), "NBChub/bgcflow")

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
        for name, counterpart in PORT_ONLY_UPSTREAM_COUNTERPART.items():
            self.assertIn(name, manifest)
            self.assertIn(counterpart, upstream)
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

    def test_manifest_rule_descriptions_match_upstream_claims(self):
        rules = all_rules()
        descriptions = {
            name: rule.get("description", "") for name, rule in rules.items()
        }
        self.assertEqual(len(descriptions), 126)
        for name, desc in descriptions.items():
            self.assertTrue(isinstance(desc, str) and desc.strip(), name)
        self.assertEqual(
            _description_errors(descriptions, upstream_rules_v112()), []
        )

    def test_description_guard_mutations_caught(self):
        rules = all_rules()
        descriptions = {
            name: rule.get("description", "") for name, rule in rules.items()
        }
        upstream = upstream_rules_v112()
        self.assertEqual(_description_errors(descriptions, upstream), [])
        # Prior false wording for prokka_gbk must fail.
        mutated = dict(descriptions)
        mutated["prokka_gbk"] = (
            "prokka annotation from a user-provided genbank "
            "(upstream prokka_gbk, input_type=gbk)"
        )
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any("prokka_gbk" in e and "port-only" in e for e in errs), errs
        )
        self.assertTrue(
            any("prokka_gbk" in e and "copy_prokka_gbk" in e for e in errs), errs
        )
        # Dropping the counterpart disclosure must also fail.
        mutated["prokka_gbk"] = (
            "prokka annotation from a user-provided genbank "
            "(port-only GBK-input branch)"
        )
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any("prokka_gbk" in e and "copy_prokka_gbk" in e for e in errs), errs
        )
        # Misleading upstream rule name on a mapped rule must fail.
        mutated = dict(descriptions)
        mutated["prokka"] = "Annotate with prokka (upstream format_gbk)"
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any("prokka" in e and "format_gbk" in e for e in errs), errs
        )
        # Claiming an unported upstream rule as a ported rule's source must fail.
        mutated = dict(descriptions)
        mutated["copy_custom_genbank"] = (
            "copy user-provided genbank files (upstream copy_converted_gbk)"
        )
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any("copy_custom_genbank" in e and "copy_converted_gbk" in e for e in errs),
            errs,
        )
        # Port-only rules may not claim another port-only rule upstream.
        mutated = dict(descriptions)
        mutated["antismash_v6"] = "antiSMASH v6 (upstream prokka_gbk)"
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any("antismash_v6" in e and "prokka_gbk" in e for e in errs), errs
        )
        # Missing description must fail.
        mutated = dict(descriptions)
        mutated["prokka"] = ""
        errs = _description_errors(mutated, upstream)
        self.assertTrue(any("prokka" in e and "missing" in e for e in errs), errs)
        # A description denying a known upstream unported rule must fail.
        mutated = dict(descriptions)
        mutated["format_gbk"] = (
            "Add BGCflow metadata comments to the prokka genbank file "
            "(upstream format_gbk; upstream has no copy_prokka_gbk rule)"
        )
        errs = _description_errors(mutated, upstream)
        self.assertTrue(
            any(
                "format_gbk" in e and "copy_prokka_gbk" in e and "absent upstream" in e
                for e in errs
            ),
            errs,
        )

    def test_readme_sweep_and_not_ported_prose_is_exact(self):
        readme = (REPO / "README.md").read_text()
        meta = json.loads((REPO / "metadata.json").read_text())
        excluded = meta.get("excluded", [])
        manifest = set(all_rules())
        upstream = upstream_rules_v112()
        self.assertEqual(_disclosure_errors(readme, excluded, manifest, upstream), [])
        self.assertEqual(_prose_errors(readme, excluded, manifest, upstream), [])

    def test_sweep_and_not_ported_prose_mutations_caught(self):
        readme = (REPO / "README.md").read_text()
        meta = json.loads((REPO / "metadata.json").read_text())
        excluded = list(meta.get("excluded", []))
        manifest = set(all_rules())
        upstream = upstream_rules_v112()
        self.assertEqual(_prose_errors(readme, excluded, manifest, upstream), [])
        # Inserting a false prokka_gbk upstream claim into the sweep paragraph.
        bad = readme.replace(
            "## Not ported",
            "`prokka_gbk` is the ported upstream `prokka_gbk` rule.\n\n## Not ported",
            1,
        )
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(
            any("port-only rule prokka_gbk" in e for e in errs), errs
        )
        # Replacing the accurate port-only wording with the same false claim.
        bad = readme.replace(
            "`prokka_gbk` is a port-only GBK-input Prokka branch",
            "`prokka_gbk` is the ported upstream `prokka_gbk` rule",
        )
        self.assertNotEqual(bad, readme)
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(
            any("port-only rule prokka_gbk" in e for e in errs), errs
        )
        # Stale/wrong sweep counts must fail.
        for pattern, replacement in (
            (r"121 upstream rule names", "122 upstream rule names"),
            (r"50 are unported", "49 are unported"),
            (r"five\s+port-only\s+rules", "six port-only rules"),
            (r"171 unique non-`all` rule declarations",
             "170 unique non-`all` rule declarations"),
        ):
            mutated, count = re.subn(pattern, replacement, readme, count=1)
            self.assertEqual(count, 1, pattern)
            errs = _prose_errors(mutated, excluded, manifest, upstream)
            self.assertTrue(errs, f"count mutation not caught: {pattern!r}")
        # An unported rule inserted into the sweep paragraph must fail.
        bad = readme.replace(
            "## Not ported",
            "`extract_meta_genbank` is ported here.\n\n## Not ported",
            1,
        )
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(any("extract_meta_genbank" in e for e in errs), errs)
        # Port-only rule claimed as upstream in the sweep paragraph.
        bad = readme.replace(
            "## Not ported",
            "`antismash_v6` is an upstream rule.\n\n## Not ported",
            1,
        )
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(any("antismash_v6" in e for e in errs), errs)
        # Inserting an unknown rule-like token into README Not ported must fail.
        bad = readme.replace(
            "## Test",
            "- `mystery_rule`: not ported\n\n## Test",
            1,
        )
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(any("mystery_rule" in e for e in errs), errs)
        # Reverting the prokka_gbk processed-GenBank wording to the false
        # "upstream has no counterpart" claim must fail the absence guard and
        # the sweep processed-GenBank copy-chain checks.
        bad, count = re.subn(
            r"upstream rule; upstream's annotated-GenBank copy into the processed folder is\s+"
            r"the `format_gbk` \+ `copy_prokka_gbk` chain[^)]*\)\.",
            "upstream rule; upstream has no counterpart for processed-GenBank copying).",
            readme,
            count=1,
        )
        self.assertEqual(count, 1)
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(
            any("absence/counterpart" in e and "processed-GenBank" in e for e in errs),
            errs,
        )
        self.assertTrue(
            any(
                "processed-GenBank copy rule" in e
                and ("format_gbk" in e or "copy_prokka_gbk" in e)
                for e in errs
            ),
            errs,
        )
        # Removing copy_prokka_gbk's unported disclosure must fail.
        bad = readme.replace("unported/excluded here", "ported here")
        self.assertNotEqual(bad, readme)
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(
            any("disclose unported counterpart copy_prokka_gbk" in e for e in errs),
            errs,
        )
        # False absence claims for known upstream rules format_gbk and
        # copy_prokka_gbk must fail.
        for false_claim, rule in (
            ("upstream has no `format_gbk` rule.", "format_gbk"),
            ("upstream does not define `copy_prokka_gbk`.", "copy_prokka_gbk"),
            ("`copy_prokka_gbk` is not an upstream rule.", "copy_prokka_gbk"),
            ("upstream lacks processed-GenBank copy rules.", "absence/counterpart"),
        ):
            bad = readme.replace(
                "## Not ported",
                false_claim + "\n\n## Not ported",
                1,
            )
            self.assertNotEqual(bad, readme)
            errs = _prose_errors(bad, excluded, manifest, upstream)
            self.assertTrue(
                any(rule in e and ("absence" in e or "absent" in e) for e in errs),
                (false_claim, errs),
            )
        # The class guard covers arbitrary known upstream unported rules.
        for rule in ("copy_prokka_gbk", "rnammer_setup", "bigscape_no_mibig"):
            bad = readme.replace(
                "## Not ported",
                f"upstream has no `{rule}` rule.\n\n## Not ported",
                1,
            )
            errs = _prose_errors(bad, excluded, manifest, upstream)
            self.assertTrue(
                any(rule in e and "absent upstream" in e for e in errs),
                (rule, errs),
            )
        # Legitimate absence wording must not be flagged.
        legit = readme + (
            "\nupstream has no rules.yaml gate for `create_diamond_db`; "
            "upstream rules with no ported counterpart: `copy_prokka_gbk`.\n"
        )
        self.assertEqual(_absence_claim_errors(legit, manifest, upstream), [])
        # Metadata false absence claim for copy_prokka_gbk must fail.
        bad_excluded = [
            e + " upstream has no copy_prokka_gbk rule." if "copy_prokka_gbk" in e else e
            for e in excluded
        ]
        self.assertNotEqual(bad_excluded, excluded)
        errs = _prose_errors(readme, bad_excluded, manifest, upstream)
        self.assertTrue(
            any(
                "metadata excluded prose" in e
                and "copy_prokka_gbk" in e
                and "absent upstream" in e
                for e in errs
            ),
            errs,
        )

    def test_report_entrypoint_mutations_caught(self):
        readme = (REPO / "README.md").read_text()
        meta = json.loads((REPO / "metadata.json").read_text())
        excluded = list(meta.get("excluded", []))
        manifest = set(all_rules())
        upstream = upstream_rules_v112()
        stale_bullet = (
            "- **Report (workflow/rules/report.smk)**: `copy_readme`, "
            "`copy_template_notebook`, `copy_template_rnotebook`, "
            "`mkdocs_py_report`, `mkdocs_rpy_report` (report assembly and "
            "notebook-copy rules; upstream `report.smk` has no entrypoint include)"
        )
        bad = re.sub(
            r"(?m)^- \*\*Report \(workflow/rules/report\.smk\)\*\*:.*$",
            stale_bullet,
            readme,
        )
        self.assertNotEqual(bad, readme)
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(
            any("stale/false report-entrypoint" in e or "Report bullet" in e for e in errs),
            errs,
        )
        bad = re.sub(
            r"(?m)^\| report rules \(.*\) \| not ported \| jupyter/mkdocs \|.*\|$",
            "| report rules (copy_readme, copy_template_notebook, "
            "copy_template_rnotebook, mkdocs_*_report) | not ported | "
            "jupyter/mkdocs | separate `bgcflow build report` command, "
            "not in the main Snakefile |",
            readme,
        )
        self.assertNotEqual(bad, readme)
        errs = _prose_errors(bad, excluded, manifest, upstream)
        self.assertTrue(any("fidelity report row" in e for e in errs), errs)
        bad_excluded = [
            e.replace("workflow/Report", "report command") if "copy_readme" in e else e
            for e in excluded
        ]
        self.assertNotEqual(bad_excluded, excluded)
        errs = _prose_errors(readme, bad_excluded, manifest, upstream)
        self.assertTrue(any("metadata Report entry" in e for e in errs), errs)
        stale_entry = (
            "Report upstream rules with no ported counterpart: copy_readme, "
            "copy_template_notebook, copy_template_rnotebook, mkdocs_py_report, "
            "mkdocs_rpy_report — upstream report assembly/notebook copy; "
            "no entrypoint include."
        )
        bad_excluded = [stale_entry if "copy_readme" in e else e for e in excluded]
        errs = _prose_errors(readme, bad_excluded, manifest, upstream)
        self.assertTrue(
            any("stale/false report-entrypoint" in e for e in errs), errs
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
        # Python 3.8/3.9/3.10-parseable (envs/bgc_analytics pins
        # python=3.9.18; Ubuntu 22.04 ships 3.10).
        feature_version = min(9, sys.version_info.minor)
        ast.parse(source, feature_version=feature_version)
        for py in sorted(Path(REPO / "test").glob("*.py")) + sorted(
            Path(REPO / "scripts").glob("*.py")
        ):
            ast.parse(py.read_text(), feature_version=feature_version)
        ast.parse(source, feature_version=8)
        for py in sorted(Path(REPO / "test").glob("*.py")) + sorted(
            Path(REPO / "scripts").glob("*.py")
        ):
            ast.parse(py.read_text(), feature_version=8)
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
                        rule.get("description"),
                        fallback[name].get("description"),
                        f"{name}: description mismatch",
                    )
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
            "assert all(r.get('description') for r in rules.values())\n"
            "assert len(rules['csv_to_parquet']['depends_on']) == 64\n"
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
