#!/usr/bin/env python3
"""README usability contracts guarded against regressions.

- Every Markdown table in the root docs (README.md, NOTICE.md, docs/*.md)
  has one cell count per column under GitHub/GFM rules, where unescaped
  pipes split cells even inside inline code (mutation self-test included).
- The own-genome recipe works with the documented sample-group label left
  as "genomes" and a project override (project=my_project): engine dry-run
  reports no blocked inputs and copy_antismash writes under the project tree
  consumed by antismash_summary (executed README scenario + static guard).
- The sample-table guidance is honestly CSV-only: the README example parses
  and the real get_organism_info.py reader accepts it, while a TSV built
  from the same table fails with the documented pandas KeyError
  (executed with pandas when available).
- Branch prerequisites are complete (run_lsabgc needs run_bigscape, along
  with alleleome/ppanggolin needing roary) and match the engine's pruning.
- The troubleshooting claim about atomic outputs names the direct-write
  exceptions (copy_mibig_table/extract_meta_prokka/prokka) and the hardened
  direct-writing PPanGGOLiN branch rules.
- Config-table output paths and GTDB release descriptions match the rules,
  and the README distinguishes v0.38.0 validation/tests from the 0.14.1
  end-to-end verification record.
"""

import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import (  # noqa: E402
    REPO,
    make_workdir,
    oxo_bin,
    python_bin,
    python_has_modules,
)
from test_rule_sweep_and_docs import all_rules, dry_plan as engine_dry_plan  # noqa: E402

HAS_PANDAS = python_has_modules("pandas")


def root_docs():
    docs = {p.resolve() for p in REPO.glob("*.md")}
    docs.update(p.resolve() for p in (REPO / "docs").glob("**/*.md"))
    return [Path(p) for p in sorted(docs)]


def _is_escaped(text, index):
    backslashes = 0
    pos = index - 1
    while pos >= 0 and text[pos] == "\\":
        backslashes += 1
        pos -= 1
    return backslashes % 2 == 1


def split_table_row(line):
    """Split a GFM table row on unescaped pipes (code spans do not protect)."""
    text = line.strip()
    leading = text.startswith("|")
    if leading:
        text = text[1:]
    trailing = text.endswith("|") and not _is_escaped(text, len(text) - 1)
    if trailing:
        text = text[:-1]
    cells = []
    current = []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch == "\\" and i + 1 < len(text) and text[i + 1] == "|":
            current.append("|")
            i += 2
            continue
        if ch == "|":
            cells.append("".join(current).strip())
            current = []
            i += 1
            continue
        current.append(ch)
        i += 1
    cells.append("".join(current).strip())
    return cells


def _is_separator_row(line):
    stripped = line.strip()
    if "|" not in stripped:
        return False
    cells = split_table_row(stripped)
    if not cells:
        return False
    return all(re.fullmatch(r":?-{3,}:?", cell) for cell in cells)


def markdown_table_errors(name, text):
    """Return cell-count errors for all GFM tables outside fenced code."""
    errors = []
    lines = text.splitlines()
    in_fence = False
    fence_marker = None
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if in_fence:
            if stripped.startswith(fence_marker):
                in_fence = False
                fence_marker = None
            i += 1
            continue
        if stripped.startswith("```") or stripped.startswith("~~~"):
            in_fence = True
            fence_marker = stripped[:3]
            i += 1
            continue
        if _is_separator_row(lines[i]) and i > 0:
            header = lines[i - 1]
            if "|" not in header:
                i += 1
                continue
            header_cells = split_table_row(header)
            sep_cells = split_table_row(lines[i])
            if len(sep_cells) != len(header_cells):
                errors.append(
                    f"{name}:{i + 1}: separator has {len(sep_cells)} cells, "
                    f"header has {len(header_cells)}"
                )
            j = i + 1
            while j < len(lines):
                row = lines[j]
                row_stripped = row.strip()
                if (
                    not row_stripped
                    or "|" not in row_stripped
                    or row_stripped.startswith("```")
                    or row_stripped.startswith("~~~")
                ):
                    break
                cells = split_table_row(row)
                if len(cells) != len(header_cells):
                    errors.append(
                        f"{name}:{j + 1}: row has {len(cells)} cells, "
                        f"header has {len(header_cells)}"
                    )
                j += 1
            i = j
            continue
        i += 1
    return errors


def _section(text, start, end):
    if start not in text:
        return ""
    tail = text.split(start, 1)[1]
    if end in tail:
        tail = tail.split(end, 1)[0]
    return tail


def _table_row(section, needle):
    for line in section.splitlines():
        stripped = line.strip()
        if stripped.startswith("|") and needle in stripped:
            return stripped
    return ""


def branch_prereq_errors(readme):
    errors = []
    phrase = (
        "`run_alleleome`/`run_ppanggolin` need `run_roary`; "
        "`run_lsabgc` needs `run_bigscape` for "
        "`lsabgc_ready`/`lsabgc_autoanalyze`"
    )
    if readme.count(phrase) < 2:
        errors.append(
            "README config table and troubleshooting must list all branch "
            "prerequisites including run_lsabgc -> run_bigscape"
        )
    fidelity = _section(readme, "## Fidelity", "## Upstream v1.1.2")
    if "needs `run_bigscape` for `lsabgc_ready`/`lsabgc_autoanalyze`" not in fidelity:
        errors.append("README fidelity lsabgc row must document run_bigscape prerequisite")
    return errors


def atomic_claim_errors(readme):
    errors = []
    troubleshooting = _section(readme, "### Troubleshooting", "## Source")
    row = _table_row(troubleshooting, "A rule failed and outputs are missing")
    if not row:
        return ["README troubleshooting atomic-output row missing"]
    if "Rules fail closed and stage outputs atomically" in row:
        errors.append("README makes the blanket atomic-output claim")
    if "most rules" in row:
        errors.append(
            "README atomic-output row must not scope the claim to 'most rules' "
            "(branch rules are upstream-verbatim direct writers)"
        )
    if "hardened default-path and gather/convert rules fail closed" not in row:
        errors.append(
            "README atomic-output row must scope the atomic claim to the "
            "hardened default-path/gather rules"
        )
    if "write directly to their declared paths" not in row:
        errors.append(
            "README atomic-output row must state branch rules write directly"
        )
    for token in ("copy_mibig_table", "extract_meta_prokka", "prokka",
                  "bigscape", "interproscan", "prepare_aa_mmseqs2",
                  "lsabgc_ready"):
        if token not in row:
            errors.append(
                f"README atomic-output row must name direct-write rule {token}"
            )
    pp_prefix = "The hardened PPanGGOLiN branch rules"
    pp_sentence = ""
    if pp_prefix in row:
        pp_sentence = row.split(pp_prefix, 1)[1].split(".", 1)[0]
    if not pp_sentence:
        errors.append(
            "README atomic-output row must document hardened PPanGGOLiN "
            "direct-writing branch rules"
        )
    else:
        for token in ("fail closed", "set -euo pipefail",
                      "rule-scoped stale-output clearing", "trap cleanup",
                      "output validation", "write directly to their declared paths",
                      "without staging"):
            if token not in pp_sentence:
                errors.append(
                    "README PPanGGOLiN atomic-output sentence missing: " + token
                )
        for claim in ("stage outputs atomically", "replace outputs atomically"):
            if claim in pp_sentence:
                errors.append(
                    "README PPanGGOLiN sentence must not claim atomic staging"
                )
    return errors


def config_precision_errors(readme):
    errors = []
    config = _section(readme, "### Configuration defaults and units", "### Outputs")
    versions_row = ""
    gtdb_row = ""
    for line in config.splitlines():
        if line.strip().startswith("| `write_dependency_versions`"):
            versions_row = line.strip()
        if "gtdb_release` / `gtdb_release_major` / `gtdb_release_version`" in line:
            gtdb_row = line.strip()
    if "data/processed/{project}/metadata/dependency_versions.json" not in versions_row:
        errors.append("write_dependency_versions config row must show the full project path")
    for token in ("`R{major}`", "`release{major}/{release}`", "GTDB-Tk package URL",
                  "`gtdbtk_{version}_data.tar.gz`", "split package"):
        if token not in gtdb_row:
            errors.append(f"GTDB release config row missing precision: {token}")
    if "table URL and API release label" in gtdb_row:
        errors.append("GTDB release config row still has the vague description")
    install = _section(readme, "## Installation", "## Usage")
    if "Tested with **oxo-flow v0.38.0**" in install:
        errors.append("installation text must not read as end-to-end tested at v0.38.0")
    for token in ("oxo-flow v0.38.0", "end-to-end", "0.14.1", "docs/verification.md"):
        if token not in install:
            errors.append(f"installation text missing scope split token: {token}")
    verification = (REPO / "docs" / "verification.md").read_text()
    if "oxo-flow 0.14.1" not in verification:
        errors.append("docs/verification.md must preserve the 0.14.1 end-to-end record")
    return errors


class MarkdownTableTests(unittest.TestCase):
    def test_all_root_docs_tables_have_consistent_cells(self):
        docs = root_docs()
        self.assertIn((REPO / "README.md").resolve(), [p.resolve() for p in docs])
        tables_seen = 0
        errors = []
        for path in docs:
            text = path.read_text()
            tables_seen += sum(1 for line in text.splitlines() if _is_separator_row(line))
            errors.extend(markdown_table_errors(path.name, text))
        self.assertGreaterEqual(tables_seen, 5)
        self.assertEqual(errors, [])

    def test_unescaped_pipe_mutation_is_caught(self):
        readme = (REPO / "README.md").read_text()
        self.assertIn("\\|\\|", readme)
        mutated = readme.replace("\\|\\|", "||")
        errors = markdown_table_errors("README.md", mutated)
        self.assertTrue(any("row has" in e for e in errors), errors)


class OwnGenomeProjectPathTests(unittest.TestCase):
    def test_copy_antismash_uses_project_not_group(self):
        rules = all_rules()
        self.assertEqual(
            rules["copy_antismash"]["output"],
            ["data/processed/{config.project}/antismash/{config.antismash_version}/{sample}"],
        )
        self.assertIn("copy_antismash", rules["csv_to_parquet"]["depends_on"])
        for path in (REPO / "main.oxoflow", REPO / "rules" / "branches.oxoflow"):
            self.assertNotIn("{group}", path.read_text(), path.name)
        readme = (REPO / "README.md").read_text()
        self.assertIn("`name` is a group label only", readme)
        self.assertIn("does not need to match `project`", readme)
        fidelity = _section(readme, "## Fidelity", "## Upstream v1.1.2")
        self.assertIn("output path follows `config.project`", fidelity)

    def test_project_override_matches_consumer_and_clears_block(self):
        plan = engine_dry_plan({"project": "my_project"})
        self.assertEqual(plan.get("blocked"), [])
        copy_items = [p for p in plan["plan"] if p["name"].startswith("copy_antismash_")]
        self.assertEqual(len(copy_items), 1)
        self.assertEqual(
            copy_items[0]["outputs_expanded"],
            ["data/processed/my_project/antismash/7.1.0/S1"],
        )
        summary = next(p for p in plan["plan"] if p["name"] == "antismash_summary")
        self.assertIn(
            "data/processed/my_project/antismash/7.1.0/S1",
            summary["inputs_expanded"],
        )
        order = plan["execution_order"]
        self.assertLess(order.index(copy_items[0]["name"]), order.index("antismash_summary"))

    def test_readme_own_genome_scenario_dry_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copy2(REPO / "main.oxoflow", root / "main.oxoflow")
            shutil.copytree(REPO / "rules", root / "rules")
            shutil.copytree(REPO / "envs", root / "envs")
            shutil.copytree(REPO / "scripts", root / "scripts")
            (root / "raw" / "fasta").mkdir(parents=True)
            for src, dst in (("S1.fna", "genomeA.fna"), ("S2.fna", "genomeB.fna")):
                shutil.copy2(REPO / "test" / "fixtures" / "raw" / "fasta" / src,
                             root / "raw" / "fasta" / dst)
            (root / "config").mkdir()
            (root / "config" / "my_samples.csv").write_text(
                "genome_id,source,organism,genus,species,strain,closest_placement_reference\n"
                "genomeA,custom,My organism A,Mygenus,sp.,strainA,GB_GCA_000000000.1\n"
                "genomeB,custom,My organism B,Mygenus,sp.,strainB,GB_GCA_000000001.1\n"
            )
            text = (root / "main.oxoflow").read_text()
            # README keeps the group name "genomes"; only the sample fan-out
            # and samples_list change, with project supplied on the CLI.
            self.assertIn('name = "genomes"', text)
            text = text.replace(
                'samples_list = ["S1", "S2"]',
                'samples_list = ["genomeA", "genomeB"]',
            ).replace(
                'samples = ["S1", "S2"]\n',
                'samples = ["genomeA", "genomeB"]\n',
            )
            (root / "main.oxoflow").write_text(text)
            proc = subprocess.run(
                [
                    oxo_bin(), "dry-run", "main.oxoflow", "--json",
                    "project=my_project", "raw_dir=raw",
                    "samples_csv=config/my_samples.csv",
                ],
                cwd=str(root), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr[-3000:])
            plan = json.loads(proc.stdout)
            self.assertEqual(plan.get("blocked"), [])
            items = {p["name"]: p for p in plan["plan"]}
            for sample in ("genomeA", "genomeB"):
                self.assertEqual(
                    items[f"copy_antismash_genomes_{sample}"]["outputs_expanded"],
                    [f"data/processed/my_project/antismash/7.1.0/{sample}"],
                )
            summary = items["antismash_summary"]
            for sample in ("genomeA", "genomeB"):
                self.assertIn(
                    f"data/processed/my_project/antismash/7.1.0/{sample}",
                    summary["inputs_expanded"],
                )


class SampleTableCsvTests(unittest.TestCase):
    def _readme_examples(self):
        readme = (REPO / "README.md").read_text()
        schema = _section(readme, "### Sample table schema", "### Configuration defaults")
        block = re.search(r"```csv\n(.*?)\n```", schema, re.S)
        return readme, schema, block.group(1) if block else ""

    def test_readme_states_csv_only_and_example_is_valid_csv(self):
        readme, schema, example = self._readme_examples()
        self.assertIn("Comma-separated CSV", schema)
        self.assertIn("tab-separated files are not supported", schema)
        self.assertNotIn("tab-separated too", readme)
        self.assertNotIn("pandas accepts", readme)
        rows = [line for line in example.splitlines() if line]
        self.assertGreaterEqual(len(rows), 3)
        for row in rows:
            self.assertEqual(len(row.split(",")), 7, row)
        self.assertTrue(rows[0].startswith("genome_id,source,organism,genus,species,strain,"))

    @unittest.skipUnless(HAS_PANDAS, "requires pandas in BGC_TEST_PYTHON")
    def test_real_reader_accepts_readme_csv_and_rejects_tsv(self):
        readme, schema, example = self._readme_examples()
        self.assertTrue(example)
        normalized = " ".join(schema.split())
        self.assertIn("the sample-table readers use pandas' default comma separator", normalized)
        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "work")
            csv_path = work / "samples.csv"
            tsv_path = work / "samples.tsv"
            csv_path.write_text(example + "\n")
            tsv_lines = []
            for line in example.splitlines():
                tsv_lines.append("\t".join(line.split(",")))
            tsv_path.write_text("\n".join(tsv_lines) + "\n")
            (work / "prokka_csv").mkdir()
            (work / "prokka_tsv").mkdir()
            csv_proc = subprocess.run(
                [
                    python_bin(), "scripts/get_organism_info.py", "genomeA",
                    "samples.csv", "assembly_report", "prokka_csv",
                ],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(csv_proc.returncode, 0, csv_proc.stderr[-3000:])
            self.assertEqual(
                (work / "prokka_csv" / "genomeA" / "organism_info.txt").read_text(),
                "Mygenus,sp.,strain1",
            )
            tsv_proc = subprocess.run(
                [
                    python_bin(), "scripts/get_organism_info.py", "genomeA",
                    "samples.tsv", "assembly_report", "prokka_tsv",
                ],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertNotEqual(tsv_proc.returncode, 0)
            self.assertIn("KeyError", tsv_proc.stderr)
            self.assertIn("genome_id", tsv_proc.stderr)


class BranchPrereqTests(unittest.TestCase):
    def test_readme_lists_all_three_prerequisite_pairs(self):
        readme = (REPO / "README.md").read_text()
        self.assertEqual(branch_prereq_errors(readme), [])
        mutated = readme.replace(
            "`run_lsabgc` needs `run_bigscape` for `lsabgc_ready`/`lsabgc_autoanalyze`",
            "`run_lsabgc` is standalone",
        )
        self.assertTrue(branch_prereq_errors(mutated))

    def test_engine_prunes_lsabgc_without_bigscape(self):
        branches = (REPO / "rules" / "branches.oxoflow").read_text()
        block = ""
        for candidate in re.split(r"(?m)^\[\[rules\]\]\s*$", branches):
            if re.search(r'(?m)^name\s*=\s*"lsabgc_ready"', candidate):
                block = candidate
                break
        self.assertTrue(block)
        self.assertIn('when = "config.run_lsabgc"', block)
        self.assertIn(
            "data/interim/bigscape/{config.project}/{config.project}_output/run_data/index.html",
            block,
        )
        alone = engine_dry_plan({"run_lsabgc": True})
        alone_running = {p["name"] for p in alone["plan"] if p["status"] == "run"}
        self.assertNotIn("lsabgc_ready", alone_running)
        self.assertNotIn("lsabgc_autoanalyze", alone_running)
        both = engine_dry_plan({"run_lsabgc": True, "run_bigscape": True})
        both_running = {p["name"] for p in both["plan"] if p["status"] == "run"}
        for name in (
            "install_lsabgc_db", "lsabgc_prepare", "lsabgc_ready",
            "lsabgc_prepare_tax", "lsabgc_autoanalyze", "bigscape",
        ):
            self.assertIn(name, both_running)


class FailureOutputClaimTests(unittest.TestCase):
    def test_troubleshooting_claim_qualifies_direct_write_rules(self):
        readme = (REPO / "README.md").read_text()
        self.assertEqual(atomic_claim_errors(readme), [])
        rules = all_rules()
        # Every rule the README names as a direct writer must really lack a
        # strict shell (the honest-scoping facts behind the wording).
        for name in ("copy_mibig_table", "extract_meta_prokka", "prokka",
                     "bigscape", "interproscan", "prepare_aa_mmseqs2",
                     "lsabgc_ready"):
            self.assertNotIn(
                "set -euo pipefail", rules[name]["shell"], name)
        self.assertIn("cp ", rules["copy_mibig_table"]["shell"])
        self.assertIn("--force", rules["prokka"]["shell"])
        # Mutation: regressing to a global "most rules" claim is caught.
        mutated = readme.replace(
            "The hardened default-path and gather/convert rules fail closed",
            "Most rules fail closed and replace outputs atomically",
        )
        self.assertNotEqual(mutated, readme)
        self.assertTrue(atomic_claim_errors(mutated))
        # Mutation: dropping the branch direct-writer list is caught.
        mutated = readme.replace(
            "`bigscape`, `interproscan`, `prepare_aa_mmseqs2`, "
            "`lsabgc_ready`",
            "`copy_mibig_table`",
        )
        self.assertNotEqual(mutated, readme)
        self.assertTrue(atomic_claim_errors(mutated))
        # Mutation: removing the PPanGGOLiN direct-write scoping sentence is
        # caught.
        pp_sentence = (
            "The hardened PPanGGOLiN branch rules also fail closed "
            "(`set -euo pipefail`, rule-scoped stale-output clearing, trap "
            "cleanup, and output validation) but write directly to their "
            "declared paths without staging. "
        )
        mutated = readme.replace(pp_sentence, "", 1)
        self.assertNotEqual(mutated, readme)
        self.assertTrue(atomic_claim_errors(mutated))
        # Mutation: claiming PPanGGOLiN branches stage outputs atomically is
        # caught.
        mutated = readme.replace(
            "The hardened PPanGGOLiN branch rules also fail closed",
            "The hardened PPanGGOLiN branch rules stage outputs atomically "
            "and fail closed",
            1,
        )
        self.assertNotEqual(mutated, readme)
        self.assertTrue(atomic_claim_errors(mutated))
        # Mutation: removing the row entirely is caught.
        mutated = readme.replace(
            "| A rule failed and outputs are missing |", "| Unrelated row |", 1)
        self.assertNotEqual(mutated, readme)
        self.assertTrue(atomic_claim_errors(mutated))


class ConfigPrecisionTests(unittest.TestCase):
    def test_config_rows_match_rule_paths_and_uses(self):
        readme = (REPO / "README.md").read_text()
        self.assertEqual(config_precision_errors(readme), [])
        rules = all_rules()
        self.assertEqual(
            rules["write_dependency_versions"]["output"],
            ["data/processed/{config.project}/metadata/dependency_versions.json"],
        )
        main_text = (REPO / "main.oxoflow").read_text()
        branches_text = (REPO / "rules" / "branches.oxoflow").read_text()
        self.assertIn("R{config.gtdb_release_major}", main_text)
        self.assertIn(
            "release{config.gtdb_release_major}/{config.gtdb_release}", main_text
        )
        self.assertIn("gtdbtk_{config.gtdb_release_version}_data.tar.gz", branches_text)
        self.assertIn("split_package", branches_text)

    def test_config_precision_mutations_are_caught(self):
        readme = (REPO / "README.md").read_text()
        mutated = readme.replace(
            "data/processed/{project}/metadata/dependency_versions.json",
            "metadata/dependency_versions.json",
        )
        self.assertTrue(config_precision_errors(mutated))
        mutated = readme.replace(
            "GTDB release identifiers.", "GTDB release identifiers (table URL and API release label)."
        )
        self.assertTrue(config_precision_errors(mutated))

    def test_threads_row_names_per_rule_resources(self):
        # D12: the threads row must reference the per-rule
        # [rules.resources] declarations, not a nonexistent [defaults]
        # section (main.oxoflow has no [defaults]; prokka/antismash declare
        # [rules.resources] threads = 4).
        readme = (REPO / "README.md").read_text()

        def threads_row(text):
            config = _section(
                text, "### Configuration defaults and units", "### Outputs")
            for line in config.splitlines():
                if line.strip().startswith("| `[rules.resources] threads`"):
                    return line.strip()
            return ""

        row = threads_row(readme)
        self.assertTrue(row, "README config-table threads row missing")
        self.assertIn("no `[defaults]` section", row)
        self.assertIn("`4` on `prokka`/`antismash`", row)
        self.assertNotIn("| `[defaults] threads`", readme)
        main_text = (REPO / "main.oxoflow").read_text()
        self.assertNotIn("[defaults]", main_text)
        self.assertIn("[rules.resources]\nthreads = 4", main_text)
        # Mutation: regressing to the nonexistent [defaults] wording makes
        # the contract row undiscoverable (the guard above fails).
        mutated = readme.replace(
            "| `[rules.resources] threads` (per rule) |",
            "| `[defaults] threads` / rule resources |", 1)
        self.assertNotEqual(mutated, readme)
        self.assertEqual(threads_row(mutated), "")


if __name__ == "__main__":
    unittest.main(verbosity=2)
