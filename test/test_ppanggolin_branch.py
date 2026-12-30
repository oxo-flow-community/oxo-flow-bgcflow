#!/usr/bin/env python3
"""Executed branch-complete tests for the gated PPanGGOLiN rules.

The optional `run_ppanggolin` branch has three chains in
`rules/branches.oxoflow`:

* `ppanggolin_bgc_prep` -> `ppanggolin_BGC` (antiSMASH BGC pan-genome);
* `ppanggolin_genome` -> 15 write/draw rules (prokka GFF pan-genome);
* `ppanggolin_genome_roary` -> 15 write/draw rules (roary-seeded pan-genome).

These tests execute the *rendered production rule shells* (via engine
dry-run JSON) with deterministic `ppanggolin` and `python` stubs, assert the
declared outputs and numerical table contents, exercise all chained
commands, and verify strict fail-closed behavior:

* every rule shell has strict mode, rule-scoped stale-output clearing, trap
  cleanup, and output validation (plus mutation checks showing removing any
  hardening makes a test fail);
* failures at the first, middle, and last chained `ppanggolin` call stop the
  chain, remove declared outputs, preserve unrelated siblings/inputs, and
  never allow a later command to mask the failure;
* missing, empty, and malformed outputs fail closed;
* rerun/stale-output behavior clears only the rule's own declared outputs;
* legitimate empty results verified from pangenome HDF5 metadata (zero
  spots, no drawable spots, zero core families) succeed while the matching
  missing-output failures still fail closed;
* the four Python helper scripts are tested with real code and small
  deterministic fixtures when their dependencies are available (CI pins
  pandas 2.2.3 and pytables 3.10.1).

The real PPanGGOLiN binary/conda environment is not installed here, so these
are stub-executed branch tests (honest scope; see README/docs/verification.md)
rather than a live cluster run.
"""

import json
import os
import subprocess
import sys
import tempfile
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
    run_rule,
    write_executable,
)
from test_rule_sweep_and_docs import all_rules  # noqa: E402

HAS_PANDAS = python_has_modules("pandas")
HAS_TABLES = python_has_modules("tables")

PROJECT = "genomes"
ANTISMASH_VERSION = "7.1.0"
BGCS_DIR = "data/interim/bgcs/{}/{}".format(PROJECT, ANTISMASH_VERSION)
BGC_DATASET = "data/interim/ppanggolin/BGC/dataset/{}_{}.tsv".format(
    PROJECT, ANTISMASH_VERSION)
BGC_DIR = "data/ppanggolin/BGC/{}_{}".format(PROJECT, ANTISMASH_VERSION)
GENOME_DIR = "data/processed/{}/ppanggolin/genome".format(PROJECT)
ROARY_DIR = "data/processed/{}/ppanggolin/genome_roary".format(PROJECT)
TMP_DIR = "data/interim/tmp/ppanggolin/{}".format(PROJECT)

PPANG_BGC_RULES = ["ppanggolin_bgc_prep", "ppanggolin_BGC"]
PPANG_GENOME_SUFFIXES = [
    "write_regions", "write_stats", "write_spots", "draw_ucurve",
    "draw_tile_plot", "draw_tile_plot_nocloud", "draw_spots", "gexf",
    "gene_pres_abs", "partitions", "projection", "families", "borders",
    "modules", "spot_modules",
]
PPANG_GENOME_RULES = ["ppanggolin_genome"] + [
    "ppanggolin_genome_" + s for s in PPANG_GENOME_SUFFIXES
]
PPANG_ROARY_RULES = ["ppanggolin_genome_roary"] + [
    "ppanggolin_genome_roary_" + s for s in PPANG_GENOME_SUFFIXES
]
PPANG_ALL_RULES = PPANG_BGC_RULES + PPANG_GENOME_RULES + PPANG_ROARY_RULES

PYTHON_STUB = '''#!@@PYTHON@@
import json
import os
import sys
from pathlib import Path


def log_call(argv):
    dest = os.environ.get("STUB_PY_CALLS")
    if dest:
        with open(dest, "a", encoding="utf-8") as fh:
            fh.write(json.dumps({"argv": argv}) + "\\n")


def main():
    argv = sys.argv[1:]
    log_call(argv)
    if not argv:
        sys.exit(2)
    script = os.path.basename(argv[0])
    fail_tokens = set(filter(None, os.environ.get("STUB_PY_FAIL", "").split(",")))
    fail_names = {
        "bgc_prep": "ppanggolin_bgc_prep.py",
        "prep_annotation": "prep_ppanggolin_from_roary.py",
        "prep_roary_clusters": "prep_roary_cluster_to_mmseqs2_format.py",
        "pangenome_counts": "ppanggolin_pangenome_counts.py",
    }
    if script in fail_tokens or any(script == fail_names.get(t) for t in fail_tokens):
        sys.stderr.write("INJECTED PYTHON STUB FAILURE: " + script + "\\n")
        sys.exit(9)
    empty_tokens = set(filter(None, os.environ.get("STUB_PY_EMPTY", "").split(",")))
    malformed_tokens = set(filter(None, os.environ.get("STUB_PY_MALFORMED", "").split(",")))
    if script == "ppanggolin_bgc_prep.py":
        src, out = Path(argv[1]), Path(argv[2])
        out.parent.mkdir(parents=True, exist_ok=True)
        if "bgc_prep" in empty_tokens:
            out.write_text("")
            return 0
        if not src.is_dir():
            sys.stderr.write("missing input dir: " + str(src) + "\\n")
            sys.exit(3)
        rows = []
        for child in sorted(src.iterdir(), key=lambda p: p.name):
            if child.name.startswith(".snakemake"):
                continue
            if not child.is_dir():
                continue
            rows.append("{}\\t{}\\n".format(child.name, child / (child.name + ".gbk")))
        if "bgc_prep" in malformed_tokens:
            rows = ["only_one_column\\n"]
        out.write_text("".join(rows))
        return 0
    if script == "prep_ppanggolin_from_roary.py":
        inp, out = Path(argv[1]), Path(argv[2])
        out.parent.mkdir(parents=True, exist_ok=True)
        if "prep_annotation" in empty_tokens:
            out.write_text("")
            return 0
        tokens = inp.read_text().split()
        out.write_text("".join(
            "{}\\t{}\\n".format(Path(token).stem, token) for token in tokens))
        return 0
    if script == "prep_roary_cluster_to_mmseqs2_format.py":
        inp, out = Path(argv[1]), Path(argv[2])
        out.parent.mkdir(parents=True, exist_ok=True)
        if not inp.exists():
            sys.stderr.write("missing clusters file: " + str(inp) + "\\n")
            sys.exit(3)
        if "prep_roary_clusters" in empty_tokens:
            out.write_text("")
            return 0
        out.write_text("geneA\\tS1_1\\ngeneA\\tS1_2\\ngeneB\\tS2_1\\n")
        return 0
    if script == "ppanggolin_pangenome_counts.py":
        if len(argv) < 3:
            sys.stderr.write("counts stub: missing mode/pangenome\\n")
            sys.exit(5)
        mode, pangenome = argv[1], Path(argv[2])
        if not pangenome.is_file():
            sys.stderr.write("counts stub: missing pangenome: {}\\n".format(pangenome))
            sys.exit(5)
        counts = {
            "spots": os.environ.get("STUB_SPOTS_COUNT", "2"),
            "drawable-spots": os.environ.get("STUB_DRAWABLE_SPOTS_COUNT", "1"),
            "core-families": os.environ.get("STUB_CORE_FAMILIES", "1"),
        }
        if mode not in counts:
            sys.stderr.write("counts stub: unknown mode: {}\\n".format(mode))
            sys.exit(5)
        if "pangenome_counts" in empty_tokens:
            print("")
            return 0
        if "pangenome_counts" in malformed_tokens:
            print("not-a-number")
            return 0
        print(counts[mode])
        return 0
    sys.stderr.write("unknown python stub script: " + script + "\\n")
    sys.exit(4)


if __name__ == "__main__":
    sys.exit(main())
'''

PPANGGOLIN_STUB = '''#!@@PYTHON@@
import json
import os
import sys
from pathlib import Path


def opt(args, *names, **kwargs):
    default = kwargs.get("default")
    for i, arg in enumerate(args):
        for name in names:
            if arg == name and i + 1 < len(args):
                return args[i + 1]
            if name.startswith("--") and arg.startswith(name + "="):
                return arg.split("=", 1)[1]
    return default


def log_call(argv, fails):
    dest = os.environ.get("STUB_CALLS")
    if not dest:
        return 1
    path = Path(dest)
    previous = 0
    if path.exists():
        previous = len([ln for ln in path.read_text().splitlines() if ln.strip()])
    ordinal = previous + 1
    fail_ord = os.environ.get("STUB_FAIL_CALL", "")
    fails = bool(fail_ord) and str(ordinal) == fail_ord
    with open(dest, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({"argv": argv, "ordinal": ordinal, "failed": fails}) + "\\n")
    return (ordinal if fails else 0)


def needs(path, label):
    if not path or not Path(path).is_file() or Path(path).stat().st_size == 0:
        sys.stderr.write("stub: missing or empty {}: {}\\n".format(label, path))
        sys.exit(3)


def main():
    argv = sys.argv[1:]
    if not argv:
        sys.stderr.write("stub: no subcommand\\n")
        sys.exit(2)
    fail_ordinal = log_call(argv, False)
    if fail_ordinal:
        sys.stderr.write("INJECTED PPANGGOLIN FAILURE call {} subcommand={}\\n".format(
            fail_ordinal, argv[0]))
        sys.exit(7)

    # Recompute ordinal for logging was already done; failing ordinal check above
    # used the same counter. The log line has failed=true for the injected call.
    sub = argv[0]
    args = argv[1:]

    omit = set(filter(None, os.environ.get("STUB_OMIT", "").split(",")))
    empty = set(filter(None, os.environ.get("STUB_EMPTY", "").split(",")))
    bad_header = set(filter(None, os.environ.get("STUB_BAD_HEADER", "").split(",")))
    all_empty = os.environ.get("STUB_EMPTY_OUTPUT") == "1"

    def write_file(path, content, token=None):
        if token and token in omit:
            return
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        if all_empty or (token and token in empty):
            content = ""
        if token and token in bad_header:
            content = "bad_header\\tcolumn\\n"
        path.write_text(content)

    def mkdir(path, token=None):
        if token and token in omit:
            return
        Path(path).mkdir(parents=True, exist_ok=True)

    if sub == "annotate":
        anno = opt(args, "--anno")
        out = opt(args, "--output", "-o")
        needs(anno, "annotation list")
        if not out:
            sys.stderr.write("stub: annotate missing --output\\n")
            sys.exit(2)
        mkdir(out)
        template = os.environ.get("STUB_H5_TEMPLATE")
        if template:
            if "h5" in omit:
                return 0
            target = Path(out) / "pangenome.h5"
            if all_empty or "h5" in empty:
                target.write_text("")
            else:
                target.write_bytes(Path(template).read_bytes())
        else:
            write_file(Path(out) / "pangenome.h5",
                       "HDF5-STUB\\norganisms=S1,S2\\nstep=annotate\\n", "h5")
        return 0

    if sub in ("cluster", "graph", "partition", "rgp", "spot", "module"):
        pangenome = opt(args, "-p", "--pangenome")
        needs(pangenome, "pangenome")
        if not os.environ.get("STUB_H5_TEMPLATE"):
            with open(pangenome, "a", encoding="utf-8") as fh:
                fh.write("step={}\\n".format(sub))
        return 0

    if sub == "rarefaction":
        pangenome = opt(args, "-p", "--pangenome")
        out = opt(args, "--output", "-o")
        needs(pangenome, "pangenome")
        mkdir(out)
        write_file(
            Path(out) / "rarefaction.csv",
            "nb_org,persistent,shell,cloud,undefined,exact_core,exact_accessory,"
            "soft_core,soft_accessory,pangenome,K\\n"
            "1,4,2,1,0,3,1,3,2,5,2\\n"
            "2,4,2,1,0,3,1,4,2,5,2\\n",
            "rarefaction_csv",
        )
        write_file(
            Path(out) / "rarefaction_parameters.csv",
            "partition,kappa,gamma,kappa_std_error,gamma_std_error,IQR_area\\n"
            "persistent,2.5,0.5,0.1,0.05,10.0\\n",
            "rarefaction_params",
        )
        write_file(Path(out) / "rarefaction_curve.html",
                   "<html><body>rarefaction</body></html>\\n", "rarefaction_html")
        return 0

    if sub == "msa":
        pangenome = opt(args, "-p", "--pangenome")
        out = opt(args, "--output", "-o")
        partition = opt(args, "--partition", default="core")
        source = opt(args, "--source", default="protein")
        needs(pangenome, "pangenome")
        aln_dir = Path(out) / "msa_{}_{}".format(partition, source)
        mkdir(aln_dir, "core_msa_dir")
        if "core_msa_dir" not in omit and "msa_aln" not in omit:
            write_file(aln_dir / "family_001.aln",
                       ">S1\\nMKTLL\\n>S2\\nMKTLL\\n", "msa_aln")
        if "--phylo" in args:
            # With zero core families upstream still writes organism headers
            # with empty sequences in the whole-genome alignment.
            if "msa_aln" in omit:
                phylo_content = ">S1\\n\\n>S2\\n\\n"
            else:
                phylo_content = ">S1\\nATGAAA\\n>S2\\nATGAAA\\n"
            write_file(
                Path(out) / "{}_genome_alignment.aln".format(partition),
                phylo_content,
                "phylo_aln",
            )
        return 0

    if sub == "panrgp":
        anno = opt(args, "--anno")
        out = opt(args, "--output", "-o")
        needs(anno, "annotation list")
        lines = [ln for ln in Path(anno).read_text().splitlines() if ln.strip()]
        if not lines or any(len(ln.split("\\t")) != 2 for ln in lines):
            sys.stderr.write("stub: panrgp annotation list is malformed\\n")
            sys.exit(3)
        mkdir(out)
        write_file(Path(out) / "pangenome.h5",
                   "HDF5-STUB\\norganisms=S1,S2\\nstep=panrgp\\n", "panrgp_h5")
        write_file(
            Path(out) / "organisms_statistics.tsv",
            "#soft_core=0.95\\n#duplication_margin=0.05\\n"
            "organism\\tnb_families\\tnb_persistent_families\\tnb_shell_families\\t"
            "nb_cloud_families\\tnb_genes\\tcompleteness\\n"
            "S1\\t100\\t60\\t30\\t10\\t180\\t100.0\\n"
            "S2\\t100\\t60\\t30\\t10\\t181\\t100.0\\n",
            "panrgp_stats",
        )
        return 0

    if sub == "write":
        pangenome = opt(args, "-p", "--pangenome")
        out = opt(args, "--output", "-o")
        needs(pangenome, "pangenome")
        out = Path(out)
        if "--partitions" in args:
            parts = out / "partitions"
            if "partitions_dir" in omit:
                return 0
            parts.mkdir(parents=True, exist_ok=True)
            table = {
                "undefined": "",
                "soft_core": "FAM_1\\nFAM_2\\n",
                "exact_core": "FAM_1\\nFAM_2\\n",
                "exact_accessory": "FAM_3\\nFAM_4\\n",
                "soft_accessory": "FAM_3\\nFAM_4\\n",
                "persistent": "FAM_1\\nFAM_2\\n",
                "shell": "FAM_3\\n",
                "cloud": "FAM_4\\n",
            }
            for key, content in table.items():
                write_file(parts / (key + ".txt"), content, "partition_" + key)
            return 0
        if "--projection" in args:
            proj = out / "projection"
            if "projection_dir" in omit:
                return 0
            proj.mkdir(parents=True, exist_ok=True)
            header = (
                "gene\\tcontig\\tstart\\tstop\\tstrand\\tfamily\\tnb_copy_in_org\\t"
                "partition\\tpersistent_neighbors\\tshell_neighbors\\tcloud_neighbors\\n"
            )
            for org in ("S1", "S2"):
                write_file(
                    proj / (org + ".tsv"),
                    header + "gene_1\\tcontig_1\\t100\\t450\\t+\\tFAM_1\\t1\\tpersistent\\t2\\t1\\t0\\n",
                    "projection_file",
                )
            return 0
        out.mkdir(parents=True, exist_ok=True)
        if "--regions" in args:
            write_file(
                Path(out) / "plastic_regions.tsv",
                "region\\torganism\\tcontig\\tstart\\tstop\\tgenes\\tcontigBorder\\twholeContig\\n"
                "region_1\\tS1\\tcontig_1\\t100\\t450\\tgene_1,gene_2\\tTrue\\tFalse\\n",
                "regions",
            )
        if "--stats" in args:
            write_file(
                Path(out) / "mean_persistent_duplication.tsv",
                "#duplication_margin=0.05\\n"
                "persistent_family\\tduplication_ratio\\tmean_presence\\t"
                "is_single_copy_marker\\n"
                "FAM_1\\t0.0\\t1.0\\tTrue\\n",
                "stats_dup",
            )
            write_file(
                Path(out) / "organisms_statistics.tsv",
                "#soft_core=0.95\\n#duplication_margin=0.05\\n"
                "organism\\tnb_families\\tnb_persistent_families\\tnb_shell_families\\t"
                "nb_cloud_families\\tnb_genes\\tcompleteness\\n"
                "S1\\t100\\t60\\t30\\t10\\t180\\t100.0\\n"
                "S2\\t100\\t60\\t30\\t10\\t181\\t100.0\\n",
                "stats_org",
            )
        if "--spots" in args:
            write_file(
                Path(out) / "spots.tsv",
                "spot_id\\trgp_id\\nspot_1\\tregion_1\\n",
                "spots_table",
            )
            write_file(
                Path(out) / "summarize_spots.tsv",
                "spot\\tnb_rgp\\tnb_families\\tnb_unique_family_sets\\tmean_nb_genes\\t"
                "stdev_nb_genes\\tmax_nb_genes\\tmin_nb_genes\\n"
                "spot_1\\t1\\t3\\t2\\t2.5\\t0.5\\t3\\t2\\n",
                "spots_summary",
            )
        if "--light_gexf" in args:
            write_file(Path(out) / "pangenomeGraph.gexf",
                       "<gexf light=\\"true\\"><graph></graph></gexf>\\n", "gexf")
        if "--gexf" in args:
            write_file(Path(out) / "pangenomeGraph.gexf",
                       "<gexf light=\\"false\\"><graph></graph></gexf>\\n", "gexf")
        if "--json" in args:
            write_file(Path(out) / "pangenomeGraph.json",
                       "{\\"directed\\": false, \\"nodes\\": 2, \\"links\\": 1}\\n", "json")
        if "--Rtab" in args:
            write_file(
                Path(out) / "gene_presence_absence.Rtab",
                "Gene\\tS1\\tS2\\nfam_1\\t1\\t1\\nfam_2\\t0\\t1\\n",
                "rtab",
            )
        if "--csv" in args:
            write_file(
                Path(out) / "matrix.csv",
                "\\"Gene\\",\\"S1\\",\\"S2\\"\\n\\"fam_1\\",\\"1\\",\\"1\\"\\n\\"fam_2\\",\\"0\\",\\"1\\"\\n",
                "csv",
            )
        if "--families_tsv" in args:
            write_file(
                Path(out) / "gene_families.tsv",
                "fam_1\\tgene_1\\t\\nfam_2\\tgene_2\\t\\nfam_2\\tgene_3\\t\\n",
                "families",
            )
        if "--borders" in args:
            write_file(
                Path(out) / "spot_borders.tsv",
                "spot_id\\tnumber\\tborder1\\tborder2\\n1\\t1\\tFAM_1,FAM_2\\tFAM_3\\n",
                "borders_tsv",
            )
            write_file(
                Path(out) / "border_protein_genes.fasta",
                ">FAM_1\\nMKTLL\\n>FAM_2\\nMKTLV\\n",
                "borders_fasta",
            )
        if "--modules" in args:
            write_file(
                Path(out) / "modules_summary.tsv",
                "module_id\\tnb_families\\tnb_organisms\\tpartition\\tmean_number_of_occurrence\\n"
                "module_1\\t3\\t2\\tpersistent\\t1.0\\n",
                "modules_summary",
            )
            write_file(
                Path(out) / "functional_modules.tsv",
                "module_id\\tfamily_id\\nmodule_1\\tFAM_1\\nmodule_1\\tFAM_2\\n",
                "functional_modules",
            )
            write_file(
                Path(out) / "modules_in_organisms.tsv",
                "module_id\\torganism\\tcompletion\\nmodule_1\\tS1\\t100.0\\nmodule_1\\tS2\\t100.0\\n",
                "modules_org",
            )
        if "--spot_modules" in args:
            write_file(
                Path(out) / "modules_spots.tsv",
                "module_id\\tspot_id\\nmodule_1\\tspot_1\\n",
                "modules_spots",
            )
            write_file(
                Path(out) / "modules_RGP_lists.tsv",
                "representative_RGP\\tnb_spots\\tmod_list\\tRGP_list\\n"
                "region_1\\t1\\tmodule_1\\tregion_1\\n",
                "modules_rgp",
            )
        return 0

    if sub == "draw":
        pangenome = opt(args, "-p", "--pangenome")
        out = opt(args, "--output", "-o")
        needs(pangenome, "pangenome")
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        if "--ucurve" in args:
            write_file(out / "Ushaped_plot.html",
                       "<html><body>Ushaped</body></html>\\n", "ucurve_html")
        if "--tile_plot" in args:
            nocloud = "true" if "--nocloud" in args else "false"
            write_file(
                out / "tile_plot.html",
                "<html data-nocloud=\\"{}\\">tile</html>\\n".format(nocloud),
                "tile_html",
            )
        if "--spots" in args or any(a.startswith("--spots=") for a in args):
            write_file(out / "spot_1.html",
                       "<html><body>spot_1</body></html>\\n", "spot_html")
            write_file(
                out / "spot_1_identical_rgps.tsv",
                "representative_rgp\\trepresentative_rgp_organism\\tidentical_rgp\\tidentical_rgp_organism\\n"
                "region_1\\tS1\\tregion_1\\tS1\\n",
                "spot_meta",
            )
            write_file(out / "spot_1.gexf",
                       "<gexf><graph></graph></gexf>\\n", "spot_gexf")
        return 0

    sys.stderr.write("stub: unknown subcommand {}\\n".format(sub))
    sys.exit(2)


if __name__ == "__main__":
    sys.exit(main())
'''


_PLAN_CACHE = {}


def pp_plan(**options):
    key = tuple(sorted(options.items()))
    if key in _PLAN_CACHE:
        return _PLAN_CACHE[key]
    cmd = [oxo_bin(), "dry-run", str(REPO / "main.oxoflow"), "--json"]
    for option, value in options.items():
        if isinstance(value, bool):
            value = "true" if value else "false"
        cmd.extend(["--arg", "{}={}".format(option, value)])
    proc = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True,
                          timeout=120)
    if proc.returncode != 0:
        raise AssertionError(
            "dry-run failed rc={}\nstderr:\n{}".format(
                proc.returncode, proc.stderr[-3000:]))
    data = json.loads(proc.stdout)
    _PLAN_CACHE[key] = data
    return data


def plan_items(**options):
    return {item["name"]: item for item in pp_plan(**options)["plan"]}


def render_pp(name, **options):
    opts = {"run_ppanggolin": True, "run_roary": True}
    opts.update(options)
    items = plan_items(**opts)
    if name not in items:
        raise AssertionError("rule not found in ppanggolin plan: " + name)
    return items[name]["command"]


def expand_outputs(name):
    rule = all_rules()[name]
    outputs = rule.get("output", [])
    if isinstance(outputs, str):
        outputs = [outputs]
    return [
        str(o).replace("{config.project}", PROJECT).replace(
            "{config.antismash_version}", ANTISMASH_VERSION)
        for o in outputs
    ]


def write_text(path, text="fixture\n"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def install_stubs(workdir):
    write_executable(
        Path(workdir) / "bin" / "ppanggolin",
        PPANGGOLIN_STUB.replace("@@PYTHON@@", python_bin()),
    )
    write_executable(
        Path(workdir) / "bin" / "python",
        PYTHON_STUB.replace("@@PYTHON@@", python_bin()),
    )


def prepare_inputs(workdir, name, project=PROJECT):
    workdir = Path(workdir)
    for sample in ("S1", "S2"):
        write_text(workdir / "data/interim/prokka" / sample / (sample + ".gff"),
                   "##gff-version 3\n")
    write_text(workdir / BGCS_DIR / "S1" / "S1.gbk", "LOCUS S1\n")
    write_text(workdir / BGCS_DIR / "S2" / "S2.gbk", "LOCUS S2\n")
    write_text(workdir / BGC_DATASET,
               "S1\t{}/S1/S1.gbk\nS2\t{}/S2/S2.gbk\n".format(BGCS_DIR, BGCS_DIR))
    write_text(workdir / "data/interim/roary" / project / "clustered_proteins",
               "geneA:S1_1\tS1_2\ngeneB:S2_1\n")
    if name in PPANG_GENOME_RULES[1:] + PPANG_ROARY_RULES[1:]:
        base = GENOME_DIR if name.startswith("ppanggolin_genome_") and not name.startswith(
            "ppanggolin_genome_roary") else ROARY_DIR
        # Avoid matching the roary prefix incorrectly.
        if name.startswith("ppanggolin_genome_roary"):
            base = ROARY_DIR
        else:
            base = GENOME_DIR
        write_text(workdir / base / "pangenome.h5",
                   "HDF5-STUB\norganisms=S1,S2\nstep=input\n")


def create_stale_outputs(workdir, name):
    workdir = Path(workdir)
    for out in expand_outputs(name):
        path = workdir / out
        if name in ("ppanggolin_genome", "ppanggolin_genome_roary") and out.endswith(
                "pangenome.h5"):
            write_text(path, "STALE\n")
        elif path.suffix in (".h5", ".tsv"):
            write_text(path, "STALE\n")
        else:
            write_text(path / "STALE_SENTINEL", "STALE\n")
    # Unrelated sibling downstream output must survive genome/roary runs.
    if name in ("ppanggolin_genome", "ppanggolin_genome_roary"):
        base = ROARY_DIR if "roary" in name else GENOME_DIR
        write_text(workdir / base / "regions" / "keep.txt", "KEEP\n")


def read_jsonl(path):
    path = Path(path)
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines()
            if line.strip()]


def read_calls(workdir):
    return read_jsonl(Path(workdir) / "calls.jsonl")


def read_py_calls(workdir):
    return read_jsonl(Path(workdir) / "pycalls.jsonl")


def run_pp_shell(tmpdir, name, env_extra=None, stale=True):
    workdir = make_workdir(Path(tmpdir) / name)
    install_stubs(workdir)
    if name == "ppanggolin_bgc_prep":
        # shell checks only the BGC input directory exists; stub python lists it
        write_text(workdir / BGCS_DIR / "S1" / "S1.gbk", "LOCUS S1\n")
        write_text(workdir / BGCS_DIR / "S2" / "S2.gbk", "LOCUS S2\n")
    prepare_inputs(workdir, name)
    if stale:
        create_stale_outputs(workdir, name)
    env = {
        "STUB_CALLS": str(workdir / "calls.jsonl"),
        "STUB_PY_CALLS": str(workdir / "pycalls.jsonl"),
    }
    env.update(env_extra or {})
    proc = run_rule(workdir, render_pp(name), env=env)
    return workdir, proc


def shell_hardening_errors(shell):
    errors = []
    if not shell.lstrip().startswith("set -euo pipefail\n"):
        errors.append("missing strict set -euo pipefail")
    if "|| true" in shell:
        errors.append("contains masking || true")
    if "trap 'rc=$?; if [ \"$rc\" -ne 0 ]; then rm -" not in shell:
        errors.append("missing fail-cleanup trap")
    if "rm -rf --" not in shell and "rm -f --" not in shell:
        errors.append("missing rule-scoped stale output clearing")
    if 'echo "ERROR:' not in shell:
        errors.append("missing fail-closed output validation")
    if 'mkdir -p' not in shell or ': >> "$LOG"' not in shell:
        errors.append("missing log setup")
    return errors


class PpangolinPlanTests(unittest.TestCase):
    def test_default_plan_gates_all_ppanggolin_rules_off(self):
        items = plan_items()
        scheduled = [name for name in PPANG_ALL_RULES
                     if items.get(name, {}).get("status") == "run"]
        self.assertEqual(scheduled, [])

    def test_run_ppanggolin_without_roary_prunes_roary_chain(self):
        items = plan_items(run_ppanggolin=True)
        genome_bgc = PPANG_BGC_RULES + PPANG_GENOME_RULES
        for name in genome_bgc:
            self.assertIn(name, items, name)
            self.assertEqual(items[name]["status"], "run", name)
        roary_running = [name for name in PPANG_ROARY_RULES
                         if items.get(name, {}).get("status") == "run"]
        self.assertEqual(roary_running, [])

    def test_run_ppanggolin_and_roary_schedules_all_34_rules(self):
        items = plan_items(run_ppanggolin=True, run_roary=True)
        for name in PPANG_ALL_RULES:
            self.assertIn(name, items, name)
            self.assertEqual(items[name]["status"], "run", name)
        self.assertEqual(len(PPANG_ALL_RULES), 34)


class PpangolinStaticContractTests(unittest.TestCase):
    def test_all_34_rule_shells_have_strict_hardening_contract(self):
        rules = all_rules()
        ppanggolin_names = sorted(n for n in rules if n.startswith("ppanggolin"))
        self.assertEqual(ppanggolin_names, sorted(PPANG_ALL_RULES))
        for name in PPANG_ALL_RULES:
            shell = rules[name]["shell"]
            errors = shell_hardening_errors(shell)
            self.assertEqual(errors, [], "{}: {}".format(name, errors))

    def test_hardening_guard_mutations_are_detected(self):
        rules = all_rules()
        shell = rules["ppanggolin_genome"]["shell"]
        self.assertEqual(shell_hardening_errors(shell), [])
        for removed, replacement in (
            ("set -euo pipefail\n", ""),
            ("rm -rf -- ", ""),
            ('echo "ERROR:', 'echo "BROKEN:'),
            ("trap 'rc=$?; if [ \"$rc\" -ne 0 ]; then rm -", "true #"),
        ):
            mutated = shell.replace(removed, replacement)
            self.assertNotEqual(mutated, shell, removed)
            self.assertTrue(shell_hardening_errors(mutated), removed)
        # A masking || true must be rejected too.
        self.assertTrue(shell_hardening_errors(shell + "\ntrue || true\n"))

    def test_rendered_commands_preserve_upstream_flags_and_arguments(self):
        rules = all_rules()
        expectations = {
            "ppanggolin_bgc_prep": [
                'python scripts/ppanggolin_bgc_prep.py "{}" "$OUT"'.format(BGCS_DIR),
            ],
            "ppanggolin_BGC": [
                'ppanggolin panrgp --anno "{}" --cpu 1 --output "$OUT"'.format(BGC_DATASET),
            ],
            "ppanggolin_genome": [
                'python scripts/prep_ppanggolin_from_roary.py "$INPUT_GFF" "$ORGANISM_ANNOTATION_LIST"',
                'ppanggolin annotate --anno "$ORGANISM_ANNOTATION_LIST" --output "$OUTDIR" --cpu 1 --force --verbose 1',
                'ppanggolin cluster -p "{}/pangenome.h5" --identity 0.8 --coverage 0.8 --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin graph -p "{}/pangenome.h5" --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin partition -p "{}/pangenome.h5" --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin rgp -p "{}/pangenome.h5" --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin spot -p "{}/pangenome.h5" --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin module -p "{}/pangenome.h5" --cpu 1 --verbose 1'.format(GENOME_DIR),
                'ppanggolin rarefaction -f --min 5 --max 30 --depth 10 -p "{}/pangenome.h5" --cpu 1 --output "{}/rarefaction"'.format(GENOME_DIR, GENOME_DIR),
                'ppanggolin msa -f -p "{}/pangenome.h5" --partition core --output "{}/msa_core"'.format(GENOME_DIR, GENOME_DIR),
                'ppanggolin msa -f -p "{}/pangenome.h5" --phylo --output "{}/msa_phylo"'.format(GENOME_DIR, GENOME_DIR),
            ],
            "ppanggolin_genome_roary": [
                'set -- data/interim/roary/genomes data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff',
                'printf \'%s\\n\' "$*" > "$INPUT_GFF"',
                'python scripts/prep_ppanggolin_from_roary.py "$INPUT_GFF" "$ORGANISM_ANNOTATION_LIST"',
                'python scripts/prep_roary_cluster_to_mmseqs2_format.py data/interim/roary/genomes/clustered_proteins "$CLUSTERS_FILE"',
                'ppanggolin cluster -p "{}/pangenome.h5" --identity 0.8 --coverage 0.8 --clusters "$CLUSTERS_FILE" --infer_singletons --cpu 1 --verbose 1'.format(ROARY_DIR),
                'ppanggolin rarefaction -f --min 5 --max 50 --depth 30 -p "{}/pangenome.h5" --cpu 1 --output "{}/rarefaction"'.format(ROARY_DIR, ROARY_DIR),
                'ppanggolin msa -f -p "{}/pangenome.h5" --partition core --output "{}/msa_core"'.format(ROARY_DIR, ROARY_DIR),
                'ppanggolin msa -f -p "{}/pangenome.h5" --phylo --output "{}/msa_phylo"'.format(ROARY_DIR, ROARY_DIR),
            ],
        }
        for prefix, base in (("ppanggolin_genome_", GENOME_DIR),
                             ("ppanggolin_genome_roary_", ROARY_DIR)):
            flag_map = {
                "write_regions": "write -f -p {}/pangenome.h5 --regions --output \"$OUT\"",
                "write_stats": "write -f -p {}/pangenome.h5 --stats --output \"$OUT\"",
                "write_spots": "write -f -p {}/pangenome.h5 --spots --output \"$OUT\"",
                "draw_ucurve": "draw -f -p {}/pangenome.h5 --ucurve --output \"$OUT\"",
                "draw_tile_plot": "draw -f -p {}/pangenome.h5 --tile_plot --output \"$OUT\"",
                "draw_tile_plot_nocloud": "draw -f -p {}/pangenome.h5 --tile_plot --nocloud --output \"$OUT\"",
                "draw_spots": "draw -f -p {}/pangenome.h5 --spots all --output \"$OUT\"",
                "gexf": "write -f -p {}/pangenome.h5 --light_gexf --output \"$OUT\"",
                "gene_pres_abs": "write -f -p {}/pangenome.h5 --Rtab --output \"$OUT\"",
                "partitions": "write -f -p {}/pangenome.h5 --partitions --output $(dirname {}/pangenome.h5)",
                "projection": "write -f -p {}/pangenome.h5 --projection --output $(dirname {}/pangenome.h5)",
                "families": "write -f -p {}/pangenome.h5 --families_tsv --output \"$OUT\"",
                "borders": "write -f -p {}/pangenome.h5 --borders --output \"$OUT\"",
                "modules": "write -f -p {}/pangenome.h5 --modules --output \"$OUT\"",
                "spot_modules": "write -f -p {}/pangenome.h5 --spot_modules --output \"$OUT\"",
            }
            for suffix in PPANG_GENOME_SUFFIXES:
                name = prefix + suffix
                fragments = ["ppanggolin " + flag_map[suffix].format(base, base)]
                if suffix == "gexf":
                    fragments.append(
                        "ppanggolin write -f -p {}/pangenome.h5 --gexf --output \"$OUT\"".format(base))
                    fragments.append(
                        "ppanggolin write -f -p {}/pangenome.h5 --json --output \"$OUT\"".format(base))
                if suffix == "gene_pres_abs":
                    fragments.append(
                        "ppanggolin write -f -p {}/pangenome.h5 --csv --output \"$OUT\"".format(base))
                expectations[name] = fragments
        for name in PPANG_ALL_RULES:
            cmd = render_pp(name)
            self.assertIn("set -euo pipefail", cmd, name)
            for bad in ("{config.", "{threads}", "{input", "{output"):
                self.assertNotIn(bad, cmd, name)
            for fragment in expectations.get(name, []):
                self.assertIn(fragment, cmd, name)
        self.assertEqual(set(expectations), set(PPANG_ALL_RULES))

    def test_generated_commands_keep_rounded_rarefaction_params(self):
        # The original inner-shell scripts both carry upstream rarefaction
        # bounds; ensure neither was silently changed.
        self.assertIn("--min 5 --max 30 --depth 10", render_pp("ppanggolin_genome"))
        self.assertIn("--min 5 --max 50 --depth 30", render_pp("ppanggolin_genome_roary"))

    def test_empty_result_metadata_guards_and_explicit_roary_gff_selection(self):
        helpers = {
            "write_spots": "ppanggolin_pangenome_counts.py spots",
            "draw_spots": "ppanggolin_pangenome_counts.py drawable-spots",
        }
        for prefix in ("ppanggolin_genome_", "ppanggolin_genome_roary_"):
            for suffix, fragment in helpers.items():
                self.assertIn(fragment, render_pp(prefix + suffix), prefix + suffix)
        for name in ("ppanggolin_genome", "ppanggolin_genome_roary"):
            cmd = render_pp(name)
            self.assertIn("ppanggolin_pangenome_counts.py core-families", cmd, name)
            self.assertIn('[ "$core_count" = "0" ]', cmd, name)
        roary = render_pp("ppanggolin_genome_roary")
        self.assertIn('set -- data/interim/roary/genomes ', roary)
        self.assertIn('ROARY_INPUT="$1"', roary)
        self.assertIn('shift\n', roary)
        self.assertNotIn("case \"$gff\"", roary)
        self.assertNotIn("*.gff)", roary)


class PpangolinExecutedChainTests(unittest.TestCase):
    def _assert_common_stale_cleared(self, workdir, name):
        for out in expand_outputs(name):
            path = Path(workdir) / out
            if path.is_dir():
                sentinel = path / "STALE_SENTINEL"
                self.assertFalse(sentinel.exists(), "stale survived: " + str(sentinel))

    def test_bgc_chain_executes_with_stub_and_numeric_assertions(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(tmp, "ppanggolin_bgc_prep")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / BGC_DATASET
            self.assertTrue(out.is_file())
            self.assertEqual(
                out.read_text(),
                "S1\t{}/S1/S1.gbk\nS2\t{}/S2/S2.gbk\n".format(BGCS_DIR, BGCS_DIR),
            )
            self._assert_common_stale_cleared(work, "ppanggolin_bgc_prep")
            py_calls = read_py_calls(work)
            self.assertEqual(len(py_calls), 1)
            self.assertIn("scripts/ppanggolin_bgc_prep.py", py_calls[0]["argv"][0])

        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(tmp, "ppanggolin_BGC")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / BGC_DIR
            h5 = (out / "pangenome.h5").read_text()
            self.assertIn("organisms=S1,S2", h5)
            self.assertIn("step=panrgp", h5)
            stats = (out / "organisms_statistics.tsv").read_text().splitlines()
            self.assertIn("organism\tnb_families\tnb_persistent_families", stats[2])
            self.assertEqual(stats[3].split("\t")[0], "S1")
            self.assertEqual(stats[3].split("\t")[-1], "100.0")
            self.assertEqual(stats[4].split("\t")[-1], "100.0")
            self._assert_common_stale_cleared(work, "ppanggolin_BGC")
            calls = read_calls(work)
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0]["argv"][0], "panrgp")
            self.assertEqual(calls[0]["argv"][1], "--anno")
            self.assertEqual(calls[0]["argv"][2], BGC_DATASET)
            self.assertTrue(calls[0]["argv"][-4:-1] == ["--cpu", "1", "--output"])

    def test_genome_chain_executes_all_ten_commands(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(tmp, "ppanggolin_genome")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / GENOME_DIR
            h5 = (out / "pangenome.h5").read_text()
            self.assertIn("organisms=S1,S2", h5)
            steps = [ln.split("=", 1)[1] for ln in h5.splitlines()
                     if ln.startswith("step=")]
            self.assertEqual(steps, ["annotate", "cluster", "graph", "partition",
                                     "rgp", "spot", "module"])
            # Rarefaction numeric outputs.
            rare = out / "rarefaction"
            rare_lines = (rare / "rarefaction.csv").read_text().splitlines()
            self.assertEqual(rare_lines[0].split(",")[0], "nb_org")
            self.assertEqual(rare_lines[1].split(",")[0], "1")
            self.assertEqual(rare_lines[1].split(",")[5], "3")
            self.assertIn("partition,kappa,gamma", (rare / "rarefaction_parameters.csv").read_text())
            self.assertIn("persistent,2.5,0.5", (rare / "rarefaction_parameters.csv").read_text())
            self.assertIn("rarefaction", (rare / "rarefaction_curve.html").read_text())
            # MSA outputs.
            aln = out / "msa_core" / "msa_core_protein" / "family_001.aln"
            self.assertEqual(aln.read_text().splitlines(),
                             [">S1", "MKTLL", ">S2", "MKTLL"])
            phylo = out / "msa_phylo" / "core_genome_alignment.aln"
            self.assertIn(">S1\nATGAAA", phylo.read_text())
            # Intermediate input lists and helper output.
            gff_list = (Path(work) / TMP_DIR / "prokka_gff.txt").read_text().strip()
            self.assertEqual(
                gff_list,
                "data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff",
            )
            anno = (Path(work) / TMP_DIR / "ORGANISM_ANNOTATION_LIST.txt").read_text().splitlines()
            self.assertEqual(anno, [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            # Sibling output preserved; stale declared outputs gone.
            self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
            for p in (out / "rarefaction" / "STALE_SENTINEL",
                      out / "msa_core" / "STALE_SENTINEL",
                      out / "msa_phylo" / "STALE_SENTINEL"):
                self.assertFalse(p.exists(), p)
            self.assertNotEqual((out / "pangenome.h5").read_text(), "STALE\n")
            # Exact chain calls in order with upstream arguments.
            calls = read_calls(work)
            self.assertEqual([c["argv"][0] for c in calls], [
                "annotate", "cluster", "graph", "partition", "rgp", "spot",
                "module", "rarefaction", "msa", "msa",
            ])
            self.assertFalse(any(c["failed"] for c in calls))
            annotate_args = calls[0]["argv"]
            self.assertIn("--anno", annotate_args)
            self.assertEqual(annotate_args[annotate_args.index("--anno") + 1],
                             TMP_DIR + "/ORGANISM_ANNOTATION_LIST.txt")
            cluster_args = calls[1]["argv"]
            self.assertEqual(cluster_args[cluster_args.index("--identity") + 1], "0.8")
            self.assertEqual(cluster_args[cluster_args.index("--coverage") + 1], "0.8")
            rare_args = calls[7]["argv"]
            self.assertEqual(rare_args[rare_args.index("--min") + 1], "5")
            self.assertEqual(rare_args[rare_args.index("--max") + 1], "30")
            self.assertEqual(rare_args[rare_args.index("--depth") + 1], "10")
            self.assertEqual(calls[8]["argv"][calls[8]["argv"].index("--partition") + 1], "core")
            self.assertIn("--phylo", calls[9]["argv"])

    def test_genome_roary_chain_filters_roary_dir_and_executes_all_commands(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(tmp, "ppanggolin_genome_roary")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / ROARY_DIR
            h5 = (out / "pangenome.h5").read_text()
            steps = [ln.split("=", 1)[1] for ln in h5.splitlines()
                     if ln.startswith("step=")]
            self.assertEqual(steps, ["annotate", "cluster", "graph", "partition",
                                     "rgp", "spot", "module"])
            # Regression: the roary directory must not be passed as a genome GFF.
            gff_list = (Path(work) / TMP_DIR / "prokka_gff_roary.txt").read_text().strip()
            self.assertEqual(
                gff_list,
                "data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff",
            )
            self.assertNotIn("data/interim/roary", gff_list)
            anno = (Path(work) / TMP_DIR / "ORGANISM_ANNOTATION_LIST_roary.txt").read_text().splitlines()
            self.assertEqual(anno, [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            self.assertFalse(any(ln.startswith("genomes\t") for ln in anno))
            clusters = (Path(work) / TMP_DIR / "CLUSTERS_FILE.txt").read_text().splitlines()
            self.assertEqual(clusters, ["geneA\tS1_1", "geneA\tS1_2", "geneB\tS2_1"])
            calls = read_calls(work)
            self.assertEqual([c["argv"][0] for c in calls], [
                "annotate", "cluster", "graph", "partition", "rgp", "spot",
                "module", "rarefaction", "msa", "msa",
            ])
            cluster_args = calls[1]["argv"]
            self.assertIn("--clusters", cluster_args)
            self.assertEqual(cluster_args[cluster_args.index("--clusters") + 1],
                             TMP_DIR + "/CLUSTERS_FILE.txt")
            self.assertIn("--infer_singletons", cluster_args)
            rare_args = calls[7]["argv"]
            self.assertEqual(rare_args[rare_args.index("--min") + 1], "5")
            self.assertEqual(rare_args[rare_args.index("--max") + 1], "50")
            self.assertEqual(rare_args[rare_args.index("--depth") + 1], "30")
            self.assertTrue((out / "rarefaction" / "rarefaction.csv").is_file())
            self.assertTrue((out / "msa_core" / "msa_core_protein" / "family_001.aln").is_file())
            self.assertTrue((out / "msa_phylo" / "core_genome_alignment.aln").is_file())
            self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
            self.assertNotEqual((out / "pangenome.h5").read_text(), "STALE\n")
            for p in (out / "rarefaction" / "STALE_SENTINEL",
                      out / "msa_core" / "STALE_SENTINEL",
                      out / "msa_phylo" / "STALE_SENTINEL"):
                self.assertFalse(p.exists(), p)
            py_calls = read_py_calls(work)
            scripts = [Path(c["argv"][0]).name for c in py_calls]
            self.assertEqual(scripts, [
                "prep_ppanggolin_from_roary.py",
                "prep_roary_cluster_to_mmseqs2_format.py",
            ])

    def test_all_30_downstream_write_draw_rules_execute_and_assert_contents(self):
        for name in PPANG_GENOME_RULES[1:] + PPANG_ROARY_RULES[1:]:
            with self.subTest(rule=name), tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name)
                self.assertEqual(proc.returncode, 0, name + ": " + proc.stderr)
                base = ROARY_DIR if name.startswith("ppanggolin_genome_roary") else GENOME_DIR
                out = Path(work) / expand_outputs(name)[0]
                # Determine suffix from the rule name (genome vs genome_roary).
                if name.startswith("ppanggolin_genome_roary_"):
                    suffix = name[len("ppanggolin_genome_roary_"):]
                else:
                    suffix = name[len("ppanggolin_genome_"):]
                calls = read_calls(work)
                self.assertFalse(any(c["failed"] for c in calls), name)
                if suffix == "write_regions":
                    rows = (out / "plastic_regions.tsv").read_text().splitlines()
                    self.assertTrue(rows[0].startswith("region\t"))
                    cols = rows[1].split("\t")
                    self.assertEqual(cols[0], "region_1")
                    self.assertEqual(cols[3], "100")
                    self.assertEqual(cols[4], "450")
                    self.assertEqual([c["argv"][0] for c in calls], ["write"])
                    self.assertIn("--regions", calls[0]["argv"])
                elif suffix == "write_stats":
                    dup = (out / "mean_persistent_duplication.tsv").read_text().splitlines()
                    self.assertTrue(dup[0].startswith("#duplication_margin="))
                    self.assertIn("persistent_family\tduplication_ratio", dup[1])
                    vals = dup[2].split("\t")
                    self.assertEqual(vals[0], "FAM_1")
                    self.assertEqual(vals[1], "0.0")
                    self.assertEqual(vals[2], "1.0")
                    org = (out / "organisms_statistics.tsv").read_text().splitlines()
                    self.assertTrue(org[0].startswith("#soft_core="))
                    self.assertTrue(org[2].startswith("organism\t"))
                    self.assertEqual(org[3].split("\t")[-1], "100.0")
                    self.assertIn("--stats", calls[0]["argv"])
                elif suffix == "write_spots":
                    spots = (out / "spots.tsv").read_text().splitlines()
                    self.assertEqual(spots[0], "spot_id\trgp_id")
                    self.assertEqual(spots[1], "spot_1\tregion_1")
                    summary = (out / "summarize_spots.tsv").read_text().splitlines()
                    self.assertTrue(summary[0].startswith("spot\tnb_rgp"))
                    self.assertEqual(summary[1].split("\t")[0], "spot_1")
                    self.assertEqual(summary[1].split("\t")[1], "1")
                    self.assertIn("--spots", calls[0]["argv"])
                elif suffix == "draw_ucurve":
                    self.assertIn("Ushaped", (out / "Ushaped_plot.html").read_text())
                    self.assertEqual(calls[0]["argv"][0], "draw")
                    self.assertIn("--ucurve", calls[0]["argv"])
                elif suffix in ("draw_tile_plot", "draw_tile_plot_nocloud"):
                    html = (out / "tile_plot.html").read_text()
                    self.assertEqual(calls[0]["argv"][0], "draw")
                    self.assertIn("--tile_plot", calls[0]["argv"])
                    if suffix == "draw_tile_plot_nocloud":
                        self.assertIn("--nocloud", calls[0]["argv"])
                        self.assertIn('data-nocloud="true"', html)
                    else:
                        self.assertNotIn("--nocloud", calls[0]["argv"])
                        self.assertIn('data-nocloud="false"', html)
                elif suffix == "draw_spots":
                    self.assertIn("spot_1", (out / "spot_1.html").read_text())
                    self.assertTrue((out / "spot_1_identical_rgps.tsv").is_file())
                    self.assertTrue((out / "spot_1.gexf").is_file())
                    self.assertEqual(calls[0]["argv"][0], "draw")
                    self.assertIn("--spots", calls[0]["argv"])
                    self.assertIn("all", calls[0]["argv"])
                elif suffix == "gexf":
                    self.assertIn('<gexf light="false">', (out / "pangenomeGraph.gexf").read_text())
                    payload = json.loads((out / "pangenomeGraph.json").read_text())
                    self.assertEqual(payload["nodes"], 2)
                    self.assertEqual(payload["links"], 1)
                    self.assertEqual([c["argv"][0] for c in calls], ["write", "write", "write"])
                    self.assertIn("--light_gexf", calls[0]["argv"])
                    self.assertIn("--gexf", calls[1]["argv"])
                    self.assertIn("--json", calls[2]["argv"])
                elif suffix == "gene_pres_abs":
                    rtab = (out / "gene_presence_absence.Rtab").read_text().splitlines()
                    self.assertEqual(rtab[0], "Gene\tS1\tS2")
                    self.assertEqual(rtab[1].split("\t"), ["fam_1", "1", "1"])
                    matrix = (out / "matrix.csv").read_text().splitlines()
                    self.assertEqual(matrix[0], '"Gene","S1","S2"')
                    self.assertEqual(matrix[1], '"fam_1","1","1"')
                    self.assertEqual([c["argv"][0] for c in calls], ["write", "write"])
                    self.assertIn("--Rtab", calls[0]["argv"])
                    self.assertIn("--csv", calls[1]["argv"])
                elif suffix == "partitions":
                    for key in ("undefined", "soft_core", "exact_core", "exact_accessory",
                                "soft_accessory", "persistent", "shell", "cloud"):
                        self.assertTrue((out / (key + ".txt")).is_file(), key)
                    self.assertEqual((out / "exact_core.txt").read_text().splitlines(),
                                     ["FAM_1", "FAM_2"])
                    self.assertEqual((out / "cloud.txt").read_text().splitlines(), ["FAM_4"])
                    # Input pangenome.h5 in the parent must survive.
                    self.assertTrue((Path(work) / base / "pangenome.h5").is_file())
                    self.assertEqual(calls[0]["argv"][0], "write")
                    self.assertIn("--partitions", calls[0]["argv"])
                    self.assertEqual(calls[0]["argv"][calls[0]["argv"].index("--output") + 1],
                                     base)
                elif suffix == "projection":
                    for org in ("S1", "S2"):
                        rows = (out / (org + ".tsv")).read_text().splitlines()
                        self.assertTrue(rows[0].startswith("gene\tcontig\tstart"))
                        cols = rows[1].split("\t")
                        self.assertEqual(cols[0], "gene_1")
                        self.assertEqual(cols[2], "100")
                        self.assertEqual(cols[3], "450")
                    self.assertTrue((Path(work) / base / "pangenome.h5").is_file())
                    self.assertIn("--projection", calls[0]["argv"])
                    self.assertEqual(calls[0]["argv"][calls[0]["argv"].index("--output") + 1],
                                     base)
                elif suffix == "families":
                    rows = (out / "gene_families.tsv").read_text().splitlines()
                    self.assertEqual(rows[0].split("\t")[0], "fam_1")
                    self.assertEqual(len(rows), 3)
                    self.assertIn("--families_tsv", calls[0]["argv"])
                elif suffix == "borders":
                    rows = (out / "spot_borders.tsv").read_text().splitlines()
                    self.assertEqual(rows[0], "spot_id\tnumber\tborder1\tborder2")
                    fasta = (out / "border_protein_genes.fasta").read_text()
                    self.assertIn(">FAM_1", fasta)
                    self.assertIn("MKTLL", fasta)
                    self.assertIn("--borders", calls[0]["argv"])
                elif suffix == "modules":
                    summary = (out / "modules_summary.tsv").read_text().splitlines()
                    self.assertTrue(summary[0].startswith("module_id\tnb_families"))
                    self.assertEqual(summary[1].split("\t")[0], "module_1")
                    func = (out / "functional_modules.tsv").read_text().splitlines()
                    self.assertEqual(func[0], "module_id\tfamily_id")
                    orgs = (out / "modules_in_organisms.tsv").read_text().splitlines()
                    self.assertEqual(orgs[0], "module_id\torganism\tcompletion")
                    self.assertEqual(orgs[1].split("\t")[-1], "100.0")
                    self.assertIn("--modules", calls[0]["argv"])
                elif suffix == "spot_modules":
                    spots = (out / "modules_spots.tsv").read_text().splitlines()
                    self.assertEqual(spots[0], "module_id\tspot_id")
                    self.assertEqual(spots[1], "module_1\tspot_1")
                    rgps = (out / "modules_RGP_lists.tsv").read_text().splitlines()
                    self.assertEqual(rgps[0],
                                     "representative_RGP\tnb_spots\tmod_list\tRGP_list")
                    self.assertIn("--spot_modules", calls[0]["argv"])
                else:
                    self.fail("unhandled suffix " + str(suffix))
                # Stale rerun sentinel in the declared output dir is cleared.
                self.assertFalse((out / "STALE_SENTINEL").exists(), name)
                # Rerun a second time without recreating stale sentinel to prove
                # idempotence and that outputs are produced fresh each time.
                proc2 = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls2.jsonl"),
                    "STUB_PY_CALLS": str(work / "pycalls2.jsonl"),
                })
                self.assertEqual(proc2.returncode, 0, name + " rerun: " + proc2.stderr)
                self.assertTrue(out.exists(), name)


class PpangolinFailureInjectionTests(unittest.TestCase):
    def test_genome_and_roary_chain_failures_stop_and_clean_declared_outputs(self):
        for name, total_calls in (("ppanggolin_genome", 10),
                                  ("ppanggolin_genome_roary", 10)):
            for fail_call in (1, 5, total_calls):
                with self.subTest(rule=name, fail_call=fail_call), \
                        tempfile.TemporaryDirectory() as tmp:
                    work, proc = run_pp_shell(
                        tmp, name, env_extra={"STUB_FAIL_CALL": str(fail_call)})
                    self.assertNotEqual(proc.returncode, 0, name)
                    calls = read_calls(work)
                    self.assertEqual(len(calls), fail_call, name)
                    self.assertTrue(calls[-1]["failed"])
                    self.assertEqual(calls[-1]["ordinal"], fail_call)
                    # No later chained call executed.
                    self.assertEqual(len(calls), fail_call)
                    # Declared outputs removed by trap; sibling preserved.
                    out = Path(work) / (ROARY_DIR if "roary" in name else GENOME_DIR)
                    for rel in ("pangenome.h5", "rarefaction", "msa_core", "msa_phylo"):
                        self.assertFalse((out / rel).exists(), (name, fail_call, rel))
                    self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
                    log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                    self.assertIsNotNone(log)
                    self.assertIn("INJECTED PPANGGOLIN FAILURE", log.read_text())

    def test_bgc_and_downstream_failure_injection(self):
        cases = [
            ("ppanggolin_BGC", 1),
            ("ppanggolin_genome_write_regions", 1),
            ("ppanggolin_genome_draw_ucurve", 1),
            ("ppanggolin_genome_gexf", 1),
            ("ppanggolin_genome_gexf", 2),
            ("ppanggolin_genome_gexf", 3),
            ("ppanggolin_genome_gene_pres_abs", 1),
            ("ppanggolin_genome_gene_pres_abs", 2),
            ("ppanggolin_genome_roary_modules", 1),
            ("ppanggolin_genome_roary_spot_modules", 1),
        ]
        for name, fail_call in cases:
            with self.subTest(rule=name, fail_call=fail_call), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(
                    tmp, name, env_extra={"STUB_FAIL_CALL": str(fail_call)})
                self.assertNotEqual(proc.returncode, 0, name)
                calls = read_calls(work)
                self.assertEqual(len(calls), fail_call, name)
                self.assertTrue(calls[-1]["failed"])
                out = Path(work) / expand_outputs(name)[0]
                self.assertFalse(out.exists(), (name, out))
                if name.endswith(("partitions", "projection")):
                    base = ROARY_DIR if "roary" in name else GENOME_DIR
                    self.assertTrue((Path(work) / base / "pangenome.h5").is_file())
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("INJECTED PPANGGOLIN FAILURE", log.read_text())

    def test_helper_script_failures_are_not_masked(self):
        cases = [
            ("ppanggolin_bgc_prep", "ppanggolin_bgc_prep.py"),
            ("ppanggolin_genome", "prep_ppanggolin_from_roary.py"),
            ("ppanggolin_genome_roary", "prep_ppanggolin_from_roary.py"),
            ("ppanggolin_genome_roary", "prep_roary_cluster_to_mmseqs2_format.py"),
        ]
        for name, script in cases:
            with self.subTest(rule=name, script=script), \
                    tempfile.TemporaryDirectory() as tmp:
                token = {
                    "ppanggolin_bgc_prep.py": "bgc_prep",
                    "prep_ppanggolin_from_roary.py": "prep_annotation",
                    "prep_roary_cluster_to_mmseqs2_format.py": "prep_roary_clusters",
                }[script]
                work, proc = run_pp_shell(
                    tmp, name, env_extra={"STUB_PY_FAIL": token})
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertEqual(read_calls(work), [], name)
                for out in expand_outputs(name):
                    self.assertFalse((Path(work) / out).exists(), (name, out))
                if name in ("ppanggolin_genome", "ppanggolin_genome_roary"):
                    base = ROARY_DIR if "roary" in name else GENOME_DIR
                    self.assertEqual((Path(work) / base / "regions" / "keep.txt").read_text(),
                                     "KEEP\n")

    def test_roary_gff_selection_handles_gff_project_and_mutation_is_detected(self):
        project = "genomes.gff"
        # A dry-run with project=genomes.gff reports the (intentionally
        # fixture-free) roary directory as a missing source, so derive the
        # custom-project command by substituting the rendered project token.
        default_cmd = render_pp("ppanggolin_genome_roary")
        cmd = default_cmd.replace(PROJECT, project)
        self.assertNotEqual(cmd, default_cmd)
        self.assertIn("data/interim/roary/" + project, cmd)
        tmp_rel = "data/interim/tmp/ppanggolin"
        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "real")
            install_stubs(work)
            prepare_inputs(work, "ppanggolin_genome_roary", project=project)
            proc = run_rule(work, cmd, env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            tmp_path = Path(work) / tmp_rel / project
            gff_list = (tmp_path / "prokka_gff_roary.txt").read_text().strip()
            self.assertEqual(
                gff_list,
                "data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff",
            )
            self.assertNotIn("data/interim/roary", gff_list)
            anno = (tmp_path / "ORGANISM_ANNOTATION_LIST_roary.txt").read_text().splitlines()
            self.assertEqual(anno, [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            self.assertFalse(any("data/interim/roary" in line for line in anno))

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "mut")
            install_stubs(work)
            prepare_inputs(work, "ppanggolin_genome_roary", project=project)
            # Mutation: do not drop the explicit roary input before building
            # the GFF list; the old suffix filter also leaked this path when
            # the project name ended in .gff.
            mutated = cmd.replace("shift\n", "true\n", 1)
            self.assertNotEqual(mutated, cmd)
            proc = run_rule(work, mutated, env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            tmp_path = Path(work) / tmp_rel / project
            gff_list = (tmp_path / "prokka_gff_roary.txt").read_text().strip()
            self.assertIn("data/interim/roary/" + project, gff_list)
            self.assertNotIn("\t", gff_list)
            anno = (tmp_path / "ORGANISM_ANNOTATION_LIST_roary.txt").read_text().splitlines()
            self.assertIn("genomes\tdata/interim/roary/" + project, anno)
            self.assertEqual(len(anno), 3)


class PpangolinMissingEmptyOutputTests(unittest.TestCase):
    def test_all_34_rules_fail_closed_on_missing_or_empty_key_output(self):
        missing_tokens = {
            "ppanggolin_bgc_prep": ("bgc_prep", True),
            "ppanggolin_BGC": ("panrgp_stats", False),
            "ppanggolin_genome": ("rarefaction_csv", False),
            "ppanggolin_genome_roary": ("phylo_aln", False),
        }
        token_by_suffix = {
            "write_regions": "regions",
            "write_stats": "stats_org",
            "write_spots": "spots_summary",
            "draw_ucurve": "ucurve_html",
            "draw_tile_plot": "tile_html",
            "draw_tile_plot_nocloud": "tile_html",
            "draw_spots": "spot_html",
            "gexf": "json",
            "gene_pres_abs": "rtab",
            "partitions": "partition_cloud",
            "projection": "projection_file",
            "families": "families",
            "borders": "borders_tsv",
            "modules": "modules_summary",
            "spot_modules": "modules_rgp",
        }
        for prefix in ("ppanggolin_genome_", "ppanggolin_genome_roary_"):
            for suffix, token in token_by_suffix.items():
                missing_tokens[prefix + suffix] = (token, False)
        self.assertEqual(set(missing_tokens), set(PPANG_ALL_RULES))
        for name in PPANG_ALL_RULES:
            token, is_python = missing_tokens[name]
            for mode in ("omit", "empty"):
                with self.subTest(rule=name, mode=mode), tempfile.TemporaryDirectory() as tmp:
                    if is_python:
                        env = {"STUB_PY_EMPTY": token} if mode == "empty" else {
                            "STUB_PY_FAIL": token}
                    elif name.endswith("partitions") and mode == "empty":
                        env = {"STUB_EMPTY_OUTPUT": "1"}
                    else:
                        env = {"STUB_OMIT": token} if mode == "omit" else {"STUB_EMPTY": token}
                    work, proc = run_pp_shell(tmp, name, env_extra=env)
                    self.assertNotEqual(proc.returncode, 0, (name, mode))
                    for out in expand_outputs(name):
                        self.assertFalse((Path(work) / out).exists(), (name, mode, out))
                    if name in ("ppanggolin_genome", "ppanggolin_genome_roary"):
                        base = ROARY_DIR if "roary" in name else GENOME_DIR
                        self.assertEqual((Path(work) / base / "regions" / "keep.txt").read_text(),
                                         "KEEP\n")
                    log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                    self.assertIsNotNone(log)
                    self.assertTrue(log.read_text().strip(), (name, mode))

    def test_bgc_prep_malformed_table_and_header_mutations_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(
                tmp, "ppanggolin_bgc_prep",
                env_extra={"STUB_PY_MALFORMED": "bgc_prep"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse((Path(work) / BGC_DATASET).exists())
            log = next(iter((Path(work) / "logs").rglob("*.log")), None)
            self.assertIn("malformed", log.read_text())

        header_cases = [
            ("ppanggolin_BGC", "panrgp_stats"),
            ("ppanggolin_genome_write_regions", "regions"),
            ("ppanggolin_genome_write_stats", "stats_org"),
            ("ppanggolin_genome_write_stats", "stats_dup"),
            ("ppanggolin_genome_roary_write_stats", "stats_dup"),
            ("ppanggolin_genome_write_spots", "spots_summary"),
            ("ppanggolin_genome_write_spots", "spots_table"),
            ("ppanggolin_genome_roary_write_spots", "spots_table"),
            ("ppanggolin_genome_gexf", "gexf"),
            ("ppanggolin_genome_gene_pres_abs", "rtab"),
            ("ppanggolin_genome_gene_pres_abs", "csv"),
            ("ppanggolin_genome_borders", "borders_tsv"),
            ("ppanggolin_genome_modules", "modules_summary"),
            ("ppanggolin_genome_modules", "functional_modules"),
            ("ppanggolin_genome_modules", "modules_org"),
            ("ppanggolin_genome_spot_modules", "modules_spots"),
            ("ppanggolin_genome_spot_modules", "modules_rgp"),
            ("ppanggolin_genome_projection", "projection_file"),
            ("ppanggolin_genome", "phylo_aln"),
            ("ppanggolin_genome_roary", "phylo_aln"),
        ]
        for name, token in header_cases:
            with self.subTest(rule=name, token=token), tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(
                    tmp, name, env_extra={"STUB_BAD_HEADER": token})
                self.assertNotEqual(proc.returncode, 0, (name, token))
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
        for token in ("rarefaction_csv", "rarefaction_params", "msa_aln"):
            with self.subTest(rule="ppanggolin_genome", token=token), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(
                    tmp, "ppanggolin_genome", env_extra={"STUB_BAD_HEADER": token})
                self.assertNotEqual(proc.returncode, 0, token)
                self.assertFalse((Path(work) / GENOME_DIR / "pangenome.h5").exists())

    def test_partition_and_projection_empty_or_missing_fail_closed(self):
        for name, env in (
            ("ppanggolin_genome_partitions", {"STUB_EMPTY_OUTPUT": "1"}),
            ("ppanggolin_genome_partitions", {"STUB_OMIT": "partitions_dir"}),
            ("ppanggolin_genome_projection", {"STUB_EMPTY": "projection_file"}),
            ("ppanggolin_genome_projection", {"STUB_OMIT": "projection_dir"}),
            ("ppanggolin_genome_draw_spots", {"STUB_EMPTY_OUTPUT": "1"}),
            ("ppanggolin_genome_draw_spots", {"STUB_OMIT": "spot_html"}),
            ("ppanggolin_genome_borders", {"STUB_OMIT": "borders_fasta"}),
            ("ppanggolin_genome_roary_borders", {"STUB_OMIT": "borders_fasta"}),
            ("ppanggolin_genome_gexf", {"STUB_OMIT": "gexf"}),
        ):
            with self.subTest(rule=name, env=env), tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra=env)
                self.assertNotEqual(proc.returncode, 0, (name, env))
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
                if name.endswith(("partitions", "projection")):
                    base = ROARY_DIR if "roary" in name else GENOME_DIR
                    self.assertTrue((Path(work) / base / "pangenome.h5").is_file())

    def test_genome_chain_validates_each_stage_output(self):
        for env in (
            {"STUB_OMIT": "h5"},
            {"STUB_OMIT": "rarefaction_params"},
            {"STUB_EMPTY": "rarefaction_html"},
            {"STUB_OMIT": "core_msa_dir"},
            {"STUB_OMIT": "msa_aln"},
            {"STUB_EMPTY": "msa_aln"},
            {"STUB_OMIT": "phylo_aln"},
            {"STUB_EMPTY": "phylo_aln"},
        ):
            with self.subTest(env=env), tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, "ppanggolin_genome", env_extra=env)
                self.assertNotEqual(proc.returncode, 0, env)
                out = Path(work) / GENOME_DIR
                for rel in ("pangenome.h5", "rarefaction", "msa_core", "msa_phylo"):
                    self.assertFalse((out / rel).exists(), (env, rel))
                self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")


class PpangolinLegitimateEmptyOutputTests(unittest.TestCase):
    def test_zero_spot_write_spots_succeeds_and_nonzero_missing_fails(self):
        for name in ("ppanggolin_genome_write_spots",
                     "ppanggolin_genome_roary_write_spots"):
            with self.subTest(rule=name, case="zero-spots-success"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spots_table,spots_summary",
                    "STUB_SPOTS_COUNT": "0",
                })
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = Path(work) / expand_outputs(name)[0]
                self.assertTrue(out.is_dir())
                self.assertFalse((out / "spots.tsv").exists())
                self.assertFalse((out / "summarize_spots.tsv").exists())
                self.assertFalse((out / "STALE_SENTINEL").exists())
                calls = read_calls(work)
                self.assertEqual([c["argv"][0] for c in calls], ["write"])
                self.assertIn("--spots", calls[0]["argv"])

            with self.subTest(rule=name, case="missing-with-nonzero-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spots_table,spots_summary",
                    "STUB_SPOTS_COUNT": "2",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("2 spots", log.read_text())

            with self.subTest(rule=name, case="partial-spots-output"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spots_table",
                    "STUB_SPOTS_COUNT": "0",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())

            with self.subTest(rule=name, case="counts-helper-fails"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spots_table,spots_summary",
                    "STUB_SPOTS_COUNT": "0",
                    "STUB_PY_FAIL": "pangenome_counts",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("INJECTED PYTHON STUB FAILURE", log.read_text())

    def test_zero_or_singleton_drawable_spots_succeeds_and_missing_fails(self):
        for name in ("ppanggolin_genome_draw_spots",
                     "ppanggolin_genome_roary_draw_spots"):
            for case, spot_count in (("zero-spots-success", "0"),
                                     ("singleton-spots-success", "2")):
                with self.subTest(rule=name, case=case), \
                        tempfile.TemporaryDirectory() as tmp:
                    work, proc = run_pp_shell(tmp, name, env_extra={
                        "STUB_OMIT": "spot_html,spot_meta,spot_gexf",
                        "STUB_SPOTS_COUNT": spot_count,
                        "STUB_DRAWABLE_SPOTS_COUNT": "0",
                    })
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    out = Path(work) / expand_outputs(name)[0]
                    self.assertTrue(out.is_dir())
                    self.assertEqual(list(out.glob("spot_*.html")), [])
                    self.assertFalse((out / "STALE_SENTINEL").exists())
                    calls = read_calls(work)
                    self.assertEqual([c["argv"][0] for c in calls], ["draw"])
                    self.assertIn("--spots", calls[0]["argv"])

            with self.subTest(rule=name, case="missing-with-drawable-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spot_html,spot_meta,spot_gexf",
                    "STUB_SPOTS_COUNT": "2",
                    "STUB_DRAWABLE_SPOTS_COUNT": "1",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("1 drawable spot", log.read_text())

            with self.subTest(rule=name, case="counts-helper-fails"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "spot_html,spot_meta,spot_gexf",
                    "STUB_DRAWABLE_SPOTS_COUNT": "0",
                    "STUB_PY_FAIL": "pangenome_counts",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("INJECTED PYTHON STUB FAILURE", log.read_text())

    def test_zero_core_family_msa_succeeds_and_missing_core_fails(self):
        for name, base in (("ppanggolin_genome", GENOME_DIR),
                           ("ppanggolin_genome_roary", ROARY_DIR)):
            with self.subTest(rule=name, case="zero-core-success"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "msa_aln",
                    "STUB_CORE_FAMILIES": "0",
                })
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = Path(work) / base
                core_dir = out / "msa_core" / "msa_core_protein"
                self.assertTrue(core_dir.is_dir())
                self.assertEqual(list(core_dir.glob("*.aln")), [])
                phylo = out / "msa_phylo" / "core_genome_alignment.aln"
                self.assertTrue(phylo.is_file())
                self.assertIn(">S1", phylo.read_text())
                self.assertEqual(len(read_calls(work)), 10)
                for rel in ("msa_core/STALE_SENTINEL", "msa_phylo/STALE_SENTINEL",
                            "rarefaction/STALE_SENTINEL"):
                    self.assertFalse((out / rel).exists(), (name, rel))
                self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
                self.assertNotEqual((out / "pangenome.h5").read_text(), "STALE\n")

            with self.subTest(rule=name, case="missing-with-core-families"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "msa_aln",
                    "STUB_CORE_FAMILIES": "1",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                out = Path(work) / base
                for rel in ("pangenome.h5", "rarefaction", "msa_core", "msa_phylo"):
                    self.assertFalse((out / rel).exists(), (name, rel))
                self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("1 core families", log.read_text())

            with self.subTest(rule=name, case="counts-helper-fails"), \
                    tempfile.TemporaryDirectory() as tmp:
                work, proc = run_pp_shell(tmp, name, env_extra={
                    "STUB_OMIT": "msa_aln",
                    "STUB_CORE_FAMILIES": "0",
                    "STUB_PY_FAIL": "pangenome_counts",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                out = Path(work) / base
                for rel in ("pangenome.h5", "rarefaction", "msa_core", "msa_phylo"):
                    self.assertFalse((out / rel).exists(), (name, rel))
                self.assertEqual((out / "regions" / "keep.txt").read_text(), "KEEP\n")
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("INJECTED PYTHON STUB FAILURE", log.read_text())


class PpangolinDynamicMutationTests(unittest.TestCase):
    def test_removing_strict_mode_masks_first_gexf_failure_in_mutated_shell(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Original strict shell fails at first chained call and cleans up.
            work, proc = run_pp_shell(
                tmp, "ppanggolin_genome_gexf",
                env_extra={"STUB_FAIL_CALL": "1"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse((Path(work) / expand_outputs("ppanggolin_genome_gexf")[0]).exists())

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "mutated")
            install_stubs(work)
            prepare_inputs(work, "ppanggolin_genome_gexf")
            cmd = render_pp("ppanggolin_genome_gexf")
            mutated = cmd.replace("set -euo pipefail\n", "", 1)
            self.assertNotEqual(mutated, cmd)
            proc = run_rule(work, mutated, env={
                "STUB_FAIL_CALL": "1",
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            # Without strict mode the failed --light_gexf is masked because the
            # later --gexf and --json calls succeed and validation passes.
            self.assertEqual(proc.returncode, 0, proc.stderr)
            calls = read_calls(work)
            self.assertEqual(len(calls), 3)
            self.assertTrue(calls[0]["failed"])
            self.assertIn("failed", calls[0])

    def test_removing_stale_clearing_leaves_stale_file_and_test_catches_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(tmp, "ppanggolin_genome_write_regions")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / expand_outputs("ppanggolin_genome_write_regions")[0]
            self.assertFalse((out / "STALE_SENTINEL").exists())

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "mutated")
            install_stubs(work)
            prepare_inputs(work, "ppanggolin_genome_write_regions")
            create_stale_outputs(work, "ppanggolin_genome_write_regions")
            cmd = render_pp("ppanggolin_genome_write_regions")
            mutated = cmd.replace('rm -rf -- "$OUT"\n', "", 1)
            self.assertNotEqual(mutated, cmd)
            proc = run_rule(work, mutated, env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = Path(work) / expand_outputs("ppanggolin_genome_write_regions")[0]
            self.assertTrue((out / "STALE_SENTINEL").exists())

    def test_removing_output_validation_masks_missing_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, proc = run_pp_shell(
                tmp, "ppanggolin_genome_draw_ucurve",
                env_extra={"STUB_OMIT": "ucurve_html"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse((Path(work) / expand_outputs("ppanggolin_genome_draw_ucurve")[0]).exists())

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "mutated")
            install_stubs(work)
            prepare_inputs(work, "ppanggolin_genome_draw_ucurve")
            cmd = render_pp("ppanggolin_genome_draw_ucurve")
            mutated = cmd.replace(
                '[ -s "$OUT/Ushaped_plot.html" ] || { echo "ERROR: ppanggolin draw --ucurve produced no Ushaped_plot.html" >> "$LOG"; exit 1; }',
                "",
                1,
            )
            self.assertNotEqual(mutated, cmd)
            proc = run_rule(work, mutated, env={
                "STUB_OMIT": "ucurve_html",
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_secondary_output_validation_mutations_are_detected(self):
        cases = [
            (
                "ppanggolin_genome_write_stats",
                {"STUB_BAD_HEADER": "stats_dup"},
                "grep -q 'persistent_family' \"$OUT/mean_persistent_duplication.tsv\" || { echo \"ERROR: mean_persistent_duplication.tsv missing expected header\" >> \"$LOG\"; exit 1; }",
            ),
            (
                "ppanggolin_genome_write_spots",
                {"STUB_BAD_HEADER": "spots_table"},
                "grep -q '^spot_id' \"$OUT/spots.tsv\" || { echo \"ERROR: spots.tsv missing expected header\" >> \"$LOG\"; exit 1; }",
            ),
            (
                "ppanggolin_genome",
                {"STUB_BAD_HEADER": "phylo_aln"},
                "grep -q '^>' \"data/processed/genomes/ppanggolin/genome/msa_phylo/core_genome_alignment.aln\" || { echo \"ERROR: core_genome_alignment.aln contains no sequences\" >> \"$LOG\"; exit 1; }",
            ),
            (
                "ppanggolin_genome_borders",
                {"STUB_OMIT": "borders_fasta"},
                "[ -f \"$OUT/border_protein_genes.fasta\" ] || { echo \"ERROR: ppanggolin write --borders produced no border_protein_genes.fasta\" >> \"$LOG\"; exit 1; }",
            ),
        ]
        for name, env, line in cases:
            with self.subTest(rule=name, case="original-fails"), \
                    tempfile.TemporaryDirectory() as tmp:
                _, proc = run_pp_shell(tmp, name, env_extra=env)
                self.assertNotEqual(proc.returncode, 0, name)
            with self.subTest(rule=name, case="mutated-check-passes"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = make_workdir(Path(tmp) / "mutated")
                install_stubs(work)
                prepare_inputs(work, name)
                cmd = render_pp(name)
                self.assertIn(line, cmd, name)
                mutated = cmd.replace(line + "\n", "", 1)
                self.assertNotEqual(mutated, cmd, name)
                run_env = {
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
                }
                run_env.update(env)
                proc = run_rule(work, mutated, env=run_env)
                self.assertEqual(proc.returncode, 0, (name, proc.stderr))


def write_pangenome_h5(path, organism_genes=(), families=(), rgps=(), spots=(),
                       omit=()):
    """Write a minimal PPanGGOLiN 1.2.105 HDF5 schema for helper tests.

    The table paths and fields mirror the upstream writer/reader
    (``/annotations/genes`` with nested ``gene.ID``/``gene.position``,
    ``/geneFamilies``, ``/RGP`` and ``/spots``).
    """
    import tables

    omit = set(omit)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tables.open_file(str(path), "w") as h5:
        if "annotations" not in omit:
            annotations = h5.create_group("/", "annotations")
            table = h5.create_table(
                annotations,
                "genes",
                {
                    "organism": tables.StringCol(64),
                    "gene": {
                        "ID": tables.StringCol(64),
                        "position": tables.UInt32Col(),
                    },
                },
            )
            row = table.row
            for organism, gene, position in organism_genes:
                row["organism"] = organism.encode("utf-8")
                row["gene/ID"] = gene.encode("utf-8")
                row["gene/position"] = position
                row.append()
            table.flush()
        if "geneFamilies" not in omit:
            table = h5.create_table(
                "/", "geneFamilies",
                {"geneFam": tables.StringCol(64), "gene": tables.StringCol(64)})
            row = table.row
            for family, gene in families:
                row["geneFam"] = family.encode("utf-8")
                row["gene"] = gene.encode("utf-8")
                row.append()
            table.flush()
        if "RGP" not in omit:
            table = h5.create_table(
                "/", "RGP",
                {"RGP": tables.StringCol(64), "gene": tables.StringCol(64)})
            row = table.row
            for rgp, gene in rgps:
                row["RGP"] = rgp.encode("utf-8")
                row["gene"] = gene.encode("utf-8")
                row.append()
            table.flush()
        if "spots" not in omit:
            table = h5.create_table(
                "/", "spots",
                {"spot": tables.UInt32Col(), "RGP": tables.StringCol(64)})
            row = table.row
            for spot, rgp in spots:
                row["spot"] = spot
                row["RGP"] = rgp.encode("utf-8")
                row.append()
            table.flush()


@unittest.skipUnless(HAS_TABLES, "requires pytables in BGC_TEST_PYTHON")
class PpangolinPangenomeCountsHelperTests(unittest.TestCase):
    def run_helper(self, mode, pangenome):
        return subprocess.run(
            [
                python_bin(),
                str(REPO / "scripts" / "ppanggolin_pangenome_counts.py"),
                mode,
                str(pangenome),
            ],
            cwd=str(REPO),
            capture_output=True,
            text=True,
            timeout=120,
        )

    def prepare_real_helper_workdir(self, tmp, name):
        work = make_workdir(Path(tmp) / name)
        write_executable(
            work / "bin" / "ppanggolin",
            PPANGGOLIN_STUB.replace("@@PYTHON@@", python_bin()))
        install_python_wrapper(work, python=python_bin())
        prepare_inputs(work, name)
        return work

    def test_helper_counts_spots_and_drawable_spots_from_real_hdf5(self):
        with tempfile.TemporaryDirectory() as tmp:
            zero = Path(tmp) / "zero.h5"
            write_pangenome_h5(
                zero,
                [("S1", "g1", 0), ("S2", "g2", 0)],
                [],
                [],
                [],
            )
            for mode in ("spots", "drawable-spots"):
                proc = self.run_helper(mode, zero)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(proc.stdout.strip(), "0", mode)

            fixture = Path(tmp) / "spots.h5"
            genes = [
                ("S1", "g1", 0), ("S1", "g2", 1), ("S1", "g3", 2),
                ("S1", "g4", 0), ("S1", "g5", 1), ("S1", "g6", 2),
                ("S2", "g7", 0), ("S2", "g8", 1), ("S2", "g9", 2),
                ("S2", "g10", 0), ("S2", "g11", 1), ("S2", "g12", 2),
                ("S2", "g13", 0),
                ("S2", "g14", 0), ("S2", "g15", 1),
                ("S2", "g16", 0), ("S2", "g17", 1),
            ]
            families = [
                ("F1", "g1"), ("F2", "g2"), ("F3", "g3"),
                ("F1", "g4"), ("F2", "g5"), ("F3", "g6"),
                ("F1", "g7"), ("F2", "g8"), ("F3", "g9"),
                ("F1", "g10"), ("F3", "g11"), ("F2", "g12"),
                ("F1", "g13"),
                ("F1", "g14"), ("F2", "g15"),
                ("F2", "g16"), ("F1", "g17"),
            ]
            rgps = [
                # spot 1: r1 and out-of-row-order r2 have the same
                # position-ordered synteny (F1, F2, F3) -> not drawable.
                ("r1", "g1"), ("r1", "g2"), ("r1", "g3"),
                ("r2", "g6"), ("r2", "g4"), ("r2", "g5"),
                # spot 2: r3 and r4 have distinct syntenies -> drawable.
                ("r3", "g7"), ("r3", "g8"), ("r3", "g9"),
                ("r4", "g10"), ("r4", "g11"), ("r4", "g12"),
                # spot 3: singleton RGP -> not drawable.
                ("r5", "g13"),
                # spot 4: r6 and reversed r7 have the same synteny.
                ("r6", "g14"), ("r6", "g15"),
                ("r7", "g16"), ("r7", "g17"),
            ]
            spots = [
                (1, "r1"), (1, "r2"),
                (2, "r3"), (2, "r4"),
                (3, "r5"),
                (4, "r6"), (4, "r7"),
            ]
            write_pangenome_h5(fixture, genes, families, rgps, spots)
            proc = self.run_helper("spots", fixture)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "4")
            proc = self.run_helper("drawable-spots", fixture)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "1")

    def test_helper_counts_core_families_from_real_hdf5(self):
        with tempfile.TemporaryDirectory() as tmp:
            core = Path(tmp) / "core.h5"
            genes = [
                ("S1", "g1", 0), ("S1", "g2", 1),
                ("S1", "g3", 2), ("S1", "g4", 3),
                ("S2", "g5", 0), ("S2", "g6", 1),
                ("S2", "g7", 2), ("S2", "g8", 3),
            ]
            families = [
                ("F_CORE", "g1"),
                ("F_DUP", "g2"), ("F_DUP", "g3"),
                ("F_PARTIAL", "g4"),
                ("F_CORE", "g5"),
                ("F_DUP", "g6"), ("F_DUP", "g7"),
                ("F_OTHER", "g8"),
            ]
            write_pangenome_h5(core, genes, families, [], [])
            proc = self.run_helper("core-families", core)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            # The rule command does not pass --single_copy, so duplicated
            # families present in every organism are still core MSAs.
            self.assertEqual(proc.stdout.strip(), "2")

            no_core = Path(tmp) / "no_core.h5"
            write_pangenome_h5(
                no_core,
                [("S1", "g1", 0), ("S2", "g2", 0)],
                [("F_S1", "g1"), ("F_S2", "g2")],
                [],
                [],
            )
            proc = self.run_helper("core-families", no_core)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "0")

    def test_helper_fails_closed_on_missing_tables_or_corrupt_hdf5(self):
        with tempfile.TemporaryDirectory() as tmp:
            corrupt = Path(tmp) / "corrupt.h5"
            corrupt.write_text("not an HDF5 file\n")
            for mode in ("spots", "drawable-spots", "core-families"):
                proc = self.run_helper(mode, corrupt)
                self.assertNotEqual(proc.returncode, 0, mode)
                self.assertIn("ERROR:", proc.stderr, mode)

            no_spots = Path(tmp) / "no_spots.h5"
            write_pangenome_h5(no_spots, [("S1", "g1", 0)], [("F1", "g1")],
                               [], [], omit=("spots",))
            for mode in ("spots", "drawable-spots"):
                proc = self.run_helper(mode, no_spots)
                self.assertNotEqual(proc.returncode, 0, mode)
                self.assertIn("ERROR:", proc.stderr, mode)

            no_families = Path(tmp) / "no_families.h5"
            write_pangenome_h5(no_families, [("S1", "g1", 0)], [],
                               [], [], omit=("geneFamilies",))
            proc = self.run_helper("core-families", no_families)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("ERROR:", proc.stderr)

            no_annotations = Path(tmp) / "no_annotations.h5"
            write_pangenome_h5(no_annotations, [], [], [], [],
                               omit=("annotations",))
            proc = self.run_helper("core-families", no_annotations)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("ERROR:", proc.stderr)

    def test_real_helper_zero_and_nonzero_spots_through_rendered_write_spots(self):
        for name, base in (
            ("ppanggolin_genome_write_spots", GENOME_DIR),
            ("ppanggolin_genome_roary_write_spots", ROARY_DIR),
        ):
            with self.subTest(rule=name, case="zero-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                write_pangenome_h5(
                    Path(work) / base / "pangenome.h5",
                    [("S1", "g1", 0)], [], [], [])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "spots_table,spots_summary",
                })
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = Path(work) / expand_outputs(name)[0]
                self.assertFalse((out / "spots.tsv").exists())
                self.assertFalse((out / "summarize_spots.tsv").exists())

            with self.subTest(rule=name, case="missing-nonzero-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                write_pangenome_h5(
                    Path(work) / base / "pangenome.h5",
                    [("S1", "g1", 0)], [], [], [(1, "r1")])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "spots_table,spots_summary",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())

    def test_real_helper_singleton_and_drawable_spots_through_rendered_draw_spots(self):
        for name, base in (
            ("ppanggolin_genome_draw_spots", GENOME_DIR),
            ("ppanggolin_genome_roary_draw_spots", ROARY_DIR),
        ):
            with self.subTest(rule=name, case="singleton-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                write_pangenome_h5(
                    Path(work) / base / "pangenome.h5",
                    [("S1", "g1", 0)],
                    [("F1", "g1")],
                    [("r1", "g1")],
                    [(1, "r1")])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "spot_html,spot_meta,spot_gexf",
                })
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = Path(work) / expand_outputs(name)[0]
                self.assertTrue(out.is_dir())
                self.assertEqual(list(out.glob("spot_*.html")), [])

            with self.subTest(rule=name, case="missing-drawable-spots"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                write_pangenome_h5(
                    Path(work) / base / "pangenome.h5",
                    [
                        ("S1", "g1", 0), ("S1", "g2", 1),
                        ("S2", "g3", 0), ("S2", "g4", 1),
                    ],
                    [
                        ("F1", "g1"), ("F2", "g2"),
                        ("F1", "g3"), ("F3", "g4"),
                    ],
                    [
                        ("r1", "g1"), ("r1", "g2"),
                        ("r2", "g3"), ("r2", "g4"),
                    ],
                    [(1, "r1"), (1, "r2")])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "spot_html,spot_meta,spot_gexf",
                })
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertFalse((Path(work) / expand_outputs(name)[0]).exists())

    def test_real_helper_zero_core_msa_through_rendered_genome_and_roary(self):
        for name, base in (
            ("ppanggolin_genome", GENOME_DIR),
            ("ppanggolin_genome_roary", ROARY_DIR),
        ):
            with self.subTest(rule=name, case="zero-core"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                template = Path(work) / "template.h5"
                write_pangenome_h5(
                    template,
                    [("S1", "g1", 0), ("S2", "g2", 0)],
                    [("F_S1", "g1"), ("F_S2", "g2")],
                    [], [])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "msa_aln",
                    "STUB_H5_TEMPLATE": str(template),
                })
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out = Path(work) / base
                core_dir = out / "msa_core" / "msa_core_protein"
                self.assertTrue(core_dir.is_dir())
                self.assertEqual(list(core_dir.glob("*.aln")), [])
                phylo = out / "msa_phylo" / "core_genome_alignment.aln"
                self.assertTrue(phylo.is_file())
                self.assertIn(">S1", phylo.read_text())

            with self.subTest(rule=name, case="missing-nonzero-core"), \
                    tempfile.TemporaryDirectory() as tmp:
                work = self.prepare_real_helper_workdir(tmp, name)
                template = Path(work) / "template.h5"
                write_pangenome_h5(
                    template,
                    [("S1", "g1", 0), ("S2", "g2", 0)],
                    [("F_CORE", "g1"), ("F_CORE", "g2")],
                    [], [])
                proc = run_rule(work, render_pp(name), env={
                    "STUB_CALLS": str(work / "calls.jsonl"),
                    "STUB_OMIT": "msa_aln",
                    "STUB_H5_TEMPLATE": str(template),
                })
                self.assertNotEqual(proc.returncode, 0, name)
                out = Path(work) / base
                for rel in ("pangenome.h5", "rarefaction", "msa_core", "msa_phylo"):
                    self.assertFalse((out / rel).exists(), (name, rel))
                log = next(iter((Path(work) / "logs").rglob("*.log")), None)
                self.assertIsNotNone(log)
                self.assertIn("1 core families", log.read_text())

@unittest.skipUnless(HAS_PANDAS, "requires pandas in BGC_TEST_PYTHON")
class PpangolinHelperScriptTests(unittest.TestCase):
    def test_ppanggolin_bgc_prep_real_script_with_fixtures(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            bgc_dir = work / BGCS_DIR
            write_text(bgc_dir / "S1" / "S1.gbk", "LOCUS S1\n")
            write_text(bgc_dir / "S2" / "S2.gbk", "LOCUS S2\n")
            write_text(bgc_dir / ".snakemake" / "hidden.gbk", "HIDDEN\n")
            out = work / "data/interim/ppanggolin/BGC/dataset/genomes_7.1.0.tsv"
            proc = subprocess.run(
                [python_bin(), str(REPO / "scripts" / "ppanggolin_bgc_prep.py"),
                 BGCS_DIR, str(out)],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(sorted(out.read_text().splitlines()), [
                "S1\t{}/S1/S1.gbk".format(BGCS_DIR),
                "S2\t{}/S2/S2.gbk".format(BGCS_DIR),
            ])
            self.assertNotIn(".snakemake", out.read_text())

    def test_prep_ppanggolin_from_roary_real_script_with_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            inp = work / "gffs.txt"
            inp.write_text("data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff\n")
            out = work / "nested/annotation_list.txt"
            proc = subprocess.run(
                [python_bin(), str(REPO / "scripts" / "prep_ppanggolin_from_roary.py"),
                 str(inp), str(out)],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(out.read_text().splitlines(), [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            # Confirm the helper maps every whitespace token; this is why the
            # rule shell must not include the roary directory in the list.
            inp.write_text("data/interim/roary/genomes data/interim/prokka/S1/S1.gff\n")
            proc = subprocess.run(
                [python_bin(), str(REPO / "scripts" / "prep_ppanggolin_from_roary.py"),
                 str(inp), str(out)],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("genomes\tdata/interim/roary/genomes", out.read_text())

    def test_prep_roary_cluster_format_real_script_with_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            inp = work / "clustered_proteins"
            inp.write_text("geneA:S1_1\tS1_2\ngeneB:S2_1\n")
            out = work / "nested/CLUSTERS_FILE.txt"
            out.parent.mkdir(parents=True, exist_ok=True)
            proc = subprocess.run(
                [python_bin(), str(REPO / "scripts" / "prep_roary_cluster_to_mmseqs2_format.py"),
                 str(inp), str(out)],
                cwd=str(work), capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(out.read_text().splitlines(), [
                "geneA\tS1_1",
                "geneA\tS1_2",
                "geneB\tS2_1",
            ])
            self.assertTrue((out.parent / "export_paired_values.log").is_file())

    def test_real_helper_scripts_through_rendered_genome_and_bgc_shells(self):
        # Run the production shells with the real Python helper scripts and the
        # ppanggolin stub. On CI pandas is installed; locally tests skip when
        # pandas is absent.
        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "bgc")
            write_executable(
                work / "bin" / "ppanggolin",
                PPANGGOLIN_STUB.replace("@@PYTHON@@", python_bin()))
            install_python_wrapper(work, python=python_bin())
            bgc_dir = work / BGCS_DIR
            write_text(bgc_dir / "S1" / "S1.gbk", "LOCUS S1\n")
            write_text(bgc_dir / "S2" / "S2.gbk", "LOCUS S2\n")
            write_text(bgc_dir / ".snakemake" / "hidden.gbk", "HIDDEN\n")
            proc = run_rule(work, render_pp("ppanggolin_bgc_prep"), env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(sorted((work / BGC_DATASET).read_text().splitlines()), [
                "S1\t{}/S1/S1.gbk".format(BGCS_DIR),
                "S2\t{}/S2/S2.gbk".format(BGCS_DIR),
            ])

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "roary")
            write_executable(
                work / "bin" / "ppanggolin",
                PPANGGOLIN_STUB.replace("@@PYTHON@@", python_bin()))
            install_python_wrapper(work, python=python_bin())
            prepare_inputs(work, "ppanggolin_genome_roary")
            proc = run_rule(work, render_pp("ppanggolin_genome_roary"), env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            gff_list = (work / TMP_DIR / "prokka_gff_roary.txt").read_text().strip()
            self.assertEqual(
                gff_list,
                "data/interim/prokka/S1/S1.gff data/interim/prokka/S2/S2.gff",
            )
            anno = (work / TMP_DIR / "ORGANISM_ANNOTATION_LIST_roary.txt").read_text().splitlines()
            self.assertEqual(anno, [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            clusters = (work / TMP_DIR / "CLUSTERS_FILE.txt").read_text().splitlines()
            self.assertEqual(clusters, [
                "geneA\tS1_1",
                "geneA\tS1_2",
                "geneB\tS2_1",
            ])
            self.assertTrue((work / ROARY_DIR / "pangenome.h5").is_file())

        with tempfile.TemporaryDirectory() as tmp:
            work = make_workdir(Path(tmp) / "genome")
            write_executable(
                work / "bin" / "ppanggolin",
                PPANGGOLIN_STUB.replace("@@PYTHON@@", python_bin()))
            install_python_wrapper(work, python=python_bin())
            prepare_inputs(work, "ppanggolin_genome")
            proc = run_rule(work, render_pp("ppanggolin_genome"), env={
                "STUB_CALLS": str(work / "calls.jsonl"),
                "STUB_PY_CALLS": str(work / "pycalls.jsonl"),
            })
            self.assertEqual(proc.returncode, 0, proc.stderr)
            anno = (work / TMP_DIR / "ORGANISM_ANNOTATION_LIST.txt").read_text().splitlines()
            self.assertEqual(anno, [
                "S1\tdata/interim/prokka/S1/S1.gff",
                "S2\tdata/interim/prokka/S2/S2.gff",
            ])
            self.assertTrue((work / GENOME_DIR / "pangenome.h5").is_file())


if __name__ == "__main__":
    unittest.main()
