# oxo-flow-bgcflow — Biosynthetic gene cluster (BGC) genome mining: annotation, antiSMASH and data warehouse

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-bgcflow/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-bgcflow/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`NBChub/bgcflow`](https://github.com/NBChub/bgcflow) @ `v1.1.2` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

This workflow takes a set of your own bacterial genomes and takes them
end-to-end through biosynthetic gene cluster (BGC) discovery: prokka
annotation of every genome, antiSMASH 7 secondary-metabolite mining with
automated database setup, per-genome BGC counts and overview tables, GTDB
taxonomy lookup for each genome, download of the MIBiG reference table,
BigSCAPE-compatible comparison preparation (region symlinks, taxonomy table,
dataset registry, visualization mapping), and conversion of all result tables
into a parquet data warehouse — ready for downstream comparison, exploration,
and reporting.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.12.0**. The release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively, conda users may `conda install -c bioconda oxo-flow-cli` — note
it may lag behind releases; binaries for other platforms are on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-bgcflow.git
cd oxo-flow-bgcflow
```

### 3. Requirements

**Reference data you must provide:**

- One genome FASTA per genome, `{config.raw_dir}/fasta/<genome_id>.fna`
  (`raw_dir` defaults to `test/fixtures/raw`; `.fna`/`.fasta`/`.fa` are all
  accepted) — see `config/samples.csv` for the sample table format (columns
  `genome_id,source,organism,genus,species,strain`).
- Optional: GTDB offline taxonomy TSVs (space-separated list via
  `config.gtdb_tax_paths`) if you want to skip the GTDB API/table download.

**Downloads on first run** (network access required): the antiSMASH databases
into `resources/antismash_db` (several GB), the GTDB
`bac120_metadata_r220.tsv` fallback table, and the MIBiG JSON 3.1 collection
into `resources/mibig/`.

**Offline or pre-staged mode** (optional, no network access on first run):

- antiSMASH: stage an already-prepared antiSMASH database (the output of
  `download-antismash-databases --database-dir <dir>` plus
  `antismash --database <dir> --prepare-data`) and pass
  `--arg skip_antismash_db_setup=true --arg antismash_db_path=<dir>`. This
  skips the `antismash_db_setup` download rule and `antismash` uses the staged
  database at `antismash_db_path`. The default (`skip_antismash_db_setup=false`,
  `antismash_db_path=resources/antismash_db`) keeps the upstream download and
  prepare commands.
- MIBiG: pass `--arg mibig_staged_json=<dir>` pointing at an extracted
  `mibig_json_3.1/` directory. Its JSON files are copied into
  `resources/mibig/json/` and converted to the table; the `wget` download and
  extraction are skipped. The default (empty) keeps the upstream path.
- GTDB: pass `--arg gtdb_tax_paths=<tsv> --arg gtdb_offline=true` (or a
  space-separated list of TSV paths) with a user taxonomy TSV (`user_genome`,
  `classification` columns); no GTDB API or fallback-table download is needed.

**Compute:** the default path uses up to 4 CPUs per rule (`prokka`,
`antismash`); optional gated rules declare their upstream thread requests
(`antismash_v6` 4, `checkm` 16, `gtdbtk` 32). There are no explicit memory
limits in the workflow — antiSMASH is by far the heaviest step. Allow several
GB of disk for the downloaded resources plus the `data/` output tree.

**Tool delivery:** conda environments declared in `main.oxoflow`
(`envs/antismash.yaml`, `envs/prokka.yaml`, `envs/bgc_analytics.yaml`) —
antiSMASH 7.1.0, prokka 1.14.6 and the pinned Python analytics stack
(python 3.9.18, pandas 2.0.3, pyarrow 14.0.2, biopython 1.81, requests 2.31.0,
alive_progress 3.1.5). All 29 environment specs pin every direct dependency to
a resolved version/build where applicable, with pip dependencies pinned to
exact versions or immutable VCS refs (`test/test_helpers.py` enforces the pin
audit). Requires conda/mamba.

## Usage

```bash
# 1. install oxo-flow (see Installation)
# 2. prepare data: test/fixtures/raw/fasta/<genome_id>.fna + a sample table
#    (see config/samples.csv; columns genome_id,source,organism,genus,species,strain)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run
oxo-flow run main.oxoflow -j 8
# 5. run a subset
oxo-flow run main.oxoflow -t antismash --samples first:1
```

Configuration lives in the `[config]` section of `main.oxoflow`: point
`raw_dir` and `samples_csv` at your data, and tune `antismash_db_path`
(default `resources/antismash_db`), `antismash_taxon` (default `bacteria`),
and the GTDB release settings (`gtdb_release`, `gtdb_offline`). antiSMASH
requires network access on first run to download its databases unless a
pre-staged database is supplied (`skip_antismash_db_setup` +
`antismash_db_path`; see Offline or pre-staged mode above); MIBiG likewise
accepts a pre-staged JSON directory via `mibig_staged_json`.

## Source

Upstream: **[NBChub/bgcflow](https://github.com/NBChub/bgcflow)** @ `v1.1.2`
(sha `f668687aca98a7651eb0cb5a29e55286270c318d`), MIT license. Created
2026-08-15; this workflow may lag behind upstream releases. Upstream
attribution in [NOTICE.md](NOTICE.md).

## Fidelity

| Upstream rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| copy_custom_fasta | `copy_custom_fasta` | bash/coreutils | strict shell; resolves `.fna`/`.fasta`/`.fa` under `{config.raw_dir}/fasta` and fails on missing or ambiguous inputs (upstream resolves extension through the sample table's `input_file`) |
| gtdb_prep | `gtdb_prep` | python 3.9.18, requests 2.31.0 | identical command + wget/API fallback |
| extract_meta_prokka | `extract_meta_prokka` | python 3.9.18, pandas 2.0.3 | identical command |
| prokka | `prokka` | prokka 1.14.6 | identical command; `--cpus {threads}` (4) |
| format_gbk | `format_gbk` | python 3.9.18, biopython 1.81 | strict shell, atomic output; collision repair materializes repaired records before removing the temporary GBK, validates LOCUS layout without unchecked indexes; `Run date` defaults to the input GBK mtime (UTC) and is overridable with `SOURCE_DATE_EPOCH` for reproducible bytes |
| antismash_db_setup | `antismash_db_setup` / `antismash_db_setup_v6` | antiSMASH 7.1.0 / 6.x | v7 rule keeps upstream `--prepare-data`; v6 rule (`antismash_db_setup_v6`) uses `--check-prereqs --databases` and v6 database paths; both strict shells. Optional `skip_antismash_db_setup=true` skips the download rule and uses a pre-staged prepared DB at `antismash_db_path` (default false = upstream) |
| antismash | `antismash` | antiSMASH 7.1.0 | v7 branch, fail-closed status capture (`set -euo pipefail`), fresh staging output dir, validates GBK/JSON/ZIP before atomic install; `--reuse-result` only from a validated prior JSON copied under its original `{sample}.json` basename (antiSMASH names its outputs from that basename) and only the two documented reuse errors trigger a fresh retry; zero-region runs still emit all three declared files (`areas: []` in JSON); stale outputs never survive failure |
| copy_antismash | `copy_antismash` | bash/coreutils | strict shell; atomically replaces output dir and validates every symlink targets an existing source (stale links removed) |
| bgc_count | `bgc_count` | python 3.9.18, biopython 1.81 | identical command; strict shell; stale output cleared; atomic temp output; fails closed when no output is produced |
| antismash_overview | `antismash_overview` | python 3.9.18 | identical command; strict shell; stale output cleared; atomic temp output; fails closed when no output is produced |
| downstream_bgc_prep | `downstream_bgc_prep` | python 3.9.18, pandas 2.0.3 | strict shell; fresh deduped input list restricted to configured sample directories; exact parent-directory genome matching (S1 never matches S10); per-record change logs record the final moved `VERSION_DIR` paths in `symlink_path` (the rule passes the final destination to the script; direct callers default to the output dir) so published paths are live symlinks after the staging move; stale links/dirs cleared; dataset registry row replaced idempotently; outputs installed atomically |
| antismash_overview_gather | `antismash_overview_gather` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; output written to temp and atomically renamed (failure cannot be masked by trailing `rm`) |
| copy_log_changes | `copy_log_changes` | bash/coreutils | strict shell; atomic replacement of processed log dir, stale logs cleared, fails when no change logs exist |
| antismash_summary | `antismash_summary` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; atomic output rename |
| fix_gtdb_taxonomy | `fix_gtdb_taxonomy` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; atomic output rename |
| get_mibig_table | `get_mibig_table` | python 3.9.18, pandas 2.0.3 | strict shell; optional `mibig_staged_json=<dir>` copies a pre-staged MIBiG JSON directory into `resources/mibig/json` instead of wget/extract; both branches validate JSON presence, stage extraction privately, replace outputs atomically, and remove partial outputs on failure (default empty = upstream download) |
| copy_mibig_table | `copy_mibig_table` | bash/coreutils | identical command |
| csv_to_parquet | `csv_to_parquet` | python 3.9.18, pandas 2.0.3, pyarrow 14.0.2 | strict shell; staged output dir; every parquet re-read and checked for non-zero size, row/column match and declared-output presence; no `touch` placeholder — conversion failure fails the rule; `depends_on` all 63 processed-output producers (58 gated-branch rules writing under `data/processed/{project}` — CSV tables and result dirs that may contain CSVs — plus 5 main-path producers), matching upstream's `csv=final_outputs` ordering so enabled-branch tables are never omitted from the warehouse (`validate`: 126 rules / 258 dependencies) |
| prokka_gbk | `prokka_gbk` | prokka 1.14.6 | port-only GBK-input Prokka branch (`when = config.input_type == 'gbk'`; no upstream `prokka_gbk` rule — upstream's annotated-GenBank copy into the processed folder is the `format_gbk` + `copy_prokka_gbk` chain, with `copy_prokka_gbk` unported/excluded); default copy_custom_fasta/prokka/format_gbk now gate on `'fna'` |
| antismash (v6 branch) | `antismash_v6` | antiSMASH 6.x | `when = config.antismash_major == '6'`, envs/antismash6.yaml (upstream antismash_v6.yaml verbatim); consumes processed GenBank, runs `--genefinding-tool none`, declares GBK/JSON/ZIP, and depends on `antismash_db_setup_v6` |
| write_dependency_versions | `write_dependency_versions` | python 3.9.18, pyyaml 6.0.1 | `when = config.write_dependency_versions`; upstream get_dependencies.py ported as scripts/write_dependency_versions.py (metadata/dependency_versions.json, upstream output path) |
| seqfu_stats / seqfu_combine | `seqfu_stats` / `seqfu_combine` | seqfu 1.20.3 | `when = config.run_seqfu`; combine gathers via expand_inputs |
| mash / mash_convert | `mash` / `mash_convert` | mash 2.3 | `when = config.run_mash`; convert_triangular_matrix.py verbatim; strict shell, fresh atomic input list/matrix (no rerun append) |
| fastani / fastani_convert | `fastani` / `fastani_convert` | fastani 1.33 | `when = config.run_fastani`; strict shell, fresh atomic input list/outputs (no rerun append; stale outputs cleared) |
| install_checkm / checkm / checkm_out | `install_checkm` / `checkm` | checkm-genome 1.2.2 | `when = config.run_checkm`; the 2015 CheckM DB is staged and extracted into the declared `resources/checkm` directory (upstream output contract), with `checkm` consuming that directory edge; checkm_out (report-table extraction via get_checkm_data.py) not ported |
| install_gtdbtk / gtdbtk / gtdbtk_fna_fail / evaluate_gtdbtk_input | `install_gtdbtk` / `gtdbtk` | gtdbtk 2.4.0 | `when = config.run_gtdbtk`; release major >= 220 uses upstream split-package download, output is the `resources/gtdbtk` directory consumed by `gtdbtk`, and `gtdbtk` exports `GTDBTK_DATA_PATH` (upstream post-deploy equivalent); the gtdbtk_fna_fail rule + evaluate_gtdbtk_input branching (fna-fail reroute) not ported |
| prokka_db_setup / install_* rules | `install_checkm` / `install_gtdbtk` / `install_eggnog` | various | install rules for the off-by-default pipelines, same downloads as upstream |
| bigscape / bigscape_no_mibig / copy_bigscape_zip / bigscape_to_cytoscape / copy_bigscape | `bigscape` | bigscape (conda) | `when = config.run_bigscape`; needs the pfam + MIBiG databases in resources/ (upstream install_bigscape step); bigscape_no_mibig / copy_bigscape_zip / bigscape_to_cytoscape / copy_bigscape (report-view variants) not ported — documented in the rule header |
| bigslice / bigslice_prep | `bigslice` / `bigslice_prep` | bigslice (NBChub fork) | `when = config.run_bigslice`; models downloaded by install_bigslice (upstream env post-deploy equivalent); env pip-installs the NBChub fork @c0085de (original medema-group/bigslice discontinued) |
| fetch_bigslice_db / query_bigslice / summarize_bigslice_query / annotate_bigfam_hits | `fetch_bigslice_db` / `query_bigslice` / `summarize_bigslice_query` / `annotate_bigfam_hits` | bigslice + python | `when = config.run_query_bigslice`; fetch_bigslice_db downloads the BiG-FAM full-run-result bundle (~18GB, bioinformatics.nl — verified alive 2026-08) |
| automlst_wrapper / automlst_wrapper_out / prep_automlst_gbk / install_automlst_wrapper | `automlst_wrapper` / `automlst_wrapper_out` / `prep_automlst_gbk` / `install_automlst_wrapper` | automlst-simplified-wrapper 0.1.2 (python 2.7 env) | `when = config.run_automlst`; install downloads the release zip (not a git clone); scripts verbatim |
| arts + 6 arts_* rules | `arts` | arts env (upstream pins) | `when = config.run_arts`; needs the ARTS reference bundle in resources/arts; arts_extract + the 5 arts_*_combine/final report rules not ported (arts_extract_all.py is shipped but no rule consumes it) |
| roary / roary_out / roary_reassign_pangene_categories / eggnog_roary / eggnog_roary_result_copy / deeptfactor_roary / diamond_roary | `roary` / `roary_out` | roary 3.13.0 | `when = config.run_roary`; verbatim flags (-i 80 -g 80000 -e -n -r -v); fail-closed strict shell (no `|| true`), fresh staged output; header-only fallback only when `roary_allow_degenerate_fallback=true` (default false) AND exit 0 AND current-run log contains the exact documented message `Got a sequence without letters`, with a provenance note; the reassign / eggnog_roary / deeptfactor_roary / diamond_roary report rules not ported |
| install_eggnog / eggnog | `install_eggnog` / `eggnog` | eggnog-mapper 2.1.6 | `when = config.run_eggnog`; DB download + create_dbs.py as upstream |
| deeptfactor / deeptfactor_setup / deeptfactor_to_json / deeptfactor_summary | `deeptfactor` / `deeptfactor_setup` / `deeptfactor_to_json` / `deeptfactor_summary` | deeptfactor (bitbucket, ~23MB) | `when = config.run_deeptfactor`; setup git-clones the unpinned bitbucket repo (model bundle included — verified public 2026-08); env is upstream's python 3.6 + pytorch 1.10.2 pin |
| install_lsabgc_db / lsabgc_prepare / lsabgc_ready / lsabgc_prepare_tax / lsabgc_autoanalyze | same names | lsaBGC 1.52 (env) | `when = config.run_lsabgc`; standalone workflow/lsabgc entrypoint; lsaBGC software installed by install_lsabgc_db (upstream env post-deploy equivalent); lsabgc_ready consumes the port's bigscape output path (upstream layout differs); prepare run-blocks extracted to scripts/lsabgc_prepare{,_tax}.py |
| prepare_alleleome / prepare_alleleome_fasta / alleleome | same names | Core-Alleleome 0.1.0 (env pip) | `when = config.run_alleleome`; needs run_roary (upstream chains alleleome off the pangenome); env is upstream's verbatim pin set (Core-Alleleome v0.1.0 pip-installed from GitHub in-env); scripts copied verbatim |
| ppanggolin_bgc_prep + ppanggolin_BGC / ppanggolin_genome + 15 write/draw rules / ppanggolin_genome_roary + 15 write/draw rules | same names | PPanGGOLiN 1.2.105 | `when = config.run_ppanggolin`; both chains ported one-to-one (workflow/ppanggolin entrypoint incl. ppanggolin_roary.smk); genome_roary seeds clustering from roary (--clusters + --infer_singletons); ppanggolin_bgc_prep run-block extracted to scripts/ppanggolin_bgc_prep.py; env verbatim (ppanggolin 1.2.105, no post-deploy) |
| antismash_colourmap / prep_clinker / clinker_gene_functions / clinker / clinker_extract | same names | clinker 0.0.28 | `when = config.run_clinker`; workflow/BGC comparison entrypoint (clinker.smk); input = downstream_bgc_prep symlink dir (upstream get_bgc_inputs lambda); prep_clinker.py / clinker_extract.py / get_antismash_gene_kind.py verbatim |
| install_interproscan / prepare_aa_interproscan / interproscan | same names | InterProScan 5.60-92.0 | `when = config.run_interproscan`; workflow/BGC comparison entrypoint (interproscan.smk); install rule downloads the ~600MB EBI tarball + property setup + 2 self-tests (resource-gated, never run in tests); create_aa.py verbatim; appl TIGRFAM,PFAM |
| prep_gbk_mmseqs2 / prepare_aa_mmseqs2 / minimap2 / mmseqs2_easy_cluster / mmseqs2 / mmseqs2_extract / mmseqs2_extract_cog / mmseqs2_annotate_cog / mmseq_all | same names | mmseqs2 + minimap2 + any2fasta | `when = config.run_mmseqs2`; workflow/BGC comparison entrypoint (mmseqs2.smk); mmseq_all has no env upstream (kept env-less); mmseqs2_extract.py needs networkx (added to bgc_analytics.yaml, unpinned upstream) |
| getphylo_prep / getphylo | same names | getphylo 0.2.1 | `when = config.run_getphylo`; workflow/BGC comparison entrypoint (getphylo.smk); upstream uses 8 threads, port uses the global threads; strict atomic prep copy clears stale files; env pinned (diamond 2.2.9, muscle 3.8.1551, fasttree 2.2.0, getphylo 0.2.1) |
| cblaster_genome_db / cblaster_bgc_db | `cblaster_genome_db` | cblaster 1.3.18 | `when = config.run_cblaster`; verbatim makedb over prokka GBKs; cblaster_bgc_db (MIBiG-BGC database build) not ported |
| gecco / antismash_sideload_gecco / gecco_aggregate | `gecco` | gecco 0.9.10 | `when = config.run_gecco`; verbatim gecco run --antismash-sideload; antismash_sideload_gecco + gecco_aggregate (report tables) not ported |
| amrfinderplus / amrfinder_gather | `amrfinderplus` / `amrfinder_gather` | ncbi-amrfinderplus | `when = config.run_amrfinderplus`; verbatim flags; gather_amrfinder.py verbatim |
| create_diamond_db | `create_diamond_db` | diamond 2.0.15 (antismash env) | `when = config.run_diamond`; upstream has no rules.yaml gate (main-Snakefile include, unreachable in its own default DAG) — ported with a fresh gate; expand_inputs over prokka `.faa` + `diamond makedb`; upstream uses 8 threads, port uses the global threads |
| mlst | `mlst` | mlst 2.19.0 | `when = config.run_mlst`; upstream has no rules.yaml gate — ported with a fresh gate; `mlst --csv` per genome (pubmlst schemes on demand) |
| refseq_masher | `refseq_masher` | refseq-masher 0.1.2 | `when = config.run_refseq_masher`; upstream has no rules.yaml gate — ported with a fresh gate; `refseq_masher matches --top-n-results 10` (RefSeq sketch download on first run) |
| get_project_metadata | `get_project_metadata` | python | `when = config.run_get_project_metadata`; upstream has no rules.yaml gate — ported with a fresh gate; scripts/get_project_metadata.py adapted port (same JSON: description/rule_used/sample_size/references/bgcflow_version; assembled from main.oxoflow gates + the verbatim config/rules_dict.yaml copy, no peppy) |
| metabase_install / metabase_duckdb_plugin / build_warehouse | not ported | metabase/duckdb | metabase.smk + build-database.smk are not in the main Snakefile; upstream reaches them via its own entrypoint `workflow/Metabase` / `workflow/Database` (`snakemake --snakefile workflow/<Name>`) — no oxo-flow port of those entrypoints. There is no wrapper CLI: `workflow/bgcflow/bgcflow/cli.py` is a console-script stub and the advertised `bgcflow build report` is unimplemented; the warehouse branch additionally needs a live Metabase server + credentials. Upstream toolchain **live-verified** (see [Metabase live verification](#metabase-live-verification-bioinfo-wsx-2026-09-08)) |
| ncbi_genome_download / extract_ncbi_information (+ patric meta rules) | `ncbi_genome_download` | ncbi-genome-download | `when = config.project_source == 'ncbi'`; deviation: bulk genus download via `--genera` (upstream fetches per-accession with `-A`); extract_ncbi_information / download_patric_tables / extract_patric_meta meta rules not ported |
| patric_genome_download + patric meta rules | not ported | patric | per-sample source=patric; download endpoint ftp.patricbrc.org is dead (PATRIC decommissioned 2023, merged into BV-BRC; verified 550/connection-refused 2026-08) |
| copy_custom_genbank / genbank_to_fna + genbank_to_faa / extract_meta_genbank / genbank_to_gff / copy_converted_gbk / summarize_converted_gbk | `copy_custom_genbank` / `genbank_to_fna` | python | gbk-input path (`input_type = 'gbk'`); genbank_to_fna reads the raw gbk directly (upstream uses input-function branching to avoid the producer overlap); the faa/gff/meta/summary extras not ported |
| report rules (copy_readme, copy_template_notebook, copy_template_rnotebook, mkdocs_*_report) | not ported | jupyter/mkdocs | separate `workflow/Report` Snakefile entrypoint (includes `rules/report.smk`), not the main Snakefile; not ported; advertised `bgcflow build report` CLI is an unimplemented stub |

Known deviations: the upstream `mlst`, `refseq_masher`, `diamond`, and
`get_project_metadata` rules are unreachable in upstream's own default DAG
(no rules.yaml gate or consumer wires them in). The port still ships them as
freshly gated branches (`run_diamond` / `run_mlst` / `run_refseq_masher` /
`run_get_project_metadata`, all default-off) so the includes are reachable;
get_project_metadata's script is an adapted port (no peppy). `diamond` also
survives inside the eggnog DB build (`create_dbs.py -m diamond`).

## Upstream v1.1.2 rule-name sweep

The upstream v1.1.2 rule inventory has 171 unique non-`all` rule declarations
across `workflow/Snakefile` and the 41 `workflow/rules/*.smk` files (including
indented conditional rules). The complete sweep is tracked in
`test/fixtures/upstream-v1.1.2-rules.txt` and checked against the 126-rule port
manifest by `test/test_audit_2026_12_21.py`: 121 upstream rule names map
directly to port rules, 50 are unported and listed below, and five port-only
rules implement split branches/installers: `antismash_v6` and
`antismash_db_setup_v6` are the v6 twins of upstream's conditional
`antismash`/`antismash_db_setup` declarations, `install_amrfinder` and
`install_bigslice` are port installers for the AMRFinder and BiG-SLiCE
databases, and `prokka_gbk` is a port-only GBK-input Prokka branch (not an
upstream rule; upstream's annotated-GenBank copy into the processed folder is
the `format_gbk` + `copy_prokka_gbk` chain — the former ported, the latter
unported/excluded here).

## Not ported (per-rule, upstream v1.1.2)

The ported gated branch modules and their rules are documented in the
fidelity table above; this section lists all 50 upstream v1.1.2 rules/modules
with no ported counterpart in this repository.

- **Prokka (workflow/rules/prokka.smk)**: `rnammer_setup`, `prokka_db_setup`, `copy_prokka_gbk` (RNAmmer resource test, Prokka reference-DB setup, and processed-GenBank copy to `data/processed`; the port's metadata config still echoes the upstream processed-GenBank final-output declaration, which this unported rule would have produced)
- **GenBank conversion (workflow/rules/convert_genbank.smk)**: `genbank_to_faa`, `extract_meta_genbank`, `genbank_to_gff`, `copy_converted_gbk`, `summarize_converted_gbk` (only the custom-GBK copy and GBK-to-FNA conversion are ported)
- **Group-level gaps (fidelity-table rows)**: `arts_extract`, `arts_allhits_combine`, `arts_bgctable_combine`, `arts_coretable_combine`, `arts_final`, `arts_knownhits_combine`, `checkm_out`, `gtdbtk_fna_fail`, `evaluate_gtdbtk_input`, `install_bigscape`, `bigscape_no_mibig`, `bigscape_to_cytoscape`, `copy_bigscape_zip`, `copy_bigscape`, `roary_reassign_pangene_categories`, `eggnog_roary`, `eggnog_roary_result_copy`, `deeptfactor_roary`, `diamond_roary`, `cblaster_bgc_db`, `antismash_sideload_gecco`, `gecco_aggregate` (ARTS extraction plus its 5 combine/final report rules; CheckM output, GTDB-Tk input evaluation, BiG-SCAPE no-MIBiG/cytoscape/copy variants, Roary cross-tool copies, cblaster MIBiG DB, and GECCO report rules)
- **NCBI / PATRIC (workflow/rules/ncbi.smk + workflow/rules/patric.smk)**: `extract_ncbi_information`, `download_patric_tables`, `extract_patric_meta`, `patric_genome_download` (NCBI extraction and PATRIC download/meta rules; the PATRIC endpoint is dead, verified 550/connection-refused in 2026-08)
- **Report (workflow/rules/report.smk)**: `copy_readme`, `copy_template_notebook`, `copy_template_rnotebook`, `mkdocs_py_report`, `mkdocs_rpy_report` (report assembly and notebook-copy rules; upstream reaches them through a separate `workflow/Report` Snakemake entrypoint that includes `rules/report.smk`, not the main Snakefile; not ported; the advertised `bgcflow build report` CLI is an unimplemented stub)
- **BGC selection (workflow/rules/bgc_selection.smk)**: `downstream_bgc_prep_selection` (upstream `workflow/BGC` peppy multi-project entrypoint rule; NOT ported — the port's main-path single-project BGC prep rule is the equivalent, using the same helper scripts and `datasets.tsv` registry; see the BGC-comparison header in `rules/branches.oxoflow`)
- **Database (workflow/Database)**: `antismash_db_duckdb`, `antismash_json_extract`, `build_cdss_table`, `build_database`, `build_dna_sequences_table`, `build_regions_table`, `build_warehouse`, `get_dbt_template` (Database entrypoint extras; not reachable from the main Snakefile)
- **Metabase (workflow/Metabase)**: `metabase_install`, `metabase_duckdb_plugin` (Metabase server/driver setup; separate workflow/Metabase entrypoint; upstream toolchain live-verified 2026-09-08)

## Test

```bash
bash test/run.sh
```

Runs `validate` + `lint` + dry-runs (default and branch-flip plans), the
offline/staged MIBiG regression, and `test/test_*.py`: executed rule-shell
tests (stubbed external tools where needed) covering antiSMASH failures/reuse/zero-region basename behavior,
parquet conversion and validation, install markers, MIBiG download rerun
safety, downstream idempotence/exact sample selection/multi-record logs, GTDB
concurrent fallback locking, Roary fail-closed fallback gating, mash/fastANI
rerun safety, and env pin auditing. `python -m pip install pandas pyarrow
biopython alive_progress requests PyYAML` is needed for the script-runtime
tests; without them those tests skip and only the static/shell suite runs.
Set `BGC_TEST_PYTHON=/path/to/python` to run them with a prepared interpreter
(`OXO=/path/to/oxo-flow bash test/run.sh`). The suite is Python 3.8/3.9/3.10
compatible (`test/test_audit_2026_12_21.py` uses `tomllib`/`tomli` when
available and a built-in `[[rules]]` fallback parser on Python 3.8–3.10).
`test/test_audit_2026_12_21.py` needs only `pandas` for its 3 `csv_to_parquet`
tests (parquet backend stubbed with JSON; real pandas CSV read), which skip when
pandas is absent; its other 21 tests run with the standard library + engine +
stubs (no `Bio`/`alive_progress`/`pyarrow` needed), including the complete
upstream-v1.1.2 rule-name sweep/disclosure guard, the per-rule manifest
description accuracy guard, the README sweep/NOT-ported prose,
report-entrypoint, and upstream-absence/counterpart accuracy guards, and
their mutation self-checks:
it drives the rendered
`csv_to_parquet` rule shell on a `run_seqfu` branch table, the rendered
`downstream_bgc_prep` rule shell with real `bgc_downstream_prep_selection.py`
plus stub `Bio`/`alive_progress`/helper scripts, and stubbed
`bgc_count`/`antismash_overview` failure-injection shells, alongside engine
dry-run/plan dependency checks and README/metadata drift guards.

## Live verification (bioinfo-wsx, oxo-flow 0.14.1, conda envs)

| Stage | Scope | Status |
|---|---|---|
| default path | S1/S2 mini fixtures: gtdb_prep, prokka, antismash v7 (+db setup), format_gbk, overview/summary, mibig table | ✅ |
| branches tier 1 | run_seqfu + run_mash + run_fastani + run_roary | ✅ (run_roary mini fallback requires `roary_allow_degenerate_fallback=true` — see below) |
| branches tier 2 | run_checkm (+DB install) + run_amrfinderplus (+DB install, gather) | ✅ |

Mini-fixture fallbacks (documented): roary fails closed by default; pass
`--arg roary_allow_degenerate_fallback=true` on the tiny synthetic fixture to
write a header-only `summary_statistics.txt` plus a provenance note. The
fallback is only taken when roary exits 0, the current-run log contains the
exact known `Got a sequence without letters` message, and the flag is true; any
real failure or other message fails the rule and preserves stderr in the log.
Real-data runs take the verbatim path.
Resource-gated, not live-run here: gtdbtk (r220 database ~100GB), eggnog
(20GB+), gecco/cblaster/arts/bigscape (large DBs or upstream result-layout
dependencies), bigslice (models ~490MB + BiG-FAM bundle ~18GB),
automlst (python 2.7 tool download), deeptfactor (git-cloned model bundle),
lsabgc (lsaBGC-database download + lsaBGC v1.52 install), alleleome
(Core-Alleleome pip install; needs roary), ppanggolin (env build +
pangenome compute; needs roary for the genome_roary chain), clinker /
interproscan / mmseqs2 / getphylo (BGC comparison branch: interproscan
downloads the ~600MB 5.60-92.0 tarball from EBI; clinker/getphylo are pip
tools with their own diamond/muscle/fasttree deps; mmseqs2 chains need
sizeable BGC sets to produce meaningful clusters).

## Metabase live verification (bioinfo-wsx, 2026-09-08)

The metabase/warehouse chain stays **excluded** (it lives behind upstream's
separate `workflow/Metabase` / `workflow/Database` Snakefile entrypoints, not
the main Snakefile — no gate to mirror), but the upstream toolchain was
verified end-to-end on bioinfo-wsx so the exclusion is evidence-based rather
than assumed:

| Step | Result |
|---|---|
| jar downloads (upstream wget URLs, pinned) | metabase v0.49.6 jar 363,516,778 B (md5 05f519d0…); duckdb driver 0.2.8 66,396,134 B — both from `downloads.metabase.com` / `MotherDuck-Open-Source` release URL as in `workflow/rules/metabase.smk` |
| server boot | upstream env vars verbatim (java 17, `-Xms2g -Xmx8g`, `MB_SETUP_TOKEN`, plugin dir); `/api/health` 200; log: `Metabase v0.49.6 (5abf130)`, `Registered driver :duckdb` |
| `/api/setup` | succeeded with upstream `setup_params` (site_name BGCFlow, admin@bgcflow.com); login verified via `/api/user/current` |
| warehouse registration | engine=duckdb over a real `.duckdb` file → database id 2, initial sync complete, table metadata synced |
| SQL + saved card | `POST /api/dataset` native query → completed (product counts); saved card query → same rows |

Gotchas recorded for future work: (1) the duckdb driver's `details` key is
**`database_file`**, not `db` — the wrong key raises a driver NPE
(`Cannot invoke "java.lang.CharSequence.length()"`, confirmed in the
plugin's `duckdb.clj` jdbc_spec); (2) the driver rejects bare `.parquet`
files — the warehouse must be a real `.duckdb` database (upstream builds
one via dbt); (3) H2 persistence (`metabase.db.mv.db`) keeps users across
restarts, so a second `/api/setup` returns "can only be used to create the
first user" — log in instead.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream (MIT) attribution
in [NOTICE.md](NOTICE.md).

## Community

https://oxo-flow-community.github.io/
