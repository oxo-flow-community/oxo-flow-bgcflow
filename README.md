# oxo-flow-bgcflow — Biosynthetic gene cluster (BGC) genome mining: annotation, antiSMASH and data warehouse

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-bgcflow-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-bgcflow/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-bgcflow/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Port of [`NBChub/bgcflow`](https://github.com/NBChub/bgcflow) @ `v1.1.2` — same tools and pinned versions; see [Fidelity](#fidelity) and [Not ported](#not-ported-per-rule-upstream-v112) for the documented differences. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

This workflow takes a set of your own bacterial genomes and takes them
end-to-end through biosynthetic gene cluster (BGC) discovery: prokka
annotation of every genome, antiSMASH 7 secondary-metabolite mining with
automated database setup, per-genome BGC counts and overview tables, GTDB
taxonomy lookup for each genome, download of the MIBiG reference table,
BigSCAPE-compatible comparison preparation (region symlinks, taxonomy table,
dataset registry, visualization mapping), and conversion of all result tables
into a parquet data warehouse — ready for downstream comparison, exploration,
and reporting.

**Contents:** [Installation](#installation) · [Usage](#usage) ·
[Running on your own genomes](#running-on-your-own-genomes) ·
[Sample table schema](#sample-table-schema) ·
[Configuration defaults and units](#configuration-defaults-and-units) ·
[Outputs](#outputs) · [Troubleshooting](#troubleshooting) ·
[Fidelity](#fidelity) · [Not ported](#not-ported-per-rule-upstream-v112) ·
[Test](#test) · [Verification notes](#verification-notes)

## Installation

### 1. Install oxo-flow

CI validates, lints, dry-runs and tests the workflow with **oxo-flow v0.38.0**,
which is pinned (versioned asset + SHA-256) in CI and in the install command
below; `main.oxoflow` declares `min_version = 0.38.0`. The earlier end-to-end
verification recorded in [docs/verification.md](docs/verification.md) used
oxo-flow 0.14.1 (see that file for its scope).

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.38.0
```

Alternatively, conda users may `conda install -c bioconda oxo-flow-cli` — note
it may lag behind releases; verify `oxo-flow --version` is >= 0.38.0. Binaries
for other platforms are on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-bgcflow.git
cd oxo-flow-bgcflow
```

Run commands from the repository root: `raw_dir`, `samples_csv`, `data/`,
`resources/` and `logs/` are relative to the working directory by default.

### 3. Requirements

**Reference data you must provide:**

- One genome FASTA per genome, `{config.raw_dir}/fasta/<genome_id>.fna`
  (`raw_dir` defaults to `test/fixtures/raw`; `.fna`/`.fasta`/`.fa` are all
  accepted; keep exactly one extension per genome). For `input_type = "gbk"`
  provide `{config.raw_dir}/gbk/<genome_id>.gbk` instead.
- A sample table CSV (`config.samples_csv`, default `config/samples.csv`) with
  columns `genome_id,source,organism,genus,species,strain,closest_placement_reference`
  (the last column is required and may be empty; see
  [Sample table schema](#sample-table-schema)).
- The sample list in `[[sample_groups]]` **and** `[config] samples_list` in
  `main.oxoflow` must match the `genome_id` rows of your sample table. The
  sample table supplies metadata only — **it does not create the sample
  fan-out**; edit `main.oxoflow` for your genomes (see
  [Running on your own genomes](#running-on-your-own-genomes)).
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
limits in the workflow — **antiSMASH is the heaviest step and can dominate
memory** (prokka is much lighter); on a scheduler that enforces limits, give
`antismash` several GB to tens of GB depending on genome/DB size or add a
`[rules.resources] memory` declaration for it. Allow several GB of disk for
the downloaded resources plus the `data/` output tree.

**Tool delivery:** conda environments declared in `main.oxoflow`
(`envs/antismash.yaml`, `envs/prokka.yaml`, `envs/bgc_analytics.yaml`) —
antiSMASH 7.1.0, prokka 1.14.6 and the pinned Python analytics stack
(python 3.9.18, pandas 2.0.3, pyarrow 14.0.2, biopython 1.81, requests 2.31.0,
alive_progress 3.1.5). All 29 environment specs pin every direct dependency to
a resolved version/build where applicable, with pip dependencies pinned to
exact versions or immutable VCS refs (`test/test_helpers.py` enforces the pin
audit). Requires conda/mamba.

## Usage

### Shipped fixture quickstart

```bash
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 4
# run a subset
oxo-flow run main.oxoflow -t antismash --samples first:1
```

The defaults use the tiny S1/S2 fixtures (`raw_dir = test/fixtures/raw`,
`samples_csv = config/samples.csv`, `[[sample_groups]]` and `samples_list`
both `["S1", "S2"]`).

### Running on your own genomes

1. Put one FASTA per genome at `{raw_dir}/fasta/<genome_id>.fna`
   (`.fasta`/`.fa` accepted; keep exactly one extension per genome), or
   `{raw_dir}/gbk/<genome_id>.gbk` when `input_type = "gbk"`.
2. Write a sample table CSV (default `config/samples.csv`) with one row per
   genome using the schema below. `genome_id` must match the FASTA/GBK stem
   and the sample lists in `main.oxoflow`.
3. Edit `main.oxoflow`:
   - `[config]`: set `project` (names all processed outputs under
     `data/processed/{project}/...`), `raw_dir`, `samples_csv`, and keep
     `samples_list` in sync;
   - `[[sample_groups]]` `name`/`samples`: `samples` is the per-sample
     fan-out — set it to your genome IDs. `name` is a group label only and
     does not need to match `project`:

     ```toml
     [[sample_groups]]
     name = "genomes"
     samples = ["genomeA", "genomeB"]
     ```

   - `[config] samples_list = ["genomeA", "genomeB"]` must contain the same
     IDs (the gathered `expand_inputs` patterns reference it). The sample
     table supplies metadata only and does not create the sample fan-out.
     Project outputs always follow `config.project`, not the group `name`;
     with `project = "my_project"` the processed antiSMASH results land under
     `data/processed/my_project/antismash/...`.
4. Validate, preview and run:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow
   oxo-flow run main.oxoflow -j 4
   ```

   Scalar config keys can also be overridden on the command line, for
   example
   `oxo-flow run main.oxoflow project=my_project raw_dir=raw samples_csv=config/my_samples.csv -j 4`;
   the sample lists still need editing in `main.oxoflow`. In that example
   `my_project` becomes the project directory even though the group is named
   `genomes`, and `oxo-flow dry-run` should report no blocked inputs.

### Sample table schema

Comma-separated CSV with header; tab-separated files are not supported (the
sample-table readers use pandas' default comma separator). The shipped
`config/samples.csv` is a CSV; keep the header names exact:

```csv
genome_id,source,organism,genus,species,strain,closest_placement_reference
S1,custom,Streptomyces sp. PVA 94-07,Streptomyces,sp.,PVA 94-07,
S2,custom,Streptomyces sp. P8-2B-3,Streptomyces,sp.,P8-2B-3,
genomeA,custom,My organism,Mygenus,sp.,strain1,GB_GCA_000000000.1
```

| Column | Required | Meaning |
|---|---|---|
| `genome_id` | yes | Unique sample ID; must match the FASTA/GBK stem, `[[sample_groups]]` `samples`, and `samples_list`. |
| `source` | yes | `custom` or `ncbi`; selects how `gtdb_prep.py` resolves taxonomy. |
| `organism` | yes | Free-text organism name used in metadata/overviews. |
| `genus` | yes | Genus name; used for GTDB genus-based taxonomy fallback. |
| `species` | yes | Species epithet/string. |
| `strain` | yes | Strain/isolate label (may be empty). |
| `closest_placement_reference` | yes (column must exist; value may be empty) | GTDB/NCBI accession of a close reference used by the GTDB API to place taxonomy; empty falls through to `source`/`genus` lookup. A CSV without this column can fail in `gtdb_prep.py`. |

### Configuration defaults and units

`main.oxoflow` `[config]` keys can be overridden on the command line as
`key=value` (or `--arg key=value`). TOML booleans are bare `true`/`false`;
`gtdb_offline`, `gtdb_tax_paths`, version strings and `ncbi_genera` are
quoted strings.

| Key(s) | Default | Meaning / accepted values |
|---|---|---|
| `project` | `genomes` | Project name; outputs under `data/processed/{project}/`. |
| `raw_dir` | `test/fixtures/raw` | Input root; genomes in `fasta/` (or `gbk/` for GBK input). |
| `samples_csv` | `config/samples.csv` | Sample table path (schema above). |
| `input_type` | `fna` | `fna` (FASTA input) or `gbk` (GenBank input under `raw_dir/gbk/`). |
| `antismash_major` / `antismash_version` | `7` / `7.1.0` | antiSMASH branch (`6` or `7`) and version label used in paths; set e.g. `6` / `6.1.1` together. |
| `antismash_db_path` / `skip_antismash_db_setup` | `resources/antismash_db` / `false` | Prepared antiSMASH DB directory; `true` skips the download/prepare rule and uses the pre-staged directory. |
| `antismash_taxon` | `bacteria` | antiSMASH taxon mode (`BGCFLOW_ANTISMASH_MODE`). |
| `gtdb_release` / `gtdb_release_major` / `gtdb_release_version` | `220.0` / `220` / `r220` | GTDB release identifiers. `gtdb_release_major` is the API release label (`R{major}`) and, together with `gtdb_release`, the metadata-table release path (`release{major}/{release}`). `gtdb_release_version` (`r220`) is used only in the GTDB-Tk package URL for releases below major 220 (`gtdbtk_{version}_data.tar.gz`; major >= 220 uses the split package keyed on `gtdb_release_major`). |
| `gtdb_api_base` | `https://gtdb-api.ecogenomic.org` | GTDB API base URL. |
| `gtdb_offline` | `"False"` | Quoted string; `true` (case-insensitive) avoids the API/table fallback and returns user-provided/empty taxonomy. |
| `gtdb_tax_paths` | `"[]"` | Quoted, space-separated string of user taxonomy TSV paths (`user_genome`, `classification` columns), e.g. `"/data/tax_a.tsv /data/tax_b.tsv"`; not a TOML list. `"[]"` is the placeholder for none. |
| `gtdb_table_url` | `""` | Optional override for the GTDB metadata fallback table URL; empty uses the release URL. |
| `bgcflow_version`, `mibig_version` | `"1.1.2"`, `"3.1"` | Version labels written into metadata; MIBiG JSON release. |
| `mibig_staged_json` | `""` | Pre-staged extracted `mibig_json_3.1/` directory; empty uses the upstream download/extract. |
| `bgc_dataset` | `data/interim/bgcs/datasets.tsv` | Comparison dataset registry file. |
| `samples_list` | `["S1", "S2"]` | TOML list; keep in sync with `[[sample_groups]]` `samples` and `genome_id` rows (see above). |
| `run_seqfu`, `run_mash`, `run_fastani`, `run_checkm`, `run_gtdbtk`, `run_amrfinderplus`, `run_roary`, `run_eggnog`, `run_gecco`, `run_cblaster`, `run_arts`, `run_bigscape`, `run_bigslice`, `run_query_bigslice`, `run_automlst`, `run_deeptfactor`, `run_lsabgc`, `run_alleleome`, `run_ppanggolin`, `run_clinker`, `run_interproscan`, `run_mmseqs2`, `run_getphylo`, `run_diamond`, `run_mlst`, `run_refseq_masher`, `run_get_project_metadata` | `false` | Optional branch gates (all off by default, matching upstream). Enable with `run_mash=true` etc.; some chains have prerequisites (`run_alleleome`/`run_ppanggolin` need `run_roary`; `run_lsabgc` needs `run_bigscape` for `lsabgc_ready`/`lsabgc_autoanalyze`). |
| `roary_allow_degenerate_fallback` | `false` | Allow the documented header-only fallback only for a zero-exit Roary run with the exact known `Got a sequence without letters` message (mini fixtures); real failures always fail. |
| `project_source` / `ncbi_genera` | `custom` / `""` | `custom` or `ncbi` input source; comma/space-separated genera for NCBI download. |
| `write_dependency_versions` | `false` | Write `data/processed/{project}/metadata/dependency_versions.json`. |
| `gecco_version` | `0.9.10` | GECCO version label passed to the gecco branch. |
| `[rules.resources] threads` (per rule) | `4` on `prokka`/`antismash` | Per-rule thread resources declared in `main.oxoflow` (there is no `[defaults]` section); no memory limits are declared (see Requirements for antiSMASH memory guidance). |

Branch enable example: `oxo-flow dry-run main.oxoflow run_mash=true` (then
`oxo-flow run main.oxoflow run_mash=true`), or edit the `run_*` gate in
`main.oxoflow` to `true`. GTDB offline example:
`--arg gtdb_tax_paths="/data/my_tax.tsv" --arg gtdb_offline=true`.

### Outputs

Default main-path results (relative to the working directory, with
`{project}` = `config.project` and `{version}` =
`config.antismash_version`):

```text
data/processed/{project}/
├── antismash/{version}/{sample}/          processed antiSMASH outputs (GBK/JSON/ZIP + region GBKs)
├── tables/
│   ├── df_gtdb_meta.csv                   GTDB taxonomic metadata per genome
│   ├── df_regions_antismash_{version}.csv BGC region table
│   ├── df_antismash_{version}_summary.csv per-genome BGC summary counts
│   └── df_mibig_bgcs.csv                  MIBiG reference table
├── log_changes/{version}/                 change/log files from comparison prep
└── data_warehouse/tables/*.parquet        all project CSV tables converted and validated as parquet
data/interim/bgcs/
├── datasets.tsv                           comparison dataset registry (config.bgc_dataset)
├── taxonomy/taxonomy_{project}_antismash_{version}.tsv
├── {project}/{version}/                   per-region symlinks + input_list.txt
└── {project}/{project}_antismash_{version}.csv   visualization mapping table
resources/antismash_db/                    antiSMASH database (downloaded or pre-staged)
resources/mibig/{json/,df_mibig_bgcs.csv}  MIBiG JSON source + table
logs/                                      per-rule logs (logs/<stage>/<rule>/...)
```

**How to inspect results.** Open the parquet warehouse
(`data/processed/{project}/data_warehouse/tables/*.parquet` — derived from the
CSV tables in `data/processed/{project}/tables/`): start with
`df_antismash_{version}_summary.csv` / `.parquet` (per-genome BGC counts),
`df_regions_antismash_{version}.csv` (BGC regions), `df_gtdb_meta.csv`
(taxonomy) and `df_mibig_bgcs.csv` (reference BGCs). Processed antiSMASH
outputs are under `data/processed/{project}/antismash/{version}/{sample}/`;
the comparison preparation inputs live under `data/interim/bgcs/{project}/`
and the registry in `data/interim/bgcs/datasets.tsv`. Optional branches add
their own CSV tables/result directories under `data/processed/{project}/`
(any CSVs under `tables/` are included in the parquet warehouse when their
producers are enabled) and write per-rule logs under `logs/`.

### Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `no genome FASTA found` or `multiple genome FASTA files found` | Provide exactly one `<genome_id>.fna`/`.fasta`/`.fa` under `{raw_dir}/fasta/`; `genome_id` must match `[[sample_groups]]` and `samples_list`. For GBK input use `{raw_dir}/gbk/<genome_id>.gbk` with `input_type="gbk"`. |
| Wrong number of samples in the plan / new genomes ignored | The sample table does not create the fan-out. Edit `[[sample_groups]]` `samples` and keep `[config] samples_list` and the sample table rows in sync. |
| `gtdb_prep` fails with a missing `closest_placement_reference` error | Add the `closest_placement_reference` column to your sample CSV (it may be empty). |
| GTDB API/table lookup fails or offline | The rule falls back to the `bac120_metadata_r{major}.tsv` table when the API fails; to stay fully offline supply user taxonomy TSVs via `gtdb_tax_paths="/path/a.tsv /path/b.tsv"` (`user_genome`, `classification` columns) and `gtdb_offline=true`. |
| `antismash_db_setup` fails (download or prepare) | Network is required on first run; or pre-stage an already-prepared antiSMASH DB and pass `skip_antismash_db_setup=true antismash_db_path=/path/to/db`. Check `logs/antismash/antismash_db_setup.log`. |
| MIBiG download fails | Use a pre-staged `mibig_json_3.1/` directory via `mibig_staged_json=/path/to/mibig_json_3.1`; see `logs/bigscape/get_mibig_table.log`. |
| antiSMASH runs out of memory or is killed by the scheduler | No memory limit is declared in the workflow; antiSMASH dominates. Lower `-j`, request more memory for `antismash` in your scheduler/profile, or add `[rules.resources] memory` in `main.oxoflow`. |
| An optional branch does not run | Check its `run_*` gate is true and its prerequisites are enabled (`run_alleleome`/`run_ppanggolin` need `run_roary`; `run_lsabgc` needs `run_bigscape` for `lsabgc_ready`/`lsabgc_autoanalyze`; large-DB branches need their databases/resources). `dry-run` lists skipped rules and reasons. |
| Roary fails on the tiny synthetic fixture | Roary fails closed by default; only for the shipped degenerate fixture you may pass `roary_allow_degenerate_fallback=true` (it requires exit 0 + the exact known message). Real data uses the verbatim path. |
| Conda solve/environment creation fails | Requires conda/mamba; environments are pinned in `envs/*.yaml` (default path uses `antismash`, `prokka`, `bgc_analytics`). Re-run after fixing network/solver issues. |
| A rule failed and outputs are missing | A failed rule exits non-zero. The hardened default-path and gather/convert rules fail closed (`set -euo pipefail` plus fail-closed output checks) and replace outputs atomically via staging/scratch (e.g. `format_gbk`, `antismash`, `copy_antismash`, `get_mibig_table`, and the strict gather/convert rules). The hardened PPanGGOLiN branch rules also fail closed (`set -euo pipefail`, rule-scoped stale-output clearing, trap cleanup, and output validation) but write directly to their declared paths without staging. Most other gated branch rules are upstream-verbatim and write directly to their declared paths without staging, so a mid-run failure can leave partial outputs there (e.g. `bigscape`, `interproscan`, `prepare_aa_mmseqs2`, `lsabgc_ready`); the default-path direct writers `copy_mibig_table` (plain `cp`), `extract_meta_prokka`, and `prokka` (which passes `--force`) behave the same way. Inspect the per-rule log under `logs/<stage>/<rule>/` or the engine log; parquet conversion validates every table and fails on empty/corrupt output. |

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
| copy_antismash | `copy_antismash` | bash/coreutils | strict shell; atomically replaces output dir and validates every symlink targets an existing source (stale links removed); output path follows `config.project` so it matches `antismash_summary` inputs |
| bgc_count | `bgc_count` | python 3.9.18, biopython 1.81 | identical command; strict shell; stale output cleared; atomic temp output; fails closed when no output is produced |
| antismash_overview | `antismash_overview` | python 3.9.18 | identical command; strict shell; stale output cleared; atomic temp output; fails closed when no output is produced |
| downstream_bgc_prep | `downstream_bgc_prep` | python 3.9.18, pandas 2.0.3 | strict shell; fresh deduped input list restricted to configured sample directories; exact parent-directory genome matching (S1 never matches S10); per-record change logs record the final moved `VERSION_DIR` paths in `symlink_path` (the rule passes the final destination to the script; direct callers default to the output dir) so published paths are live symlinks after the staging move; stale links/dirs cleared; dataset registry row replaced idempotently; outputs installed atomically |
| antismash_overview_gather | `antismash_overview_gather` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; output written to temp and atomically renamed (failure cannot be masked by trailing `rm`) |
| copy_log_changes | `copy_log_changes` | bash/coreutils | strict shell; atomic replacement of processed log dir, stale logs cleared, fails when no change logs exist |
| antismash_summary | `antismash_summary` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; atomic output rename |
| fix_gtdb_taxonomy | `fix_gtdb_taxonomy` | python 3.9.18, pandas 2.0.3 | strict shell; temp input cleanup via trap; atomic output rename |
| get_mibig_table | `get_mibig_table` | python 3.9.18, pandas 2.0.3 | strict shell; optional `mibig_staged_json=<dir>` copies a pre-staged MIBiG JSON directory into `resources/mibig/json` instead of wget/extract; both branches validate JSON presence, stage extraction privately, replace outputs atomically, and remove partial outputs on failure (default empty = upstream download) |
| copy_mibig_table | `copy_mibig_table` | bash/coreutils | identical command |
| csv_to_parquet | `csv_to_parquet` | python 3.9.18, pandas 2.0.3, pyarrow 14.0.2 | strict shell; staged output dir; every parquet re-read and checked for non-zero size, row/column match and declared-output presence; no `touch` placeholder — conversion failure fails the rule; `depends_on` all 64 processed-output producers (58 gated-branch rules writing under `data/processed/{project}` — CSV tables and result dirs that may contain CSVs — plus 6 main-path producers), matching upstream's `csv=final_outputs` ordering so enabled-branch tables are never omitted from the warehouse (`validate`: 126 rules / 260 dependencies) |
| prokka_gbk | `prokka_gbk` | prokka 1.14.6 | port-only GBK-input Prokka branch (`when = config.input_type == 'gbk'`; no upstream `prokka_gbk` rule — upstream's annotated-GenBank copy into the processed folder is the `format_gbk` + `copy_prokka_gbk` chain, with `copy_prokka_gbk` unported/excluded); default copy_custom_fasta/prokka/format_gbk now gate on `'fna'` |
| antismash (v6 branch) | `antismash_v6` | antiSMASH 6.x | `when = config.antismash_major == '6'`, envs/antismash6.yaml (upstream antismash_v6.yaml verbatim); consumes processed GenBank, runs `--genefinding-tool none`, declares GBK/JSON/ZIP, and depends on `antismash_db_setup_v6` |
| write_dependency_versions | `write_dependency_versions` | python 3.9.18, pyyaml 6.0.1 | `when = config.write_dependency_versions`; upstream get_dependencies.py ported as scripts/write_dependency_versions.py (`data/processed/{project}/metadata/dependency_versions.json`) |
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
| roary / roary_out / roary_reassign_pangene_categories / eggnog_roary / eggnog_roary_result_copy / deeptfactor_roary / diamond_roary | `roary` / `roary_out` | roary 3.13.0 | `when = config.run_roary`; verbatim flags (-i 80 -g 80000 -e -n -r -v); fail-closed strict shell (no `\|\| true` error masking), fresh staged output; header-only fallback only when `roary_allow_degenerate_fallback=true` (default false) AND exit 0 AND current-run log contains the exact documented message `Got a sequence without letters`, with a provenance note; the reassign / eggnog_roary / deeptfactor_roary / diamond_roary report rules not ported |
| install_eggnog / eggnog | `install_eggnog` / `eggnog` | eggnog-mapper 2.1.6 | `when = config.run_eggnog`; DB download + create_dbs.py as upstream |
| deeptfactor / deeptfactor_setup / deeptfactor_to_json / deeptfactor_summary | `deeptfactor` / `deeptfactor_setup` / `deeptfactor_to_json` / `deeptfactor_summary` | deeptfactor (bitbucket, ~23MB) | `when = config.run_deeptfactor`; setup git-clones the unpinned bitbucket repo (model bundle included — verified public 2026-08); env is upstream's python 3.6 + pytorch 1.10.2 pin |
| install_lsabgc_db / lsabgc_prepare / lsabgc_ready / lsabgc_prepare_tax / lsabgc_autoanalyze | same names | lsaBGC 1.52 (env) | `when = config.run_lsabgc`; needs `run_bigscape` for `lsabgc_ready`/`lsabgc_autoanalyze`; standalone workflow/lsabgc entrypoint; lsaBGC software installed by install_lsabgc_db (upstream env post-deploy equivalent); lsabgc_ready consumes the port's bigscape output path (upstream layout differs); prepare run-blocks extracted to scripts/lsabgc_prepare{,_tax}.py |
| prepare_alleleome / prepare_alleleome_fasta / alleleome | same names | Core-Alleleome 0.1.0 (env pip) | `when = config.run_alleleome`; needs run_roary (upstream chains alleleome off the pangenome); env is upstream's verbatim pin set (Core-Alleleome v0.1.0 pip-installed from GitHub in-env); scripts copied verbatim |
| ppanggolin_bgc_prep + ppanggolin_BGC / ppanggolin_genome + 15 write/draw rules / ppanggolin_genome_roary + 15 write/draw rules | same names | PPanGGOLiN 1.2.105 | `when = config.run_ppanggolin`; both chains ported one-to-one (workflow/ppanggolin entrypoint incl. ppanggolin_roary.smk); genome_roary seeds clustering from roary (--clusters + --infer_singletons) and passes only prokka `.gff` inputs selected by input position to the annotation list (upstream `input.gff`, not the roary directory, even for `.gff`-suffixed project names); ppanggolin_bgc_prep run-block extracted to scripts/ppanggolin_bgc_prep.py; strict shells clear rule-scoped stale outputs, clean declared outputs on failure, validate expected key files/tables, and accept absent spot/draw/MSA outputs only when scripts/ppanggolin_pangenome_counts.py confirms zero spots, zero drawable spots, or zero core families in the pangenome HDF5; env verbatim (ppanggolin 1.2.105, no post-deploy); gated branches are stub/fixture-executed (not live-cluster-run) by test/test_ppanggolin_branch.py |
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
| metabase_install / metabase_duckdb_plugin / build_warehouse | not ported | metabase/duckdb | metabase.smk + build-database.smk are not in the main Snakefile; upstream reaches them via its own entrypoint `workflow/Metabase` / `workflow/Database` (`snakemake --snakefile workflow/<Name>`) — no oxo-flow port of those entrypoints. There is no wrapper CLI: `workflow/bgcflow/bgcflow/cli.py` is a console-script stub and the advertised `bgcflow build report` is unimplemented; the warehouse branch additionally needs a live Metabase server + credentials. Upstream toolchain notes are in [docs/verification.md](docs/verification.md). |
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
manifest by `test/test_rule_sweep_and_docs.py`: 121 upstream rule names map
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
- **Metabase (workflow/Metabase)**: `metabase_install`, `metabase_duckdb_plugin` (Metabase server/driver setup; separate workflow/Metabase entrypoint; upstream toolchain notes in [docs/verification.md](docs/verification.md))

## Test

```bash
# optional: prepared Python with the runtime test dependencies (same pins as CI)
python3 -m venv .venv && . .venv/bin/activate
python -m pip install pandas==2.2.3 pyarrow==17.0.0 biopython==1.84 \
    alive_progress==3.1.5 requests==2.31.0 PyYAML==6.0.2 tables==3.10.1
BGC_TEST_PYTHON=python OXO=/path/to/oxo-flow bash test/run.sh
```

Runs `validate` + `lint` + dry-runs (default, offline/pre-staged, and
branch-flip plans), the offline/staged MIBiG regression, and `test/test_*.py`:
executed rule-shell tests (stubbed external tools where needed) covering
antiSMASH failures/reuse/zero-region basename behavior, parquet conversion and
validation, install markers, MIBiG download rerun safety, downstream
idempotence/exact sample selection/multi-record logs, GTDB concurrent fallback
locking, Roary fail-closed fallback gating, mash/fastANI rerun safety,
PPanGGOLiN gated-chain branch execution (all 34 rendered rule shells with
deterministic stubs: failure injection, missing/empty/header checks,
legitimate empty-result handling verified from pangenome HDF5 metadata,
explicit roary GFF selection, rerun stale clearing, dynamic hardening
mutations, and real helper-script fixtures when pandas/pytables are
available), and env pin auditing. `test/test_readme_usability.py` guards the README contracts
(Markdown table cell consistency across root docs with a mutation self-test,
own-genome `project`/`copy_antismash` path alignment via engine dry-run,
CSV-only sample-table guidance with an executed reader test, branch
prerequisite disclosure, and config-table/output-path accuracy). Without the
optional Python packages, script-runtime tests skip
and only the static/shell suite runs. `test/test_rule_sweep_and_docs.py` needs
`pandas` only for its 3 `csv_to_parquet` tests (parquet backend stubbed with
JSON; real pandas CSV read), which skip when pandas is absent; its other 21
tests run with the standard library + engine + stubs, including the complete
upstream-v1.1.2 rule sweep/disclosure guard, the per-rule manifest description
accuracy guard, the README sweep/NOT-ported/report-entrypoint and
upstream-absence/counterpart accuracy guards, and their mutation self-checks.
It drives the rendered `csv_to_parquet` rule shell on a `run_seqfu` branch
table, the rendered `downstream_bgc_prep` rule shell with real
`bgc_downstream_prep_selection.py` plus stub `Bio`/`alive_progress`/helper
scripts, and stubbed `bgc_count`/`antismash_overview` failure-injection
shells, alongside engine dry-run/plan dependency checks and README/metadata
drift guards. `test/test_regression_fixes.py` covers the earlier executed
rule-shell/script regression fixes. The suite is Python 3.8/3.9/3.10
compatible (`test/test_rule_sweep_and_docs.py` uses `tomllib`/`tomli` when
available and a built-in `[[rules]]` fallback parser on Python 3.8–3.10).

## Verification notes

The default path and selected optional branches were exercised end-to-end with
conda environments, while large/resource-gated branches (including PPanGGOLiN)
were not live-run locally. PPanGGOLiN branch logic and its helper scripts are
covered by deterministic stub/fixture tests in `test/test_ppanggolin_branch.py`
(including real HDF5 metadata fixtures for legitimate zero-spot, singleton-spot,
and zero-core-family paths and their missing-output failures; real PPanGGOLiN
compute remains to be live-verified). Details of the tested
scope, mini-fixture fallbacks, resource-gated branches, and the excluded
Metabase/warehouse toolchain notes are in
[docs/verification.md](docs/verification.md).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream (MIT) attribution
in [NOTICE.md](NOTICE.md).

## Community

https://oxo-flow-community.github.io/
