# Verification notes

Historical verification scope and toolchain notes for oxo-flow-bgcflow.
These notes are maintainer records, not required steps for running the
workflow; see the README for user instructions.

## End-to-end verification (oxo-flow 0.14.1, conda envs)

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
(Core-Alleleome pip install; needs roary), ppanggolin (PPanGGOLiN 1.2.105
environment build + real pangenome compute; needs roary for the genome_roary
chain; the 34 gate-controlled rule shells and the four helper scripts are
stub/fixture-executed by `test/test_ppanggolin_branch.py` — including
fail-closed failure/missing/empty checks, legitimate zero-result paths verified
from real HDF5 metadata fixtures via `scripts/ppanggolin_pangenome_counts.py`,
explicit roary GFF selection, and rerun stale-output handling — but not
live-cluster-run with the real PPanGGOLiN binary), clinker /
interproscan / mmseqs2 / getphylo (BGC comparison branch: interproscan
downloads the ~600MB 5.60-92.0 tarball from EBI; clinker/getphylo are pip
tools with their own diamond/muscle/fasttree deps; mmseqs2 chains need
sizeable BGC sets to produce meaningful clusters).

## Metabase / warehouse toolchain notes (excluded entrypoints)

The metabase/warehouse chain stays **excluded** (it lives behind upstream's
separate `workflow/Metabase` / `workflow/Database` Snakefile entrypoints, not
the main Snakefile — no gate to mirror), but the upstream toolchain was
exercised end-to-end with the pinned upstream toolchain so the exclusion is
evidence-based rather than assumed:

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

