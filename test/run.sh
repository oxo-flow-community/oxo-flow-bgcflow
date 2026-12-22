#!/usr/bin/env bash
# Acceptance test for oxo-flow-bgcflow port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
export OXO
TEST_PYTHON=${BGC_TEST_PYTHON:-python3}
export BGC_TEST_PYTHON="$TEST_PYTHON"

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -qE "would (execute|run)" /tmp/oxo-dryrun-$$.txt

echo "==> offline/pre-staged gates: skip_antismash_db_setup=true bypasses the download rule"
# Default path keeps the upstream download rule scheduled and its outputs at
# the default resources/antismash_db location.
grep -qE "^[[:space:]]*[0-9]+\. antismash_db_setup[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-$$.txt || { echo "default plan: expected antismash_db_setup scheduled"; cat /tmp/oxo-dryrun-$$.txt; exit 1; }
grep -q 'outputs: \["resources/antismash_db/as-js/0.13", .*"resources/antismash_db/tigrfam"\]' /tmp/oxo-dryrun-$$.txt || { echo "default plan: antismash_db_setup outputs not at resources/antismash_db"; exit 1; }
"$OXO" dry-run main.oxoflow \
    --arg skip_antismash_db_setup=true \
    --arg antismash_db_path=/tmp/bgcflow-staged-antismash-db \
    --arg mibig_staged_json=/tmp/bgcflow-staged-mibig-json \
    --arg gtdb_tax_paths=/tmp/bgcflow-staged-gtdb.tsv \
    --arg gtdb_offline=true > /tmp/oxo-dryrun-offline-$$.txt 2>&1
grep -qE "^[[:space:]]*[0-9]+\. antismash_db_setup[[:space:]]+\[skip" /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: expected antismash_db_setup skipped"; cat /tmp/oxo-dryrun-offline-$$.txt; exit 1; }
# The skipped rule's outputs follow the configured antismash_db_path (this is
# what satisfies the antismash consumers' external inputs).
grep -q 'outputs: \["/tmp/bgcflow-staged-antismash-db/as-js/0.13", .*"/tmp/bgcflow-staged-antismash-db/tigrfam"\]' /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: antismash_db_setup outputs not derived from antismash_db_path"; exit 1; }
for r in antismash_genomes_S1 antismash_genomes_S2 get_mibig_table gtdb_prep_genomes_S1 gtdb_prep_genomes_S2; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: expected ${r} scheduled"; cat /tmp/oxo-dryrun-offline-$$.txt; exit 1; }
done
# Anchor on the consumer's antismash invocation, not the skipped setup rule's
# command (which also contains --database <configured path>).
grep -qE 'antismash --genefinding-tool none .*--database /tmp/bgcflow-staged-antismash-db( |")' /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: antismash consumer not expanded with configured antismash_db_path"; cat /tmp/oxo-dryrun-offline-$$.txt; exit 1; }
grep -q "Using pre-staged MIBiG JSON directory: /tmp/bgcflow-staged-mibig-json" /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: get_mibig_table not using pre-staged JSON branch"; cat /tmp/oxo-dryrun-offline-$$.txt; exit 1; }
grep -q "/tmp/bgcflow-staged-gtdb.tsv" /tmp/oxo-dryrun-offline-$$.txt || { echo "offline plan: gtdb_prep not expanded with gtdb_tax_paths"; cat /tmp/oxo-dryrun-offline-$$.txt; exit 1; }
rm -f /tmp/oxo-dryrun-offline-$$.txt

echo "==> offline/pre-staged MIBiG branch: rerun-safe copy and fail-closed checks"
OXO="$OXO" bash test/test_offline_mibig.sh

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow 2>&1 | grep -qE '\{(sample|group|config\.)' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> branch-flip: run_lsabgc=true shows the 5 lsabgc rules"
# lsabgc_ready and lsabgc_autoanalyze consume the bigscape output and are
# pruned when run_bigscape is off, so the prerequisite gate must be flipped too.
sed -e 's/^run_lsabgc = false/run_lsabgc = true/' \
    -e 's/^run_bigscape = false/run_bigscape = true/' \
    main.oxoflow > .tmp.oxoflow
grep -q '^run_bigscape = true' .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-lsabgc-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-lsabgc-$$.txt 2>&1
for r in install_lsabgc_db lsabgc_prepare lsabgc_ready lsabgc_prepare_tax lsabgc_autoanalyze; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-lsabgc-$$.txt || { echo "lsabgc branch: expected ${r} scheduled"; cat /tmp/oxo-dryrun-lsabgc-$$.txt; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_alleleome=true shows the 3 alleleome rules"
# alleleome consumes the roary pangenome (upstream: needs run_roary). From
# oxo-flow 0.35.0 the planner prunes rules whose upstream is when-gated off,
# so the prerequisite gate must be flipped too or the branch is invisible.
sed -e 's/^run_alleleome = false/run_alleleome = true/' \
    -e 's/^run_roary = false/run_roary = true/' \
    main.oxoflow > .tmp.oxoflow
grep -q '^run_roary = true' .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-alleleome-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-alleleome-$$.txt 2>&1
for r in prepare_alleleome prepare_alleleome_fasta alleleome; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-alleleome-$$.txt || { echo "alleleome branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_ppanggolin=true shows the ppanggolin rules"
# The ppanggolin_genome_roary chain consumes the roary pangenome (upstream:
# needs run_roary); flip that prerequisite so the planner keeps the chain.
sed -e 's/^run_ppanggolin = false/run_ppanggolin = true/' \
    -e 's/^run_roary = false/run_roary = true/' \
    main.oxoflow > .tmp.oxoflow
grep -q '^run_roary = true' .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-ppanggolin-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-ppanggolin-$$.txt 2>&1
for r in ppanggolin_bgc_prep ppanggolin_BGC ppanggolin_genome ppanggolin_genome_spot_modules ppanggolin_genome_roary ppanggolin_genome_roary_spot_modules; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-ppanggolin-$$.txt || { echo "ppanggolin branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_clinker=true shows the 5 clinker rules"
sed -e 's/^run_clinker = false/run_clinker = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-clinker-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-clinker-$$.txt 2>&1
for r in antismash_colourmap prep_clinker clinker_gene_functions clinker clinker_extract; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-clinker-$$.txt || { echo "clinker branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_interproscan=true shows the 3 interproscan rules"
sed -e 's/^run_interproscan = false/run_interproscan = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-interproscan-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-interproscan-$$.txt 2>&1
for r in install_interproscan prepare_aa_interproscan interproscan; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-interproscan-$$.txt || { echo "interproscan branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_mmseqs2=true shows the 9 mmseqs2 rules"
sed -e 's/^run_mmseqs2 = false/run_mmseqs2 = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-mmseqs2-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-mmseqs2-$$.txt 2>&1
for r in prep_gbk_mmseqs2 prepare_aa_mmseqs2 minimap2 mmseqs2_easy_cluster mmseqs2 mmseqs2_extract mmseqs2_extract_cog mmseqs2_annotate_cog mmseq_all; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-mmseqs2-$$.txt || { echo "mmseqs2 branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_getphylo=true shows the 2 getphylo rules"
sed -e 's/^run_getphylo = false/run_getphylo = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-getphylo-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-getphylo-$$.txt 2>&1
for r in getphylo_prep getphylo; do
    grep -qE "^[[:space:]]*[0-9]+\. ${r}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-getphylo-$$.txt || { echo "getphylo branch: expected ${r} scheduled"; exit 1; }
done
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_diamond=true shows create_diamond_db"
sed -e 's/^run_diamond = false/run_diamond = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-diamond-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-diamond-$$.txt 2>&1
grep -qE "^[[:space:]]*[0-9]+\. create_diamond_db[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-diamond-$$.txt || { echo "diamond branch: expected create_diamond_db scheduled"; exit 1; }
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_mlst=true shows mlst"
sed -e 's/^run_mlst = false/run_mlst = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-mlst-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-mlst-$$.txt 2>&1
grep -qE "^[[:space:]]*[0-9]+\. mlst_genomes_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-mlst-$$.txt || { echo "mlst branch: expected mlst scheduled"; exit 1; }
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_refseq_masher=true shows refseq_masher"
sed -e 's/^run_refseq_masher = false/run_refseq_masher = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-masher-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-masher-$$.txt 2>&1
grep -qE "^[[:space:]]*[0-9]+\. refseq_masher_genomes_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-masher-$$.txt || { echo "masher branch: expected refseq_masher scheduled"; exit 1; }
trap - EXIT
rm -f .tmp.oxoflow

echo "==> branch-flip: run_get_project_metadata=true shows get_project_metadata"
sed -e 's/^run_get_project_metadata = false/run_get_project_metadata = true/' main.oxoflow > .tmp.oxoflow
trap 'rm -f .tmp.oxoflow /tmp/oxo-dryrun-meta-*.txt' EXIT
"$OXO" dry-run .tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-meta-$$.txt 2>&1
grep -qE "^[[:space:]]*[0-9]+\. get_project_metadata[[:space:]]+\[(run|RUN)(:[^]]*)?\]" /tmp/oxo-dryrun-meta-$$.txt || { echo "metadata branch: expected get_project_metadata scheduled"; exit 1; }
trap - EXIT
rm -f .tmp.oxoflow

echo "==> runtime regression tests (executed rule shells + scripts)"
for t in test/test_*.py; do
    echo "--> $t"
    "$TEST_PYTHON" "$t"
done

echo "PASS"
