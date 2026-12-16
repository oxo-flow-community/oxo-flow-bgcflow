#!/usr/bin/env bash
# Regression test for get_mibig_table's pre-staged MIBiG branch:
#   - stale resources/mibig/json contents are cleared, not merged;
#   - read-only staged references remain rerunnable (--rerun safety);
#   - missing/empty staged directories fail closed;
#   - wget is never called on the staged branch.
# Extracts the expanded shell command from `oxo-flow dry-run` and runs it in
# a throwaway workdir with stub wget/python.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OXO=${OXO:-oxo-flow}
OXO_ABS="$(command -v "$OXO" || printf '%s' "$OXO")"
TMP="$(mktemp -d /tmp/bgc-mibig-staged.XXXXXX)"
STUB="$TMP/bin"
mkdir -p "$STUB" "$TMP/work/scripts"
trap 'chmod -R u+w "$TMP" 2>/dev/null || true; rm -rf "$TMP"' EXIT

cat > "$STUB/wget" <<'EOF'
#!/usr/bin/env bash
echo "ERROR: wget must not run on the staged MIBiG branch" >&2
exit 99
EOF
cat > "$STUB/python" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
# stub for scripts/get_mibig_data.py: list the json dir into the csv target
[ "$1" = "scripts/get_mibig_data.py" ]
ls "$2" | sort > "$3"
EOF
chmod +x "$STUB/wget" "$STUB/python"

render() {  # <staged json dir> <cmd out>
    local staged="$1" out="$2" dry="$TMP/dry.$$.txt"
    "$OXO_ABS" dry-run "$ROOT/main.oxoflow" \
        --arg skip_antismash_db_setup=true \
        --arg antismash_db_path="$TMP/db" \
        --arg mibig_staged_json="$staged" \
        --arg gtdb_tax_paths="$TMP/gtdb.tsv" \
        --arg gtdb_offline=true > "$dry" 2>&1
    awk -v name="get_mibig_table" '
        $0 ~ ("^  [0-9]+\\. " name "  \\[") { inrule = 1; next }
        inrule && /^  [0-9]+\. / { exit }
        inrule && /^     command: / { cmd = 1; sub(/^     command: /, ""); print; next }
        inrule && cmd { print }
    ' "$dry" > "$out"
    rm -f "$dry"
    grep -q 'resources/mibig/json' "$out" || {
        echo "failed to extract get_mibig_table command from dry-run" >&2
        exit 1
    }
}

# Run 1: read-only staged dir with stale output already present.
mkdir -p "$TMP/mibig-ro"
printf '{"id":"BGC000001"}\n' > "$TMP/mibig-ro/BGC000001.json"
chmod 0444 "$TMP/mibig-ro/BGC000001.json"
chmod 0555 "$TMP/mibig-ro"
cd "$TMP/work"
mkdir -p resources/mibig/json logs/bigscape
printf '{"id":"STALE"}\n' > resources/mibig/json/stale.json
render "$TMP/mibig-ro" "$TMP/cmd1.sh"
PATH="$STUB:$PATH" bash "$TMP/cmd1.sh"
[ "$(ls resources/mibig/json)" = "BGC000001.json" ] || {
    echo "run 1: stale JSON persisted or copy incomplete: $(ls resources/mibig/json)" >&2
    exit 1
}
[ -w resources/mibig/json ] || { echo "run 1: output dir not writable" >&2; exit 1; }
grep -qx 'BGC000001.json' resources/mibig/df_mibig_bgcs.csv || {
    echo "run 1: conversion did not see staged JSON" >&2; exit 1
}

# Run 2 (rerun): different read-only staged set; old JSON must not linger.
mkdir -p "$TMP/mibig-ro2"
printf '{"id":"BGC000002"}\n' > "$TMP/mibig-ro2/BGC000002.json"
chmod 0444 "$TMP/mibig-ro2/BGC000002.json"
chmod 0555 "$TMP/mibig-ro2"
render "$TMP/mibig-ro2" "$TMP/cmd2.sh"
PATH="$STUB:$PATH" bash "$TMP/cmd2.sh"
[ "$(ls resources/mibig/json)" = "BGC000002.json" ] || {
    echo "run 2: rerun did not replace JSON cleanly: $(ls resources/mibig/json)" >&2
    exit 1
}
grep -qx 'BGC000002.json' resources/mibig/df_mibig_bgcs.csv || {
    echo "run 2: conversion did not see new staged JSON" >&2; exit 1
}

# Negative: missing and empty staged dirs fail closed without output dir.
rm -rf resources/mibig/json resources/mibig/df_mibig_bgcs.csv
render "$TMP/missing" "$TMP/cmd3.sh"
if PATH="$STUB:$PATH" bash "$TMP/cmd3.sh"; then
    echo "missing staged dir should fail" >&2; exit 1
fi
[ ! -e resources/mibig/json ] || { echo "missing staged dir created output" >&2; exit 1; }
mkdir -p "$TMP/mibig-empty"
render "$TMP/mibig-empty" "$TMP/cmd4.sh"
if PATH="$STUB:$PATH" bash "$TMP/cmd4.sh"; then
    echo "empty staged dir should fail" >&2; exit 1
fi
[ ! -e resources/mibig/json ] || { echo "empty staged dir created output" >&2; exit 1; }

echo "PASS: staged MIBiG branch rerun-safe and fail-closed"
