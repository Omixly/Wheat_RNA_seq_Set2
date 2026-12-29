#!/usr/bin/env bash
# pipeline_info/salmon_index.json must be valid JSON with the build time, with or without GNU time.
#   bash tests/test_index_record.sh
set -u

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

mkdir -p "$TMP/bin" "$TMP/ref/salmon_index"
printf '#!/bin/sh\necho "salmon 1.10.3"\n' > "$TMP/bin/salmon"
printf '#!/bin/sh\necho 8\n' > "$TMP/bin/nproc"
chmod +x "$TMP/bin/"*
export PATH=$TMP/bin:$PATH
head -c 30000000 /dev/zero > "$TMP/ref/salmon_index/seq.bin"

# index_record from rnaseq.sh, called as if the build started 2 h 3 min ago from 15.2 GB of sequence
{
    echo "set -euo pipefail; LOG=\$1 REF=$TMP/ref DECOY=1 THREADS=8"
    sed -n '/^index_record()/,/^}/p' "$HERE/rnaseq.sh"
    echo 'index_record $(( $(date +%s) - 7380 )) 2026-12-29T10:00:00Z 15200000000'
} > "$TMP/record.sh"

fails=0
check() {   # check <name> <log folder> <expected peak_memory_gb>
    bash "$TMP/record.sh" "$2" > "$TMP/$1.json" || { echo "FAIL $1: index_record failed"; fails=$((fails + 1)); return; }
    if python3 -I - "$TMP/$1.json" "$3" <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
peak = None if sys.argv[2] == "null" else float(sys.argv[2])
assert 7375 <= d["seconds"] <= 7400, d["seconds"]
assert d["decoys"] == 1 and d["threads"] == 8 and d["cores"] == 8, d
assert d["peak_memory_gb"] == peak, d["peak_memory_gb"]
assert d["input_gb"] == 15.2 and d["index_gb"] > 0 and d["salmon"] == "1.10.3", d
assert d["started"] == "2026-12-29T10:00:00Z" and d["finished"].endswith("Z"), d
EOF
    then echo "ok   $1"; else echo "FAIL $1"; cat "$TMP/$1.json"; fails=$((fails + 1)); fi
}

mkdir -p "$TMP/logs_plain" "$TMP/logs_gnu"
printf '\tMaximum resident set size (kbytes): 125829120\n' > "$TMP/logs_gnu/salmon_index.time"
check without_gnu_time "$TMP/logs_plain" null
check with_gnu_time "$TMP/logs_gnu" 120.0

[[ $fails -eq 0 ]] && echo "all passed" || { echo "$fails failed"; exit 1; }
