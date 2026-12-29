#!/usr/bin/env bash
# A run that stops must say why in logs/pipeline.log, so nobody has to guess from the terminal.
#   bash tests/test_logging.sh
set -u

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# stand-ins for the real tools: nproc is missing on macOS, R is not needed, pigz fails like a broken download
mkdir -p "$TMP/bin"
printf '#!/bin/sh\necho 2\n' > "$TMP/bin/nproc"
printf '#!/bin/sh\necho R\n' > "$TMP/bin/Rscript"
printf '#!/bin/sh\necho "pigz: genome.fa.gz: unexpected end of file" >&2\nexit 1\n' > "$TMP/bin/pigz"
chmod +x "$TMP/bin/"*
export PATH=$TMP/bin:$PATH

touch "$TMP/genome.fa.gz" "$TMP/annot.gtf"
for s in A1 A2 B1 B2; do echo reads > "$TMP/$s.fastq.gz"; done

fails=0
check() {   # check <name> <text expected in pipeline.log>
    if grep -qF "$2" "$TMP/out_$1/logs/pipeline.log"; then echo "ok   $1: $2"
    else echo "FAIL $1: no \"$2\" in pipeline.log"; cat "$TMP/out_$1/logs/pipeline.log"; fails=$((fails + 1)); fi
}
run() {     # run <name> <samplesheet>
    bash "$HERE/rnaseq.sh" -s "$2" -g "$TMP/genome.fa.gz" -a "$TMP/annot.gtf" -o "$TMP/out_$1" -e "$TMP/noenv" > /dev/null 2>&1
}

# a problem with the inputs
printf 'sample\n' > "$TMP/bad.csv"
run bad_sheet "$TMP/bad.csv"
check bad_sheet "samplesheet needs columns"
check bad_sheet "stopped with an error"

# a refused rerun (decoy setting does not match) changes nothing, so its message must stay the last line:
# the run dashboard reads the last line to show how the previous run ended
mkdir -p "$TMP/out_refused/.done"; echo "decoys=0" > "$TMP/out_refused/.done/salmon_index"
run refused "$TMP/bad.csv"
last=$(grep -v '^$' "$TMP/out_refused/logs/pipeline.log" | tail -1)
if [[ $last == *"this results folder has a Salmon index"* ]]; then echo "ok   refused: refusal is the last line"
else echo "FAIL refused: last line is: $last"; fails=$((fails + 1)); fi

# a tool failing part way: its own message and the stop are both in the log
# (needs bash 4 or newer, as on the server; the bash that comes with macOS is 3.2)
if (( BASH_VERSINFO[0] < 4 )); then
    echo "skip tool_fails: bash $BASH_VERSION is too old for rnaseq.sh, run this test on the server"
    [[ $fails -eq 0 ]] && echo "all passed" || { echo "$fails failed"; exit 1; }
    exit 0
fi
{ echo "sample,condition,fastq_1"; for s in A1 A2 B1 B2; do echo "$s,${s:0:1},$TMP/$s.fastq.gz"; done; } > "$TMP/good.csv"
run tool_fails "$TMP/good.csv"
check tool_fails "preparing reference"
check tool_fails "pigz: genome.fa.gz: unexpected end of file"
check tool_fails "preparing reference failed, stopped with an error"   # starts with the step, for the dashboard

[[ $fails -eq 0 ]] && echo "all passed" || { echo "$fails failed"; exit 1; }
