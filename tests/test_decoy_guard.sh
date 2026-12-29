#!/usr/bin/env bash
# A results folder keeps one Salmon index. Running again with a different decoy setting must stop
# instead of silently reusing the old index and the old quantifications.
#   bash tests/test_decoy_guard.sh
set -u

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# nproc is missing on macOS; the guard runs before any real tool is needed
mkdir -p "$TMP/bin"
printf '#!/bin/sh\necho 2\n' > "$TMP/bin/nproc"
chmod +x "$TMP/bin/nproc"
export PATH=$TMP/bin:$PATH

printf 'sample\n' > "$TMP/sheet.csv"        # header only: the script stops at the sheet check if the guard lets it through
touch "$TMP/genome.fa" "$TMP/annot.gtf"

fails=0
run() {   # run <name> <marker content or "none"> <extra args...>
    local name=$1 marker=$2; shift 2
    local out=$TMP/out_$name
    mkdir -p "$out/.done"
    [[ $marker == none ]] || printf '%s' "$marker" > "$out/.done/salmon_index"
    bash "$HERE/rnaseq.sh" -s "$TMP/sheet.csv" -g "$TMP/genome.fa" -a "$TMP/annot.gtf" -o "$out" -e "$TMP/noenv" "$@" > "$out.log" 2>&1
}
expect_guard() {   # the run stopped because of the decoy setting
    if grep -q "Use a new -o folder" "$TMP/out_$1.log"; then echo "ok   $1"; else echo "FAIL $1 (guard did not stop it)"; cat "$TMP/out_$1.log"; fails=$((fails + 1)); fi
}
expect_pass() {    # the guard let it through (it then stops later at the dummy sample sheet)
    if grep -q "Use a new -o folder" "$TMP/out_$1.log"; then echo "FAIL $1 (guard stopped a valid run)"; cat "$TMP/out_$1.log"; fails=$((fails + 1)); else echo "ok   $1"; fi
}

# decoys are the default; -d still works and -n turns them off
run no_decoy_index_then_default_run "decoys=0";    expect_guard no_decoy_index_then_default_run
run no_decoy_index_then_decoy_run  "decoys=0" -d; expect_guard no_decoy_index_then_decoy_run
run decoy_index_then_plain_run     "decoys=1" -n; expect_guard decoy_index_then_plain_run
# folders from before the setting was recorded: an empty marker, and reference/decoys.txt only if decoys were used
run old_plain_then_default_run     "";            expect_guard old_plain_then_default_run
run old_plain_resumed              ""         -n; expect_pass  old_plain_resumed
mkdir -p "$TMP/out_old_decoy_resumed/reference"; echo chr1A > "$TMP/out_old_decoy_resumed/reference/decoys.txt"
run old_decoy_resumed              "";            expect_pass  old_decoy_resumed
mkdir -p "$TMP/out_old_decoy_then_plain/reference"; echo chr1A > "$TMP/out_old_decoy_then_plain/reference/decoys.txt"
run old_decoy_then_plain           ""         -n; expect_guard old_decoy_then_plain
run same_setting_default           "decoys=1";    expect_pass  same_setting_default
run same_setting_decoys            "decoys=1" -d; expect_pass  same_setting_decoys
run same_setting_plain             "decoys=0" -n; expect_pass  same_setting_plain
run new_folder                     none;          expect_pass  new_folder
run hisat2_only_ignores_salmon     "decoys=0" -m hisat2; expect_pass hisat2_only_ignores_salmon

[[ $fails -eq 0 ]] && echo "all passed" || { echo "$fails failed"; exit 1; }
