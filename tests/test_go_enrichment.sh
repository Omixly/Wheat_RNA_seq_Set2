#!/usr/bin/env bash
# GO enrichment on a tiny made-up dataset: a term shared by the changed genes must come out enriched,
# a term spread evenly over all genes must not, and the core set must be written.
#   bash tests/test_go_enrichment.sh
set -u

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# 600 tested genes; g001-g020 are up under heat and drought, g021-g030 down in both
mkdir -p "$TMP/de"
for c in heat_vs_control drought_vs_control; do
    { echo '"gene","baseMean","log2FoldChange","lfcSE","log2FoldChange_shrunk","pvalue","padj","significant"'
      for i in $(seq 1 600); do g=$(printf 'gene:g%03d' "$i")
          if (( i <= 20 )); then echo "\"$g\",100,3,0.2,2.9,1e-10,1e-8,TRUE"
          elif (( i <= 30 )); then echo "\"$g\",100,-3,0.2,-2.9,1e-10,1e-8,TRUE"
          else echo "\"$g\",100,0.1,0.2,0.05,0.5,0.9,FALSE"; fi
      done; } > "$TMP/de/de_$c.csv"
    { head -1 "$TMP/de/de_$c.csv"; grep TRUE "$TMP/de/de_$c.csv"; } > "$TMP/de/de_${c}_significant.csv"
done
# GO:0009408 (response to heat) on g001-g020 plus 10 others; GO:0006950 is its parent;
# GO:0008152 (metabolism) on every third gene; every gene also has GO:0005575 (a root, ignored)
{ for i in $(seq 1 600); do g=$(printf 'g%03d' "$i")
      (( i <= 20 || i % 60 == 0 )) && printf '%s\tGO:0009408\tresponse to heat\tbiological_process\n' "$g"
      (( i % 3 == 0 )) && printf '%s\tGO:0008152\tmetabolic process\tbiological_process\n' "$g"
      printf '%s\tGO:0005575\tcellular_component\tcellular_component\n' "$g"
  done; } > "$TMP/go_terms.tsv"
cat > "$TMP/go-basic.obo" <<'EOF'
format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process

[Term]
id: GO:0006950
name: response to stress
namespace: biological_process
is_a: GO:0008150 ! biological_process

[Term]
id: GO:0009408
name: response to heat
namespace: biological_process
is_a: GO:0006950 ! response to stress

[Term]
id: GO:0008152
name: metabolic process
namespace: biological_process
is_a: GO:0008150 ! biological_process

[Term]
id: GO:0005575
name: cellular_component
namespace: cellular_component
EOF

fails=0
check() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fails=$((fails + 1)); fi; }
python3 -I "$HERE/bin/go_enrichment.py" "$TMP/de" "$TMP/go_terms.tsv" "$TMP/go-basic.obo" "$TMP/out" > "$TMP/run.log" 2>&1
check "script ran"                 '[[ -s $TMP/out/go_summary.csv ]]'
check "heat term enriched in up"   'awk -F, '"'"'$1=="GO:0009408" && $4==20 && $10+0 < 0.001'"'"' "$TMP/out/go_heat_vs_control_up.csv" | grep -q .'
check "parent term also enriched"  'grep -q "^GO:0006950,.*response to stress" "$TMP/out/go_heat_vs_control_up.csv"'
check "metabolism not enriched"    '! awk -F, '"'"'$1=="GO:0008152" && $10+0 < 0.05'"'"' "$TMP/out/go_heat_vs_control_up.csv" | grep -q .'
check "down list has no heat term" '! grep -q "GO:0009408" "$TMP/out/go_heat_vs_control_down.csv"'
check "core set: 30 genes"         '[[ $(tail -n +2 "$TMP/out/core_genes.csv" | wc -l) -eq 30 ]]'
check "core enrichment written"    '[[ -s $TMP/out/go_core_all_contrasts.csv ]]'
check "summary has 5 gene sets"    '[[ $(tail -n +2 "$TMP/out/go_summary.csv" | wc -l) -eq 5 ]]'
[[ $fails -eq 0 ]] || cat "$TMP/run.log"

[[ $fails -eq 0 ]] && echo "all passed" || { echo "$fails failed"; exit 1; }
