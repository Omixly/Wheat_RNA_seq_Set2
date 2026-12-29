#!/usr/bin/env bash
# Wheat reference from Ensembl Plants release 63 (IWGSC RefSeq assembly + gene annotation), checked against Ensembl's CHECKSUMS.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
OUT=${1:-$HERE/data/reference}
BASE=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63
GENOME=fasta/triticum_aestivum/dna/Triticum_aestivum.IWGSC.dna.toplevel.fa.gz
ANNOT=gff3/triticum_aestivum/Triticum_aestivum.IWGSC.63.gff3.gz

mkdir -p "$OUT"
# everything this script prints also goes to download.log, with the time
exec > >(while IFS= read -r line; do printf '[%s] %s\n' "$(date '+%F %T')" "$line"; done | tee -a "$OUT/download.log") 2>&1
trap 'rc=$?; (( rc == 0 )) || echo "stopped with an error (exit $rc), see the line above"' EXIT
for path in "$GENOME" "$ANNOT"; do
    f=$OUT/$(basename "$path")
    # Ensembl CHECKSUMS uses the BSD `sum` algorithm (default of `sum` on Linux and macOS)
    want=$(curl -fsSL "$BASE/$(dirname "$path")/CHECKSUMS" | awk -v n="$(basename "$path")" '$3==n{print $1, $2}')
    if [[ -s $f && $(sum "$f" | awk '{print $1, $2}') == "$want" ]]; then
        echo "already have $(basename "$f")"
        continue
    fi
    echo "downloading $(basename "$f")"
    curl -fsSL --retry 5 --retry-delay 10 -C - -o "$f" "$BASE/$path"
    got=$(sum "$f" | awk '{print $1, $2}')
    [[ $got == "$want" ]] || { echo "checksum mismatch for $f ($got, expected $want); delete it and rerun" >&2; exit 1; }
done
echo "reference in $OUT"
