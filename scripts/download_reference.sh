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
# GO terms per gene (for the GO enrichment step) from Ensembl Plants BioMart, and the GO ontology
if [[ -s $OUT/go_terms.tsv && -s $OUT/go-basic.obo ]]; then
    echo "already have go_terms.tsv and go-basic.obo"
else
    echo "downloading go_terms.tsv (wheat GO annotation from Ensembl Plants BioMart, about 35 MB)"
    query='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="plants_mart" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6"><Dataset name="taestivum_eg_gene" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="go_id"/><Attribute name="name_1006"/><Attribute name="namespace_1003"/></Dataset></Query>'
    curl -fsSL --retry 3 -G --data-urlencode "query=$query" -o "$OUT/go_terms.tsv.part" "https://plants.ensembl.org/biomart/martservice"
    n=$(grep -c "GO:" "$OUT/go_terms.tsv.part" || true)
    [[ $n -gt 100000 ]] || { echo "go_terms.tsv looks wrong ($n lines with a GO id); delete it and rerun" >&2; exit 1; }
    mv "$OUT/go_terms.tsv.part" "$OUT/go_terms.tsv"
    echo "downloading go-basic.obo (the GO ontology, about 32 MB)"
    curl -fsSL --retry 3 -o "$OUT/go-basic.obo" "https://purl.obolibrary.org/obo/go/go-basic.obo"
    grep -q "^\[Term\]" "$OUT/go-basic.obo" || { echo "go-basic.obo looks wrong; delete it and rerun" >&2; exit 1; }
fi
echo "reference in $OUT"
