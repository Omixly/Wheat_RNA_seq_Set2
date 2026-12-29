#!/usr/bin/env bash
# Download the 32 runs of GSE183007 / PRJNA758708, convert to fastq.gz, write a samplesheet for rnaseq.sh.
# The runs are suppressed in SRA (no fastq on ENA, empty run table on NCBI), but the .sra files are still
# served from the AWS Open Data bucket, so we fetch those and convert them locally with fasterq-dump.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
RUNS=$HERE/metadata/runs.tsv
OUT=$HERE/data/reads
THREADS=$( (nproc || sysctl -n hw.ncpu) 2>/dev/null || echo 4)
KEEP_SRA=0
ONLY=""
ENV_PREFIX=$HERE/env-download

usage() {
    echo "usage: $0 [-o outdir] [-t threads] [-s sample1,sample2] [-k]" >&2
    echo "  -o  where the fastq.gz files go (default data/reads)" >&2
    echo "  -s  only these samples, e.g. -s C1,C2 for a quick test" >&2
    echo "  -k  keep the .sra files after conversion" >&2
    exit 1
}

while getopts "o:t:s:kh" opt; do
    case $opt in
        o) OUT=$OPTARG ;;
        t) THREADS=$OPTARG ;;
        s) ONLY=",$OPTARG," ;;
        k) KEEP_SRA=1 ;;
        *) usage ;;
    esac
done

# sra-tools + pigz: use what's on PATH, else a small conda env next to the repo
export PATH=$ENV_PREFIX/bin:$PATH
if ! command -v fasterq-dump > /dev/null || ! command -v pigz > /dev/null; then
    CONDA=${CONDA:-$(command -v mamba || command -v conda || echo "$HOME/miniforge3/bin/conda")}
    [[ -x $CONDA || -n $(command -v "$CONDA") ]] || { echo "need fasterq-dump and pigz; run ./install.sh first (it installs conda)" >&2; exit 1; }
    echo "installing sra-tools into $ENV_PREFIX"
    "$CONDA" create -y -p "$ENV_PREFIX" --override-channels -c conda-forge -c bioconda sra-tools=3.1.1 pigz
fi

md5() { if command -v md5sum > /dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
log() { echo "[$(date '+%F %T')] $*" | tee -a "$OUT/download.log"; }

mkdir -p "$OUT/.done" "$OUT/tmp"
trap 'rc=$?; (( rc == 0 )) || log "stopped with an error (exit $rc), see the line above"' EXIT
OUT=$(cd "$OUT" && pwd)
log "runs: $RUNS  out: $OUT  threads: $THREADS"

# columns: sample condition treatment genotype run experiment geo_sample sra_bytes sra_md5 url
while IFS=$'\t' read -r sample condition treatment genotype run exp gsm bytes sum url <&3; do
    [[ -z $ONLY || $ONLY == *",$sample,"* ]] || continue
    [[ -e $OUT/.done/$run ]] && continue

    sra=$OUT/tmp/$run.sra
    if [[ ! -s $sra || $(md5 "$sra") != "$sum" ]]; then
        log "$sample $run: downloading $((bytes / 1000000)) MB"
        curl -fL --retry 5 --retry-delay 10 -C - -o "$sra" "$url" || curl -fL --retry 5 -o "$sra" "$url"
        got=$(md5 "$sra")
        [[ $got == "$sum" ]] || { log "$sample $run: md5 mismatch ($got, expected $sum); delete $sra and rerun"; exit 1; }
    fi

    log "$sample $run: fasterq-dump"
    fasterq-dump --split-3 -e "$THREADS" -t "$OUT/tmp" -O "$OUT/tmp" "$sra" > "$OUT/tmp/$run.dump.log" 2>&1
    if [[ -s $OUT/tmp/${run}_1.fastq ]]; then
        rm -f "$OUT/tmp/$run.fastq"   # unpaired leftovers from --split-3
        files=("$OUT/tmp/${run}_1.fastq" "$OUT/tmp/${run}_2.fastq")
    else
        files=("$OUT/tmp/$run.fastq")
    fi
    pigz -p "$THREADS" "${files[@]}"
    for f in "${files[@]}"; do mv "$f.gz" "$OUT/"; done
    (( KEEP_SRA )) || rm -f "$sra"
    rm -f "$OUT/tmp/$run.dump.log"
    touch "$OUT/.done/$run"
    log "$sample $run: done"
done 3< <(tail -n +2 "$RUNS")

# samplesheet for rnaseq.sh, only for samples that finished
sheet=$OUT/samplesheet.csv
echo "sample,condition,fastq_1,fastq_2" > "$sheet"
tail -n +2 "$RUNS" | while IFS=$'\t' read -r sample condition _ _ run _; do
    [[ -e $OUT/.done/$run ]] || continue
    if [[ -s $OUT/${run}_1.fastq.gz ]]; then
        echo "$sample,$condition,$OUT/${run}_1.fastq.gz,$OUT/${run}_2.fastq.gz"
    else
        echo "$sample,$condition,$OUT/$run.fastq.gz,"
    fi
done >> "$sheet"
rmdir "$OUT/tmp" 2> /dev/null || true
log "samplesheet: $sheet ($(($(wc -l < "$sheet") - 1)) of $(($(wc -l < "$RUNS") - 1)) samples)"
