#!/usr/bin/env bash
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

SHEET="" GENOME="" ANNOT="" OUT="" REF_LEVEL="" DECOY=1 GO_TABLE=""
THREADS=$(nproc)
MODE=salmon
DESIGN="~ condition"
STRAND=auto
ENV_PREFIX=$HERE/env

usage() {
    echo "usage: $0 -s samplesheet.csv -g genome.fa[.gz] -a annotation.gtf|gff3 -o outdir [-m salmon|hisat2|both] [-t threads] [-r ref_condition] [-f '~ condition'] [-S auto|0|1|2] [-n] [-G go_terms.tsv] [-e env]" >&2
    exit 1
}

while getopts "s:g:a:o:m:t:r:f:S:dnG:e:h" opt; do
    case $opt in
        s) SHEET=$(realpath "$OPTARG") ;;
        g) GENOME=$(realpath "$OPTARG") ;;
        a) ANNOT=$(realpath "$OPTARG") ;;
        o) OUT=$OPTARG ;;
        m) MODE=$OPTARG ;;
        t) THREADS=$OPTARG ;;
        r) REF_LEVEL=$OPTARG ;;
        f) DESIGN=$OPTARG ;;
        S) STRAND=$OPTARG ;;
        d) DECOY=1 ;;   # the default; kept so older commands still work
        n) DECOY=0 ;;
        G) GO_TABLE=$(realpath "$OPTARG") ;;   # GO terms per gene; default: go_terms.tsv next to the annotation
        e) ENV_PREFIX=$OPTARG ;;
        *) usage ;;
    esac
done
[[ -n $SHEET && -n $GENOME && -n $ANNOT && -n $OUT ]] || usage
[[ $MODE =~ ^(salmon|hisat2|both)$ ]] || usage

export PATH=$ENV_PREFIX/bin:$PATH
mkdir -p "$OUT"
OUT=$(realpath "$OUT")
REF=$OUT/reference
DONE=$OUT/.done
LOG=$OUT/logs
mkdir -p "$REF" "$DONE" "$LOG" "$OUT/pipeline_info"

log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG/pipeline.log"; }
STEP=""
step() { STEP=$*; log "$*"; }   # a step starting; the run dashboard reads these lines
done_or() { [[ -e $DONE/$1 ]]; }
mark() { touch "$DONE/$1"; }

# A results folder keeps one Salmon index, recorded as decoys=0 or decoys=1 in .done/salmon_index.
# A run with the other setting would reuse that index and every finished sample, so stop instead.
# Decoys are the default (-d); -n turns them off.
# Older folders have an empty marker; a decoy index always left reference/decoys.txt behind.
if [[ $MODE != hisat2 ]] && done_or salmon_index; then
    built=$(cat "$DONE/salmon_index")
    [[ -n $built ]] || { [[ -s $REF/decoys.txt ]] && built=decoys=1 || built=decoys=0; }
    if [[ $built != "decoys=$DECOY" ]]; then
        log "this results folder has a Salmon index built with $built, but this run asks for decoys=$DECOY. Use a new -o folder, or add -n to continue a folder built without decoys"
        exit 1
    fi
fi

# Error messages from the tools also go to pipeline.log, and a failed run says so on its last line,
# starting with the step that failed.
exec 2> >(tee -a "$LOG/pipeline.log" >&2)
trap 'rc=$?; (( rc == 0 )) || log "${STEP:+$STEP failed, }stopped with an error (exit $rc). The tool message is above; the step logs are in $LOG"' EXIT

# samplesheet: sample,condition,fastq_1,fastq_2 (+ any extra factor columns); several runs per sample separated by ;
col() { head -1 "$SHEET" | tr -d '\r' | tr ',' '\n' | grep -nx "$1" | cut -d: -f1; }
C_S=$(col sample) C_C=$(col condition) C_1=$(col fastq_1) C_2=$(col fastq_2 || true)
[[ -n $C_S && -n $C_C && -n $C_1 ]] || { log "samplesheet needs columns sample,condition,fastq_1[,fastq_2]"; exit 1; }

mapfile -t SAMPLES < <(tail -n +2 "$SHEET" | tr -d '\r' | awk -F, -v c="$C_S" 'NF{print $c}')
dups=$(printf '%s\n' "${SAMPLES[@]}" | sort | uniq -d)
[[ -z $dups ]] || { log "duplicate sample names: $dups"; exit 1; }
field() { tail -n +2 "$SHEET" | tr -d '\r' | awk -F, -v s="$1" -v cs="$C_S" -v c="$2" '$cs==s{print (c?$c:"")}'; }

PAIRED=1
for s in "${SAMPLES[@]}"; do
    r1=$(field "$s" "$C_1"); r2=$(field "$s" "${C_2:-0}")
    [[ -z $r2 ]] && PAIRED=0
    for f in ${r1//;/ } ${r2//;/ }; do [[ -s $f ]] || { log "missing file for $s: $f"; exit 1; }; done
done
[[ $(tail -n +2 "$SHEET" | awk -F, -v c="$C_C" 'NF{print $c}' | sort -u | wc -l) -ge 2 ]] || { log "need at least 2 conditions"; exit 1; }
single=$(tail -n +2 "$SHEET" | tr -d '\r' | awk -F, -v c="$C_C" 'NF{print $c}' | sort | uniq -c | awk '$1<2{print $2}')
[[ -z $single ]] || { log "each condition needs at least 2 replicates, these have 1: $single"; exit 1; }

{
    echo "date: $(date)"
    echo "command: $0 $*"
    echo "mode: $MODE  paired: $PAIRED  threads: $THREADS  design: $DESIGN  decoys: $DECOY"
    for t in fastp salmon hisat2 samtools featureCounts gffread multiqc; do
        printf '%s: ' "$t"; ($t --version 2>&1 || $t -v 2>&1 || true) | grep -m1 -Eo '[0-9]+\.[0-9]+(\.[0-9]+)?' || echo NA
    done
    printf 'R: '; Rscript -e 'cat(R.version.string, "DESeq2", as.character(packageVersion("DESeq2")), "\n")'
} > "$OUT/pipeline_info/versions.txt" 2>&1
cp "$SHEET" "$OUT/pipeline_info/samplesheet.csv"
log "samples: ${#SAMPLES[@]}, paired: $PAIRED, mode: $MODE"

# reference
if ! done_or reference; then
    step "preparing reference"
    if [[ $GENOME == *.gz ]]; then pigz -dc -p "$THREADS" "$GENOME" > "$REF/genome.fa"; else ln -sf "$GENOME" "$REF/genome.fa"; fi
    if [[ $ANNOT == *.gz ]]; then pigz -dc "$ANNOT" > "$REF/annotation.in"; else ln -sf "$ANNOT" "$REF/annotation.in"; fi
    gffread "$REF/annotation.in" -T -o "$REF/annotation.gtf" 2> "$LOG/gffread.log"
    gffread "$REF/annotation.gtf" -g "$REF/genome.fa" -w "$REF/transcripts.fa" 2>> "$LOG/gffread.log"
    awk -F'\t' '$3=="transcript"{t=$9; g=$9; sub(/.*transcript_id "/,"",t); sub(/".*/,"",t)
        if (g ~ /gene_id "/) {sub(/.*gene_id "/,"",g); sub(/".*/,"",g)} else g=t; print t"\t"g}' \
        "$REF/annotation.gtf" | sort -u > "$REF/tx2gene.tsv"
    [[ -s $REF/tx2gene.tsv && -s $REF/transcripts.fa ]] || { log "reference preparation failed, see $LOG/gffread.log"; exit 1; }
    log "transcripts: $(grep -c '>' "$REF/transcripts.fa"), genes: $(cut -f2 "$REF/tx2gene.tsv" | sort -u | wc -l)"
    mark reference
fi

# trimming
mkdir -p "$OUT/fastp" "$OUT/work"
FASTP_T=$(( THREADS > 16 ? 16 : THREADS ))
for s in "${SAMPLES[@]}"; do
    done_or "fastp_$s" && continue
    step "fastp $s"
    r1=$(field "$s" "$C_1"); r2=$(field "$s" "${C_2:-0}")
    if [[ $r1 == *";"* ]]; then cat ${r1//;/ } > "$OUT/work/${s}_in_R1.fastq.gz"; r1=$OUT/work/${s}_in_R1.fastq.gz; fi
    if [[ $r2 == *";"* ]]; then cat ${r2//;/ } > "$OUT/work/${s}_in_R2.fastq.gz"; r2=$OUT/work/${s}_in_R2.fastq.gz; fi
    if (( PAIRED )); then
        fastp -i "$r1" -I "$r2" -o "$OUT/fastp/${s}_R1.fastq.gz" -O "$OUT/fastp/${s}_R2.fastq.gz" \
            --detect_adapter_for_pe -w "$FASTP_T" -j "$OUT/fastp/$s.fastp.json" -h "$OUT/fastp/$s.fastp.html" 2> "$LOG/fastp_$s.log"
    else
        fastp -i "$r1" -o "$OUT/fastp/${s}_R1.fastq.gz" \
            -w "$FASTP_T" -j "$OUT/fastp/$s.fastp.json" -h "$OUT/fastp/$s.fastp.html" 2> "$LOG/fastp_$s.log"
    fi
    rm -f "$OUT/work/${s}_in_R"*.fastq.gz
    mark "fastp_$s"
done

# How long the Salmon index took and what it was built from, so the next build can be estimated
# (the run dashboard can read it). One JSON object; null where a value is not known on this machine.
index_record() {   # index_record <start, epoch seconds> <start, ISO time> <input bytes>
    local end memory=null peak=null version
    end=$(date +%s)
    [[ -r /proc/meminfo ]] && memory=$(awk '/^MemTotal/{printf "%.1f", $2 / 1048576}' /proc/meminfo)
    [[ -s $LOG/salmon_index.time ]] && peak=$(awk -F': ' '/Maximum resident set size/{printf "%.1f", $2 / 1048576}' "$LOG/salmon_index.time")
    version=$(salmon --version 2>&1 | awk '{print $NF; exit}')
    printf '{"decoys": %d, "started": "%s", "finished": "%s", "seconds": %d, "threads": %d, "cores": %d, ' \
        "$DECOY" "$2" "$(date -u +%FT%TZ)" "$((end - $1))" "$THREADS" "$(nproc)"
    printf '"memory_gb": %s, "peak_memory_gb": %s, "input_gb": %.2f, "index_gb": %.2f, "salmon": "%s"}\n' \
        "${memory:-null}" "${peak:-null}" "$(awk -v b="$3" 'BEGIN{print b / 1e9}')" \
        "$(du -sk "$REF/salmon_index" | awk '{print $1 * 1024 / 1e9}')" "$version"
}

reads() {
    if (( PAIRED )); then echo "$2 $OUT/fastp/${1}_R1.fastq.gz $3 $OUT/fastp/${1}_R2.fastq.gz"
    else echo "$4 $OUT/fastp/${1}_R1.fastq.gz"; fi
}

# salmon
if [[ $MODE != hisat2 ]]; then
    if ! done_or salmon_index; then
        step "salmon index (decoys: $DECOY)"
        index_start=$(date +%s) index_started=$(date -u +%FT%TZ)
        # peak memory, where GNU time is installed
        timer=(); /usr/bin/time --version 2>&1 | grep -q GNU && timer=(/usr/bin/time -v -o "$LOG/salmon_index.time")
        if (( DECOY )); then
            log "salmon index (decoys: 1): 1/3 listing genome sequences as decoys"
            grep '^>' "$REF/genome.fa" | cut -d' ' -f1 | sed 's/^>//' > "$REF/decoys.txt"
            log "salmon index (decoys: 1): 2/3 joining transcripts and genome ($(du -h "$REF/genome.fa" | cut -f1) genome)"
            cat "$REF/transcripts.fa" "$REF/genome.fa" > "$REF/gentrome.fa"
            index_input=$(wc -c < "$REF/gentrome.fa")
            log "salmon index (decoys: 1): 3/3 building the index, the longest part (progress in $LOG/salmon_index.log)"
            ${timer[@]+"${timer[@]}"} salmon index -t "$REF/gentrome.fa" -d "$REF/decoys.txt" -i "$REF/salmon_index" -p "$THREADS" > "$LOG/salmon_index.log" 2>&1
            rm -f "$REF/gentrome.fa"
        else
            index_input=$(wc -c < "$REF/transcripts.fa")
            ${timer[@]+"${timer[@]}"} salmon index -t "$REF/transcripts.fa" -i "$REF/salmon_index" -p "$THREADS" > "$LOG/salmon_index.log" 2>&1
        fi
        index_record "$index_start" "$index_started" "$index_input" > "$OUT/pipeline_info/salmon_index.json"
        secs=$(( $(date +%s) - index_start ))
        log "salmon index (decoys: $DECOY): done in $((secs / 3600)) h $((secs % 3600 / 60)) min, $(du -sh "$REF/salmon_index" | cut -f1)"
        echo "decoys=$DECOY" > "$DONE/salmon_index"
    fi
    mkdir -p "$OUT/salmon"
    for s in "${SAMPLES[@]}"; do
        done_or "salmon_$s" && continue
        step "salmon quant $s"
        extra=(--seqBias); (( PAIRED )) && extra+=(--gcBias)
        salmon quant -i "$REF/salmon_index" -l A $(reads "$s" -1 -2 -r) -p "$THREADS" \
            --validateMappings "${extra[@]}" -o "$OUT/salmon/$s" > "$LOG/salmon_$s.log" 2>&1
        mark "salmon_$s"
    done
fi

# hisat2 + featureCounts
if [[ $MODE != salmon ]]; then
    if ! done_or hisat2_index; then
        step "hisat2 index"
        mkdir -p "$REF/hisat2"
        hisat2-build -p "$THREADS" "$REF/genome.fa" "$REF/hisat2/genome" > "$LOG/hisat2_index.log" 2>&1
        mark hisat2_index
    fi
    mkdir -p "$OUT/hisat2"
    for s in "${SAMPLES[@]}"; do
        done_or "hisat2_$s" && continue
        step "hisat2 $s"
        hisat2 -p "$THREADS" -x "$REF/hisat2/genome" $(reads "$s" -1 -2 -U) \
            --new-summary --summary-file "$OUT/hisat2/$s.hisat2.summary.txt" 2> "$LOG/hisat2_$s.log" \
            | samtools sort -@ 4 -m 2G -T "$OUT/work/$s" -o "$OUT/hisat2/$s.bam" - 2>> "$LOG/hisat2_$s.log"
        # CSI: wheat chromosomes are longer than the BAI limit
        samtools index -c "$OUT/hisat2/$s.bam" 2>> "$LOG/hisat2_$s.log"
        samtools flagstat -@ 4 "$OUT/hisat2/$s.bam" > "$OUT/hisat2/$s.flagstat.txt" 2>> "$LOG/hisat2_$s.log"
        mark "hisat2_$s"
    done

    if ! done_or featurecounts; then
        if [[ $STRAND == auto ]]; then
            STRAND=0
            lf=$OUT/salmon/${SAMPLES[0]}/lib_format_counts.json
            if [[ -s $lf ]]; then
                fmt=$(grep -m1 '"expected_format"' "$lf" | cut -d'"' -f4)
                case $fmt in *SF) STRAND=1 ;; *SR) STRAND=2 ;; esac
                log "library type from salmon: $fmt -> featureCounts -s $STRAND"
            else
                log "no salmon run to infer strandedness, using unstranded (-s 0); set -S if known"
            fi
        fi
        step "featureCounts"
        fc_pe=(); (( PAIRED )) && fc_pe=(-p --countReadPairs)
        bams=(); for s in "${SAMPLES[@]}"; do bams+=("$OUT/hisat2/$s.bam"); done
        featureCounts -T "$THREADS" "${fc_pe[@]}" -s "$STRAND" -t exon -g gene_id \
            -a "$REF/annotation.gtf" -o "$OUT/hisat2/featureCounts.txt" "${bams[@]}" > "$LOG/featurecounts.log" 2>&1
        mark featurecounts
    fi
fi

# differential expression
run_de() {
    local src=$1 input=$2 dest=$3
    done_or "deseq2_$src" && return
    step "DESeq2 ($src)"
    Rscript "$HERE/bin/deseq2.R" "$SHEET" "$dest" "$DESIGN" "$REF_LEVEL" "$src" "$input" "$REF/tx2gene.tsv" > "$LOG/deseq2_$src.log" 2>&1 \
        || { log "DESeq2 failed, see $LOG/deseq2_$src.log"; exit 1; }
    mark "deseq2_$src"
}
[[ $MODE != hisat2 ]] && run_de salmon "$OUT/salmon" "$OUT/deseq2_salmon"
[[ $MODE != salmon ]] && run_de featurecounts "$OUT/hisat2/featureCounts.txt" "$OUT/deseq2_hisat2"

# GO enrichment: which biological processes the changed genes belong to. Needs a GO table (gene, GO id,
# term, namespace) and go-basic.obo next to it; download_reference.sh fetches both where Ensembl has them.
[[ -n $GO_TABLE ]] || GO_TABLE=$(dirname "$ANNOT")/go_terms.tsv
run_go() {
    local src=$1 dest=$2
    done_or "go_$src" && return
    if [[ ! -s $GO_TABLE ]]; then
        log "GO enrichment skipped: no GO table at $GO_TABLE (see the README)"
        return
    fi
    step "GO enrichment ($src)"
    python3 -I "$HERE/bin/go_enrichment.py" "$dest" "$GO_TABLE" "$(dirname "$GO_TABLE")/go-basic.obo" "$dest/go_enrichment" > "$LOG/go_$src.log" 2>&1 \
        || { log "GO enrichment failed, see $LOG/go_$src.log"; exit 1; }
    mark "go_$src"
}
[[ $MODE != hisat2 ]] && run_go salmon "$OUT/deseq2_salmon"
[[ $MODE != salmon ]] && run_go featurecounts "$OUT/deseq2_hisat2"

step "MultiQC"
multiqc -f --cl-config "fastp: {s_name_filenames: true}" -o "$OUT/multiqc" "$OUT/fastp" $( [[ -d $OUT/salmon ]] && echo "$OUT/salmon" ) \
    $( [[ -d $OUT/hisat2 ]] && echo "$OUT/hisat2" ) > "$LOG/multiqc.log" 2>&1

rm -rf "$OUT/work"
log "finished: $OUT"
