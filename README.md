# Wheat RNA-seq, set 2: combined abiotic stress (GSE183007)

Flag-leaf RNA-seq of spring wheat cv. Stettler under heat, drought, salt and every combination of them,
plus a control: 8 treatments x 4 replicates = 32 samples (Illumina HiSeq 2500, TruSeq).

| | |
|---|---|
| GEO | [GSE183007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183007), "Multi-omics atlas of combinatorial abiotic stress responses in wheat" (public 2023-06-02) |
| BioProject / SRA study | PRJNA758708 / SRP334627 |
| Runs | SRR15663929 - SRR15663960, about 90 GB of `.sra` files |
| Original analysis | Trimmomatic, STAR + RSEM on IWGSC v1.1; their TPM table is on GEO (see below) |

## Note on the SRA records

All 32 experiments are marked **suppressed** in SRA: the NCBI run table is empty and ENA has no fastq files.
The `.sra` files are still served by NCBI's cloud copy (AWS Open Data, `sra-pub-run-odp`), so
`scripts/download_reads.sh` downloads them from there, checks each one's MD5 and converts it with `fasterq-dump`.
The links, sizes and MD5s in `metadata/runs.tsv` came from NCBI's locate service
(`https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=<SRX>&location=s3.us-east-1`) on 2026-11-21.

## Samples

`metadata/runs.tsv`: one row per sample (sample, condition, original treatment label, genotype, SRR, SRX, GSM, size, MD5, URL).

| condition | samples |
|---|---|
| control | C1 C2 C4 C8 |
| drought | D1 D4 D6 D8 |
| heat | H1 H2 H3 H4 |
| salt | S1 S3 S5 S8 |
| heat_drought | HD3 HD4 HD7 HD8 |
| salt_drought | SD1 SD5 SD6 SD8 |
| salt_heat | SH2 SH3 SH4 SH8 |
| salt_heat_drought | SHD4 SHD5 SHD6 SHD7 |

## Layout

```
metadata/runs.tsv              sample table + download links
scripts/download_reads.sh      .sra -> fastq.gz, writes data/reads/samplesheet.csv
scripts/download_reference.sh  wheat genome + GFF3 (Ensembl Plants release 63)
install.sh, environment.lock.yml   pipeline tools (conda)
rnaseq.sh, bin/deseq2.R        pipeline: fastp -> Salmon -> DESeq2 -> MultiQC
data/, results/                created on the machine, not in git
```

## Run it (on the cloud machine)

```bash
git clone https://github.com/Omixly/Wheat_RNA_seq_Set2.git /scratch/Wheat_RNA_seq_Set2
cd /scratch/Wheat_RNA_seq_Set2

./install.sh                                  # once: pipeline tools into ./env
./scripts/download_reference.sh               # about 4.3 GB
./scripts/download_reads.sh -s C1,C2 -t 8     # quick test with 2 samples first
./scripts/download_reads.sh -t 8              # then all 32 (finished samples are skipped)

./rnaseq.sh -s data/reads/samplesheet.csv \
  -g data/reference/Triticum_aestivum.IWGSC.dna.toplevel.fa.gz \
  -a data/reference/Triticum_aestivum.IWGSC.63.gff3.gz \
  -o results_decoy -t 8 -r control -d
```

### Salmon decoys

`-d` builds a decoy-aware Salmon index: the whole wheat genome is added next to the transcripts, so reads
from elsewhere in the genome (intergenic regions, unannotated genes, pseudogenes) are not counted against a
similar transcript. This makes the counts more accurate, at a cost:

- the index is built from about 15 GB of sequence (the 14.5 Gb genome plus the transcripts) instead of the
  transcripts alone, so it needs much more memory and time, and about 15 GB of extra temporary disk while it
  is built (`reference/gentrome.fa`, deleted afterwards)
- the machine must be sized for it: ask George before the run. Test with the two quick-test samples (`C1,C2`)
  first; the index is built once per results folder and reused for all 32 samples

Without decoys, drop `-d` and use `-o results`. A results folder keeps the index it was built with, so
use a separate folder for each setting (the pipeline stops if they do not match). Keeping both lets you
compare the two.

Both download scripts keep a log next to their files: `data/reference/download.log` and
`data/reads/download.log`. To follow one while it runs: `tail -f data/reads/download.log` (Ctrl+C stops
watching, not the download). If a download stops, the last line says so.

`download_reads.sh` can be stopped and rerun: finished samples are skipped and a half-downloaded file
resumes. It installs `sra-tools` into `./env-download` if `fasterq-dump` isn't found. Space needed:
about 3 GB per `.sra` plus about 15 GB temporary per sample during conversion; the `.sra` is deleted
afterwards unless you pass `-k`. Run it inside `tmux` so it survives a dropped SSH connection.

The published TPM table, for comparison with our results:

```bash
curl -fLO https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183007/suppl/GSE183007_Wheat_abiotic_stress_transcriptome_RSEM_TPM_v1.1.xlsx
```
