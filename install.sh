#!/usr/bin/env bash
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ENV_PREFIX=${1:-$HERE/env}
# keep the package cache next to the env, home quotas are small
export CONDA_PKGS_DIRS=${CONDA_PKGS_DIRS:-$HERE/.conda_pkgs}

CONDA=${CONDA:-$(command -v mamba || command -v conda || true)}
if [[ -z $CONDA ]]; then
    tmp=$(mktemp -d)
    curl -fsSL -o "$tmp/miniforge.sh" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash "$tmp/miniforge.sh" -b -p "$HOME/miniforge3"
    rm -rf "$tmp"
    CONDA=$HOME/miniforge3/bin/conda
fi

"$CONDA" create -y -p "$ENV_PREFIX" --override-channels -c conda-forge -c bioconda --strict-channel-priority \
    fastp=0.23.4 salmon=1.10.3 hisat2=2.2.1 samtools=1.21 subread=2.0.6 gffread=0.12.7 \
    multiqc pigz \
    r-base=4.3 bioconductor-deseq2 bioconductor-tximport r-ashr r-ggplot2 r-ggrepel r-pheatmap r-jsonlite r-readr

"$CONDA" env export -p "$ENV_PREFIX" > "$HERE/environment.lock.yml"
echo "Installed to $ENV_PREFIX"
