#!/bin/bash -l
#SBATCH -J fastqc_multiqc
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o fastqc_%j.out
#SBATCH -e fastqc_%j.err

# Run FastQC on every FASTQ in a directory, then summarize with MultiQC.
#
# Usage:
#   sbatch s2_quality_report.sh [FASTQ_DIR] [FASTQC_DIR] [MULTIQC_DIR]
#
# Defaults: FASTQ_DIR=fastq_files  FASTQC_DIR=fastqc_reports  MULTIQC_DIR=multiqc_report
# Handles .fastq, .fq, and gzipped variants.
# Env override: CONDA_ENV (path to env containing multiqc)

set -euo pipefail

FASTQ_DIR="${1:-fastq_files}"
FASTQC_DIR="${2:-fastqc_reports}"
MULTIQC_DIR="${3:-multiqc_report}"
CONDA_ENV="${CONDA_ENV:-/courses/BIOL2406.202710/shared/multiqc_env}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

[[ -d "$FASTQ_DIR" ]] || {
  echo "FASTQ dir not found: $FASTQ_DIR" >&2
  exit 1
}

module purge
module load fastqc/0.12.1 anaconda3/2024.06
source activate "$CONDA_ENV"

mkdir -p "$FASTQC_DIR"

# Collect FASTQ files (fail early if there are none)
mapfile -d '' FILES < <(find "$FASTQ_DIR" -maxdepth 1 -type f \
  \( -name '*.fastq' -o -name '*.fq' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) -print0)
((${#FILES[@]} > 0)) || {
  echo "No FASTQ files found in $FASTQ_DIR" >&2
  exit 1
}

fastqc -t "$THREADS" -o "$FASTQC_DIR" "${FILES[@]}"

multiqc "$FASTQC_DIR" -o "$MULTIQC_DIR"
