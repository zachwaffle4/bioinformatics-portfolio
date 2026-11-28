#!/bin/bash -l
#SBATCH -J prefetch-fasterq
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 12:00:00
#SBATCH --mem=16G
#SBATCH -o prefetch_%j.out
#SBATCH -e prefetch_%j.err

# Download SRA runs and convert them to FASTQ.
#
# Usage:
#   sbatch s1_prefetch_dump.sh [ACCESSIONS_FILE] [SRA_DIR] [FASTQ_DIR]
#
# ACCESSIONS_FILE lists one run accession (SRR/ERR/DRR...) per line.
# Defaults: ACCESSIONS_FILE=accessions.txt  SRA_DIR=sra_files  FASTQ_DIR=fastq_files
# Paired-end runs produce <run>_1.fastq / <run>_2.fastq; single-end produce <run>.fastq.

set -euo pipefail

ACCESSIONS="${1:-accessions.txt}"
SRA_DIR="${2:-sra_files}"
FASTQ_DIR="${3:-fastq_files}"
THREADS="${SLURM_NTASKS:-4}"
TMP_DIR="${TMPDIR:-/tmp}"

[[ -f "$ACCESSIONS" ]] || { echo "Accessions file not found: $ACCESSIONS" >&2; exit 1; }

module load sratoolkit/12Dec2024

mkdir -p "$SRA_DIR" "$FASTQ_DIR"

prefetch --option-file "$ACCESSIONS" --output-directory "$SRA_DIR"

# Convert each accession listed in the file (not whatever happens to be in SRA_DIR)
while read -r acc _; do
  [[ -z "$acc" || "$acc" == \#* ]] && continue
  sra="${SRA_DIR}/${acc}/${acc}.sra"
  [[ -f "$sra" ]] || { echo "Missing prefetched file: $sra" >&2; exit 1; }
  fasterq-dump --split-3 --threads "$THREADS" --outdir "$FASTQ_DIR" --temp "$TMP_DIR" "$sra"
done < "$ACCESSIONS"
