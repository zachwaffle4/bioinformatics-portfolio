#!/bin/bash -l
#SBATCH -J star_align
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --constraint="broadwell|haswell|cascadelake|skylake_avx512"
#SBATCH -o align_%j.out.txt
#SBATCH -e align_%j.err.txt

# Align reads for every sample in a sample sheet with STAR (sorted BAM + gene counts).
#
# Usage:
#   sbatch s3_star_align.sh SAMPLE_SHEET [GENOME_DIR] [FASTQ_DIR] [OUT_DIR]
#
# SAMPLE_SHEET is tab-separated, one sample per line, no header:
#   <sample_name><TAB><run1,run2,...>
# Lines starting with '#' and blank lines are ignored. Runs listed for a sample are
# merged into a single alignment. FASTQ files are expected at
#   FASTQ_DIR/<run>_1.fastq (and FASTQ_DIR/<run>_2.fastq for paired-end data).
# Paired-end vs single-end is detected per sample from whether <run>_2.fastq exists.
#
# Defaults: GENOME_DIR=GenomeDir  FASTQ_DIR=fastq_files  OUT_DIR=aligned_output
# Env overrides: CONDA_ENV (path to env containing STAR), STAR_RAM (bytes for BAM sorting)

set -euo pipefail

SAMPLE_SHEET="${1:?Usage: sbatch star_align.sh SAMPLE_SHEET [GENOME_DIR] [FASTQ_DIR] [OUT_DIR]}"
GENOME_DIR="${2:-GenomeDir}"
FASTQ_DIR="${3:-fastq_files}"
OUT_DIR="${4:-aligned_output}"
CONDA_ENV="${CONDA_ENV:-/courses/BIOL2406.202710/shared/star_env}"
STAR_RAM="${STAR_RAM:-20000000000}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

[[ -f "$SAMPLE_SHEET" ]] || { echo "Sample sheet not found: $SAMPLE_SHEET" >&2; exit 1; }
[[ -d "$GENOME_DIR" ]] || { echo "Genome dir not found: $GENOME_DIR" >&2; exit 1; }

module purge
module load anaconda3/2024.06

eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

mkdir -p "$OUT_DIR"

while IFS=$'\t' read -r sample runs || [[ -n "$sample" ]]; do
  # Skip blanks and comments
  [[ -z "$sample" || "$sample" == \#* ]] && continue
  [[ -n "${runs:-}" ]] || { echo "No runs listed for sample '$sample'" >&2; exit 1; }

  R1_LIST=""
  R2_LIST=""
  PAIRED=0

  IFS=', ' read -r -a RUN_ARR <<< "$runs"
  for run in "${RUN_ARR[@]}"; do
    [[ -z "$run" ]] && continue
    r1="${FASTQ_DIR}/${run}_1.fastq"
    r2="${FASTQ_DIR}/${run}_2.fastq"
    [[ -f "$r1" ]] || { echo "Missing FASTQ: $r1" >&2; exit 1; }

    R1_LIST="${R1_LIST:+$R1_LIST,}${r1}"
    if [[ -f "$r2" ]]; then
      PAIRED=1
      R2_LIST="${R2_LIST:+$R2_LIST,}${r2}"
    fi
  done

  echo "Aligning ${sample} ($([[ $PAIRED -eq 1 ]] && echo paired-end || echo single-end))"

  READ_FILES=("$R1_LIST")
  [[ $PAIRED -eq 1 ]] && READ_FILES+=("$R2_LIST")

  STAR --genomeDir "$GENOME_DIR" \
    --readFilesIn "${READ_FILES[@]}" \
    --runThreadN "$THREADS" \
    --outFileNamePrefix "${OUT_DIR}/${sample}_" \
    --outSAMtype BAM SortedByCoordinate \
    --quantMode GeneCounts \
    --limitBAMsortRAM "$STAR_RAM"
done < "$SAMPLE_SHEET"
