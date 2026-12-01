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
#   paired-end:  FASTQ_DIR/<run>_1.fastq and FASTQ_DIR/<run>_2.fastq
#   single-end:  FASTQ_DIR/<run>.fastq (or FASTQ_DIR/<run>_1.fastq alone)
# Paired-end vs single-end is detected per run from which files exist. All runs of
# one sample must be the same type.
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

[[ -f "$SAMPLE_SHEET" ]] || {
  echo "Sample sheet not found: $SAMPLE_SHEET" >&2
  exit 1
}
[[ -d "$GENOME_DIR" ]] || {
  echo "Genome dir not found: $GENOME_DIR" >&2
  exit 1
}

module purge
module load anaconda3/2024.06

eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

mkdir -p "$OUT_DIR"

while IFS=$'\t' read -r sample runs || [[ -n "$sample" ]]; do
  # Skip blanks and comments
  [[ -z "$sample" || "$sample" == \#* ]] && continue
  [[ -n "${runs:-}" ]] || {
    echo "No runs listed for sample '$sample'" >&2
    exit 1
  }

  R1_LIST=""
  R2_LIST=""
  N_PE=0
  N_SE=0

  IFS=', ' read -r -a RUN_ARR <<<"$runs"
  for run in "${RUN_ARR[@]}"; do
    [[ -z "$run" ]] && continue
    r1="${FASTQ_DIR}/${run}_1.fastq"
    r2="${FASTQ_DIR}/${run}_2.fastq"
    se="${FASTQ_DIR}/${run}.fastq"

    if [[ -f "$r1" && -f "$r2" ]]; then
      N_PE=$((N_PE + 1))
      R1_LIST="${R1_LIST:+$R1_LIST,}${r1}"
      R2_LIST="${R2_LIST:+$R2_LIST,}${r2}"
    elif [[ -f "$r1" ]]; then
      # Only mate 1 present: treat as single-end
      N_SE=$((N_SE + 1))
      R1_LIST="${R1_LIST:+$R1_LIST,}${r1}"
    elif [[ -f "$se" ]]; then
      N_SE=$((N_SE + 1))
      R1_LIST="${R1_LIST:+$R1_LIST,}${se}"
    else
      echo "Missing FASTQ for run '$run': expected $r1 or $se" >&2
      exit 1
    fi
  done

  # STAR cannot mix paired-end and single-end files in one alignment
  if ((N_PE > 0 && N_SE > 0)); then
    echo "Sample '$sample' mixes paired-end and single-end runs; list them as separate samples" >&2
    exit 1
  fi
  PAIRED=$((N_PE > 0 ? 1 : 0))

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
done <"$SAMPLE_SHEET"
