#!/bin/bash -l
#SBATCH --job-name=create_counts
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=counts_%j.out
#SBATCH --error=counts_%j.err

# Build a gene-level counts table from STAR BAM files with featureCounts.
#
# Usage:
#   sbatch s4_create_counts.sh ANNOTATION_GTF [BAM_DIR] [OUTPUT]
#
# Defaults: BAM_DIR=aligned_output  OUTPUT=counts.txt
# Env overrides:
#   PAIRED=1|0     1 = paired-end (count read pairs, default), 0 = single-end
#   CONDA_ENV      path to env containing featureCounts
#   FC_FEATURE     feature type to count (default: exon)
#   FC_ATTR        attribute to group by (default: gene_id)
#   FC_STRAND      0 unstranded (default), 1 stranded, 2 reverse-stranded

set -euo pipefail

GTF="${1:?Usage: sbatch create_counts.sh ANNOTATION_GTF [BAM_DIR] [OUTPUT]}"
BAM_DIR="${2:-aligned_output}"
OUTPUT="${3:-counts.txt}"
PAIRED="${PAIRED:-1}"
CONDA_ENV="${CONDA_ENV:-/courses/BIOL2406.202710/shared/subread_env}"
FC_FEATURE="${FC_FEATURE:-exon}"
FC_ATTR="${FC_ATTR:-gene_id}"
FC_STRAND="${FC_STRAND:-0}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

[[ -f "$GTF" ]] || { echo "Annotation not found: $GTF" >&2; exit 1; }

shopt -s nullglob
BAMS=("$BAM_DIR"/*.bam)
(( ${#BAMS[@]} > 0 )) || { echo "No BAM files in $BAM_DIR" >&2; exit 1; }

module load anaconda3/2024.06
source activate "$CONDA_ENV"

PAIR_FLAGS=()
[[ "$PAIRED" == "1" ]] && PAIR_FLAGS=(-p --countReadPairs)

featureCounts -a "$GTF" \
  -t "$FC_FEATURE" -g "$FC_ATTR" -s "$FC_STRAND" \
  "${PAIR_FLAGS[@]}" \
  -o "$OUTPUT" \
  -T "$THREADS" \
  "${BAMS[@]}"
