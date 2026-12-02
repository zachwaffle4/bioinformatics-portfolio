#!/bin/bash -l
#SBATCH -J rscript
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o rscript_%j.out
#SBATCH -e rscript_%j.err

# Run one of the R steps (s5, s6) as a SLURM job inside the course RStudio
# container, so it uses the same R version and packages as OnDemand RStudio
# (DESeq2, ComplexHeatmap, org.*.eg.db installed in ~/R/.../4.5).
#
# Usage:
#   sbatch rstudio_rscript.sh SCRIPT.R [script options...]
# e.g.
#   sbatch scripts/rstudio_rscript.sh scripts/s5_pca_plot.R --counts counts.txt --metadata metadata.csv
#
# The container only sees $HOME, /tmp and the working directory by default. This
# wrapper also mounts the directory one level above SCRIPT.R (the module folder),
# so inputs and outputs inside it are reachable. Mount anything else with the
# standard APPTAINER_BIND variable, e.g. APPTAINER_BIND=/scratch/$USER.
# Env override: SIF (container image)

set -euo pipefail

SCRIPT="${1:?Usage: sbatch rstudio_rscript.sh SCRIPT.R [options...]}"
shift
SIF="${SIF:-/shared/container_repository/explorer/rstudio/4.5.2/rocker-geospatial-4.5.2.sif}"

[[ -f "$SCRIPT" ]] || { echo "R script not found: $SCRIPT" >&2; exit 1; }
[[ -f "$SIF" ]] || { echo "Container image not found: $SIF" >&2; exit 1; }

SCRIPT="$(cd "$(dirname "$SCRIPT")" && pwd)/$(basename "$SCRIPT")"
MODULE_DIR="$(dirname "$(dirname "$SCRIPT")")"

apptainer exec --bind "$MODULE_DIR" "$SIF" Rscript "$SCRIPT" "$@"
