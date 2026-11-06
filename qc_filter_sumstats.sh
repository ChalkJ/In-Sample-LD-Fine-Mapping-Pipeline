#!/bin/bash
#SBATCH --mem=20G
#SBATCH --time=01:00:00
#SBATCH --job-name=pgc4-qc-sumstats
#SBATCH --output=logs/qc_sumstats_%A.out
#SBATCH --error=logs/qc_sumstats_%A.err

# SLURM wrapper for qc_filter_sumstats.R; extra args are passed through.
# Usage: sbatch qc_filter_sumstats.sh <phenotype> --sumstats-file=<file> [--dedup=off] [--hetpva-cutoff=<value>|off]
module load 2025
module load R/4.5.1-gfbf-2025a
set -euo pipefail

# Under sbatch the script runs from SLURM's spool, so the repo comes from PIPELINE_DIR.
SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
Rscript --vanilla "$SCRIPT_DIR/qc_filter_sumstats.R" "$@"
