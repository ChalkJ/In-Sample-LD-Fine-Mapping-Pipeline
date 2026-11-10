#!/bin/bash
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --job-name=pgc4-finemap
#SBATCH --output=logs/finemap_%A.out
#SBATCH --error=logs/finemap_%A.err

# Runs run_finemapping.R (one job: FINEMAP batches all loci in one call), then submits 06.
# Usage: sbatch 05_run_finemapping.sh <phenotype> [--finemap-config=<path>]
module load 2025
module load R/4.5.1-gfbf-2025a
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PHENO=${1:?phenotype required}
BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/$PHENO"

# If some loci fail, reports are still made for the rest and this job then exits non-zero.
rc=0
Rscript --vanilla "$SCRIPT_DIR/run_finemapping.R" "$@" || rc=$?
mkdir -p "$BASE/logs"
sbatch --export=ALL --job-name="${PHENO}-reports" --output="$BASE/logs/reports_%A.out" --error="$BASE/logs/reports_%A.err" \
  "$SCRIPT_DIR/06_generate_reports.sh" "$PHENO"
exit $rc
