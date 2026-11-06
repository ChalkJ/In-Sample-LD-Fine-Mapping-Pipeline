#!/bin/bash
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --job-name=pgc4-reports
#SBATCH --output=logs/reports_%A.out
#SBATCH --error=logs/reports_%A.err

# Usage: sbatch 06_generate_reports.sh <phenotype>
module load 2025
module load R/4.5.1-gfbf-2025a
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
Rscript --vanilla "$SCRIPT_DIR/generate_reports.R" "${1:?phenotype required}"
