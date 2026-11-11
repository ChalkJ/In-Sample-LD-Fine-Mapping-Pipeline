#!/bin/bash
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --job-name=pgc4-finalize-loci
#SBATCH --output=logs/finalize_loci_%A.out
#SBATCH --error=logs/finalize_loci_%A.err

# Runs 02 and 03, then submits the LD array (one task per locus) and 05.
# Usage: sbatch 04_finalize_loci_and_launch_ld.sh <phenotype> [ref_cohort] --sumstats-file=<file> [--dataset-config=<path>] [--finemap-config=<path>]
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
DATASET_CONFIG="$SCRIPT_DIR/datasets/ricopili_cross_bcs.sh"
FINEMAP_CONFIG="$SCRIPT_DIR/finemap_config.R"
POS=()
for arg in "$@"; do
  case "$arg" in
    --dataset-config=*) DATASET_CONFIG="${arg#*=}" ;;
    --finemap-config=*) FINEMAP_CONFIG="${arg#*=}" ;;
    --sumstats-file=*)  SUMSTATS_FILE="${arg#*=}" ;;
    *) POS+=("$arg") ;;
  esac
done
PHENO=${POS[0]:?phenotype required}
BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/$PHENO"

bash "$SCRIPT_DIR/02_make_loci_report.sh" "$PHENO" "--sumstats-file=${SUMSTATS_FILE:?--sumstats-file required}"
bash "$SCRIPT_DIR/03_make_chunk_lookup.sh" "$PHENO" "${POS[1]:-grp10neu3}" "--dataset-config=$DATASET_CONFIG"

N_LOCI=$(wc -l < "$BASE/loci_input.txt")
[ "$N_LOCI" -gt 0 ] || { echo "ERROR: no loci in $BASE/loci_input.txt" >&2; exit 1; }

mkdir -p "$BASE/logs"
LD_JOBID=$(sbatch --parsable --export=ALL --job-name="${PHENO}-ld" --array="1-${N_LOCI}%32" \
  --output="$BASE/logs/LD_%A_%a.out" --error="$BASE/logs/LD_%A_%a.err" \
  "$SCRIPT_DIR/run_ld_pipeline.sh" "$PHENO" "--dataset-config=$DATASET_CONFIG")
# afterany: one failed LD task mustn't block fine-mapping; 05 reports loci without LD as failures.
FINEMAP_JOBID=$(sbatch --parsable --export=ALL --job-name="${PHENO}-finemap" --dependency=afterany:$LD_JOBID \
  --output="$BASE/logs/finemap_%A.out" --error="$BASE/logs/finemap_%A.err" \
  "$SCRIPT_DIR/05_run_finemapping.sh" "$PHENO" "--finemap-config=$FINEMAP_CONFIG")
echo "Submitted LD array $LD_JOBID (1-$N_LOCI) and fine-mapping $FINEMAP_JOBID"
