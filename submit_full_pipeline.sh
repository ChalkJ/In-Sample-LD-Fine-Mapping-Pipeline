#!/bin/bash
# Queues the whole pipeline as chained SLURM jobs:
#   00 snplist -> 01 clump array --+
#   QC ----------------------------+-> 04 (runs 02, 03; submits LD array -> 05 -> 06)
# Usage: bash submit_full_pipeline.sh <phenotype> --sumstats-file=<file> [--dedup=off]
#          [--hetpva-cutoff=<value>|off] [--ref-cohort=<cohort>] [--dataset-config=<path>] [--finemap-config=<path>]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# sbatch runs a spool copy of each script, so jobs find the repo through PIPELINE_DIR. Every sbatch call
# passes --export=ALL because Snellius does not pass the environment to jobs by default.
export PIPELINE_DIR="$SCRIPT_DIR"
DATASET_CONFIG="$SCRIPT_DIR/datasets/ricopili_cross_bcs.sh"
FINEMAP_CONFIG="$SCRIPT_DIR/finemap_config.R"
QC_ARGS=()
REF_COHORT=()
for arg in "$@"; do
  case "$arg" in
    --dataset-config=*) DATASET_CONFIG=$(realpath "${arg#*=}") ;;
    --finemap-config=*) FINEMAP_CONFIG=$(realpath "${arg#*=}") ;;
    --sumstats-file=*)  SUMSTATS_FILE="${arg#*=}" ;;
    --dedup=*|--hetpva-cutoff=*) QC_ARGS+=("$arg") ;;
    --ref-cohort=*)     REF_COHORT=("${arg#*=}") ;;
    *) PHENO="$arg" ;;
  esac
done
LOGS="${FINEMAP_ROOT:?set FINEMAP_ROOT}/${PHENO:?phenotype required}/logs"
SS="--sumstats-file=${SUMSTATS_FILE:?--sumstats-file required}"
mkdir -p "$LOGS"
sub() { local name=$1; shift; sbatch --parsable --export=ALL --job-name="$PHENO-$name" --output="$LOGS/${name}_%j.out" --error="$LOGS/${name}_%j.err" "$@"; }

SNPLIST=$(sub snplists "$SCRIPT_DIR/00_make_snplists.sh" "$PHENO" "$SS")
QC=$(sub qc "$SCRIPT_DIR/qc_filter_sumstats.sh" "$PHENO" "$SS" "${QC_ARGS[@]}")
CLUMP=$(sub clump --dependency=afterok:$SNPLIST "$SCRIPT_DIR/01_extract_merge_clump.sh" "$PHENO" "$SS" "--dataset-config=$DATASET_CONFIG")
FINAL=$(sub finalize --dependency=afterok:$CLUMP:$QC "$SCRIPT_DIR/04_finalize_loci_and_launch_ld.sh" \
  "$PHENO" "${REF_COHORT[@]}" "$SS" "--dataset-config=$DATASET_CONFIG" "--finemap-config=$FINEMAP_CONFIG")
echo "Queued: snplists $SNPLIST, QC $QC, clump $CLUMP, finalize $FINAL (submits LD, fine-mapping, reports). Monitor: squeue -u \$USER"
