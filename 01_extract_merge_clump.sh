#!/bin/bash
#SBATCH --mem=20G
#SBATCH --time=08:00:00
#SBATCH --job-name=pgc4-clump
#SBATCH --output=logs/pgc4_clump_%A_%a.out
#SBATCH --error=logs/pgc4_clump_%A_%a.err
#SBATCH --array=1-22%8

# Per chromosome (array task = CHR): extract GWAS SNPs from every cohort's
# best-guess genotypes, merge cohorts, and clump the raw sumstats.
# Usage: sbatch 01_extract_merge_clump.sh <phenotype> --sumstats-file=<file> [--dataset-config=<path>]
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
DATASET_CONFIG="$SCRIPT_DIR/datasets/ricopili_cross_bcs.sh"
for arg in "$@"; do
  case "$arg" in
    --dataset-config=*) DATASET_CONFIG="${arg#*=}" ;;
    --sumstats-file=*)  SUMSTATS_FILE="${arg#*=}" ;;
    *) PHENO="$arg" ;;
  esac
done
source "$DATASET_CONFIG"

CHR=$SLURM_ARRAY_TASK_ID
BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/${PHENO:?phenotype required}"
SUMSTATS="$BASE/${SUMSTATS_FILE:?--sumstats-file required}"
PLINK2=$FINEMAP_ROOT/plink/plink2/plink2
PLINK19=$FINEMAP_ROOT/plink/plink1.9/plink
WORKDIR=$TMPDIR/clump_${PHENO}_chr${CHR}
mkdir -p "$WORKDIR/cohorts" "$BASE/clump"

# chrN.done records which sumstats file (path, size, mtime) was clumped, so a
# changed input is redone and a chromosome with no hits isn't.
DONE=$BASE/clump/chr${CHR}.done
SIG="$SUMSTATS $(stat -c '%s %Y' "$SUMSTATS")"
if [ "$(cat "$DONE" 2>/dev/null)" = "$SIG" ]; then
  echo "chr$CHR already clumped for this sumstats file, skipping."
  exit 0
fi

MERGELIST=$WORKDIR/mergelist.txt
: > "$MERGELIST"
while read -r COHORT || [ -n "$COHORT" ]; do  # also reads a last line with no newline
  [ -z "$COHORT" ] && continue
  BED=$(dataset_find_cohort_bed "$COHORT" | head -1)
  if [ -z "$BED" ]; then
    echo "WARNING: no genotype file for cohort $COHORT" >&2
    continue
  fi
  # bed, not pgen: the cross-cohort merge below needs plink1.9 (plink2 can't merge different samples yet).
  "$PLINK2" --bfile "${BED%.bed}" --chr "$CHR" --extract "$BASE/snplist.txt" \
    --rm-dup exclude-all --make-bed --memory 18000 --out "$WORKDIR/cohorts/$COHORT"
  [ -f "$WORKDIR/cohorts/$COHORT.bed" ] && echo "$WORKDIR/cohorts/$COHORT" >> "$MERGELIST"
done < "$BASE/EUR_cohorts.txt"
[ -s "$MERGELIST" ] || { echo "ERROR: no cohort data for chr $CHR" >&2; exit 1; }

tail -n +2 "$MERGELIST" > "$WORKDIR/rest.txt"
MERGE=()
[ -s "$WORKDIR/rest.txt" ] && MERGE=(--merge-list "$WORKDIR/rest.txt")
"$PLINK19" --bfile "$(head -1 "$MERGELIST")" "${MERGE[@]}" \
  --allow-no-sex --make-bed --memory 18000 --out "$WORKDIR/merged"
rm -rf "$WORKDIR/cohorts"   # largest thing in $TMPDIR on big chromosomes

# plink2 writes no .clumps file when nothing is significant, so remove any old one first.
rm -f "$BASE/clump/chr${CHR}.clumps"
"$PLINK2" --bfile "$WORKDIR/merged" --clump "$SUMSTATS" \
  --clump-p1 5e-8 --clump-p2 1e-4 --clump-r2 0.1 --clump-kb 3000 \
  --clump-id-field SNP --clump-field P \
  --memory 18000 --out "$BASE/clump/chr${CHR}"

echo "$SIG" > "$DONE"
