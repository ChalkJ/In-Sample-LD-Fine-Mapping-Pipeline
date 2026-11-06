#!/bin/bash
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --job-name=pgc4-snplists
#SBATCH --output=logs/snplists_%A.out
#SBATCH --error=logs/snplists_%A.err

# SNP column of the whole-genome sumstats -> snplist.txt (plink --extract list for stage 01).
# Usage: 00_make_snplists.sh <phenotype> --sumstats-file=<filename>
set -euo pipefail

for arg in "$@"; do
  case "$arg" in
    --sumstats-file=*) SUMSTATS_FILE="${arg#*=}" ;;
    *) PHENO="$arg" ;;
  esac
done
BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/${PHENO:?phenotype required}"
SUMSTATS="$BASE/${SUMSTATS_FILE:?--sumstats-file required}"

gzip -dcf "$SUMSTATS" | awk -F'\t' 'NR > 1 { print $2 }' > "$BASE/snplist.txt"
echo "$PHENO: $(wc -l < "$BASE/snplist.txt") SNPs"
