#!/bin/bash
#SBATCH --mem=16G  # regularise_ld.R eigen of the largest loci (~10k SNPs)
#SBATCH --time=02:00:00
#SBATCH --job-name=LD-dosage
#SBATCH --output=logs/LD_dosage_%A_%a.out
#SBATCH --error=logs/LD_dosage_%A_%a.err
#SBATCH --array=1-10%8

# One array task per locus (row of loci_input.txt): per-cohort LD from dosages
# (make_dataset_ld.sh), merged across cohorts (LDmerge_v2.R), made PSD (regularise_ld.R) -> output/ld/<locus>.*
# Usage: sbatch --array=1-<n_loci> run_ld_pipeline.sh <phenotype> [--dataset-config=<path>]
# (04_finalize_loci_and_launch_ld.sh submits this with the right array size.)
module load 2025
module load R/4.5.1-gfbf-2025a
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
DATASET_CONFIG="$SCRIPT_DIR/datasets/ricopili_cross_bcs.sh"
for arg in "$@"; do
  case "$arg" in
    --dataset-config=*) DATASET_CONFIG="${arg#*=}" ;;
    *) PHENO="$arg" ;;
  esac
done
case "$DATASET_CONFIG" in /*) ;; *) DATASET_CONFIG="$SCRIPT_DIR/$DATASET_CONFIG" ;; esac

DATADIR="${FINEMAP_ROOT:?set FINEMAP_ROOT}/${PHENO:?phenotype required}"
SUMSTATS="$DATADIR/daner_${PHENO}_qc.gz"
PLINK2="$FINEMAP_ROOT/plink/plink2/plink2"
OUTDIR="$DATADIR/output/ld"
mkdir -p "$OUTDIR"

read -r n chr_num start end < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n' "$DATADIR/loci_input.txt" | tr -d '\r')
locus=$(printf "%03d" "$n")
if [ $(( end - start )) -le 10000 ]; then   # pad narrow loci to reduce edge effects
  start=$(( start - 5000 )); end=$(( end + 5000 ))
fi
read -r -a chunks <<< "$(awk -v l="$locus" '$1 == l { for (i = 2; i <= NF; i++) if ($i != "NA") printf "%s ", $i }' "$DATADIR/chunk_lookup.txt")"
[ "${#chunks[@]}" -gt 0 ] || { echo "ERROR: no dosage chunks for locus $locus in chunk_lookup.txt"; exit 1; }
echo "Locus $locus: chr${chr_num}:${start}-${end}, chunks: ${chunks[*]}"

# Skip only if the outputs exist AND were built for this exact window and chunk set.
region="$chr_num $start $end ${chunks[*]}"
if [ -f "$OUTDIR/$locus.ld.gz" ] && [ -f "$OUTDIR/$locus.snp.log" ] && [ "$(cat "$OUTDIR/$locus.region" 2>/dev/null)" = "$region" ]; then
  echo "Locus $locus already done, skipping."
  exit 0
fi

cd "$TMPDIR"
cp "$SCRIPT_DIR/make_dataset_ld.sh" "$SCRIPT_DIR/LDmerge_v2.R" .

# From the QC'd sumstats (cols CHR SNP BP A1 A2): <locus>.ref = SNP A2 for --ref-allele,
# <locus>.bp = SNP BP A1 A2 for the allele and genome-build checks.
gzip -dc "$SUMSTATS" | awk -v c="$chr_num" -v s="$start" -v e="$end" \
  'NR > 1 && $1 == c && $3 >= s && $3 <= e { print $2, $3, $4, $5 }' | sort -nk2 > "$locus.bp"
[ -s "$locus.bp" ] || { echo "ERROR: no sumstats SNPs in locus $locus"; exit 1; }
awk '{ print $1, $4 }' "$locus.bp" > "$locus.ref"
cut -d' ' -f1 "$locus.bp" > "$locus.snplist"

while read -r cohort || [ -n "$cohort" ]; do  # also reads a last line with no newline
  [ -z "$cohort" ] && continue
  bash make_dataset_ld.sh "$cohort" "$locus" "$PLINK2" "$DATASET_CONFIG" "${chunks[@]}" \
    || echo "WARNING: make_dataset_ld.sh failed for $cohort"
done < "$DATADIR/EUR_cohorts.txt"

shopt -s nullglob; mats=(./*_"$locus".vcor1.gz); nfiles=${#mats[@]}
echo "$nfiles cohorts contributed LD for locus $locus"
[ "$nfiles" -ge 2 ] || { echo "ERROR: need at least 2 cohort LD matrices"; exit 1; }
Rscript --vanilla LDmerge_v2.R "$locus"

# Copy as .tmp and rename with the matrix last, so a killed job never leaves outputs the skip check accepts.
gzip -9 "$locus.ld"
Rscript --vanilla "$SCRIPT_DIR/regularise_ld.R" "$locus.ld.gz"   # -> PSD .ld.gz, raw kept as .ld_raw.gz
echo "$region" > "$locus.region"
files=("$locus.snp.log" "$locus.samples.log" "$locus.dropped.log" "$locus.pairs.log" "$locus.psd.log" "$locus.ld_raw.gz" "$locus.region" "$locus.ld.gz")
for f in "${files[@]}"; do cp "$f" "$OUTDIR/$f.tmp"; done
for f in "${files[@]}"; do mv "$OUTDIR/$f.tmp" "$OUTDIR/$f"; done
echo "Locus $locus complete."
