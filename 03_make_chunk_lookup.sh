#!/bin/bash
# clump/loci_report.txt -> loci_input.txt (locus chr start stop, unpadded) and
# chunk_lookup.txt (padded locus, then every dosage chunk the locus overlaps).
# MHC loci (chr6:25-34 Mb) are dropped and overlapping loci merged first.
# A loci_input.txt already in place (e.g. a vetted locus list) is kept, minus MHC loci, with its ids.
# Usage: 03_make_chunk_lookup.sh <phenotype> [ref_cohort] [--dataset-config=<path>]
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
DATASET_CONFIG="$SCRIPT_DIR/datasets/ricopili_cross_bcs.sh"
POS=()
for arg in "$@"; do
  case "$arg" in
    --dataset-config=*) DATASET_CONFIG="${arg#*=}" ;;
    *) POS+=("$arg") ;;
  esac
done
source "$DATASET_CONFIG"
PHENO=${POS[0]:?phenotype required}
REF_COHORT=${POS[1]:-grp10neu3}

BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/$PHENO"
REPORT=$BASE/clump/loci_report.txt
LOCI_OUT=$BASE/loci_input.txt
CHUNK_OUT=$BASE/chunk_lookup.txt
SRC_MD5=$BASE/loci_input.src.md5
# Existing outputs are kept (they may be hand-edited), unless the clump report changed since.
if [ -s "$LOCI_OUT" ] && [ -s "$CHUNK_OUT" ]; then
  if [ -s "$SRC_MD5" ] && [ "$(md5sum < "$REPORT")" != "$(cat "$SRC_MD5")" ]; then
    echo "ERROR: $REPORT changed since $LOCI_OUT was built -- delete $LOCI_OUT and $CHUNK_OUT to regenerate" >&2
    exit 1
  fi
  echo "$LOCI_OUT and $CHUNK_OUT exist, skipping (delete both to regenerate)."
  exit 0
fi

# Chunk table (chr label start_mb end_mb) from one cohort's dosage files; chunking is the same for all cohorts.
CHUNKS=$(mktemp)
ls "$(dataset_find_qc1_dir "$REF_COHORT")"/*.out.dosage.gz \
  | sed -nE "s#${DATASET_CHUNK_NAME_REGEX}#\1#p" | sort -u \
  | awk -F_ -v OFS='\t' '{ print substr($1, 4), $0, $2 + 0, $3 + 0 }' > "$CHUNKS"

# MHC (chr6:25-34 Mb): extreme long-range LD makes LD very slow and the matrix badly conditioned, so any
# locus overlapping it is excluded, as is standard. Applies to supplied locus lists too (ids are kept).
mkdir -p "$BASE/clump"
if [ -s "$LOCI_OUT" ]; then
  awk -v mhc="$BASE/clump/mhc_excluded_loci.txt" 'BEGIN { printf "" > mhc }
    $2 == 6 && $3 <= 34000000 && $4 >= 25000000 { print > mhc; next } { print }' "$LOCI_OUT" > "$LOCI_OUT.tmp"
  mv "$LOCI_OUT.tmp" "$LOCI_OUT"
  rm -f "$SRC_MD5"
  echo "Using the supplied $LOCI_OUT ($(wc -l < "$LOCI_OUT") loci); MHC loci excluded: $(wc -l < "$BASE/clump/mhc_excluded_loci.txt")"
else
  [ -s "$REPORT" ] || { echo "ERROR: $REPORT missing -- run 02 first" >&2; exit 1; }
  # Overlapping loci are merged (keeping the lowest-P index SNP) so one signal isn't fine-mapped twice.
  tail -n +2 "$REPORT" | sort -k1,1n -k4,4n | awk -v OFS='	' -v mhc="$BASE/clump/mhc_excluded_loci.txt" '
    BEGIN { printf "" > mhc }
    $1 == 6 && $4 <= 34000000 && $5 >= 25000000 { print > mhc; next }
    chr != "" && $1 == chr && $4 <= stop { if ($5 > stop) stop = $5; if ($3 + 0 < p + 0) p = $3; next }
    chr != "" { print ++n, chr, start, stop }
    { chr = $1; p = $3; start = $4; stop = $5 }
    END { if (chr != "") print ++n, chr, start, stop }' > "$LOCI_OUT"
  md5sum < "$REPORT" > "$SRC_MD5"
  echo "MHC loci excluded: $(wc -l < "$BASE/clump/mhc_excluded_loci.txt")"
fi

# Every chunk overlapping the locus window +-5 kb (run_ld_pipeline.sh pads narrow loci by 5 kb).
awk 'NR == FNR { n[$1]++; s[$1, n[$1]] = $3 * 1e6; e[$1, n[$1]] = $4 * 1e6; lab[$1, n[$1]] = $2; next }
  {
    line = sprintf("%03d", $1); lo = $3 - 5000; hi = $4 + 5000
    for (i = 1; i <= n[$2]; i++) if (s[$2, i] <= hi && e[$2, i] >= lo) line = line " " lab[$2, i]
    if (line == sprintf("%03d", $1)) print "WARNING: locus " $1 " overlaps no dosage chunk" > "/dev/stderr"
    print line
  }' "$CHUNKS" "$LOCI_OUT" > "$CHUNK_OUT"
rm -f "$CHUNKS"
echo "Wrote $CHUNK_OUT ($(wc -l < "$LOCI_OUT") loci)"
