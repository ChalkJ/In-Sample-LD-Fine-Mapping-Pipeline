#!/bin/bash
# Per-chromosome clumps -> clump/loci_report.txt (CHR SNP P START STOP), where
# START/STOP span the index SNP and all its SP2 (clumped) SNPs.
# Usage: 02_make_loci_report.sh <phenotype> --sumstats-file=<filename>
set -euo pipefail

for arg in "$@"; do
  case "$arg" in
    --sumstats-file=*) SUMSTATS_FILE="${arg#*=}" ;;
    *) PHENO="$arg" ;;
  esac
done
BASE="${FINEMAP_ROOT:?set FINEMAP_ROOT}/${PHENO:?phenotype required}"
SUMSTATS="$BASE/${SUMSTATS_FILE:?--sumstats-file required}"
REPORT=$BASE/clump/loci_report.txt

echo -e "CHR\tSNP\tP\tSTART\tSTOP" > "$REPORT"
for CHR in $(seq 1 22); do
  CLUMP=$BASE/clump/chr${CHR}.clumps
  if [ ! -f "$CLUMP" ]; then
    # plink2 writes no .clumps when nothing passes --clump-p1; only warn if the log doesn't say so.
    grep -q "No significant --clump results" "$BASE/clump/chr${CHR}.log" 2>/dev/null \
      || echo "WARNING: $CLUMP missing -- check that chromosome's job log" >&2
    continue
  fi
  # BP lookup only from this chromosome, so an ID also present on another chromosome can't give a wrong position.
  gzip -dcf "$SUMSTATS" | awk -v OFS='\t' -v c="$CHR" '
    NR == FNR { k = $1; sub(/^[Cc][Hh][Rr]/, "", k); if (FNR > 1 && k == c) bp[$2] = $3; next }
    FNR == 1 || NF == 0 { next }
    {
      start = $2; stop = $2
      n = split($11, ids, ",")   # SP2 column
      for (i = 1; i <= n; i++) {
        if (ids[i] == "." || ids[i] == "NONE") continue
        if (!(ids[i] in bp)) { print "WARNING: no BP for SP2 SNP " ids[i] > "/dev/stderr"; continue }
        if (bp[ids[i]] < start) start = bp[ids[i]]
        if (bp[ids[i]] > stop)  stop  = bp[ids[i]]
      }
      print $1, $3, $4, start, stop
    }' - "$CLUMP" >> "$REPORT"
done
echo "Wrote $REPORT ($(( $(wc -l < "$REPORT") - 1 )) loci)"
