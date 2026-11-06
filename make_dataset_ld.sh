#!/bin/bash
# One cohort, one locus: dosage chunk(s) -> square signed LD matrix (r) from dosages.
# Usage: make_dataset_ld.sh <cohort> <locus> <plink2> <dataset_config> <chunk> [<chunk> ...]
# Reads <locus>.snplist/.ref/.bp (from run_ld_pipeline.sh). Writes, on success:
#   <cohort>_<locus>.vcor1.gz (matrix), .vcor1.vars (row/col SNP IDs), .fam (for Neff weights)
# Exits 0 with no output when the cohort is skipped (the WARNING says why).
cohort=$1; locus=$2; PLINK2=$3
source "$4"
shift 4
chunks=("$@")
out="${cohort}_${locus}"

skip() {
  echo "  WARNING: skipping $cohort at locus $locus: $1"
  rm -f "${out}"_c* "${out}".*
  exit 0
}

# 1. Import every overlapping chunk (dosages kept). If one is missing, skip the
#    cohort: a partial locus would look like missing LD to LDmerge_v2.R.
parts=()
for i in "${!chunks[@]}"; do
  gz=$(dataset_find_dosage_gz "$cohort" "${chunks[$i]}")
  base="${gz%.dosage.gz}.dosage"
  [ -n "$gz" ] && [ -f "$base.fam" ] && [ -f "$base.map" ] || skip "no dosage/.fam/.map for chunk ${chunks[$i]}"
  $PLINK2 --import-dosage "$gz" --fam "$base.fam" --map "$base.map" \
    --memory 4000 --threads 1 --make-pgen --out "${out}_c$i"
  [ -f "${out}_c$i.pgen" ] || skip "import of chunk ${chunks[$i]} failed"
  parts+=("${out}_c$i")
done
src=${parts[0]}
if [ "${#parts[@]}" -gt 1 ]; then
  printf '%s\n' "${parts[@]}" > "${out}_cmerge.txt"
  $PLINK2 --pmerge-list "${out}_cmerge.txt" pfile --memory 4000 --threads 1 --make-pgen --out "${out}_cm"
  [ -f "${out}_cm.pgen" ] || skip "chunk merge failed"
  src="${out}_cm"
fi

# 2. GWAS SNPs only; REF forced to GWAS A2 so ALT = A1 (the dosage files' REF/ALT don't follow A1/A2).
#    --rm-dup: adjacent chunks overlap, so a variant can appear twice.
$PLINK2 --pfile "$src" --extract "$locus.snplist" --ref-allele force "$locus.ref" \
  --rm-dup force-first --memory 4000 --threads 1 --make-pgen --out "$out"
rm -f "${out}"_c*
[ -f "$out.pgen" ] || skip "no variants left after filtering"

# 3. PLINK only warns when the GWAS allele isn't one of a variant's alleles, leaving its
#    orientation (and the sign of r) unknown, so exclude any variant without REF=A2, ALT=A1.
awk 'NR == FNR { a1[$1] = $3; a2[$1] = $4; next } !/^#/ && ($4 != a2[$3] || $5 != a1[$3]) { print $3 }' \
  "$locus.bp" "$out.pvar" > "$out.mismatch"
nvars=$(( $(grep -vc '^#' "$out.pvar") - $(wc -l < "$out.mismatch") ))
exclude=()
if [ -s "$out.mismatch" ]; then
  echo "  $cohort: excluding $(wc -l < "$out.mismatch") variant(s) with alleles not matching GWAS A1/A2"
  exclude=(--exclude "$out.mismatch")
fi
[ "$nvars" -ge 2 ] || skip "fewer than 2 variants"

# 4. Genome-build check: sumstats BP must match the dosage positions; if >5% differ the builds differ.
read -r shared moved < <(awk 'NR == FNR { bp[$1] = $2; next } !/^#/ && ($3 in bp) { n++; if (bp[$3] != $2) m++ } END { print n + 0, m + 0 }' \
  "$locus.bp" "$out.pvar")
if [ $(( moved * 20 )) -gt "$shared" ]; then
  echo "  ERROR: $moved/$shared SNPs at different positions in $cohort's dosages vs sumstats -- genome build mismatch?"
  rm -f "${out}".*
  exit 1
fi

# 5. Square r from dosages; 'ref-based' signs r by REF (= A2) in every cohort, consistent with the
#    GWAS z-scores. Monomorphic SNPs give nan (missing, not 0). Needs plink2 from Jan 2024 or later.
$PLINK2 --pfile "$out" "${exclude[@]}" --r-unphased square ref-based \
  --memory 4000 --threads 1 --out "$out"
if [ ! -f "$out.unphased.vcor1.vars" ]; then
  echo "  ERROR: plink2 --r-unphased wrote no matrix for $cohort (needs a plink2 build from Jan 2024+; see $out.log)"
  exit 1
fi
$PLINK2 --pfile "$out" --make-just-fam --memory 4000 --threads 1 --out "$out"
mv "$out.unphased.vcor1.vars" "$out.vcor1.vars"
gzip -c "$out.unphased.vcor1" > "$out.vcor1.gz"
rm -f "$out".{pgen,pvar,psam,log,mismatch} "$out.unphased.vcor1"
echo "  $cohort: $nvars x $nvars LD done"
