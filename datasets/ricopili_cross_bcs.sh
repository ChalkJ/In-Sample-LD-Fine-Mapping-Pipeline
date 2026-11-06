#!/bin/bash
# Dataset config for the RICOPILI cross_bcs individual-level data, sourced via --dataset-config.
# To use another dataset, copy this file and rewrite these to match its layout (each echoes
# nothing if not found):
#   dataset_find_cohort_bed <cohort>        -> best-guess genotype .bed path (stage 01)
#   dataset_find_qc1_dir <cohort>           -> directory of dosage-chunk files (stage 03)
#   DATASET_CHUNK_NAME_REGEX                -> sed -E regex capturing "chrN_START_END" from a chunk filename
#   dataset_find_dosage_gz <cohort> <chunk> -> that chunk's .dosage.gz path (LD stage)

DATASET_BG_ROOT="/gpfs/work5/0/pgcdac/DWFV2CJb8Piv_0116_pgc_data/cross_bcs"

dataset_find_cohort_bed() {
  ls "$DATASET_BG_ROOT/$1/cobg_dir_genome_wide"/*.bg.bed 2>/dev/null || true
}

dataset_find_qc1_dir() {
  ls -d "$DATASET_BG_ROOT/$1/dasuqc1_"*/qc1 2>/dev/null | head -1 || true
}

DATASET_CHUNK_NAME_REGEX='.*\.(chr[0-9]+_[0-9]{3}_[0-9]{3})\.out\.dosage\.gz$'

dataset_find_dosage_gz() {
  ls "$DATASET_BG_ROOT/$1/dasuqc1_scb_$1_eur_sa-qc"*.hg38.ch.fl/qc1/"dos_scb_$1_eur_sa-qc"*.hg38.ch.fl."$2".out.dosage.gz 2>/dev/null | head -1 || true
}
