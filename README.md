# In-Sample LD & Fine-Mapping Pipeline

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)

A SLURM pipeline that takes whole-genome GWAS summary statistics through QC,
clumping and locus definition, builds in-sample LD matrices from
individual-level dosages, fine-maps each locus with SuSiE and/or FINEMAP, and
writes a per-SNP results table, summary statistics and locus plots.

Built for the PGC SCZ vs BD case-case GWAS fine-mapping project. Gene
annotation (VEP) is a separate, later step and not part of this pipeline.

## Quick start

```bash
export FINEMAP_ROOT=/path/to/your/finemapping
bash submit_full_pipeline.sh my_pheno --sumstats-file=my_pheno_gwas.gz
squeue -u $USER
```

`my_pheno` is just a subdirectory name under `$FINEMAP_ROOT`. Optional flags:
`--dedup=off`, `--hetpva-cutoff=<value>|off`, `--ref-cohort=<cohort>`,
`--dataset-config=<path>`, `--finemap-config=<path>`.

## Inputs (under `$FINEMAP_ROOT/<pheno>/`)

- **One whole-genome sumstats file** (plain or gzipped), daner format,
  tab-separated, with `CHR SNP BP A1 A2` as the first five columns:
  `CHR SNP BP A1 A2 FRQ_A_x FRQ_U_x INFO OR SE P ngt Direction HetISqt HetDf HetPVa Nca Nco Neff_half`.
  A1 is the effect allele. CHR may be `1` or `chr1`; autosomes only.
- **`EUR_cohorts.txt`**: one cohort name per line, matching the
  individual-level dataset (see `datasets/ricopili_cross_bcs.sh`). These
  cohorts must be the ones in the meta-analysis, since the LD is treated as
  in-sample.

Software: plink2 (a build from January 2024 or later, for `--r-unphased`) at
`$FINEMAP_ROOT/plink/plink2/plink2`; plink1.9 at
`$FINEMAP_ROOT/plink/plink1.9/plink` (stage 01's cohort merge only); R with
`data.table`, `susieR` and `ggplot2`; a FINEMAP binary if `method` includes FINEMAP.

## Stages

| Stage | Script | What it does |
|---|---|---|
| QC | `qc_filter_sumstats.sh` → `.R` | Drops truncated rows, duplicated SNP IDs and HetPVa < 0.05 (missing HetPVa kept), dedups CHR:BP keeping the lowest P, writes `daner_<pheno>_qc.gz` and `qc_sumstats_report.txt`. |
| 00 | `00_make_snplists.sh` | SNP list from the raw sumstats, for stage 01. |
| 01 | `01_extract_merge_clump.sh` | Array over chr 1–22: extracts GWAS SNPs from each cohort's best-guess genotypes, merges cohorts (plink1.9), clumps the **raw** sumstats (p1 5e-8, p2 1e-4, r² 0.1, 3 Mb). |
| 02 | `02_make_loci_report.sh` | Locus bounds = index SNP plus its clumped SNPs → `clump/loci_report.txt`. |
| 03 | `03_make_chunk_lookup.sh` | Drops MHC loci (chr6:25–34 Mb, listed in `clump/mhc_excluded_loci.txt`), merges overlapping loci, numbers them (`loci_input.txt`) and lists every dosage chunk each overlaps (`chunk_lookup.txt`). |
| 04 | `04_finalize_loci_and_launch_ld.sh` | Runs 02 and 03, submits the LD array (one task per locus) and 05. |
| LD | `run_ld_pipeline.sh` → `make_dataset_ld.sh`, `LDmerge_v2.R` | Per cohort: imports the locus's dosage chunks, sets REF to GWAS A2, excludes variants whose alleles don't match the GWAS, checks positions match the sumstats (genome build), computes square signed r from dosages (`plink2 --r-unphased square ref-based`). Merges cohorts by SNP ID with Neff weights; SNPs whose LD wasn't measured are dropped (`<locus>.dropped.log`), never set to 0. The merged matrix is made PSD by eigenvalue clipping (`regularise_ld.R`; before/after in `<locus>.psd.log`, unregularised matrix kept as `<locus>.ld_raw.gz`). |
| 05 | `05_run_finemapping.sh` → `run_finemapping.R` | SuSiE and/or FINEMAP per locus (`finemap_config.R`), N per locus = median of 2 × `Neff_half`, adaptive rerun at L/k = 10 for saturated loci. Writes `finemapping_<pheno>_summary.tsv`; failed loci go to `finemapping_<pheno>_failed_loci.txt` and the job exits non-zero (reports still run). |
| 06 | `06_generate_reports.sh` → `generate_reports.R` | `results/all_snps_<pheno>.tsv` (sumstats + PIP + credible set per SNP), `results/summary_stats_<pheno>.tsv`, and per-locus PIP scatter and LD heatmap PNGs. |

**Reruns are safe:** each stage skips work whose output is complete and
newer than (or recorded as built from) its current inputs, and redoes it
otherwise. Outputs are written under temporary names and renamed when
complete. Delete an output to force that step to rerun. Stage 03 never
overwrites existing `loci_input.txt`/`chunk_lookup.txt` (they may be hand
edited), but stops with an error if the clump report has changed since they
were built. To use your own locus list, put it in place as `loci_input.txt`
(`id chr start stop`, tab-separated, no header) and delete `chunk_lookup.txt`:
03 then drops any MHC loci and builds the chunk lookup, keeping your numbering.

## Outputs (under `$FINEMAP_ROOT/<pheno>/`)

```
daner_<pheno>_qc.gz, qc_sumstats_report.txt       QC
clump/chr<N>.clumps, clump/loci_report.txt        01, 02
loci_input.txt, chunk_lookup.txt                  03
output/ld/<locus>.{ld.gz,ld_raw.gz,snp.log,samples.log,dropped.log,pairs.log,psd.log,region}   LD (matrix rows/cols in snp.log order)
susie/<locus>.susie_l<L>.rds                      05
finemap/<locus>/<locus>.{z,ld,snp,config,cred*,log_sss,k}          05 (.k = FINEMAP k on disk)
finemapping_<pheno>_summary.tsv                   05
results/all_snps_<pheno>.tsv, results/summary_stats_<pheno>.tsv, results/plots/   06
logs/                                             all SLURM logs
```

## Notes

- **Submitting a single stage by hand:** SLURM runs a copy of the script, so
  scripts find the repo via `PIPELINE_DIR`. `submit_full_pipeline.sh` sets
  it; otherwise run `export PIPELINE_DIR=/path/to/this/repo` first.
- **Another genotype dataset:** copy `datasets/ricopili_cross_bcs.sh`,
  rewrite its three functions and regex, and pass `--dataset-config=<path>`.
- **`loci_input.txt` locus numbers stay unpadded** (`1`, not `001`): bash
  reads `008` as octal.
- **Truncated rows:** without `fill=TRUE`, `fread` silently stops reading a
  whole-genome file at the first truncated row (a 7.2M-row test file came
  back with 2.7M rows). The QC stage reads with `fill=TRUE` and drops such
  rows. The source sumstats on the RDS were checked and have none.

## Citation

Please cite via [`CITATION.cff`](CITATION.cff), or the archived version:
[![DOI](https://zenodo.org/badge/1347179228.svg)](https://doi.org/10.5281/zenodo.22112840)

## License

Apache License 2.0, see [`LICENSE`](LICENSE).
