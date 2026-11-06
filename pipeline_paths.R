# On-disk layout for one phenotype, shared by run_finemapping.R and generate_reports.R.
get_pipeline_paths <- function(pheno) {
  root <- Sys.getenv("FINEMAP_ROOT")
  if (root == "") stop("Set FINEMAP_ROOT")
  d <- file.path(root, pheno)
  list(datadir = d,
       lddir = file.path(d, "output", "ld"),
       susiedir = file.path(d, "susie"),
       fmdir = file.path(d, "finemap"),
       sumstats = file.path(d, paste0("daner_", pheno, "_qc.gz")),
       finemapping_summary = file.path(d, paste0("finemapping_", pheno, "_summary.tsv")),
       resultsdir = file.path(d, "results"),
       plotsdir = file.path(d, "results", "plots"))
}
