# Reports whether each merged LD matrix is positive semidefinite (PSD): the smallest eigenvalue
# per locus. SuSiE/FINEMAP assume PSD but don't check (susie_rss only does with check_input = TRUE).
# Usage: Rscript check_ld_psd.R <ld_dir> [<ld_dir> ...] > ld_psd.tsv   (summary goes to stderr)
suppressPackageStartupMessages(library(data.table))

files <- unlist(lapply(commandArgs(trailingOnly = TRUE), list.files, pattern = "\\.ld\\.gz$", full.names = TRUE))
if (!length(files)) stop("no .ld.gz files found")

res <- rbindlist(lapply(files, function(f) {
  message(f)
  R <-as.matrix(fread(cmd = paste("gzip -dc", shQuote(f)), header = FALSE))
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  data.table(file = f, snps = nrow(R), min_eigen = min(ev), n_negative = sum(ev < -1e-8),
             max_asym = max(abs(R - t(R))))
}))
fwrite(res, sep = "\t")  # to stdout

message(sprintf("%d matrices; min eigenvalue %.3g (median per-locus min %.3g)", nrow(res), min(res$min_eigen), median(res$min_eigen)))
for (tol in c(-1e-8, -1e-4, -1e-2, -0.1)) message(sprintf("  loci with min eigenvalue < %g: %d", tol, sum(res$min_eigen < tol)))
message(sprintf("max asymmetry |R - t(R)|: %.3g", max(res$max_asym)))
