# Makes each merged LD matrix positive semidefinite (PSD), which SuSiE/FINEMAP assume but don't check.
# Averaging each SNP pair over a different set of cohorts (LDmerge_v2.R) can give negative eigenvalues.
# Fix: eigenvalue clipping -- negative eigenvalues set to 0, R rebuilt, diagonal rescaled to 1.
# Usage: Rscript regularise_ld.R <locus.ld.gz | ld_dir> [...]
# The unregularised matrix is kept as <locus>.ld_raw.gz and read from there; loci with a .psd.log are skipped.
# Writes <locus>.psd.log: smallest eigenvalue before/after and how much r changed.
suppressPackageStartupMessages(library(data.table))

paths <- commandArgs(trailingOnly = TRUE)
# Also list .ld_raw.gz, so a locus whose run was killed after the rename isn't missed.
files <- unique(sub("\\.ld_raw\\.gz$", ".ld.gz", unlist(lapply(paths, function(p)
  if (dir.exists(p)) list.files(p, "^[0-9]+\\.ld(_raw)?\\.gz$", full.names = TRUE) else p))))
if (!length(files)) stop("no <locus>.ld.gz files given")

for (f in files) {
  raw <- sub("\\.ld\\.gz$", ".ld_raw.gz", f)
  if (file.exists(raw) && file.exists(sub("\\.ld\\.gz$", ".psd.log", f))) next  # done (psd.log is written last)
  if (!file.exists(raw)) file.rename(f, raw)
  R <- as.matrix(fread(cmd = paste("gzip -dc", shQuote(raw)), header = FALSE))
  e <- eigen(R, symmetric = TRUE)
  R2 <- cov2cor(e$vectors %*% (pmax(e$values, 0) * t(e$vectors)))  # clipping only raises the diagonal, so cov2cor is safe
  R2 <- (R2 + t(R2)) / 2
  d <- abs(R2 - R)
  log <- data.table(locus = sub("\\.ld\\.gz$", "", basename(f)), snps = nrow(R),
                    min_eigen_before = min(e$values), n_negative = sum(e$values < -1e-8),
                    min_eigen_after = min(eigen(R2, symmetric = TRUE, only.values = TRUE)$values),
                    max_abs_change_r = max(d), mean_abs_change_r = mean(d))
  rm(e, d)
  tmp <- sub("\\.ld\\.gz$", ".tmp.gz", f)
  fwrite(as.data.table(R2), tmp, sep = " ", col.names = FALSE)
  file.rename(tmp, f)
  fwrite(log, sub("\\.ld\\.gz$", ".psd.log", f), sep = "\t")
  message(sprintf("%s: min eigenvalue %.3g -> %.3g, max |change in r| %.3g", f, log$min_eigen_before, log$min_eigen_after, log$max_abs_change_r))
}
