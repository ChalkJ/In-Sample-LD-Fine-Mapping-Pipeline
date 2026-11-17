# Merges one locus's per-cohort LD matrices (make_dataset_ld.sh) into an Neff-weighted average,
# matching cohorts by SNP ID. Pairs no cohort measured are never set to 0 (that would mean
# "independent"): those SNPs are dropped and listed in <locus>.dropped.log.
# Usage: Rscript LDmerge_v2.R <locus> [METAL|NCP]
# Writes <locus>.ld (square, no header), .snp.log (SNP order), .samples.log, .dropped.log,
# .pairs.log (how many SNP pairs every contributing cohort measured)
suppressPackageStartupMessages(library(data.table))

args         <- commandArgs(trailingOnly = TRUE)
LOCUS        <- args[1]
neff.formula <- if (length(args) < 2) "METAL" else args[2]
if (is.na(LOCUS)) stop("usage: Rscript LDmerge_v2.R <locus> [METAL|NCP]")
if (!(neff.formula %in% c("METAL", "NCP"))) stop("Invalid option for sample size formula.")

ref_file <- paste0(LOCUS, ".ref")
if (!file.exists(ref_file)) stop("Effect allele reference file not found, check locus name.")
SNP <- fread(ref_file, header = FALSE)[[1]]
if (anyDuplicated(SNP)) {
  stop("Duplicate SNP IDs in ", ref_file, ": ", paste(head(unique(SNP[duplicated(SNP)]), 10), collapse = ", "))
}

matfiles <- Sys.glob(paste0("*_", LOCUS, ".vcor1.gz"))
if (length(matfiles) < 2) stop("Fewer than two correlation matrices found, check locus name.")
cohorts <- sub(paste0("_", LOCUS, "\\.vcor1\\.gz$"), "", matfiles)

# Effective sample size per cohort, from its .fam phenotype column
neff_of <- function(cohort) {
  fam  <- fread(paste0(cohort, "_", LOCUS, ".fam"), header = FALSE, na.strings = c("NA", "-9"))
  ntot <- nrow(fam) # Takes into account missing phenotypes if used to calculate R2
  ncas <- sum(fam[[6]] == 2, na.rm = TRUE)
  if (ncas == 0) ncas <- round(ntot / 2)
  if (neff.formula == "METAL") 4 / (1 / ncas + 1 / (ntot - ncas)) else ntot * (ncas / ntot) * (1 - ncas / ntot)
}

# Accumulate sum(w * r) and sum(w) over the cohorts that measured each pair
k <- length(SNP)
S <- matrix(0, k, k)
W <- matrix(0, k, k)
NC <- matrix(0L, k, k)  # number of cohorts that measured each pair
neffvec <- numeric(length(cohorts))
for (i in seq_along(cohorts)) {
  ids <- fread(paste0(cohorts[i], "_", LOCUS, ".vcor1.vars"), header = FALSE)[[1]]
  # gzip -dc rather than fread's own .gz support, which needs R.utils (not on Snellius)
  r   <- as.matrix(fread(cmd = paste("gzip -dc", shQuote(matfiles[i])), header = FALSE, na.strings = c("nan", "-nan", "NaN", "NA")))
  if (nrow(r) != length(ids) || ncol(r) != length(ids)) {
    stop(matfiles[i], " is ", nrow(r), "x", ncol(r), " but its .vars lists ", length(ids), " SNPs")
  }
  keep <- ids %in% SNP
  idx  <- match(ids[keep], SNP)
  r    <- r[keep, keep, drop = FALSE]
  ok   <- is.finite(r)
  r[!ok] <- 0
  neffvec[i] <- neff_of(cohorts[i])
  S[idx, idx] <- S[idx, idx] + neffvec[i] * r
  W[idx, idx] <- W[idx, idx] + neffvec[i] * ok
  NC[idx, idx] <- NC[idx, idx] + ok
}
rm(r, ok)

# Drop SNPs with no data in any cohort, then greedily drop the SNP with the
# most unmeasured pairs until every remaining pair was measured somewhere.
measured <- W > 0
keep     <- diag(measured)
dropped  <- data.table(SNP = SNP[!keep], reason = "absent or monomorphic in every cohort")
n_unmeasured <- rowSums(!measured[, keep, drop = FALSE])
while (any(n_unmeasured[keep] > 0)) {
  j <- which(keep)[which.max(n_unmeasured[keep])]
  keep[j] <- FALSE
  n_unmeasured <- n_unmeasured - !measured[, j]
  dropped <- rbind(dropped, data.table(SNP = SNP[j], reason = "LD with other SNPs not measured in any shared cohort"))
}
if (sum(keep) < 2) stop("Fewer than two SNPs left with measured LD at locus ", LOCUS)
if (nrow(dropped) > 0) cat(nrow(dropped), "of", k, "SNPs dropped for missing LD -- see", paste0(LOCUS, ".dropped.log"), "\n")

LDmatrix <- S[keep, keep, drop = FALSE] / W[keep, keep, drop = FALSE]
diag(LDmatrix) <- 1
rm(S, W, measured)
nc <- NC[keep, keep][upper.tri(diag(sum(keep)))]
rm(NC)
pairs <- data.table(locus = LOCUS, snps = sum(keep), cohorts = length(cohorts), pairs = length(nc),
                    pairs_all_cohorts = sum(nc == length(cohorts)), mean_cohorts_per_pair = round(mean(nc), 2))
cat(sprintf("%.1f%% of %d SNP pairs measured in all %d cohorts\n",
            100 * pairs$pairs_all_cohorts / pairs$pairs, pairs$pairs, pairs$cohorts))

fwrite(as.data.table(LDmatrix), paste0(LOCUS, ".ld"), sep = " ", col.names = FALSE)
writeLines(SNP[keep], paste0(LOCUS, ".snp.log"))
fwrite(dropped, paste0(LOCUS, ".dropped.log"), sep = "\t")
fwrite(data.table(file = matfiles, neff = round(neffvec, 1)), paste0(LOCUS, ".samples.log"), sep = "\t")
fwrite(pairs, paste0(LOCUS, ".pairs.log"), sep = "\t")
