#!/usr/bin/env Rscript
# Fine-mapping per locus with SuSiE and/or FINEMAP (finemap_config.R), plus an
# adaptive rerun at a higher L/k for loci that saturate the first pass.
# Writes finemapping_<pheno>_summary.tsv; exits 1 if any locus failed
# (listed in finemapping_<pheno>_failed_loci.txt).
# Usage: Rscript run_finemapping.R <pheno> [--finemap-config=<path>]
suppressPackageStartupMessages(library(data.table))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "pipeline_paths.R"))
args   <- commandArgs(trailingOnly = TRUE)
PHENO  <- args[!startsWith(args, "--")][1]
cfg    <- sub("^--finemap-config=", "", grep("^--finemap-config=", args, value = TRUE))
source(if (length(cfg)) cfg else file.path(script_dir, "finemap_config.R"))  # defines CONFIG

if (CONFIG$method == "none") quit(save = "no")
stopifnot(CONFIG$method %in% c("susie", "finemap", "both"))
RUN_SUSIE   <- CONFIG$method %in% c("susie", "both")
RUN_FINEMAP <- CONFIG$method %in% c("finemap", "both")
L1   <- CONFIG$max_causal_variants
L2   <- CONFIG$adaptive_rerun$max_causal_variants_rerun
SKIP <- isTRUE(CONFIG$skip_existing)
if (RUN_FINEMAP && file.access(CONFIG$finemap$binary, 1) != 0) {
  stop("finemap$binary in the config is blank or not executable (Snellius has no FINEMAP module).")
}
if (RUN_SUSIE) suppressPackageStartupMessages(library(susieR))

P <- get_pipeline_paths(PHENO)
dir.create(P$susiedir, showWarnings = FALSE)
dir.create(P$fmdir, showWarnings = FALSE)
loci <- sort(sub("\\.snp\\.log$", "", list.files(P$lddir, pattern = "^[0-9]{3,}\\.snp\\.log$")))
if (length(loci) == 0) stop("No loci in ", P$lddir)

sumstats <- fread(cmd = paste("gzip -dc", shQuote(P$sumstats)))  # not fread(<.gz>): that needs R.utils
sumstats[, zscore := log(OR) / SE]
# Missing/zero/negative OR or SE gives a non-finite z; susie_rss would silently treat it as z = 0.
cat("Dropping", sum(!is.finite(sumstats$zscore)), "SNPs with invalid OR/SE\n")
sumstats <- sumstats[is.finite(zscore)]
# Per-SNP effective N: 2 x Neff_half (sum of per-cohort Neff). 4/(1/Nca + 1/Nco) of the summed
# totals overstates N when cohorts differ in case:control ratio.
sumstats[, Neff := 2 * Neff_half]

failures <- character()
fail <- function(loc, why) { cat("[", loc, "] FAILED:", why, "\n"); failures <<- c(failures, paste0(loc, ": ", why)) }
ld_file   <- function(loc) file.path(P$lddir, paste0(loc, ".ld.gz"))
susie_rds <- function(loc, L) file.path(P$susiedir, sprintf("%s.susie_l%d.rds", loc, L))
fm_file   <- function(loc, ext) file.path(P$fmdir, loc, paste0(loc, ext))
# An output is reusable only if it's newer than the LD and sumstats it came from.
is_fresh  <- function(out, loc) SKIP && isTRUE(file.mtime(out) > max(file.mtime(c(ld_file(loc), P$sumstats))))
# FINEMAP uses the same file names for every k; <locus>.k records which k is on disk.
fm_k      <- function(loc) if (file.exists(fm_file(loc, ".k"))) as.integer(readLines(fm_file(loc, ".k"))) else NA
# FINEMAP's posterior Pr(k causal SNPs), read from the "Post-Pr" block of .log_sss (the "Prior" block has the same format).
fm_post_pr <- function(loc, k) {
  if (!file.exists(fm_file(loc, ".log_sss"))) return(NA_real_)
  log  <- readLines(fm_file(loc, ".log_sss"))
  post <- grep("Post-Pr\\(# of causal", log)
  if (!length(post)) return(NA_real_)
  as.numeric(sub(".*-> ", "", grep(sprintf("^\\s+%d -> ", k), log[post[1]:length(log)], value = TRUE)[1]))
}

# Per-locus N: median Neff of the locus SNPs (SNPs typed in fewer cohorts have smaller N).
N_LOC <- sapply(loci, function(loc) {
  snps <- readLines(file.path(P$lddir, paste0(loc, ".snp.log")))
  round(median(sumstats[SNP %in% snps, Neff]))
})

# LD + sumstats for a locus, aligned by SNP; a string (the reason) if unusable.
load_locus <- function(loc) {
  snps <- readLines(file.path(P$lddir, paste0(loc, ".snp.log")))
  LD <- tryCatch(as.matrix(fread(cmd = paste("gzip -dc", shQuote(ld_file(loc))), header = FALSE)), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(LD) || nrow(LD) != length(snps)) return("unreadable LD matrix, or it doesn't match snp.log")
  if (anyNA(LD)) return("LD matrix contains NA")
  dimnames(LD) <- list(snps, snps)
  ss <- sumstats[SNP %in% snps]
  ss <- ss[match(intersect(snps, ss$SNP), SNP)]
  if (nrow(ss) < 2) return("<2 SNPs shared between LD and sumstats")
  list(ss = ss, LD = LD[ss$SNP, ss$SNP])
}

run_susie <- function(loc, dat, L, max_iter = 100) {
  fit <- tryCatch(susie_rss(z = dat$ss$zscore, R = dat$LD, n = N_LOC[[loc]], L = L, max_iter = max_iter,
                            estimate_residual_variance = CONFIG$susie$estimate_residual_variance,
                            lambda = CONFIG$susie$lambda, n_purity = Inf),  # purity from the whole CS, not a random 100-SNP sample (susieR default)
                  error = function(e) { fail(loc, paste("SuSiE:", conditionMessage(e))); NULL })
  if (is.null(fit)) return(NULL)
  fit$snp_ids  <- fit$snp <- dat$ss$SNP
  fit$position <- dat$ss$BP
  fit$chr      <- dat$ss$CHR[1]
  saveRDS(fit, susie_rds(loc, L))
  cat(sprintf("[ %s ] SuSiE L=%d: %d CS, max PIP %.3f, converged %s\n", loc, L, length(fit$sets$cs), max(fit$pip), fit$converged))
  fit
}

write_finemap_inputs <- function(loc, dat) {
  dir.create(file.path(P$fmdir, loc), showWarnings = FALSE)
  frq <- dat$ss[[grep("^FRQ_A_", names(dat$ss))[1]]]
  fwrite(data.table(rsid = dat$ss$SNP, chromosome = dat$ss$CHR, position = dat$ss$BP,
                    allele1 = dat$ss$A1, allele2 = dat$ss$A2, maf = pmin(frq, 1 - frq),
                    beta = log(dat$ss$OR), se = dat$ss$SE), fm_file(loc, ".z"), sep = " ")
  fwrite(as.data.table(dat$LD), fm_file(loc, ".ld"), sep = " ", col.names = FALSE)
}

# One FINEMAP --sss batch for all loci at k. Old .cred* files are cleared first (FINEMAP writes one
# per number of causal SNPs, so stale ones from another k would sit alongside the new ones).
run_finemap <- function(locs, k) {
  if (length(locs) == 0) return()
  for (loc in locs) unlink(c(Sys.glob(paste0(fm_file(loc, ".cred"), "*")), fm_file(loc, ".k")))
  master <- file.path(P$fmdir, paste0("master_k", k))
  fwrite(data.table(z = fm_file(locs, ".z"), ld = fm_file(locs, ".ld"), snp = fm_file(locs, ".snp"),
                    config = fm_file(locs, ".config"), cred = fm_file(locs, ".cred"),
                    log = fm_file(locs, ".log"), n_samples = N_LOC[locs]), master, sep = ";")
  status <- system(sprintf("%s --sss --in-files %s --n-causal-snps %d --log", CONFIG$finemap$binary, master, k))
  if (status != 0) for (loc in locs) fail(loc, sprintf("FINEMAP k=%d exited with %d", k, status))
  else for (loc in locs) writeLines(as.character(k), fm_file(loc, ".k"))
  invisible()
}

# ── First pass ──
ok <- character()
fm_todo <- character()
for (loc in loci) {
  need_susie   <- RUN_SUSIE && !is_fresh(susie_rds(loc, L1), loc)
  need_finemap <- RUN_FINEMAP && !is_fresh(fm_file(loc, ".snp"), loc)
  if (need_susie || need_finemap) {
    dat <- load_locus(loc)
    if (is.character(dat)) { fail(loc, dat); next }
    if (need_susie) run_susie(loc, dat, L1)
    if (need_finemap) { write_finemap_inputs(loc, dat); fm_todo <- c(fm_todo, loc) }
  }
  ok <- c(ok, loc)
}
if (RUN_FINEMAP) run_finemap(fm_todo, L1)

# ── Adaptive rerun: loci that saturate L1 (SuSiE unconverged with L1 sets, or FINEMAP Pr(k = L1) high) ──
saturated <- character()
if (isTRUE(CONFIG$adaptive_rerun$enabled)) {
  for (loc in ok) {
    sat <- FALSE
    if (RUN_SUSIE && file.exists(susie_rds(loc, L1))) {
      fit <- readRDS(susie_rds(loc, L1))
      sat <- !fit$converged && length(fit$sets$cs) >= L1
    }
    if (RUN_FINEMAP) {   # files already from an L2 rerun count as saturated
      sat <- sat || isTRUE(fm_k(loc) == L2) || isTRUE(fm_post_pr(loc, L1) > CONFIG$adaptive_rerun$k_posterior_threshold)
    }
    if (sat) saturated <- c(saturated, loc)
  }
  cat(length(saturated), "saturated loci, rerunning at L/k =", L2, "\n")
  for (loc in saturated) {
    if (!RUN_SUSIE || is_fresh(susie_rds(loc, L2), loc)) next
    dat <- load_locus(loc)
    if (is.character(dat)) { fail(loc, dat); next }
    fit <- run_susie(loc, dat, L2)
    # Still unconverged but below the ceiling: more iterations.
    if (!is.null(fit) && !fit$converged && length(fit$sets$cs) < L2) {
      run_susie(loc, dat, L2, CONFIG$adaptive_rerun$rerun_max_iter)
    }
  }
  if (RUN_FINEMAP) run_finemap(Filter(function(l) !(isTRUE(fm_k(l) == L2) && is_fresh(fm_file(l, ".snp"), l)), saturated), L2)
}

# ── Summary ──
summary_row <- function(loc) {
  L   <- if (loc %in% saturated && file.exists(susie_rds(loc, L2))) L2 else L1
  row <- data.table(locus = loc, n_samples = N_LOC[[loc]], s_L = NA_integer_, s_n_cs = NA_integer_,
                    s_max_pip = NA_real_, s_top_snp = NA_character_, s_converged = NA, s_sigma2 = NA_real_,
                    s_cs_sizes = "", s_cs_lbf = "", s_cs_purity = "",
                    f_n_cred = NA_integer_, f_max_pip = NA_real_, f_top_snp = NA_character_,
                    f_exp_k = NA_real_, f_pr_k5 = NA_real_, f_best_prob = NA_real_)
  if (RUN_SUSIE && file.exists(susie_rds(loc, L))) {
    fit <- readRDS(susie_rds(loc, L))
    cs  <- fit$sets$cs
    # Credible sets are ordered by purity; cs_index maps each back to its effect row in lbf_variable.
    lbf <- vapply(seq_along(cs), function(i) round(max(fit$lbf_variable[fit$sets$cs_index[i], cs[[i]]]), 2), 0)
    row[, `:=`(s_L = L, s_n_cs = length(cs), s_max_pip = round(max(fit$pip), 4), s_top_snp = fit$snp[which.max(fit$pip)],
               s_converged = fit$converged, s_sigma2 = round(fit$sigma2, 4),
               s_cs_sizes = paste(lengths(cs), collapse = ","), s_cs_lbf = paste(lbf, collapse = ","),
               s_cs_purity = if (length(cs)) paste(round(fit$sets$purity[, "min.abs.corr"], 3), collapse = ",") else "")]
  }
  if (RUN_FINEMAP && file.exists(fm_file(loc, ".snp"))) {
    snp <- fread(fm_file(loc, ".snp"))
    log <- if (file.exists(fm_file(loc, ".log_sss"))) readLines(fm_file(loc, ".log_sss")) else character()
    conf <- if (file.exists(fm_file(loc, ".config"))) fread(fm_file(loc, ".config")) else NULL
    row[, `:=`(f_n_cred = length(Sys.glob(paste0(fm_file(loc, ".cred"), "[0-9]*"))),
               f_max_pip = round(max(snp$prob), 4), f_top_snp = snp$rsid[which.max(snp$prob)],
               f_exp_k = round(as.numeric(sub(".*:\\s*", "", grep("Post-expected", log, value = TRUE)[1])), 2),
               f_pr_k5 = round(fm_post_pr(loc, L1), 4),
               f_best_prob = if (!is.null(conf) && nrow(conf)) round(conf$prob[1], 4) else NA_real_)]
  }
  row
}
summary_dt <- rbindlist(lapply(loci, summary_row))
print(summary_dt[, .(locus, s_L, s_n_cs, s_max_pip, s_top_snp, f_max_pip, f_top_snp)])
fwrite(summary_dt, P$finemapping_summary, sep = "\t")

fail_file <- file.path(P$datadir, paste0("finemapping_", PHENO, "_failed_loci.txt"))
unlink(fail_file)
if (length(failures)) {
  writeLines(failures, fail_file)
  cat(length(failures), "failure(s), listed in", fail_file, "\n")
  quit(save = "no", status = 1)
}
