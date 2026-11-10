#!/usr/bin/env Rscript
# Reports from whatever SuSiE/FINEMAP output is on disk: results/all_snps_<pheno>.tsv
# (sumstats + PIP + credible set per SNP), results/summary_stats_<pheno>.tsv, and per-locus
# PIP scatter + LD heatmap PNGs in results/plots/.
# Usage: Rscript generate_reports.R <pheno>
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "pipeline_paths.R"))
PHENO <- commandArgs(trailingOnly = TRUE)[1]
P <- get_pipeline_paths(PHENO)
dir.create(P$plotsdir, showWarnings = FALSE, recursive = TRUE)

loci <- sort(sub("\\.snp\\.log$", "", list.files(P$lddir, pattern = "^[0-9]{3,}\\.snp\\.log$")))
loci_input <- fread(file.path(P$datadir, "loci_input.txt"), col.names = c("id", "chr", "start", "end"))
sumstats <- fread(cmd = paste("gzip -dc", shQuote(P$sumstats)))  # not fread(<.gz>): that needs R.utils
sumstats[, zscore := log(OR) / SE]
locus_summary <- if (file.exists(P$finemapping_summary)) fread(P$finemapping_summary, colClasses = list(character = "locus"))

# SuSiE: use the L that run_finemapping.R's summary says it used (an older run may have left a higher-L file).
susie_file <- function(loc) {
  L <- if (!is.null(locus_summary)) locus_summary[locus == loc, s_L] else NA
  f <- file.path(P$susiedir, sprintf("%s.susie_l%s.rds", loc, L))
  if (length(L) && !is.na(L) && file.exists(f)) f else NA_character_
}

# FINEMAP: each .credK is the hypothesis of exactly K causal SNPs; use the one with the highest
# posterior probability (last number on its first line), not the highest K.
finemap_cs <- function(loc) {
  best <- NULL; best_pr <- -1
  for (f in Sys.glob(file.path(P$fmdir, loc, paste0(loc, ".cred[0-9]*")))) {
    pr <- suppressWarnings(as.numeric(sub(".*\\s", "", readLines(f, n = 1))))
    if (!is.na(pr) && pr > best_pr) { best <- f; best_pr <- pr }
  }
  if (is.null(best)) return(integer())
  cred <- fread(best, skip = "index")
  cs <- integer()
  cols <- grep("^cred[0-9]+$", names(cred), value = TRUE)
  for (i in seq_along(cols)) {
    ids <- cred[[cols[i]]]
    cs[ids[!is.na(ids) & ids != ""]] <- i
  }
  cs
}

snp_table <- function(loc) {
  snps <- readLines(file.path(P$lddir, paste0(loc, ".snp.log")))
  ss <- sumstats[SNP %in% snps]
  ss <- ss[match(intersect(snps, ss$SNP), SNP)]
  dt <- data.table(locus = loc, CHR = ss$CHR, SNP = ss$SNP, BP = ss$BP, A1 = ss$A1, A2 = ss$A2,
                   OR = ss$OR, SE = ss$SE, P = ss$P, FRQ_A = ss[[grep("^FRQ_A_", names(ss))[1]]],
                   FRQ_U = ss[[grep("^FRQ_U_", names(ss))[1]]], zscore = ss$zscore,
                   susie_pip = NA_real_, susie_cs = NA_integer_, finemap_pip = NA_real_, finemap_cs = NA_integer_)
  f <- susie_file(loc)
  if (!is.na(f)) {
    fit <- readRDS(f)
    cs <- setNames(rep(NA_integer_, length(fit$snp_ids)), fit$snp_ids)
    for (i in seq_along(fit$sets$cs)) cs[fit$snp_ids[fit$sets$cs[[i]]]] <- i
    dt[, `:=`(susie_pip = setNames(fit$pip, fit$snp_ids)[SNP], susie_cs = unname(cs[SNP]))]
  }
  fm <- file.path(P$fmdir, loc, paste0(loc, ".snp"))
  if (file.exists(fm)) {
    snp <- fread(fm)
    dt[, `:=`(finemap_pip = setNames(snp$prob, snp$rsid)[SNP], finemap_cs = unname(finemap_cs(loc)[SNP]))]
  }
  dt
}

# Plots are redrawn when older than their inputs, and drawn to .tmp then renamed so a crash
# never leaves a broken PNG that looks finished.
needs_plot <- function(png, inputs) {
  inputs <- inputs[!is.na(inputs) & file.exists(inputs)]
  !file.exists(png) || (length(inputs) && file.mtime(png) < max(file.mtime(inputs)))
}
save_png <- function(png, draw) {
  tmp <- paste0(png, ".tmp.png")
  draw(tmp)
  file.rename(tmp, png)
}

pip_scatter <- function(dt, method, loc, chr) {
  png <- file.path(P$plotsdir, sprintf("%s_%s_scatter.png", loc, tolower(method)))
  inputs <- c(susie_file(loc), file.path(P$fmdir, loc, paste0(loc, ".snp")), P$sumstats)
  if (!needs_plot(png, inputs)) return()
  d <- data.table(BP = dt$BP, logp = -log10(dt$P), PIP = dt[[paste0(tolower(method), "_pip")]],
                  in_cs = !is.na(dt[[paste0(tolower(method), "_cs")]]))
  d[is.na(PIP), PIP := 0]
  p <- ggplot(d, aes(BP, logp)) +
    geom_point(data = d[!(in_cs)], aes(size = PIP), colour = "grey70", alpha = 0.5) +
    geom_point(data = d[(in_cs)], aes(colour = PIP, size = PIP)) +
    scale_colour_gradient(low = "#5D3A9B", high = "#E66100", limits = c(0, 1)) +
    scale_size_continuous(range = c(0.5, 5), limits = c(0, 1), guide = "none") +
    labs(x = "Position", y = expression(-log[10](italic(p))), title = sprintf("%s: locus %s, chr%s", method, loc, chr)) +
    theme_bw()
  save_png(png, function(f) ggsave(f, p, width = 8, height = 4.5, dpi = 150))
}

ld_heatmap <- function(loc) {
  png <- file.path(P$plotsdir, paste0(loc, "_ld_heatmap.png"))
  ld  <- file.path(P$lddir, paste0(loc, ".ld.gz"))
  if (!needs_plot(png, ld)) return()
  LD <- as.matrix(fread(cmd = paste("gzip -dc", shQuote(ld)), header = FALSE))
  pal <- colorRampPalette(c("#313695", "#74add1", "#ffffbf", "#f46d43", "#a50026"))(256)
  save_png(png, function(f) {
    grDevices::png(f, width = 900, height = 800, res = 120)
    on.exit(dev.off())
    image(seq_len(nrow(LD)), seq_len(nrow(LD)), LD, col = pal, zlim = c(-1, 1), axes = FALSE,
          useRaster = TRUE, main = sprintf("LD r, locus %s (%d SNPs)", loc, nrow(LD)))
  })
}

rows <- list()
for (loc in loci) {
  dt  <- rows[[loc]] <- snp_table(loc)
  chr <- loci_input[id == as.integer(loc), chr]
  cat("[", loc, "]", nrow(dt), "SNPs\n")
  if (any(!is.na(dt$susie_pip)))   pip_scatter(dt, "SuSiE", loc, chr)
  if (any(!is.na(dt$finemap_pip))) pip_scatter(dt, "FINEMAP", loc, chr)
  ld_heatmap(loc)
}
all_snps <- rbindlist(rows)
fwrite(all_snps, file.path(P$resultsdir, paste0("all_snps_", PHENO, ".tsv")), sep = "\t")

# Genome-wide rollup: max-PIP stats from the locus summary, CS stats from actual CS membership.
s <- list(n_loci = length(loci))
for (method in c("susie", "finemap")) {
  if (!is.null(locus_summary)) {
    x <- na.omit(locus_summary[[if (method == "susie") "s_max_pip" else "f_max_pip"]])
    s[[paste0("n_loci_with_", method)]]    <- length(x)
    s[[paste0("mean_max_pip_", method)]]   <- if (length(x)) round(mean(x), 4) else NA
    s[[paste0("median_max_pip_", method)]] <- if (length(x)) round(median(x), 4) else NA
  }
  cs <- all_snps[!is.na(get(paste0(method, "_cs"))), .(locus, cs = get(paste0(method, "_cs")))]
  s[[paste0("mean_cs_size_", method)]]   <- if (nrow(cs)) round(mean(cs[, .N, by = .(locus, cs)]$N), 2) else NA
  s[[paste0("mean_n_cs_", method)]]      <- if (nrow(cs)) round(mean(cs[, uniqueN(cs), by = locus]$V1), 2) else 0
  s[[paste0("n_loci_zero_cs_", method)]] <- length(loci) - uniqueN(cs$locus)
}
fwrite(as.data.table(s), file.path(P$resultsdir, paste0("summary_stats_", PHENO, ".tsv")), sep = "\t")
print(as.data.table(s))
