#!/usr/bin/env Rscript
# Sumstats QC -> $FINEMAP_ROOT/<pheno>/daner_<pheno>_qc.gz (+ qc_sumstats_report.txt).
#   - drops truncated rows, rows with duplicated SNP IDs, and HetPVa < cutoff
#     (missing HetPVa is kept: the test was never run for that SNP)
#   - dedups CHR:BP keeping the lowest P (--dedup=off to skip)
#   - writes CHR as 1-22 ("chr1" -> 1)
# Usage: Rscript qc_filter_sumstats.R <pheno> --sumstats-file=<file> [--dedup=off] [--hetpva-cutoff=<value>|off]
suppressPackageStartupMessages(library(data.table))

args  <- commandArgs(trailingOnly = TRUE)
PHENO <- args[1]
opt   <- function(name, default) {
  hit <- sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(hit)) tail(hit, 1) else default
}
DEDUP_ON   <- opt("dedup", "on") != "off"
HETPVA_RAW <- opt("hetpva-cutoff", "0.05")
HETPVA_ON  <- HETPVA_RAW != "off"
CUTOFF     <- if (HETPVA_ON) as.numeric(HETPVA_RAW) else NA
if (is.na(PHENO) || opt("sumstats-file", "") == "" || (HETPVA_ON && is.na(CUTOFF))) {
  stop("usage: Rscript qc_filter_sumstats.R <pheno> --sumstats-file=<file> [--dedup=off] [--hetpva-cutoff=<value>|off]")
}

BASE    <- file.path(Sys.getenv("FINEMAP_ROOT"), PHENO)
IN_FILE <- file.path(BASE, opt("sumstats-file", ""))
OUT_GZ  <- file.path(BASE, paste0("daner_", PHENO, "_qc.gz"))
REPORT  <- file.path(BASE, "qc_sumstats_report.txt")
if (!file.exists(IN_FILE)) stop("Sumstats file not found: ", IN_FILE)

# Skip if OUT_GZ is complete (gzip -t) and was built from this input with these settings.
SETTINGS <- paste0(OUT_GZ, ".settings")
sig <- paste(normalizePath(IN_FILE), file.size(IN_FILE), as.numeric(file.mtime(IN_FILE)), DEDUP_ON, HETPVA_RAW)
if (file.exists(OUT_GZ) && file.exists(SETTINGS) && identical(readLines(SETTINGS), sig) &&
    system2("gzip", c("-t", shQuote(OUT_GZ))) == 0) {
  cat(OUT_GZ, "is up to date, skipping.\n")
  quit(save = "no")
}

report <- character()
note   <- function(...) { line <- paste0(...); cat(line, "\n"); report <<- c(report, line) }
note("QC report for ", PHENO, " (", basename(IN_FILE), "): dedup=", DEDUP_ON, ", hetpva_cutoff=", HETPVA_RAW)

# fill=TRUE: without it, one truncated line mid-file makes fread silently stop
# reading there (a real 7.2M-row file came back with 2.7M rows).
dt <- fread(cmd = paste("gzip -dcf", shQuote(IN_FILE)), sep = "\t", fill = TRUE,
            colClasses = list(character = "HetPVa"))
cols <- names(dt)
miss <- setdiff(c("CHR", "SNP", "BP", "A1", "A2", "OR", "SE", "P", if (HETPVA_ON) "HetPVa"), cols)
if (length(miss)) stop("Missing column(s): ", paste(miss, collapse = ", "),
                       if ("HetPVa" %in% miss) " (use --hetpva-cutoff=off)")

drop <- function(rows, why) {
  if (any(rows)) note("Dropped ", sum(rows), " ", why, ": ", paste(head(dt$SNP[rows], 10), collapse = ", "))
  dt[!rows]
}
# fill=TRUE pads a truncated row with NA, so NA in the always-filled last column marks one.
dt <- drop(is.na(dt[[tail(cols, 1)]]), "truncated rows")

chr <- suppressWarnings(as.integer(sub("^chr", "", dt$CHR, ignore.case = TRUE)))
if (anyNA(chr)) stop("Unrecognised CHR values: ", paste(head(unique(dt$CHR[is.na(chr)]), 10), collapse = ", "))
dt[, CHR := chr]
n_in <- dt[, .N, by = CHR]

if (HETPVA_ON) {
  het <- suppressWarnings(as.numeric(dt$HetPVa))
  dt  <- drop(!is.na(het) & het < CUTOFF, "rows with HetPVa < cutoff")
}
if (DEDUP_ON) {
  setorder(dt, CHR, BP, P, na.last = TRUE)
  dt <- drop(duplicated(dt, by = c("CHR", "BP")), "duplicate CHR:BP rows (kept lowest P)")
}
# Downstream matches sumstats to LD by SNP ID, so an ID at two positions is ambiguous: drop every copy.
dt <- drop(dt$SNP %in% dt$SNP[duplicated(dt$SNP)], "rows with a duplicated SNP ID")
if (nrow(dt) == 0) stop("QC removed every row")

counts <- merge(n_in, dt[, .N, by = CHR], by = "CHR", all.x = TRUE, suffixes = c("_in", "_out"))
counts[is.na(N_out), N_out := 0L]
for (i in seq_len(nrow(counts))) note(sprintf("chr%-2d in=%8d out=%8d", counts$CHR[i], counts$N_in[i], counts$N_out[i]))
note(sprintf("TOTAL in=%d out=%d", sum(counts$N_in), nrow(dt)))

# Write to .tmp and rename when complete, so a killed job never leaves a finished-looking file.
tmp <- tempfile(fileext = ".txt")
fwrite(dt[, ..cols], tmp, sep = "\t")
if (system2("gzip", c("-c", shQuote(tmp)), stdout = paste0(OUT_GZ, ".tmp")) != 0) stop("gzip failed")
unlink(tmp)
writeLines(report, REPORT)
invisible(file.rename(paste0(OUT_GZ, ".tmp"), OUT_GZ))
writeLines(sig, SETTINGS)
cat("Wrote", OUT_GZ, "\n")
