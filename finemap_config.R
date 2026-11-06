# Fine-mapping settings, sourced by run_finemapping.R (copy and pass --finemap-config=<path> to vary).
CONFIG <- list(
  method = "both",            # "susie", "finemap", "both" or "none"
  max_causal_variants = 5,    # SuSiE L and FINEMAP k for the first pass
  skip_existing = TRUE,       # reuse outputs that are newer than their LD/sumstats

  # TRUE because the LD comes from the same samples as the GWAS (susieR recommends TRUE for in-sample LD).
  # lambda is ignored by susieR >= 0.14 (only older versions use it).
  susie = list(estimate_residual_variance = TRUE, lambda = 0.1),

  finemap = list(binary = ""),  # required for "finemap"/"both": full path to your FINEMAP binary

  # Loci that saturate the first pass (SuSiE unconverged with L sets, or FINEMAP Pr(k = L) above the
  # threshold) are rerun at the higher L/k, then with more SuSiE iterations if still unconverged.
  adaptive_rerun = list(enabled = TRUE, k_posterior_threshold = 0.5,
                        max_causal_variants_rerun = 10, rerun_max_iter = 500)
)
