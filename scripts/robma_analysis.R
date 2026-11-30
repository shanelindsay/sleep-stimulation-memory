#!/usr/bin/env Rscript
# Sample-size-precision (sei_bias) and ordinary-SE Robust Bayesian Meta-Analysis (RoBMA-PSMA).
# Requires RoBMA 4.0.0.9001 from https://github.com/shanelindsay/RoBMA@144721c6d8886485d776baddcefd0f234226e5dd
# (diff against upstream RoBMA 4.0.0 is archived in env/robma-sei-bias-144721c6.patch).
# Run from the release root directory after scripts/analysis.R: Rscript scripts/robma_analysis.R

required_inputs <- c(
  "outputs/results/retention_samples.csv",
  "outputs/results/empirical_crossover_r.csv"
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop("Run scripts/analysis.R first. Missing inputs: ", paste(missing_inputs, collapse = ", "))
}

if (!requireNamespace("RoBMA", quietly = TRUE) || as.character(packageVersion("RoBMA")) != "4.0.0.9001") {
  stop("RoBMA 4.0.0.9001 with sei_bias is required. Install from https://github.com/shanelindsay/RoBMA@144721c6d8886485d776baddcefd0f234226e5dd or apply env/robma-sei-bias-144721c6.patch.")
}

suppressPackageStartupMessages({
  library(RoBMA)
  library(parallel)
})
stopifnot("sei_bias" %in% names(formals(RoBMA)))

main <- read.csv("outputs/results/retention_samples.csv", stringsAsFactors = FALSE)
emp  <- read.csv("outputs/results/empirical_crossover_r.csv", stringsAsFactors = FALSE)
stopifnot(nrow(main) == 41L, nrow(emp) == 18L)

r_pool <- median(emp$r_observed)

sets <- list(
  combined             = main,
  combined_so          = main[main$modality == "acoustic" | main$so_frontal_mastoid == 1L, ],
  electrical           = main[main$modality == "electrical", ],
  acoustic             = main[main$modality == "acoustic", ],
  electrical_so_anodal = main[main$so_frontal_mastoid == 1L, ]
)

# Outcome-free null-SE precision on the marginal Hedges' g scale
make_sei_bias <- function(df) {
  ifelse(df$design == "paired", sqrt(2 * (1 - r_pool) / df$n), sqrt(1 / df$n_effective))
}

specs <- list(
  list(name = "combined_design",      set = "combined",             design = TRUE),
  list(name = "combined_ordinary",    set = "combined",             design = FALSE),
  list(name = "combined_so_design",   set = "combined_so",          design = TRUE),
  list(name = "combined_so_ordinary", set = "combined_so",          design = FALSE),
  list(name = "electrical_design",    set = "electrical",           design = TRUE),
  list(name = "electrical_ordinary",  set = "electrical",           design = FALSE),
  list(name = "acoustic_design",      set = "acoustic",             design = TRUE),
  list(name = "acoustic_ordinary",    set = "acoustic",             design = FALSE),
  list(name = "so_anodal_design",     set = "electrical_so_anodal", design = TRUE),
  list(name = "so_anodal_ordinary",   set = "electrical_so_anodal", design = FALSE)
)

fit_one <- function(sp) {
  df <- sets[[sp$set]]
  args <- list(
    yi = df$g, vi = df$vi, slab = df$study, measure = "SMD", effect_direction = "positive",
    chains = 4, sample = 10000, burnin = 5000, adapt = 1000,
    autofit = FALSE, parallel = FALSE, seed = 20261116L, silent = TRUE
  )
  if (sp$design) args$sei_bias <- make_sei_bias(df)
  fit <- do.call(RoBMA, args)

  draws <- do.call(rbind, lapply(fit$fit$mcmc, as.matrix))
  alt <- which(vapply(fit$priors$outcome$mu, function(p) identical(attr(p, "component"), "alternative"), logical(1)))
  active <- draws[, "mu_indicator"] == alt
  bias_p <- fit$priors$outcome$bias
  fam <- vapply(bias_p, function(p) {
    if (inherits(p, "prior.none")) "none"
    else if (inherits(p, "prior.PET")) "PET"
    else if (inherits(p, "prior.PEESE")) "PEESE"
    else "selection"
  }, character(1))
  ff <- fam[as.integer(draws[, "bias_indicator"])]
  s <- summary(fit)
  comp <- s$inclusion_components
  est <- s$estimates
  mu_ci <- unname(quantile(draws[, "mu"], c(0.025, 0.975)))

  list(
    fit = fit,
    row = data.frame(
      spec = sp$name,
      subset = sp$set,
      precision = if (sp$design) "sample_size_sei_bias" else "ordinary_se",
      k = nrow(df),
      r_pool_used = if (sp$design) r_pool else NA_real_,
      mu_mean = mean(draws[, "mu"]),
      mu_median = median(draws[, "mu"]),
      mu_low = mu_ci[1],
      mu_high = mu_ci[2],
      mu_cond_mean = if (any(active)) mean(draws[active, "mu"]) else NA_real_,
      tau_mean = mean(draws[, "tau"]),
      BF_effect = as.numeric(comp$inclusion_BF[1]),
      BF_heterogeneity = as.numeric(comp$inclusion_BF[2]),
      BF_bias = as.numeric(comp$inclusion_BF[3]),
      post_prob_effect = as.numeric(comp$post_prob[1]),
      post_prob_bias = as.numeric(comp$post_prob[3]),
      p_none = mean(ff == "none"),
      p_selection = mean(ff == "selection"),
      p_PET = mean(ff == "PET"),
      p_PEESE = mean(ff == "PEESE"),
      max_rhat = max(c(est$R_hat, s$estimates_bias$R_hat), na.rm = TRUE),
      min_ess = min(c(est$ESS, s$estimates_bias$ESS), na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  )
}

ncores <- min(length(specs), max(1L, detectCores() - 2L))
cat("Fitting", length(specs), "RoBMA ensembles across", ncores, "cores...\n")
res <- mclapply(specs, fit_one, mc.cores = ncores)
bad <- which(vapply(res, inherits, logical(1), "try-error"))
if (length(bad)) {
  for (b in bad) cat("ERROR in", specs[[b]]$name, ":", as.character(res[[b]]), "\n")
  stop("RoBMA fitting failed.")
}

tbl <- do.call(rbind, lapply(res, function(x) x$row))
write.csv(tbl, "outputs/results/robma_summary.csv", row.names = FALSE)
fits_named <- setNames(lapply(res, function(x) x$fit), vapply(specs, function(x) x$name, character(1)))
saveRDS(fits_named, "outputs/results/robma_fits.rds")
print(tbl, digits = 3, row.names = FALSE)
