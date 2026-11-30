#!/usr/bin/env Rscript
# Frequentist retention meta-analysis, moderator and temporal regressions,
# null selection simulation, oscillatory EEG and brain-behaviour synthesis,
# crossover power calculations, and manuscript figures.
# Run from the release root directory: Rscript scripts/analysis.R

suppressPackageStartupMessages({
  library(metafor)
  library(ggplot2)
  library(scales)
  library(ragg)
})

required_inputs <- c(
  "data/retention_tasks.csv",
  "data/crossover_raw_vs_change.csv",
  "data/eeg_contrasts.csv",
  "data/brain_behaviour_correlations.csv"
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop("Run from the release root directory. Missing inputs: ", paste(missing_inputs, collapse = ", "))
}

dir.create("outputs/results", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

read_csv_clean <- function(path) {
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
}
write_result <- function(df, filename) {
  write.csv(df, file.path("outputs/results", filename), row.names = FALSE, na = "")
}
J_factor <- function(df) {
  exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
}
cs_vcov <- function(v, group, rho) {
  R <- outer(group, group, "==") * rho
  diag(R) <- 1
  R * sqrt(outer(v, v))
}

# ------------------------------------------------------------------------------
# 1. Declarative retention meta-analysis, sensitivities, and moderators
# ------------------------------------------------------------------------------

tasks_raw <- read_csv_clean("data/retention_tasks.csv")
stopifnot(!anyDuplicated(tasks_raw$task_id), nrow(tasks_raw) == 51L)

compute_task_effects <- function(df, pair_r = 0.5, prepost_r = 0.5, unlabelled_as_sd = FALSE) {
  rows <- lapply(seq_len(nrow(df)), function(i) {
    z <- df[i, , drop = FALSE]
    na <- z$n_active
    nc <- z$n_control
    r <- if (is.finite(z$r_observed)) z$r_observed else pair_r

    if (z$calculation == "paired_change_sd") {
      sd_a <- if (unlabelled_as_sd && z$dispersion_assumed_sem == 1L) z$sd_active / sqrt(na) else z$sd_active
      sd_c <- if (unlabelled_as_sd && z$dispersion_assumed_sem == 1L) z$sd_control / sqrt(na) else z$sd_control
      e <- escalc(measure = "SMCRPH", m1i = z$delta, m2i = 0,
                  sd1i = sd_a, sd2i = sd_c, ni = na, ri = r, vtype = "LS2")
    } else if (z$calculation == "paired_test_conversion") {
      dz <- z$paired_t / sqrt(na)
      e <- escalc(measure = "SMCC", m1i = dz, m2i = 0,
                  sd1i = 1, sd2i = 1, ni = na, ri = 0.5, vtype = "LS2")
      e$yi <- e$yi * sqrt(2 * (1 - r))
      e$vi <- e$vi * 2 * (1 - r)
    } else if (z$calculation == "parallel_change_sd") {
      e <- escalc(measure = "SMDH", m1i = z$delta, m2i = 0,
                  sd1i = z$sd_active, sd2i = z$sd_control, n1i = na, n2i = nc)
    } else if (z$calculation == "parallel_prepost_sd") {
      sd_a <- sqrt(z$pre_sd_active^2 + z$post_sd_active^2 - 2 * prepost_r * z$pre_sd_active * z$post_sd_active)
      sd_c <- sqrt(z$pre_sd_control^2 + z$post_sd_control^2 - 2 * prepost_r * z$pre_sd_control * z$post_sd_control)
      e <- escalc(measure = "SMDH", m1i = z$delta, m2i = 0,
                  sd1i = sd_a, sd2i = sd_c, n1i = na, n2i = nc)
    } else {
      stop("Unknown calculation method: ", z$calculation)
    }

    z$g <- as.numeric(e$yi)
    z$vi <- as.numeric(e$vi)
    z$n <- if (z$design == "paired") na else na + nc
    z$n_effective <- if (z$design == "paired") na else 1 / (1 / na + 1 / nc)
    stopifnot(is.finite(z$g), is.finite(z$vi), z$vi > 0)
    z
  })
  do.call(rbind, rows)
}

combine_sample_tasks <- function(effects, task_r = 0.5) {
  groups <- split(effects, effects$sample_id)
  rows <- lapply(groups, function(q) {
    m <- nrow(q)
    V <- cs_vcov(q$vi, rep(1L, m), task_r)
    z <- q[1, , drop = FALSE]
    z$g <- mean(q$g)
    z$vi <- sum(V) / m^2
    z$tasks <- m
    z$n <- max(q$n)
    z$n_effective <- min(q$n_effective)
    z$r_observed <- if (any(is.finite(q$r_observed))) mean(q$r_observed, na.rm = TRUE) else NA_real_
    z$ci_low <- z$g - qnorm(0.975) * sqrt(z$vi)
    z$ci_high <- z$g + qnorm(0.975) * sqrt(z$vi)
    z$p_wald <- 2 * pnorm(-abs(z$g / sqrt(z$vi)))
    z
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$modality, out$sample_id), ]
}

# Recoverable task- and sample-level empirical across-night correlations
emp_tasks <- tasks_raw[tasks_raw$analysis_role == "primary" & is.finite(tasks_raw$r_observed),
                       c("task_id", "sample_id", "study", "modality", "task", "n_active", "r_observed")]
emp_samples <- aggregate(r_observed ~ sample_id + study + modality, data = emp_tasks, FUN = mean)
r_emp_all  <- median(emp_samples$r_observed)
r_emp_elec <- median(emp_samples$r_observed[emp_samples$modality == "electrical"])
r_emp_acou <- median(emp_samples$r_observed[emp_samples$modality == "acoustic"])
write_result(emp_samples[order(emp_samples$modality, emp_samples$r_observed), ], "empirical_crossover_r.csv")

scenarios <- data.frame(
  scenario = c(
    "main", "peer_reviewed_only", "randomised_only", "pair_r_emp_mod",
    "pair_r_0.2", "pair_r_0.8", "task_r_0.2", "task_r_0.8",
    "prepost_r_0.2", "prepost_r_0.8", "healthy_only", "include_leach",
    "exclude_normalised_retention", "westerberg_F", "paired_only",
    "lustenberger_SD", "omit_lustenberger", "so_anodal", "so_anodal_open", "so_anodal_peer"
  ),
  pair_r    = c(r_emp_all, r_emp_all, r_emp_all, r_emp_all, 0.2, 0.8, rep(r_emp_all, 14)),
  task_r    = c(rep(0.5, 6), 0.2, 0.8, rep(0.5, 12)),
  prepost_r = c(rep(0.5, 8), 0.2, 0.8, rep(0.5, 10)),
  stringsAsFactors = FALSE
)

fit_reml_hk <- function(z) {
  rma.uni(yi = z$g, vi = z$vi, method = "REML", test = "knha", slab = z$study)
}
tidy_rma <- function(f, z, scenario, mod) {
  pr <- predict(f)
  data.frame(
    scenario = scenario, modality = mod, k = nrow(z),
    reports = length(unique(z$report_id)), N = sum(z$n), tasks = sum(z$tasks),
    g = as.numeric(coef(f)), se = as.numeric(f$se),
    ci_low = f$ci.lb, ci_high = f$ci.ub, p = f$pval,
    pi_low = pr$pi.lb, pi_high = pr$pi.ub,
    tau2 = f$tau2, I2 = f$I2, Q = f$QE, Q_df = f$k - 1L, Q_p = f$QEp,
    stringsAsFactors = FALSE
  )
}

unit_sets <- list()
model_rows <- list()
for (i in seq_len(nrow(scenarios))) {
  s <- scenarios[i, ]
  if (s$scenario == "pair_r_emp_mod") {
    e_el <- compute_task_effects(tasks_raw[tasks_raw$modality == "electrical", ], r_emp_elec, s$prepost_r)
    e_ac <- compute_task_effects(tasks_raw[tasks_raw$modality == "acoustic", ], r_emp_acou, s$prepost_r)
    e <- rbind(e_el, e_ac)
  } else {
    e <- compute_task_effects(tasks_raw, s$pair_r, s$prepost_r, unlabelled_as_sd = (s$scenario == "lustenberger_SD"))
  }

  z <- e[e$analysis_role == "primary", ]
  if (s$scenario == "peer_reviewed_only") z <- z[z$publication_status == "peer_reviewed", ]
  if (s$scenario == "randomised_only") z <- z[z$randomised == 1L, ]
  if (s$scenario == "healthy_only") z <- z[z$clinical == 0L, ]
  if (s$scenario == "include_leach") z <- rbind(z, e[e$analysis_role == "sensitivity_leach", ])
  if (s$scenario == "exclude_normalised_retention") z <- z[z$normalised_retention == 0L, ]
  if (s$scenario == "paired_only") z <- z[z$design == "paired", ]
  if (s$scenario == "westerberg_F") {
    z <- rbind(z[z$sample_id != "westerberg_2015", ], e[e$analysis_role == "sensitivity_westerberg_f", ])
  }
  if (s$scenario == "omit_lustenberger") z <- z[z$sample_id != "lustenberger_2016", ]
  if (s$scenario == "so_anodal") z <- z[z$modality != "electrical" | z$so_frontal_mastoid == 1L, ]
  if (s$scenario == "so_anodal_open") z <- z[z$modality != "electrical" | z$so_open_loop == 1L, ]
  if (s$scenario == "so_anodal_peer") {
    z <- z[(z$modality != "electrical" | z$so_frontal_mastoid == 1L) & z$publication_status == "peer_reviewed", ]
  }

  if (s$scenario == "main") main_tasks <- z
  u <- combine_sample_tasks(z, s$task_r)
  stopifnot(!anyDuplicated(u$sample_id))
  unit_sets[[s$scenario]] <- u

  for (mod in c("electrical", "acoustic")) {
    q <- u[u$modality == mod, ]
    model_rows[[length(model_rows) + 1L]] <- tidy_rma(fit_reml_hk(q), q, s$scenario, mod)
  }
  model_rows[[length(model_rows) + 1L]] <- tidy_rma(fit_reml_hk(u), u, s$scenario, "combined")
}

models_df <- do.call(rbind, model_rows)
main_samples <- unit_sets$main
stopifnot(nrow(main_samples) == 41L, sum(main_samples$n) == 798L, sum(main_samples$tasks) == 48L)
write_result(models_df, "retention_models.csv")
write_result(main_samples[, c(
  "sample_id", "report_id", "study", "year", "modality", "publication_status",
  "randomised", "design", "sleep_period", "clinical", "so_frontal_mastoid",
  "so_open_loop", "n", "n_active", "n_control", "n_effective", "tasks",
  "r_observed", "g", "vi", "ci_low", "ci_high", "p_wald"
)], "retention_samples.csv")

# Modality contrasts (acoustic minus electrical)
so_combined <- unit_sets$so_anodal
mc_all_common <- rma.uni(g, vi, mods = ~ I(modality == "acoustic"), data = main_samples, method = "REML", test = "knha")
mc_all_het    <- rma.mv(g, vi, mods = ~ I(modality == "acoustic"), random = ~ modality | sample_id,
                        struct = "DIAG", data = main_samples, method = "REML", test = "t", dfs = "contain")
mc_so_common  <- rma.uni(g, vi, mods = ~ I(modality == "acoustic"), data = so_combined, method = "REML", test = "knha")
mc_so_het     <- rma.mv(g, vi, mods = ~ I(modality == "acoustic"), random = ~ modality | sample_id,
                        struct = "DIAG", data = so_combined, method = "REML", test = "t", dfs = "contain")
mod_contrasts <- data.frame(
  contrast = c("all_common_tau", "all_modality_specific_tau", "so_subset_common_tau", "so_subset_modality_specific_tau"),
  k = c(nrow(main_samples), nrow(main_samples), nrow(so_combined), nrow(so_combined)),
  diff_g  = c(coef(mc_all_common)[2], coef(mc_all_het)[2], coef(mc_so_common)[2], coef(mc_so_het)[2]),
  se      = c(mc_all_common$se[2], mc_all_het$se[2], mc_so_common$se[2], mc_so_het$se[2]),
  ci_low  = c(mc_all_common$ci.lb[2], mc_all_het$ci.lb[2], mc_so_common$ci.lb[2], mc_so_het$ci.lb[2]),
  ci_high = c(mc_all_common$ci.ub[2], mc_all_het$ci.ub[2], mc_so_common$ci.ub[2], mc_so_het$ci.ub[2]),
  p       = c(mc_all_common$pval[2], mc_all_het$pval[2], mc_so_common$pval[2], mc_so_het$pval[2]),
  stringsAsFactors = FALSE
)
write_result(mod_contrasts, "modality_contrasts.csv")

# Leave-one-out checks and frequentist small-study regressions on 1 / sqrt(n_eff)
analysed_sets <- list(
  combined             = main_samples,
  combined_so          = so_combined,
  electrical           = main_samples[main_samples$modality == "electrical", ],
  acoustic             = main_samples[main_samples$modality == "acoustic", ],
  electrical_so_anodal = so_combined[so_combined$modality == "electrical", ]
)
loo_list <- ss_list <- list()
for (nm in names(analysed_sets)) {
  q <- analysed_sets[[nm]]
  l <- as.data.frame(leave1out(fit_reml_hk(q)))
  l$subset <- nm
  l$sample_omitted <- q$sample_id
  l$study_omitted <- q$study
  loo_list[[nm]] <- l

  x_inv <- 1 / sqrt(q$n_effective)
  d_ss <- rma.uni(q$g, q$vi, mods = ~ x_inv, method = "REML", test = "knha")
  ss_list[[nm]] <- data.frame(
    subset = nm, predictor = "inv_sqrt_n_effective", k = nrow(q),
    slope = unname(coef(d_ss)[2]), se = unname(d_ss$se[2]),
    t = unname(d_ss$zval[2]), df = d_ss$k - 2L, p = unname(d_ss$pval[2]),
    ci_low = unname(d_ss$ci.lb[2]), ci_high = unname(d_ss$ci.ub[2]),
    stringsAsFactors = FALSE
  )
}
write_result(do.call(rbind, loo_list), "leave_one_out.csv")
write_result(do.call(rbind, ss_list), "small_study_tests.csv")

# Three-level task-level moderators (list length and T1 corrective feedback)
main_tasks$row_id <- seq_len(nrow(main_tasks))
sub_m <- main_tasks[is.finite(main_tasks$scored_items), ]
fit_m <- rma.mv(g, cs_vcov(vi, sample_id, 0.5), mods = ~ scored_items,
                random = ~ 1 | sample_id / row_id, data = sub_m,
                method = "REML", test = "t", dfs = "contain")

sub_fb <- main_tasks[!is.na(main_tasks$t1_baseline), ]
sub_fb$feedback <- as.integer(sub_fb$t1_baseline == "test_with_corrective_feedback")
fit_fb_all <- rma.mv(g, cs_vcov(vi, sample_id, 0.5), mods = ~ feedback,
                     random = ~ 1 | sample_id / row_id, data = sub_fb,
                     method = "REML", test = "t", dfs = "contain")
tmod_rows <- list(
  data.frame(model = "list_length_all", tasks = nrow(sub_m), k = length(unique(sub_m$sample_id)),
             estimate = unname(coef(fit_m)[2]), ci_low = fit_m$ci.lb[2], ci_high = fit_m$ci.ub[2],
             p = fit_m$pval[2], list_length_pearson_r = unname(cor(sub_m$scored_items, sub_m$g)),
             g_without_corrective_feedback = NA_real_, g_with_corrective_feedback = NA_real_),
  data.frame(model = "t1_feedback_diff_all", tasks = nrow(sub_fb), k = length(unique(sub_fb$sample_id)),
             estimate = unname(coef(fit_fb_all)[2]), ci_low = fit_fb_all$ci.lb[2], ci_high = fit_fb_all$ci.ub[2],
             p = fit_fb_all$pval[2], list_length_pearson_r = NA_real_,
             g_without_corrective_feedback = NA_real_, g_with_corrective_feedback = NA_real_)
)
for (md in c("electrical", "acoustic")) {
  zm <- sub_fb[sub_fb$modality == md, ]
  f0 <- rma.mv(g, cs_vcov(vi, sample_id, 0.5), mods = ~ 0 + factor(feedback),
               random = ~ 1 | sample_id / row_id, data = zm, method = "REML", test = "t", dfs = "contain")
  f1 <- rma.mv(g, cs_vcov(vi, sample_id, 0.5), mods = ~ feedback,
               random = ~ 1 | sample_id / row_id, data = zm, method = "REML", test = "t", dfs = "contain")
  tmod_rows[[length(tmod_rows) + 1L]] <- data.frame(
    model = paste0("t1_feedback_", md), tasks = nrow(zm), k = length(unique(zm$sample_id)),
    estimate = unname(coef(f1)[2]), ci_low = f1$ci.lb[2], ci_high = f1$ci.ub[2],
    p = f1$pval[2], list_length_pearson_r = NA_real_,
    g_without_corrective_feedback = unname(coef(f0)[1]), g_with_corrective_feedback = unname(coef(f0)[2])
  )
}
write_result(do.call(rbind, tmod_rows), "task_moderators.csv")

# Publication-year meta-regressions
fit_year <- function(df, label) {
  f_raw <- rma.uni(yi = g, vi = vi, mods = ~ year, data = df, method = "REML", test = "knha")
  ct <- cor.test(df$year, df$g, method = "pearson")
  list(
    fit = f_raw,
    summary = data.frame(
      subset = label, k = nrow(df), year_min = min(df$year), year_max = max(df$year),
      slope_per_year = unname(coef(f_raw)[2]), se = unname(f_raw$se[2]),
      ci_low = unname(f_raw$ci.lb[2]), ci_high = unname(f_raw$ci.ub[2]),
      t = unname(f_raw$zval[2]), df = f_raw$k - 2L, p = unname(f_raw$pval[2]),
      tau2 = f_raw$tau2, I2 = f_raw$I2, R2 = f_raw$R2, pearson_r = unname(ct$estimate),
      stringsAsFactors = FALSE
    )
  )
}
yr_elec    <- fit_year(main_samples[main_samples$modality == "electrical", ], "electrical")
yr_acou    <- fit_year(main_samples[main_samples$modality == "acoustic", ], "acoustic")
yr_elec_pr <- fit_year(main_samples[main_samples$modality == "electrical" & main_samples$publication_status == "peer_reviewed", ], "electrical_peer_reviewed")
yr_acou_pr <- fit_year(main_samples[main_samples$modality == "acoustic" & main_samples$publication_status == "peer_reviewed", ], "acoustic_peer_reviewed")
yr_so      <- fit_year(so_combined[so_combined$modality == "electrical", ], "electrical_so_anodal")
yr_tbl     <- rbind(yr_elec$summary, yr_elec_pr$summary, yr_acou$summary, yr_acou_pr$summary, yr_so$summary)
write_result(yr_tbl, "year_regressions.csv")

# ------------------------------------------------------------------------------
# 2. Pure-null + significance-selection simulation (500 draws)
# ------------------------------------------------------------------------------

set.seed(20261116)
sim_u <- main_samples[order(main_samples$modality, main_samples$n, round(main_samples$g, 4)), ]
r_sim <- round(r_emp_all, 3)

sim_one_study <- function(n, n_act, n_ctrl, design) {
  if (design == "paired") {
    sham <- rnorm(n)
    act  <- r_sim * sham + sqrt(1 - r_sim^2) * rnorm(n)
    d_av <- mean(act - sham) / sqrt((var(act) + var(sham)) / 2)
    J    <- J_factor(2 * (n - 1) / (1 + r_sim^2))
    c(g = J * d_av, vi = J^2 * (2 * (1 - r_sim) / n + d_av^2 / (2 * n)))
  } else {
    a <- rnorm(n_act); b <- rnorm(n_ctrl)
    d <- (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
    J <- J_factor(n_act + n_ctrl - 2)
    c(g = J * d, vi = J^2 * (1 / n_act + 1 / n_ctrl + d^2 / (2 * (n_act + n_ctrl))))
  }
}

sim_dataset <- function(draw_idx) {
  out <- matrix(NA_real_, nrow(sim_u), 2)
  for (i in seq_len(nrow(sim_u))) {
    repeat {
      s <- sim_one_study(sim_u$n[i], sim_u$n_active[i], sim_u$n_control[i], sim_u$design[i])
      z <- abs(s[1]) / sqrt(s[2])
      if (z >= 1.96 && (s[1] > 0 || runif(1) < 0.30)) { out[i, ] <- s; break }
      if (z < 1.96 && runif(1) < 0.065) { out[i, ] <- s; break }
    }
  }
  df <- data.frame(g = out[, 1], vi = out[, 2], se = sqrt(out[, 2]), modality = sim_u$modality)
  fit_sim <- function(mod) {
    tryCatch(
      rma.uni(df$g[df$modality == mod], df$vi[df$modality == mod], method = "REML", test = "knha"),
      error = function(e) stop(sprintf("Null simulation REML fit failed on draw %d (%s): %s", draw_idx, mod, conditionMessage(e)), call. = FALSE)
    )
  }
  fe <- fit_sim("electrical")
  fa <- fit_sim("acoustic")
  list(df = df, e_g = as.numeric(coef(fe)), e_I2 = fe$I2, a_g = as.numeric(coef(fa)), a_I2 = fa$I2)
}

runs <- lapply(seq_len(500L), sim_dataset)
e_I2s <- vapply(runs, function(x) x$e_I2, numeric(1))
a_I2s <- vapply(runs, function(x) x$a_I2, numeric(1))
e_gs  <- vapply(runs, function(x) x$e_g, numeric(1))
a_gs  <- vapply(runs, function(x) x$a_g, numeric(1))
idx_rep <- which.min(((e_I2s - median(e_I2s)) / 15)^2 + ((a_I2s - median(a_I2s)) / 15)^2 +
                     ((e_gs - median(e_gs)) / 0.1)^2 + ((a_gs - median(a_gs)) / 0.1)^2)
rep_run <- runs[[idx_rep]]

sim_summary <- data.frame(
  n_runs = length(runs),
  elec_median_g = median(e_gs), elec_median_I2 = median(e_I2s),
  acou_median_g = median(a_gs), acou_median_I2 = median(a_I2s),
  rep_elec_g = rep_run$e_g, rep_elec_I2 = rep_run$e_I2,
  rep_acou_g = rep_run$a_g, rep_acou_I2 = rep_run$a_I2
)
write_result(sim_summary, "null_selection_simulation.csv")

# ------------------------------------------------------------------------------
# 3. Oscillatory EEG synthesis and brain-behaviour correlations
# ------------------------------------------------------------------------------

eeg_raw <- read_csv_clean("data/eeg_contrasts.csv")
bb_raw  <- read_csv_clean("data/brain_behaviour_correlations.csv")
windows <- c("acute_evoked_or_ON", "post_train_gap", "sustained_period_or_night")
targets <- c("SO/SWA", "Spindle", "Coupling")
stopifnot(nrow(eeg_raw) == 150L, length(unique(eeg_raw$sample_id)) == 29L,
          all(eeg_raw$sample_id %in% main_samples$sample_id),
          all(eeg_raw$window %in% windows), all(eeg_raw$target %in% targets))

calc_eeg_row <- function(e, rho) {
  n <- e$n_active
  v <- c(e$value1, e$value2, e$value3, e$value4)
  if (e$method %in% c("it", "im")) {
    n0 <- e$n_control
    args <- if (e$method == "im") list(m1i = v[1], sd1i = v[2], m2i = v[3], sd2i = v[4]) else list(ti = v[1])
    f <- do.call(escalc, c(list(measure = "SMD", n1i = n, n2i = n0), args))
    return(c(g = as.numeric(f$yi), vi = as.numeric(f$vi)))
  }
  if (e$method %in% c("e", "m")) {
    s <- v[c(2, 4)] * (if (e$method == "e") sqrt(n) else 1)
    f <- escalc(measure = "SMCRPH", m1i = v[1], m2i = v[3], sd1i = s[1], sd2i = s[2],
                ni = n, ri = rho, vtype = "LS2")
    return(c(g = as.numeric(f$yi), vi = as.numeric(f$vi)))
  }
  tt <- switch(e$method,
    t = v[1],
    f = sign(v[1]) * sqrt(abs(v[1])),
    p = sign(v[1]) * qt(1 - abs(v[1]) / 2, n - 1),
    q = v[1] / v[2],
    stop("Unknown EEG method: ", e$method)
  )
  dz <- tt / sqrt(n)
  f <- escalc(measure = "SMCC", m1i = dz, m2i = 0, sd1i = 1, sd2i = 1, ni = n, ri = 0.5, vtype = "LS2")
  c(g = as.numeric(f$yi) * sqrt(2 * (1 - rho)), vi = as.numeric(f$vi) * 2 * (1 - rho))
}

make_eeg_units <- function(rho_pair = 0.5, rho_endpoint = 1.0) {
  d <- eeg_raw
  gv <- t(vapply(seq_len(nrow(d)), function(i) calc_eeg_row(d[i, ], rho_pair), numeric(2)))
  d$g <- gv[, "g"]
  d$vi <- gv[, "vi"]
  groups <- split(d, interaction(d$sample_id, d$target, d$window, drop = TRUE))
  ans <- do.call(rbind, lapply(groups, function(z) {
    # Jourde et al. (2026) compares three active arms against one shared sleep control
    rho <- if (z$sample_id[1] == "jourde_2026") 0.5 else rho_endpoint
    V <- cs_vcov(z$vi, rep(1L, nrow(z)), rho)
    data.frame(
      sample_id = z$sample_id[1], modality = z$modality[1], target = z$target[1],
      window = z$window[1], n_endpoints = nrow(z),
      eeg_g = mean(z$g), eeg_v = sum(V) / nrow(z)^2, stringsAsFactors = FALSE
    )
  }))
  rownames(ans) <- NULL
  idx <- match(ans$sample_id, main_samples$sample_id)
  ans$memory_g <- main_samples$g[idx]
  ans$memory_v <- main_samples$vi[idx]
  ans
}

eeg_scenarios <- list(
  primary        = make_eeg_units(0.50, 1.0),
  r_020          = make_eeg_units(0.20, 1.0),
  r_080          = make_eeg_units(0.80, 1.0),
  endpoint_r_050 = make_eeg_units(0.50, 0.5)
)

pool_eeg_cell <- function(z, y, v) {
  if (!nrow(z)) return(c(estimate = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_, tau2 = NA_real_))
  if (nrow(z) == 1L) {
    return(c(estimate = z[[y]], low = z[[y]] - qnorm(0.975) * sqrt(z[[v]]),
             high = z[[y]] + qnorm(0.975) * sqrt(z[[v]]), p = NA_real_, tau2 = NA_real_))
  }
  f <- rma.uni(z[[y]], z[[v]], method = "REML", test = "knha")
  c(estimate = unname(coef(f)[1]), low = f$ci.lb, high = f$ci.ub, p = f$pval, tau2 = f$tau2)
}

grid_cells <- expand.grid(modality = c("acoustic", "electrical"), window = windows, target = targets, stringsAsFactors = FALSE)
eeg_pools <- do.call(rbind, Map(function(u_df, sc) {
  do.call(rbind, lapply(seq_len(nrow(grid_cells)), function(i) {
    key <- grid_cells[i, ]
    z <- u_df[u_df$modality == key$modality & u_df$window == key$window & u_df$target == key$target, ]
    do.call(rbind, lapply(c("EEG", "Memory"), function(dom) {
      res <- if (dom == "EEG") pool_eeg_cell(z, "eeg_g", "eeg_v") else pool_eeg_cell(z, "memory_g", "memory_v")
      cbind(data.frame(scenario = sc, key, domain = dom, k = nrow(z), stringsAsFactors = FALSE),
            as.data.frame(as.list(res)))
    }))
  }))
}, eeg_scenarios, names(eeg_scenarios)))
write_result(eeg_pools, "eeg_window_pools.csv")

# Study-level EEG-to-memory meta-regressions (priority: sustained -> post-train gap -> acute)
non_so_disruptive <- c("marshall_2011_nrem", "garside_2015")
reg_rows <- list()
for (sc in names(eeg_scenarios)) {
  u_sc <- eeg_scenarios[[sc]]
  for (tg in targets) {
    for (win in c("preferred", windows)) {
      z <- u_sc[u_sc$target == tg, ]
      if (win == "preferred") {
        z <- z[order(match(z$window, rev(windows))), ]
        z <- z[!duplicated(z$sample_id), ]
      } else {
        z <- z[z$window == win, ]
      }
      specs <- list(unadjusted = list(mods = ~ eeg_g, dat = z))
      if (win %in% c("preferred", "post_train_gap")) {
        specs$enhancement_targeted <- list(mods = ~ eeg_g, dat = z[!z$sample_id %in% non_so_disruptive, ])
      }
      if (win == "preferred") {
        if (length(unique(z$modality)) > 1L) specs$modality_adjusted <- list(mods = ~ eeg_g + modality, dat = z)
        if (length(unique(z$modality)) > 1L && length(unique(z$window)) > 1L) {
          specs$modality_window_adjusted <- list(mods = ~ eeg_g + modality + window, dat = z)
        }
      }
      for (sp_nm in names(specs)) {
        zd <- specs[[sp_nm]]$dat
        mods <- specs[[sp_nm]]$mods
        M <- if (nrow(zd)) model.matrix(mods, zd) else matrix(nrow = 0, ncol = 2)
        if (nrow(zd) >= ncol(M) + 3L && qr(M)$rank == ncol(M)) {
          f <- rma.uni(zd$memory_g, zd$memory_v, mods = mods, data = zd, method = "REML", test = "knha")
          est <- c(slope = unname(coef(f)[2]), ci_low = f$ci.lb[2], ci_high = f$ci.ub[2], p = f$pval[2], tau2 = f$tau2)
        } else {
          est <- c(slope = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_, tau2 = NA_real_)
        }
        reg_rows[[length(reg_rows) + 1L]] <- cbind(
          data.frame(scenario = sc, target = tg, window = win, model = sp_nm, k = nrow(zd), stringsAsFactors = FALSE),
          as.data.frame(as.list(est))
        )
      }
    }
  }
}
write_result(do.call(rbind, reg_rows), "eeg_memory_regressions.csv")

# Three-level Fisher-z models for participant-level EEG-memory correlations
fit_bb_z <- function(z, design_lbl, spec_lbl) {
  z$zi <- atanh(z$r)
  z$vi <- 1 / (z$n - 3)
  z$row_id <- seq_len(nrow(z))
  f <- rma.mv(zi, cs_vcov(z$vi, z$sample_id, 0.5), random = ~ 1 | sample_id / row_id,
              data = z, method = "REML", test = "t", dfs = "contain")
  data.frame(
    correlation_design = design_lbl, specification = spec_lbl,
    rows = nrow(z), k = length(unique(z$sample_id)),
    z = unname(coef(f)[1]), z_low = f$ci.lb, z_high = f$ci.ub,
    r = unname(tanh(coef(f)[1])), r_low = tanh(f$ci.lb), r_high = tanh(f$ci.ub),
    p = f$pval, df = f$ddf, stringsAsFactors = FALSE
  )
}
bb_models <- rbind(
  fit_bb_z(bb_raw[bb_raw$correlation_design == "paired_difference" & bb_raw$analysis_tier == "primary", ],
           "paired_difference", "numeric_coefficients"),
  fit_bb_z(bb_raw[bb_raw$correlation_design == "paired_difference" & bb_raw$analysis_tier %in% c("primary", "boundary_sensitivity"), ],
           "paired_difference", "with_printed_boundaries"),
  fit_bb_z(bb_raw[bb_raw$correlation_design == "paired_difference" & bb_raw$analysis_tier %in% c("primary", "qualitative_null_zero_imputed"), ],
           "paired_difference", "numeric_plus_zero_imputed"),
  fit_bb_z(bb_raw[bb_raw$correlation_design == "paired_difference", ],
           "paired_difference", "boundaries_plus_zero_imputed"),
  fit_bb_z(bb_raw[bb_raw$correlation_design == "single_night" & bb_raw$analysis_tier == "primary", ],
           "single_night", "numeric_coefficients"),
  fit_bb_z(bb_raw[bb_raw$correlation_design == "single_night" & bb_raw$analysis_tier %in% c("primary", "boundary_sensitivity"), ],
           "single_night", "with_printed_boundaries")
)
write_result(bb_models, "brain_behaviour_models.csv")

# ------------------------------------------------------------------------------
# 4. Crossover correlations, retrospective power, and sample-size requirements
# ------------------------------------------------------------------------------

ipd_corr <- read_csv_clean("data/crossover_raw_vs_change.csv")
stopifnot(nrow(ipd_corr) == 7L)
ipd_within <- c(ipd_corr$r_within_sham, ipd_corr$r_within_active)
ipd_across <- c(ipd_corr$r_pre_active_pre_sham, ipd_corr$r_post_active_post_sham,
                ipd_corr$r_pre_active_post_sham, ipd_corr$r_post_active_pre_sham)
write_result(data.frame(
  k = nrow(ipd_corr), N_total = sum(ipd_corr$n),
  r_within_min = min(ipd_within), r_within_max = max(ipd_within),
  r_across_raw_min = min(ipd_across), r_across_raw_max = max(ipd_across),
  r_change_min = min(ipd_corr$r_change_active_sham), r_change_max = max(ipd_corr$r_change_active_sham)
), "crossover_raw_vs_change_summary.csv")

power_2sided <- function(se, delta, alpha = 0.05) {
  zc <- qnorm(1 - alpha / 2)
  1 - pnorm(zc - delta / se) + pnorm(-zc - delta / se)
}
type_m_exact <- function(se, delta, alpha = 0.05) {
  cv <- qnorm(1 - alpha / 2) * se
  a <- (cv - delta) / se
  b <- (-cv - delta) / se
  p_pos <- 1 - pnorm(a); p_neg <- pnorm(b)
  ((delta * (p_pos - p_neg) + se * (dnorm(a) + dnorm(b))) / (p_pos + p_neg)) / delta
}
type_s_exact <- function(se, delta, alpha = 0.05) {
  cv <- qnorm(1 - alpha / 2) * se
  p_pos <- 1 - pnorm((cv - delta) / se); p_neg <- pnorm((-cv - delta) / se)
  p_neg / (p_pos + p_neg)
}
required_crossover_n <- function(r_val, g_val, target_power = 0.80, alpha = 0.05) {
  vapply(r_val, function(rv) {
    power.t.test(delta = g_val / sqrt(2 * (1 - rv)), sd = 1, sig.level = alpha,
                 power = target_power, type = "paired", alternative = "two.sided")$n
  }, numeric(1))
}

pwr_rows <- list()
for (sc in c("all", "electrical", "acoustic")) {
  sub <- if (sc == "all") main_samples else main_samples[main_samples$modality == sc, ]
  se_vec <- sqrt(sub$vi)
  for (delta in c(0.40, 0.20, 0.10)) {
    pw <- power_2sided(se_vec, delta)
    tm <- type_m_exact(se_vec, delta)
    ts <- type_s_exact(se_vec, delta)
    pwr_rows[[length(pwr_rows) + 1L]] <- data.frame(
      scope = sc, true_g = delta, k = nrow(sub), N_total = sum(sub$n),
      power_median = median(pw), power_min = min(pw), power_max = max(pw),
      type_m_median = median(tm), type_s_median = median(ts), type_s_max = max(ts),
      req_n_80_r_elec = ceiling(required_crossover_n(r_emp_elec, delta)),
      req_n_80_r_acou = ceiling(required_crossover_n(r_emp_acou, delta)),
      req_n_80_r_raw  = ceiling(required_crossover_n(median(ipd_corr$r_post_active_post_sham), delta)),
      stringsAsFactors = FALSE
    )
  }
}
write_result(do.call(rbind, pwr_rows), "crossover_power_summary.csv")

# ------------------------------------------------------------------------------
# 5. Publication figures (PNG and SVG)
# ------------------------------------------------------------------------------

save_fig <- function(plot_obj, stem, width, height) {
  ggsave(file.path("outputs/figures", paste0(stem, ".png")), plot_obj,
         width = width, height = height, units = "in", dpi = 300, device = ragg::agg_png, bg = "white")
  ggsave(file.path("outputs/figures", paste0(stem, ".svg")), plot_obj,
         width = width, height = height, units = "in", device = grDevices::svg, bg = "white")
}

# Forest plots (electrical and acoustic)
forest_lim <- range(c(main_samples$ci_low, main_samples$ci_high,
                      models_df$pi_low[models_df$scenario == "main"],
                      models_df$pi_high[models_df$scenario == "main"]), finite = TRUE)
forest_lim <- c(floor(forest_lim[1] * 2) / 2, ceiling(forest_lim[2] * 2) / 2)

for (mod in c("electrical", "acoustic")) {
  q <- main_samples[main_samples$modality == mod, ]
  q <- q[order(q$year, q$study), ]
  q$y <- rev(seq_len(nrow(q))) + 2
  q$label <- paste0(q$study, "  (", q$n, ")", ifelse(q$so_frontal_mastoid == 1L, " *", ""))
  rmod <- models_df[models_df$scenario == "main" & models_df$modality == mod, ]
  q$weight <- 1 / (q$vi + rmod$tau2)
  diamond <- data.frame(x = c(rmod$ci_low, rmod$g, rmod$ci_high, rmod$g), y = c(1, 0.72, 1, 1.28))

  p_for <- ggplot(q, aes(x = g, y = y)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.35) +
    geom_segment(aes(x = ci_low, xend = ci_high, yend = y), linewidth = 0.4) +
    geom_point(aes(size = weight), shape = 15) +
    scale_size_area(max_size = 3.7, guide = "none") +
    geom_polygon(data = diamond, aes(x = x, y = y), inherit.aes = FALSE) +
    annotate("segment", x = rmod$pi_low, xend = rmod$pi_high, y = 0.05, yend = 0.05, linewidth = 0.8) +
    scale_y_continuous(breaks = c(0.05, 1, q$y), labels = c("Prediction interval", "Pooled mean", q$label),
                       expand = expansion(add = 0.55)) +
    scale_x_continuous(limits = forest_lim, breaks = seq(forest_lim[1], forest_lim[2], by = 0.5), labels = function(x) gsub("-", "−", sprintf("%.1f", x))) +
    labs(x = "Active minus control retention (Hedges’ g)", y = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 9.7), axis.text.x = element_text(size = 10),
          plot.margin = margin(5, 8, 5, 5))
  save_fig(p_for, paste0(mod, "_forest"), 6.5, 6.1)
}

# Year meta-regression plot
make_yr_pred <- function(fit, yrs, label) {
  grid_yr <- seq(min(yrs), max(yrs), length.out = 200L)
  pr <- as.data.frame(predict(fit, newmods = grid_yr))
  data.frame(year = grid_yr, pred = pr$pred, ci_low = pr$ci.lb, ci_high = pr$ci.ub,
             Modality = factor(label, levels = c("Electrical", "Acoustic")))
}
pred_yr <- rbind(
  make_yr_pred(yr_elec$fit, main_samples$year[main_samples$modality == "electrical"], "Electrical"),
  make_yr_pred(yr_acou$fit, main_samples$year[main_samples$modality == "acoustic"], "Acoustic")
)
pred_yr$Fit <- factor("All studies", levels = c("All studies", "Peer-reviewed"))
pred_yr_pr <- rbind(
  make_yr_pred(yr_elec_pr$fit, main_samples$year[main_samples$modality == "electrical" & main_samples$publication_status == "peer_reviewed"], "Electrical"),
  make_yr_pred(yr_acou_pr$fit, main_samples$year[main_samples$modality == "acoustic" & main_samples$publication_status == "peer_reviewed"], "Acoustic")
)
pred_yr_pr$Fit <- factor("Peer-reviewed", levels = c("All studies", "Peer-reviewed"))
pred_yr_lines <- rbind(pred_yr, pred_yr_pr)
yr_plot <- main_samples
yr_plot$Modality <- factor(ifelse(yr_plot$modality == "electrical", "Electrical", "Acoustic"), levels = c("Electrical", "Acoustic"))
yr_plot$Status <- factor(ifelse(yr_plot$publication_status == "preprint", "Preprint", "Peer-reviewed"),
                         levels = c("Peer-reviewed", "Preprint"))
yr_plot$precision <- 1 / yr_plot$vi
yr_plot$x_plot <- as.numeric(yr_plot$year)
yr_plot <- yr_plot[order(yr_plot$year, yr_plot$g), ]
for (yval in unique(yr_plot$year)) {
  idx <- which(yr_plot$year == yval)
  if (length(idx) >= 2L) {
    k <- 1L
    while (k <= length(idx)) {
      j <- k + 1L
      while (j <= length(idx) && abs(yr_plot$g[idx[j]] - yr_plot$g[idx[j - 1L]]) < 0.08) j <- j + 1L
      grp <- idx[k:(j - 1L)]
      if (length(grp) >= 2L) { sp <- min(0.36, 0.18 * (length(grp) - 1L)); yr_plot$x_plot[grp] <- yr_plot$year[grp] + seq(-sp, sp, length.out = length(grp)) }
      k <- j
    }
  }
}
pal_mod <- c(Electrical = "#0072B2", Acoustic = "#D55E00")
pt_levels <- c("Electrical", "Electrical preprint", "Acoustic", "Acoustic preprint")
yr_plot$PtGroup <- factor(
  ifelse(yr_plot$Status == "Preprint", paste(as.character(yr_plot$Modality), "preprint"), as.character(yr_plot$Modality)),
  levels = pt_levels
)
pt_col   <- setNames(c("#0072B2", "#0072B2", "#D55E00", "#D55E00"), pt_levels)
pt_fill  <- setNames(c("#0072B2", "white", "#D55E00", "white"), pt_levels)
pt_shape <- setNames(c(21, 21, 24, 24), pt_levels)

p_year <- ggplot() +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.35, colour = "grey30") +
  geom_ribbon(data = pred_yr, aes(x = year, ymin = ci_low, ymax = ci_high, fill = Modality), alpha = 0.13, colour = NA, show.legend = FALSE) +
  geom_line(data = pred_yr_lines, aes(x = year, y = pred, group = interaction(Modality, Fit), linetype = Fit, linewidth = Fit),
            colour = pal_mod[as.character(pred_yr_lines$Modality)]) +
  geom_point(data = yr_plot[yr_plot$Status == "Peer-reviewed", ],
             aes(x = x_plot, y = g, colour = PtGroup, fill = PtGroup, shape = PtGroup, size = precision),
             stroke = 0.65, alpha = 0.92) +
  geom_point(data = yr_plot[yr_plot$Status == "Preprint", ],
             aes(x = x_plot, y = g, colour = PtGroup, fill = PtGroup, shape = PtGroup, size = precision),
             stroke = 0.95, alpha = 1.0) +
  scale_colour_manual(values = pt_col, name = NULL, drop = FALSE) +
  scale_fill_manual(values = c(pt_fill, pal_mod), breaks = pt_levels, name = NULL, drop = FALSE) +
  scale_shape_manual(values = pt_shape, name = NULL, drop = FALSE,
                     guide = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(size = 3.0))) +
  scale_linetype_manual(values = c("All studies" = "solid", "Peer-reviewed" = "22"), name = "Fit",
                        guide = guide_legend(order = 2, override.aes = list(colour = "#333333", linewidth = c(0.9, 0.7)))) +
  scale_linewidth_manual(values = c("All studies" = 0.9, "Peer-reviewed" = 0.65), guide = "none") +
  scale_size_area(max_size = 4.2, guide = "none") +
  guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(size = 3.0)),
         fill = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(size = 3.0))) +
  scale_x_continuous(breaks = seq(2004, 2026, by = 4), limits = c(2003.2, 2027.1), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = seq(-1.0, 1.5, by = 0.5), labels = function(x) gsub("-", "−", sprintf("%.1f", x)), expand = expansion(mult = c(0.05, 0.05))) +
  labs(x = "Publication / posting year", y = "Active minus control retention (Hedges’ g)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "center",
        legend.spacing.y = unit(2, "pt"), legend.margin = margin(1, 0, 1, 0),
        legend.key.width = unit(18, "pt"),
        legend.title = element_text(size = 9.2, face = "bold"), legend.text = element_text(size = 9.0),
        axis.text = element_text(size = 10), plot.margin = margin(6, 10, 4, 6))
save_fig(p_year, "year_regression", 6.5, 4.8)

# Observed vs simulated null funnel plot
e_main <- models_df[models_df$scenario == "main" & models_df$modality == "electrical", ]
a_main <- models_df[models_df$scenario == "main" & models_df$modality == "acoustic", ]
obs_lbl <- sprintf("A. Observed literature (I² = %.0f%% electrical, %.0f%% acoustic)", e_main$I2, a_main$I2)
sim_lbl <- sprintf("B. Pure null + selection (true g = 0, τ² = 0; I² = %.0f%%, %.0f%%)", rep_run$e_I2, rep_run$a_I2)
both_fun <- rbind(
  data.frame(panel = obs_lbl, g = sim_u$g, se = sqrt(sim_u$vi),
             Modality = factor(ifelse(sim_u$modality == "electrical", "Electrical", "Acoustic"), levels = c("Electrical", "Acoustic"))),
  data.frame(panel = sim_lbl, g = rep_run$df$g, se = rep_run$df$se,
             Modality = factor(ifelse(rep_run$df$modality == "electrical", "Electrical", "Acoustic"), levels = c("Electrical", "Acoustic")))
)
both_fun$panel <- factor(both_fun$panel, levels = c(obs_lbl, sim_lbl))
ymax <- ceiling(max(both_fun$se) * 20) / 20 + 0.02
xmax <- max(1.55, ceiling(max(abs(both_fun$g)) * 10) / 10 + 0.08)
tri_fn <- function(z, lbl) {
  do.call(rbind, lapply(levels(both_fun$panel), function(pn) {
    data.frame(panel = factor(pn, levels = levels(both_fun$panel)),
               x = c(0, -z * ymax, z * ymax), y = c(0, ymax, ymax), region = lbl)
  }))
}
bg_fun <- do.call(rbind, lapply(levels(both_fun$panel), function(pn) {
  data.frame(panel = factor(pn, levels = levels(both_fun$panel)), xmin = -xmax, xmax = xmax, ymin = 0, ymax = ymax)
}))
polys <- rbind(tri_fn(qnorm(0.995), ".01 < p ≤ .05"), tri_fn(qnorm(0.975), ".05 < p ≤ .10"), tri_fn(qnorm(0.95), "p > .10"))
polys$region <- factor(polys$region, levels = c(".01 < p ≤ .05", ".05 < p ≤ .10", "p > .10"))
means_fun <- data.frame(
  panel = factor(rep(levels(both_fun$panel), each = 2), levels = levels(both_fun$panel)),
  Modality = factor(rep(c("Electrical", "Acoustic"), 2), levels = c("Electrical", "Acoustic")),
  g = c(e_main$g, a_main$g, rep_run$e_g, rep_run$a_g)
)
p_fun <- ggplot() +
  geom_rect(data = bg_fun, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = "p ≤ .01"), inherit.aes = FALSE) +
  geom_polygon(data = polys, aes(x = x, y = y, fill = region, group = interaction(panel, region))) +
  scale_fill_manual(name = "Two-sided p",
                    values = c("p ≤ .01" = "#BDBDBD", ".01 < p ≤ .05" = "#D9D9D9", ".05 < p ≤ .10" = "#EAEAEA", "p > .10" = "#FFFFFF"),
                    breaks = c("p ≤ .01", ".01 < p ≤ .05", ".05 < p ≤ .10", "p > .10"),
                    guide = guide_legend(override.aes = list(colour = "#8C8C8C", linewidth = 0.45))) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey20") +
  geom_vline(data = means_fun, aes(xintercept = g, colour = Modality), linetype = 2, linewidth = 0.5, show.legend = FALSE) +
  geom_point(data = both_fun, aes(x = g, y = se, colour = Modality, shape = Modality), size = 2.3, alpha = 0.92) +
  scale_colour_manual(values = pal_mod, name = "Stimulation") +
  scale_shape_manual(values = c(Electrical = 16, Acoustic = 17), name = "Stimulation") +
  scale_x_continuous(breaks = seq(-1.5, 1.5, by = 0.5), labels = function(x) gsub("-", "−", sprintf("%.1f", x))) +
  scale_y_reverse(limits = c(ymax, 0), expand = c(0, 0), breaks = seq(0, 0.5, by = 0.1)) +
  coord_cartesian(xlim = c(-xmax, xmax), expand = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "Active minus control retention (Hedges’ g)", y = "Standard error") +
  theme_classic(base_size = 10.5) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9.4, hjust = 0),
        legend.position = "bottom", legend.box = "vertical", panel.spacing = unit(14, "pt"),
        plot.margin = margin(6, 12, 6, 6))
save_fig(p_fun, "observed_vs_null_funnel", 8.6, 4.6)

# EEG windows vs matched retention figure
row_order <- c(
  "acoustic|SO/SWA|acute_evoked_or_ON", "acoustic|Spindle|acute_evoked_or_ON",
  "acoustic|SO/SWA|sustained_period_or_night", "acoustic|Spindle|sustained_period_or_night",
  "electrical|SO/SWA|post_train_gap", "electrical|Spindle|post_train_gap"
)
base_labels <- c(
  "acoustic|SO/SWA|acute_evoked_or_ON"         = "Acoustic: Click-evoked / stimulation-ON slow waves",
  "acoustic|Spindle|acute_evoked_or_ON"        = "Acoustic: Click-evoked / stimulation-ON spindles",
  "acoustic|SO/SWA|sustained_period_or_night"  = "Acoustic: Sustained period / night slow waves",
  "acoustic|Spindle|sustained_period_or_night" = "Acoustic: Sustained period / night spindles",
  "electrical|SO/SWA|post_train_gap"           = "Electrical: 1-min stimulus-free slow waves",
  "electrical|Spindle|post_train_gap"          = "Electrical: 1-min stimulus-free spindles"
)
w_fig <- eeg_pools[eeg_pools$scenario == "primary" & eeg_pools$k >= 3L, ]
w_fig$row_key <- paste(w_fig$modality, w_fig$target, w_fig$window, sep = "|")
k_by_key <- setNames(w_fig$k[w_fig$domain == "EEG"], w_fig$row_key[w_fig$domain == "EEG"])
row_labels <- setNames(sprintf("%s (k = %d)", base_labels, k_by_key[names(base_labels)]), names(base_labels))
w_fig <- w_fig[w_fig$row_key %in% row_order, ]
w_fig$y_pos <- match(w_fig$row_key, rev(row_order)) + ifelse(w_fig$domain == "EEG", 0.14, -0.14)
w_fig$Outcome <- factor(ifelse(w_fig$domain == "EEG", "Oscillatory EEG effect", "Post-sleep retention (same studies)"),
                        levels = c("Oscillatory EEG effect", "Post-sleep retention (same studies)"))
p_eeg <- ggplot(w_fig, aes(x = estimate, y = y_pos, colour = Outcome, shape = Outcome)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = 6.55, fill = "#FFF7F2", alpha = 0.7) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.45, ymax = 2.5, fill = "#F3F8FC", alpha = 0.7) +
  geom_hline(yintercept = 2.5, colour = "grey76", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey38", linewidth = 0.4) +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0, orientation = "y", linewidth = 0.72) +
  geom_point(size = 2.8) +
  scale_y_continuous(breaks = seq_along(rev(row_order)), labels = unname(row_labels[rev(row_order)]),
                     limits = c(0.45, 6.55), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(-1, 2.5, 0.5), limits = c(-1.05, 2.65),
                     labels = label_number(accuracy = 0.1, style_negative = "minus")) +
  scale_colour_manual(values = c("Oscillatory EEG effect" = "#008080", "Post-sleep retention (same studies)" = "#222222")) +
  scale_shape_manual(values = c("Oscillatory EEG effect" = 16, "Post-sleep retention (same studies)" = 18)) +
  labs(x = "Random-effects Hedges’ g (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "bottom", legend.justification = "right", plot.margin = margin(6, 14, 6, 8))
save_fig(p_eeg, "eeg_windows", 7.2, 4.0)

# Within-participant sample-size power curve figure
r_raw_med <- median(ipd_corr$r_post_active_post_sham)
r_grid <- seq(0.00, r_raw_med, length.out = 171)
sc_levels <- c("g = 0.40", "g = 0.20", "g = 0.10")
curve_df <- rbind(
  data.frame(r = r_grid, N = required_crossover_n(r_grid, 0.40), Scenario = sc_levels[1]),
  data.frame(r = r_grid, N = required_crossover_n(r_grid, 0.20), Scenario = sc_levels[2]),
  data.frame(r = r_grid, N = required_crossover_n(r_grid, 0.10), Scenario = sc_levels[3])
)
curve_df$Scenario <- factor(curve_df$Scenario, levels = sc_levels)
n_el_40 <- ceiling(required_crossover_n(r_emp_elec, 0.40)); n_el_20 <- ceiling(required_crossover_n(r_emp_elec, 0.20)); n_el_10 <- ceiling(required_crossover_n(r_emp_elec, 0.10))
n_ac_40 <- ceiling(required_crossover_n(r_emp_acou, 0.40)); n_ac_20 <- ceiling(required_crossover_n(r_emp_acou, 0.20)); n_ac_10 <- ceiling(required_crossover_n(r_emp_acou, 0.10))
n_85_40 <- ceiling(required_crossover_n(r_raw_med, 0.40));  n_85_20 <- ceiling(required_crossover_n(r_raw_med, 0.20));  n_85_10 <- ceiling(required_crossover_n(r_raw_med, 0.10))

lm_df <- data.frame(
  r = c(r_emp_elec, r_emp_elec, r_emp_elec, r_emp_acou, r_emp_acou, r_emp_acou, r_raw_med, r_raw_med, r_raw_med),
  N = c(n_el_40, n_el_20, n_el_10, n_ac_40, n_ac_20, n_ac_10, n_85_40, n_85_20, n_85_10),
  col = c("#0072B2", "#0072B2", "#0072B2", "#D55E00", "#D55E00", "#D55E00", "#4A4A4A", "#4A4A4A", "#4A4A4A"),
  lbl = paste0("N = ", format(c(n_el_40, n_el_20, n_el_10, n_ac_40, n_ac_20, n_ac_10, n_85_40, n_85_20, n_85_10), big.mark = ",", trim = TRUE)),
  x_lbl = c(r_emp_elec - 0.015, r_emp_elec - 0.015, r_emp_elec - 0.015, r_emp_acou + 0.015, r_emp_acou + 0.015, r_emp_acou + 0.015, r_raw_med + 0.015, r_raw_med + 0.015, r_raw_med + 0.015),
  y_lbl = c(n_el_40 * 1.28, n_el_20 * 1.30, n_el_10 * 1.28, n_ac_40 * 1.24, n_ac_20 * 1.18, n_ac_10 * 1.16, n_85_40, n_85_20, n_85_10),
  hj = c(1, 1, 1, 0, 0, 0, 0, 0, 0),
  stringsAsFactors = FALSE
)
vl_df <- data.frame(r = c(r_emp_elec, r_emp_acou, r_raw_med), ymax = c(n_el_10, n_ac_10, n_85_10),
                    col = c("#0072B2", "#D55E00", "#555555"))

p_pwr <- ggplot() +
  annotate("rect", xmin = -0.01, xmax = 0.98, ymin = 7, ymax = 37, fill = "#DCE6EE", alpha = 0.78) +
  annotate("segment", x = -0.01, xend = 0.98, y = 7, yend = 7, colour = "#8FA6B8", linewidth = 0.3, linetype = "dotted") +
  annotate("segment", x = -0.01, xend = 0.98, y = 37, yend = 37, colour = "#8FA6B8", linewidth = 0.3, linetype = "dotted") +
  geom_segment(data = vl_df, aes(x = r, xend = r, y = 6, yend = ymax),
               colour = vl_df$col, linetype = "dotted", linewidth = 0.55) +
  annotate("rect", xmin = 0.015, xmax = 0.555, ymin = 12.6, ymax = 20.8, fill = "#E4ECF2", colour = NA) +
  annotate("text", x = 0.025, y = 16.2, label = "Observed within-participant sample range (N = 7–37)",
           hjust = 0, vjust = 0.5, size = 3.1, colour = "#233D54", fontface = "bold") +
  geom_line(data = curve_df, aes(x = r, y = N, linetype = Scenario, colour = Scenario), linewidth = 1.0) +
  geom_point(data = lm_df, aes(x = r, y = N), fill = lm_df$col, colour = "white", shape = 21, size = 2.8, stroke = 0.5) +
  geom_text(data = lm_df, aes(x = x_lbl, y = y_lbl, label = lbl, hjust = hj), colour = lm_df$col, size = 2.95, fontface = "bold") +
  annotate("text", x = r_emp_elec - 0.015, y = 165, label = sprintf("Electrical\nmedian (r = .%02.0f)", 100 * r_emp_elec), hjust = 1, size = 2.85, colour = "#0072B2", lineheight = 0.94) +
  annotate("text", x = r_emp_acou + 0.015, y = 142, label = sprintf("Acoustic\nmedian (r = .%02.0f)", 100 * r_emp_acou), hjust = 0, size = 2.85, colour = "#D55E00", lineheight = 0.94) +
  annotate("text", x = r_raw_med - 0.018, y = 190, label = sprintf("Raw post-sleep recall\nmedian (r = .%02.0f)", 100 * r_raw_med), hjust = 1, size = 2.85, colour = "#4A4A4A", lineheight = 0.94) +
  scale_colour_manual(values = setNames(c("#2A6F7F", "#1B365D", "#52657A"), sc_levels), name = "Target effect") +
  scale_linetype_manual(values = setNames(c("4212", "solid", "22"), sc_levels), name = "Target effect") +
  scale_x_continuous(limits = c(-0.01, 0.98), breaks = seq(0, 0.8, by = 0.2), expand = c(0, 0)) +
  scale_y_log10(limits = c(6, 2200), breaks = c(10, 20, 50, 100, 200, 500, 1000, 1500), labels = comma_format(), expand = c(0, 0)) +
  labs(x = "Across-night retention change correlation (r)", y = "Within-participant N required for 80% power") +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "bottom", legend.key.width = unit(18, "pt"), plot.margin = margin(8, 12, 6, 8))
save_fig(p_pwr, "crossover_power", 6.5, 4.4)

cat("Analysis complete. Results written to outputs/results/ and figures to outputs/figures/.\n")
