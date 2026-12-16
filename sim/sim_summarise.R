# Run from sim/: Rscript sim_summarise.R <scheme> [quick]
# Read stored replicates and write CSV summaries to results/<scheme>/
# (results_quick/<scheme>/ for quick runs).
# Coefficient and profile summaries are conditional on separation status when
# restricted to separated or nonseparated data. ML uses nonseparated data only.
# See sim/README.md for the definitions of the seven output tables.

args <- commandArgs(trailingOnly = TRUE)
scheme <- if (length(args) == 0) "main" else args[1]
root <- if ("quick" %in% args) "results_quick" else "results"
z <- qnorm(0.975)

mcse_mean <- function(x) sd(x) / sqrt(length(x))
mcse_prop <- function(p, n) sqrt(p * (1 - p) / n)
rbind_fill <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (length(lst) == 0) return(NULL)
  nm <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) {
    d[setdiff(nm, names(d))] <- NA
    d[nm]
  }))
}
subsets <- list(all          = function(d) rep(TRUE, nrow(d)),
                separated    = function(d) d$separated,
                nonseparated = function(d) !d$separated)
by_groups <- function(d, cols) split(d, d[cols], drop = TRUE)
write_out <- function(x, dir, name) {
  if (is.null(x) || nrow(x) == 0) return(invisible())
  write.csv(x, file.path(dir, name), row.names = FALSE)
  cat(sprintf("  %-28s %5d rows\n", name, nrow(x)))
}

summarise_scheme <- function(scheme) {
  dir <- file.path(root, scheme)
  meta <- readRDS(file.path(dir, "settings.rds"))
  settings <- meta$settings
  raw <- do.call(rbind, lapply(list.files(dir, "^raw_.*\\.rds$", full.names = TRUE), readRDS))
  sc <- intersect(c("setting_id", "link", "n", "p", "design", "covdist", "target_rate",
                    "alpha", "event_rate"), names(settings))
  cat("Scheme", scheme, ":", length(unique(raw$setting_id)), "settings\n")

  # Coefficient summaries and Wald intervals.
  coef_summary <- function(d) {
    ok <- d$status == "ok" & is.finite(d$estimate)
    N <- nrow(d)
    S <- sum(ok)
    if (S < 2) return(data.frame(N = N, S = S))
    e <- d$estimate[ok] - d$true[ok]
    se <- d$se[ok]
    lo <- d$estimate[ok] - z * se
    hi <- d$estimate[ok] + z * se
    cover <- d$true[ok] >= lo & d$true[ok] <= hi
    C <- sum(cover, na.rm = TRUE)
    data.frame(N = N, S = S, true = d$true[1], mean = mean(d$estimate[ok]),
      bias = mean(e), bias_mcse = mcse_mean(e),
      rel_bias_pct = if (d$true[1] != 0) 100 * mean(e) / d$true[1] else NA,
      median_bias = median(e), sd = sd(d$estimate[ok]),
      mean_se = mean(se), se_sd_ratio = mean(se) / sd(d$estimate[ok]),
      rmse = sqrt(mean(e^2)), mse_mcse = mcse_mean(e^2),
      mae = mean(abs(e)), mdae = median(abs(e)),
      pu = mean(e < 0), pu_mcse = mcse_prop(mean(e < 0), S),
      max_abs_est = max(abs(d$estimate[ok])),
      wald_cov = C / S, wald_cov_mcse = mcse_prop(C / S, S),
      wald_miss_low = mean(d$true[ok] < lo), wald_miss_high = mean(d$true[ok] > hi),
      wald_cov_lower_bound = C / N, wald_cov_upper_bound = (C + N - S) / N,
      wald_width_median = median(2 * z * se))
  }
  cs <- rbind_fill(lapply(names(subsets), function(sub) {
    rbind_fill(lapply(by_groups(raw, c("setting_id", "estimator", "coef")), function(d) {
      if (d$estimator[1] == "ML" && sub != "nonseparated") return(NULL)
      d <- d[subsets[[sub]](d), ]
      if (nrow(d) == 0) return(NULL)
      cbind(d[1, c("setting_id", "estimator", "coef")], subset = sub, coef_summary(d))
    }))
  }))
  write_out(merge(settings[, sc], cs, by = "setting_id"), dir, "coef_summary.csv")

  # Use intercept rows to count each data set once per estimator.
  ds <- raw[raw$coef == "(Intercept)", ]
  ss <- rbind_fill(lapply(split(ds, ds$setting_id), function(d) {
    f <- function(est, fun) fun(d[d$estimator == est, ])
    data.frame(setting_id = d$setting_id[1], R = length(unique(d$rep)),
      pct_separated  = 100 * mean(d$separated[d$estimator == "ML"]),
      pct_constant_y = 100 * mean(d$constant_y[d$estimator == "ML"]),
      total_redraws  = sum(d$redraws[d$estimator == "ML"]),
      ML_fail_nonsep = f("ML", function(x) sum(x$status == "failed")),
      Firth_fail     = f("Firth", function(x) sum(x$status == "failed")),
      Jeffreys_fail  = f("Jeffreys", function(x) sum(x$status == "failed")),
      pct_multi_Firth    = 100 * f("Firth", function(x) mean(x$n_roots > 1, na.rm = TRUE)),
      pct_multi_Jeffreys = 100 * f("Jeffreys", function(x) mean(x$n_roots > 1, na.rm = TRUE)),
      pct_default_failed_Firth        = 100 * f("Firth", function(x) mean(x$default == "failed")),
      pct_default_other_root_Firth    = 100 * f("Firth", function(x) mean(x$default == "other_root")),
      pct_default_failed_Jeffreys     = 100 * f("Jeffreys", function(x) mean(x$default == "failed")),
      pct_default_other_root_Jeffreys = 100 * f("Jeffreys", function(x) mean(x$default == "other_root")),
      cal_ML_nonsep    = f("ML", function(x) mean(x$cal, na.rm = TRUE)),
      cal_Firth        = f("Firth", function(x) mean(x$cal, na.rm = TRUE)),
      cal_Jeffreys     = f("Jeffreys", function(x) mean(x$cal, na.rm = TRUE)),
      cal_Firth_mcse   = f("Firth", function(x) mcse_mean(na.omit(x$cal))),
      cal_Jeffreys_mcse = f("Jeffreys", function(x) mcse_mean(na.omit(x$cal))),
      cal_Firth_sep    = f("Firth", function(x) mean(x$cal[x$separated], na.rm = TRUE)),
      cal_Jeffreys_sep = f("Jeffreys", function(x) mean(x$cal[x$separated], na.rm = TRUE)),
      seconds = d$seconds[1])
  }))
  write_out(merge(settings[, sc], ss, by = "setting_id"), dir, "setting_summary.csv")

  # Paired Firth minus Jeffreys differences.
  # Positive squared or absolute error differences favour Jeffreys.
  w <- merge(raw[raw$estimator == "Firth", c("setting_id", "rep", "coef", "separated", "true", "estimate", "status")],
             raw[raw$estimator == "Jeffreys", c("setting_id", "rep", "coef", "estimate", "status")],
             by = c("setting_id", "rep", "coef"), suffixes = c(".F", ".J"))
  w <- w[w$status.F == "ok" & w$status.J == "ok", ]
  pf <- rbind_fill(lapply(names(subsets), function(sub) {
    ww <- w[subsets[[sub]](w), ]
    rbind_fill(lapply(by_groups(ww, c("setting_id", "coef")), function(d) {
      dsq <- (d$estimate.F - d$true)^2 - (d$estimate.J - d$true)^2
      dab <- abs(d$estimate.F - d$true) - abs(d$estimate.J - d$true)
      dbi <- d$estimate.F - d$estimate.J
      data.frame(setting_id = d$setting_id[1], coef = d$coef[1], subset = sub, n_pairs = nrow(d),
                 diff_mse = mean(dsq), diff_mse_mcse = mcse_mean(dsq),
                 diff_mae = mean(dab), diff_mae_mcse = mcse_mean(dab),
                 mean_diff_estimate = mean(dbi), mean_diff_estimate_mcse = mcse_mean(dbi),
                 pct_identical = 100 * mean(abs(dbi) < 1e-6))
    }))
  }))
  write_out(pf, dir, "paired_firth_jeffreys.csv")

  # Profile likelihood sets for d2.
  if ("prof_status" %in% names(raw) && any(!is.na(raw$prof_status))) {
    pr <- raw[raw$estimator %in% c("ML", "Jeffreys") & raw$coef == "d2", ]
    ps <- rbind_fill(lapply(names(subsets), function(sub) {
      rbind_fill(lapply(by_groups(pr, c("setting_id", "estimator")), function(d) {
        if (d$estimator[1] == "ML" && sub != "nonseparated") return(NULL)
        d <- d[subsets[[sub]](d), ]
        N <- nrow(d)
        if (N == 0) return(NULL)
        okp <- !is.na(d$prof_status) & d$prof_status == "ok"
        S <- sum(okp)
        C <- sum(d$prof_cover[okp])
        Ch <- sum(d$prof_hull_cover[okp])
        data.frame(setting_id = d$setting_id[1], estimator = d$estimator[1], subset = sub,
          N = N, S = S, C = C,
          cov = C / S, cov_mcse = mcse_prop(C / S, S),
          cov_lower_bound = C / N, cov_upper_bound = (C + N - S) / N,
          hull_cov = Ch / S,
          pct_multicomponent = 100 * mean(d$prof_ncomp[okp] > 1),
          pct_open = 100 * mean(d$prof_status == "open", na.rm = TRUE),
          pct_failed = 100 * (N - sum(!is.na(d$prof_status))) / N,
          pct_higher_max = 100 * mean(d$prof_higher_max[okp]),
          median_length = median(d$prof_upper[okp] - d$prof_lower[okp]))
      }))
    }))
    write_out(merge(settings[, sc], ps, by = "setting_id"), dir, "profile_summary.csv")
  }

  # Empirical and predicted first-order bias.
  # Scale both biases by n. For ML the comparison is conditional on nonseparation.
  bp <- rbind_fill(lapply(by_groups(raw, c("setting_id", "estimator", "coef")), function(d) {
    d <- d[d$status == "ok" & is.finite(d$estimate), ]
    if (nrow(d) < 2) return(NULL)
    n <- settings$n[match(d$setting_id[1], settings$setting_id)]
    e <- d$estimate - d$true
    data.frame(setting_id = d$setting_id[1], estimator = d$estimator[1], coef = d$coef[1], n = n,
      S = nrow(d), n_bias = n * mean(e), n_bias_mcse = n * mcse_mean(e),
      n_pred_bias = n * mean(d$pred_bias, na.rm = TRUE),
      z_diff = (mean(e) - mean(d$pred_bias, na.rm = TRUE)) / mcse_mean(e))
  }))
  write_out(merge(settings[, setdiff(sc, "n")], bp, by = "setting_id"), dir, "bias_prediction.csv")

  # Reflection check by data set.
  if (any(!is.na(raw$refl_diff))) {
    rf <- raw[!is.na(raw$refl_diff) & raw$status == "ok", ]
    rc <- rbind_fill(lapply(by_groups(rf, c("setting_id", "estimator")), function(d) {
      md <- tapply(abs(d$refl_diff), d$rep, max)
      data.frame(setting_id = d$setting_id[1], estimator = d$estimator[1], n_datasets = length(md),
                 max_abs_diff = max(md), pct_diff_gt_1e6 = 100 * mean(md > 1e-6),
                 pct_diff_gt_1e3 = 100 * mean(md > 1e-3))
    }))
    write_out(rc, dir, "reflection_check.csv")
  }

  # Sensitivity to additional starts and standardization.
  if (any(!is.na(raw$est_many))) {
    sv <- raw[raw$estimator %in% c("Firth", "Jeffreys") & raw$status == "ok", ]
    sn <- rbind_fill(lapply(by_groups(sv, c("setting_id", "estimator")), function(d) {
      dm <- tapply(abs(d$est_many - d$estimate), d$rep, max)
      dd <- tapply(abs(d$est_std - d$estimate), d$rep, max)
      gain <- tapply(d$lJ_gain_many, d$rep, `[`, 1)
      data.frame(setting_id = d$setting_id[1], estimator = d$estimator[1], n_datasets = length(dm),
        pct_changed_20starts = 100 * mean(dm > 1e-4, na.rm = TRUE),
        pct_lJ_gain_20starts = 100 * mean(gain > 1e-6, na.rm = TRUE),
        max_lJ_gain = max(gain, na.rm = TRUE),
        pct_changed_standardized = 100 * mean(dd > 1e-4, na.rm = TRUE),
        pct_failed_20starts = 100 * mean(is.na(dm)), pct_failed_standardized = 100 * mean(is.na(dd)))
    }))
    write_out(sn, dir, "sensitivity_check.csv")
  }
}

todo <- if (scheme == "all") c("main", "sensitivity", "rare", "bias_n", "heavy") else scheme
for (sc in todo) if (dir.exists(file.path(root, sc))) summarise_scheme(sc)
