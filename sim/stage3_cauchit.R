# Cauchit follow-up: error tails in the main study and Wald diagnostics
# at a 2% event rate. Uses stored replicates without refitting.
# Run from sim/: Rscript stage3_cauchit.R [dir=<results>] [link=cauchit]
# Output: tail_errors.csv, tail_ratios.csv, rare_wald.csv under stage3/.

# Locate sim/ before resolving relative input paths.
SIM_DIR <- local({
  ok <- function(d) length(d) == 1 && file.exists(file.path(d, "sim_functions.R"))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script <- if (length(arg)) sub("^--file=", "", arg) else tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(script) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    script <- rstudioapi::getSourceEditorContext()$path
  if (length(script) && nzchar(script)) {
    d <- dirname(normalizePath(script, mustWork = FALSE))
    if (ok(d)) return(d)
  }
  d <- normalizePath(getwd())
  repeat {
    if (ok(d)) return(d)
    if (ok(file.path(d, "sim"))) return(file.path(d, "sim"))
    if (dirname(d) == d) stop("cannot find sim_functions.R; set the working directory to the sim folder")
    d <- dirname(d)
  }
})
setwd(SIM_DIR)

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(key, default) {
  a <- grep(paste0("^", key, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^", key, "="), "", a[1]) else default
}
# Folder holding main/ and rare/: dir=<path>, or SIM_RESULTS set before source(),
# or the environment variable FIRTH_SIM_RESULTS, or results/ in this folder
in_root <- arg_value("dir", if (exists("SIM_RESULTS", globalenv())) get("SIM_RESULTS", globalenv()) else
           if (nzchar(Sys.getenv("FIRTH_SIM_RESULTS"))) Sys.getenv("FIRTH_SIM_RESULTS") else "results")
in_root <- normalizePath(in_root, mustWork = FALSE)
link    <- arg_value("link", "cauchit")          # another link only for testing
out_dir <- file.path(in_root, "stage3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_scheme <- function(scheme, pattern) {
  files <- list.files(file.path(in_root, scheme), paste0("^raw_", scheme, "_", link, pattern), full.names = TRUE)
  if (!length(files)) stop("no ", link, " raw files in ", file.path(in_root, scheme),
                           ". Run sim_run.R ", scheme, " first, or point dir= to its results folder.")
  d <- do.call(rbind, lapply(files, readRDS))
  d <- d[d$estimator %in% c("Firth", "Jeffreys"), ]
  d$n <- as.integer(sub(".*_n([0-9]+)_.*", "\\1", d$setting_id))
  d$err <- d$estimate - d$true
  d$ok  <- d$status == "ok" & is.finite(d$estimate)
  cat(sprintf("%s: %d files, %d rows\n", scheme, length(files), nrow(d)))
  d
}

# Intended common subset: all recorded fits in each replicate must succeed.
common_reps <- function(d) {
  ok <- aggregate(ok ~ setting_id + rep, data = unique(d[, c("setting_id", "rep", "estimator", "ok")]),
                  FUN = all)
  ok[ok$ok, c("setting_id", "rep")]
}

# A. upper tail of the estimation errors
main <- read_scheme("main", "_")
tail_summary <- function(g) {
  e <- g$err
  a <- abs(e)
  B <- length(e)
  o <- order(a, decreasing = TRUE)
  top <- function(f) o[seq_len(max(1, ceiling(f * B)))]
  sse <- sum(e^2)
  q <- quantile(a, c(0.5, 0.9, 0.95, 0.99), names = FALSE)
  t5 <- top(0.05)
  data.frame(replicates = B, bias = mean(e), rmse = sqrt(mean(e^2)),
             median_abs = q[1], q90 = q[2], q95 = q[3], q99 = q[4], max_abs = max(a),
             share_top1 = sum(e[top(0.01)]^2) / sse, share_top5 = sum(e[t5]^2) / sse,
             rmse_without_top1 = sqrt(mean(e[-top(0.01)]^2)),
             separated_all = mean(g$separated), separated_top5 = mean(g$separated[t5]),
             several_found_all = mean(g$n_roots > 1, na.rm = TRUE),
             several_found_top5 = mean(g$n_roots[t5] > 1, na.rm = TRUE))
}
summarise_tails <- function(d, subset_name) {
  d <- d[d$ok, ]
  keys <- unique(d[, c("setting_id", "n", "estimator", "coef")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
    g <- d[d$setting_id == keys$setting_id[k] & d$estimator == keys$estimator[k] & d$coef == keys$coef[k], ]
    cbind(keys[k, ], subset = subset_name, tail_summary(g))
  }))
  out[order(out$setting_id, out$coef, out$estimator), ]
}
cm <- common_reps(main)
tails <- rbind(summarise_tails(main, "own"),
               summarise_tails(merge(main, cm, by = c("setting_id", "rep")), "common"))
rownames(tails) <- NULL
write.csv(tails, file.path(out_dir, "tail_errors.csv"), row.names = FALSE)

# Firth / Jeffreys ratios on the common subset, averaged over coefficients as in Figure 2
com <- tails[tails$subset == "common", ]
ratio_of <- function(v) {
  w <- reshape(com[, c("setting_id", "n", "coef", "estimator", v)], idvar = c("setting_id", "n", "coef"),
               timevar = "estimator", direction = "wide")
  w[[paste0(v, ".Firth")]] / w[[paste0(v, ".Jeffreys")]]
}
keys <- unique(com[, c("setting_id", "n", "coef")])
keys <- keys[order(keys$setting_id, keys$coef), ]
rat <- data.frame(keys, rmse = ratio_of("rmse"), rmse_without_top1 = ratio_of("rmse_without_top1"),
                  median_abs = ratio_of("median_abs"), q95 = ratio_of("q95"))
rat <- aggregate(cbind(rmse, rmse_without_top1, median_abs, q95) ~ setting_id + n, data = rat, FUN = mean)
write.csv(rat, file.path(out_dir, "tail_ratios.csv"), row.names = FALSE)

cat("\nA. Firth / Jeffreys ratios over the", link, "settings (common subset, averaged over coefficients)\n")
print(sapply(rat[, c("rmse", "rmse_without_top1", "median_abs", "q95")], range), digits = 3)
fj <- com[com$estimator == "Firth", ]
cat(sprintf("\nFirth: share of the sum of squared errors from the largest 1%%: median %.2f, range %.2f to %.2f\n",
            median(fj$share_top1), min(fj$share_top1), max(fj$share_top1)))
cat(sprintf("Firth: share from the largest 5%%: median %.2f, range %.2f to %.2f\n",
            median(fj$share_top5), min(fj$share_top5), max(fj$share_top5)))
cat(sprintf("Firth: separated, all replicates %.2f, largest 5%% of errors %.2f (medians over settings)\n",
            median(fj$separated_all), median(fj$separated_top5)))
cat(sprintf("Firth: several roots found, all replicates %.3f, largest 5%% of errors %.3f (medians over settings)\n",
            median(fj$several_found_all, na.rm = TRUE), median(fj$several_found_top5, na.rm = TRUE)))

# B. Wald coverage with rare events
rare <- read_scheme("rare", "_.*_rate2\\.rds$")
rare_summary <- function(g) {
  g <- g[g$ok & is.finite(g$se) & g$se > 0, ]
  e <- g$err
  z <- e / g$se
  zq <- quantile(z, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  lower <- g$estimate - 1.96 * g$se
  upper <- g$estimate + 1.96 * g$se
  data.frame(replicates = nrow(g), bias = mean(e), sd = sd(g$estimate),
             mean_se = mean(g$se), rms_se = sqrt(mean(g$se^2)), R_SE = sd(g$estimate) / sqrt(mean(g$se^2)),
             coverage = mean(g$true >= lower & g$true <= upper),
             miss_below = mean(g$true < lower), miss_above = mean(g$true > upper),
             mean_z = mean(z), mean_z2 = mean(z^2),
             z_q025 = zq[1], z_q25 = zq[2], z_median = zq[3], z_q75 = zq[4], z_q975 = zq[5],
             separated = mean(g$separated))
}
keys <- unique(rare[, c("setting_id", "n", "estimator", "coef")])
rw <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
  g <- rare[rare$setting_id == keys$setting_id[k] & rare$estimator == keys$estimator[k] & rare$coef == keys$coef[k], ]
  cbind(keys[k, ], rare_summary(g))
}))
rw <- rw[order(rw$n, rw$coef, rw$estimator), ]
rownames(rw) <- NULL
write.csv(rw, file.path(out_dir, "rare_wald.csv"), row.names = FALSE)

cat("\nB. Rare events, event rate 2%,", link, "link, first slope (d1)\n")
print(rw[rw$coef == "d1", c("n", "estimator", "bias", "sd", "rms_se", "R_SE", "coverage",
                             "miss_below", "miss_above", "mean_z2", "z_q025", "z_q975")],
      digits = 3, row.names = FALSE)
cat("\nWritten to", out_dir, "\n")
