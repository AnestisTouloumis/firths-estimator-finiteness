# Follow-up to the main simulation: replay detected multiple-root data sets
# and revisit cauchit ML fits. Run from sim/: Rscript stage2_multiplicity.R
# F-J: highest l_J; F-ML: highest log-likelihood; F-D: nearest Jeffreys
# estimate in its information metric; F-S: unique stable detected root.
# Stability uses the largest real part of the eigenvalues of I^{-1} J_F,
# with tolerance 1e-3. No tie-breaking for F-S.
# ML is refitted from up to 24 starts; this cannot certify global optimality.
# Replay requires the original R version and raw RDS files. Check replay
# and refit mismatches before interpreting results.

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
source("sim_functions.R")
library(parallel)

args     <- commandArgs(trailingOnly = TRUE)
# Folder holding main/ from the original run: dir=<path> on the command line, or
# SIM_RESULTS <- "<path>" set before source(), or the environment variable
# FIRTH_SIM_RESULTS, or results/ in this folder
in_root  <- if (length(grep("^dir=", args))) sub("dir=", "", grep("^dir=", args, value = TRUE)[1]) else
            if (exists("SIM_RESULTS", globalenv())) get("SIM_RESULTS", globalenv()) else
            if (nzchar(Sys.getenv("FIRTH_SIM_RESULTS"))) Sys.getenv("FIRTH_SIM_RESULTS") else "results"
in_root  <- normalizePath(in_root, mustWork = FALSE)
all_reps <- "all_reps" %in% args              # test mode: treat every data set as a target
in_dir   <- file.path(in_root, "main")
out_dir  <- file.path(in_root, "stage2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

base_seed <- 20261124                          # as in sim_run.R; main is scheme 1
n_cores   <- max(1, detectCores() - 1)
use_psock <- .Platform$OS.type == "windows" || Sys.getenv("SIM_PSOCK") == "1"

if (!file.exists(file.path(in_dir, "settings.rds")))
  stop("no settings.rds in ", in_dir, ". This script needs the raw output of the original run ",
       "(main/settings.rds and main/raw_*.rds). Point to the folder that contains main/ with ",
       "SIM_RESULTS <- \"<path>\" before source(), or dir=<path> with Rscript.")
n_raw <- length(list.files(in_dir, "^raw_.*\\.rds$"))
cat("Reading", n_raw, "raw files from", in_dir, "\n")
spec     <- readRDS(file.path(in_dir, "settings.rds"))
settings <- spec$settings
opts     <- modifyList(default_opts, spec$opts)
R        <- spec$R

RNGkind("L'Ecuyer-CMRG")
set.seed(base_seed + 1)
streams <- vector("list", nrow(settings))
s <- .Random.seed
for (i in seq_len(nrow(settings))) {
  streams[[i]] <- s
  s <- nextRNGStream(s)
}

## Random numbers for part 2 come from a separate seed, so that they do not
## disturb the replay of the setting's stream
with_seed <- function(seed, expr) {
  old <- get(".Random.seed", globalenv())
  on.exit(assign(".Random.seed", old, globalenv()))
  set.seed(seed, kind = "Mersenne-Twister")
  expr
}

## Per-root quantities: log-likelihood, l_J, fitted probabilities, Wald interval
## for d2, and stability under the information-preconditioned flow
describe_root <- function(b, X, y, m, link) {
  q <- quantities(b, X, y, m, link)
  J <- num_jacobian(function(z) {
    qq <- quantities(z, X, y, m, link)
    if (is.null(qq)) rep(NA_real_, length(z)) else qq$U_F
  }, b)
  ev <- if (all(is.finite(J))) Re(eigen(q$Iinv %*% J, only.values = TRUE)$values) else NA
  se <- sqrt(pmax(diag(q$Iinv), 0))
  list(b = b, loglik = q$loglik, lJ = q$lJ, pi = q$pi, I = q$I, se = se,
       stability = if (any(!is.finite(ev))) "indeterminate"
                   else if (max(ev) < -1e-3) "stable"
                   else if (max(ev) > 1e-3) "unstable" else "indeterminate")
}

analyse_roots <- function(cands, X, y, m, link, beta0, bJ, jd2) {
  roots <- lapply(cands, function(cd) describe_root(cd$b, X, y, m, link))
  k <- length(roots)
  lJ <- sapply(roots, `[[`, "lJ"); ll <- sapply(roots, `[[`, "loglik")
  stab <- sapply(roots, `[[`, "stability")
  iFJ <- which.max(lJ)
  iML <- which.max(ll)
  IJ <- if (any(is.na(bJ))) NULL else quantities(bJ, X, y, m, link)$I
  dJ <- if (is.null(IJ)) rep(NA, k) else sapply(roots, function(r) drop(t(r$b - bJ) %*% IJ %*% (r$b - bJ)))
  iD <- if (all(is.na(dJ))) NA else which.min(dJ)
  Imet <- if (is.null(IJ)) roots[[iFJ]]$I else IJ
  pairs <- combn(k, 2)
  slopes <- -1
  sign_diff <- any(apply(pairs, 2, function(ij)
    any(sign(roots[[ij[1]]]$b[slopes]) * sign(roots[[ij[2]]]$b[slopes]) < 0)))
  max_dprob <- max(apply(pairs, 2, function(ij) max(abs(roots[[ij[1]]]$pi - roots[[ij[2]]]$pi))))
  max_dist <- sqrt(max(apply(pairs, 2, function(ij) {
    d <- roots[[ij[1]]]$b - roots[[ij[2]]]$b
    drop(t(d) %*% Imet %*% d)
  })))
  n_stable <- sum(stab == "stable")
  FS <- if (any(stab == "indeterminate")) "indeterminate"
        else if (n_stable == 1) "one" else if (n_stable > 1) "several" else "none"
  ## performance of a rule's root: squared error, and the d2 Wald interval
  perf <- function(i) {
    if (is.na(i)) return(c(sq_err = NA, cover = NA, excludes0 = NA))
    r <- roots[[i]]
    lo <- r$b[jd2] - 1.96 * r$se[jd2]
    hi <- r$b[jd2] + 1.96 * r$se[jd2]
    c(sq_err = sum((r$b - beta0)^2), cover = lo <= beta0[jd2] && beta0[jd2] <= hi,
      excludes0 = lo > 0 || hi < 0)
  }
  iS <- if (FS == "one") which(stab == "stable") else NA
  pr <- rbind(FJ = perf(iFJ), FML = perf(iML), FD = perf(iD), FS = perf(iS))
  data.frame(n_roots = k, sign_diff = sign_diff, max_dprob = max_dprob, max_dist = max_dist,
             FJ_vs_FML = iFJ != iML, FJ_vs_FD = if (is.na(iD)) NA else iFJ != iD,
             FJ_stability = stab[iFJ], n_stable = n_stable, FS = FS,
             FS_vs_FJ = if (is.na(iS)) NA else iS != iFJ,
             sq_err_FJ = pr["FJ", "sq_err"], sq_err_FML = pr["FML", "sq_err"],
             sq_err_FD = pr["FD", "sq_err"], sq_err_FS = pr["FS", "sq_err"],
             cover_FJ = pr["FJ", "cover"], cover_FML = pr["FML", "cover"],
             cover_FD = pr["FD", "cover"], cover_FS = pr["FS", "cover"],
             excl0_FJ = pr["FJ", "excludes0"], excl0_FML = pr["FML", "excludes0"],
             excl0_FD = pr["FD", "excludes0"], excl0_FS = pr["FS", "excludes0"])
}

## Multistart maximum likelihood: BFGS on -l from each start, finished by Newton
## steps on U_ML, kept if the scale-aware residual is small and the Hessian is
## negative definite. Returns the kept point with the largest log-likelihood.
ml_multistart <- function(X, y, m, link, starts) {
  nll <- function(b) {
    q <- quantities(b, X, y, m, link, "ml")
    if (is.finite(q$loglik)) -q$loglik else 1e300
  }
  gr <- function(b) {
    g <- -quantities(b, X, y, m, link, "ml")$U_ML
    if (all(is.finite(g))) g else rep(0, length(b))
  }
  best <- NULL
  for (s0 in starts) {
    o <- tryCatch(optim(s0, nll, gr, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14)),
                  error = function(e) NULL)
    if (is.null(o)) next
    b <- polish(o$par, X, y, m, link, "U_ML")
    q <- quantities(b, X, y, m, link, "ml")
    if (!is.finite(q$loglik) || scaled_resid(q$U_ML, b) > 1e-6) next
    H <- num_jacobian(function(z) quantities(z, X, y, m, link, "ml")$U_ML, b)
    if (any(!is.finite(H)) || max(eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values) >= 0) next
    if (is.null(best) || q$loglik > best$loglik) best <- list(b = b, loglik = q$loglik)
  }
  best
}

run_setting <- function(i) {
  st <- settings[i, ]
  raw <- readRDS(file.path(in_dir, paste0("raw_", st$setting_id, ".rds")))
  p <- st$p
  link <- st$link
  beta0 <- c(st$alpha, true_slopes(p)); jd2 <- 3   # columns: intercept, d1, d2, ...
  firth <- raw[raw$estimator == "Firth", ]; jeff <- raw[raw$estimator == "Jeffreys", ]
  ml <- raw[raw$estimator == "ML", ]
  per_rep <- function(tab, col) tapply(tab[[col]], tab$rep, `[`, 1)
  n_roots <- per_rep(firth, "n_roots")
  multi <- as.integer(names(n_roots)[!is.na(n_roots) & n_roots >= 2])
  if (all_reps) multi <- sort(unique(raw$rep))

  ## part 2 targets: cauchit settings only
  ml_targets <- integer(0)
  ml_group <- character(0)
  if (link == "cauchit" || all_reps) {
    ml_ok <- tapply(ml$status == "ok", ml$rep, all)
    err <- tapply((ml$estimate - ml$true)^2, ml$rep, sum)
    ok_reps <- as.integer(names(ml_ok)[ml_ok])
    big <- head(ok_reps[order(-err[as.character(ok_reps)])], 10)
    mr <- intersect(multi, ok_reps)
    rest <- setdiff(ok_reps, c(big, mr))
    rnd <- with_seed(2026 + i, if (length(rest) > 20) sample(rest, 20) else rest)
    ml_targets <- c(big, mr, rnd)
    ml_group <- c(rep("largest_error", length(big)), rep("multiple_roots", length(mr)),
                  rep("random", length(rnd)))
  }

  assign(".Random.seed", streams[[i]], envir = globalenv())
  out1 <- list()
  out2 <- list()
  bad_replay <- 0L
  bad_refit <- 0L
  er <- per_rep(raw, "event_rate"); sp <- per_rep(raw, "separated")
  for (r in seq_len(R)) {
    ## replay one_replicate's random draws: design, responses, starting values
    repeat {
      X <- cbind(1, gen_covariates(st$n, p, st$pi_d, st$covdist))
      if (qr(X)$rank == p) break
    }
    m <- rep(1, st$n)
    y <- rbinom(st$n, m, link_funs[[link]]$G(drop(X %*% beta0)))
    starts <- make_starts(X, opts$n_starts)
    targeted <- r %in% multi || r %in% ml_targets
    if (!targeted) next
    sep <- is_separated(X, y, m)
    if (abs(mean(y) - er[[as.character(r)]]) > 1e-12 || sep != sp[[as.character(r)]]) {
      bad_replay <- bad_replay + 1L
      next
    }
    if (r %in% multi) {
      f <- fit_br(X, y, m, link, "firth", starts = starts)
      stored <- firth$estimate[firth$rep == r]
      if (f$status != "ok" || max(abs(f$coef - stored)) > 1e-6) bad_refit <- bad_refit + 1L
      if (f$status == "ok" && length(f$cands) >= 2) {
        bJ <- jeff$estimate[jeff$rep == r]
        out1[[length(out1) + 1]] <- cbind(
          data.frame(setting_id = st$setting_id, link = link, n = st$n, p = p,
                     design = st$design, rep = r, separated = sep),
          analyse_roots(f$cands, X, y, m, link, beta0, bJ, jd2))
      }
    }
    if (r %in% ml_targets) {
      b_old <- ml$estimate[ml$rep == r]
      ll_old <- quantities(b_old, X, y, m, link, "ml")$loglik
      fF <- firth$estimate[firth$rep == r]
      fJ <- jeff$estimate[jeff$rep == r]
      scl <- pmax(apply(abs(X), 2, max), 1e-8)
      rnd_starts <- with_seed(100000 * i + r, lapply(1:20, function(k) rnorm(p, sd = 3) / scl))
      st_ml <- c(list(b_old, rep(0, p)), Filter(function(z) all(is.finite(z)), list(fF, fJ)), rnd_starts)
      best <- ml_multistart(X, y, m, link, st_ml)
      out2[[length(out2) + 1]] <- data.frame(
        setting_id = st$setting_id, n = st$n, p = p, design = st$design, rep = r,
        group = ml_group[match(r, ml_targets)], loglik_stored = ll_old,
        loglik_best = if (is.null(best)) NA else best$loglik,
        gain = if (is.null(best)) NA else best$loglik - ll_old,
        max_coef_diff = if (is.null(best)) NA else max(abs(best$b - b_old)))
    }
  }
  res <- list(roots = do.call(rbind, out1), ml = do.call(rbind, out2),
              check = data.frame(setting_id = st$setting_id, targets = length(multi),
                                 bad_replay = bad_replay, bad_refit = bad_refit))
  saveRDS(res, file.path(out_dir, paste0("stage2_", st$setting_id, ".rds")))
  message(sprintf("%-36s %4d multi-root, %3d ML checks, replay failures %d, refit mismatches %d",
                  st$setting_id, length(multi), length(ml_targets), bad_replay, bad_refit))
  res
}

idx <- seq_len(nrow(settings))
res <- if (use_psock && n_cores > 1) {
  cl <- makeCluster(min(n_cores, length(idx)), outfile = "")
  clusterCall(cl, setwd, getwd())
  clusterExport(cl, setdiff(ls(), "cl"))
  clusterEvalQ(cl, { source("sim_functions.R"); RNGkind("L'Ecuyer-CMRG"); NULL })
  out <- parLapplyLB(cl, idx, run_setting)
  stopCluster(cl)
  out
} else mclapply(idx, run_setting, mc.cores = n_cores, mc.preschedule = FALSE)

failed <- vapply(res, inherits, TRUE, "try-error")
if (any(failed)) {
  print(res[failed])
  stop("some settings failed")
}
roots <- do.call(rbind, lapply(res, `[[`, "roots"))
mlchk <- do.call(rbind, lapply(res, `[[`, "ml"))
check <- do.call(rbind, lapply(res, `[[`, "check"))
write.csv(roots, file.path(out_dir, "multiplicity_by_dataset.csv"), row.names = FALSE)
write.csv(mlchk, file.path(out_dir, "cauchit_ml_check.csv"), row.names = FALSE)
write.csv(check, file.path(out_dir, "replay_check.csv"), row.names = FALSE)
cat("\nReplay failures:", sum(check$bad_replay), " refit mismatches:", sum(check$bad_refit), "\n")

# Detected multiplicity, from the stored results of every data set
allraw <- do.call(rbind, lapply(settings$setting_id, function(id) {
  d <- readRDS(file.path(in_dir, paste0("raw_", id, ".rds")))
  d <- d[d$estimator == "Firth" & d$coef == "(Intercept)", c("setting_id", "rep", "separated", "n_roots", "status")]
  d$link <- settings$link[settings$setting_id == id]
  d$n <- settings$n[settings$setting_id == id]
  d
}))
allraw$multi <- !is.na(allraw$n_roots) & allraw$n_roots >= 2
freq <- do.call(rbind, lapply(split(allraw, allraw$link), function(d) data.frame(
  link = d$link[1], data_sets = nrow(d), multi = sum(d$multi),
  multi_given_sep = sprintf("%d/%d", sum(d$multi & d$separated), sum(d$separated)),
  multi_given_nonsep = sprintf("%d/%d", sum(d$multi & !d$separated), sum(!d$separated)))))
write.csv(freq, file.path(out_dir, "detected_multiplicity.csv"), row.names = FALSE)

# Main-text table: by link, conditional on detected multiplicity
pct <- function(x) if (all(is.na(x))) NA else sprintf("%d/%d", sum(x, na.rm = TRUE), sum(!is.na(x)))
tab <- if (is.null(roots)) NULL else do.call(rbind, lapply(split(roots, roots$link), function(d) data.frame(
  link = d$link[1], multi_root_sets = nrow(d),
  slope_sign_differs = pct(d$sign_diff), FJ_vs_FML = pct(d$FJ_vs_FML), FJ_vs_FD = pct(d$FJ_vs_FD),
  FJ_unstable = pct(d$FJ_stability == "unstable"),
  FS_one = pct(d$FS == "one"), FS_several = pct(d$FS == "several"),
  FS_none = pct(d$FS == "none"), FS_indeterminate = pct(d$FS == "indeterminate"),
  median_max_dprob = median(d$max_dprob), max_max_dprob = max(d$max_dprob),
  mse_FJ = mean(d$sq_err_FJ), mse_FML = mean(d$sq_err_FML),
  mse_FD = mean(d$sq_err_FD, na.rm = TRUE), mse_FS = mean(d$sq_err_FS, na.rm = TRUE),
  cover_FJ = mean(d$cover_FJ), cover_FML = mean(d$cover_FML),
  cover_FD = mean(d$cover_FD, na.rm = TRUE), cover_FS = mean(d$cover_FS, na.rm = TRUE),
  excl0_differs_FJ_FML = pct(d$excl0_FJ != d$excl0_FML))))
write.csv(tab, file.path(out_dir, "multiplicity_by_link.csv"), row.names = FALSE)
if (!is.null(roots)) write.csv(aggregate(cbind(multi_root_sets = 1, FJ_vs_FML = FJ_vs_FML, FJ_unstable = FJ_stability == "unstable") ~
                                 link + n + separated, data = roots, FUN = sum),
                               file.path(out_dir, "multiplicity_by_link_n_separation.csv"), row.names = FALSE)

# Cauchit ML check
if (!is.null(mlchk)) {
  mlsum <- do.call(rbind, lapply(split(mlchk, mlchk$group), function(d) data.frame(
    group = d$group[1], checked = nrow(d),
    higher_loglik_found = sum(d$gain > 1e-6, na.rm = TRUE),
    max_gain = suppressWarnings(max(d$gain, na.rm = TRUE)),
    max_coef_diff = suppressWarnings(max(d$max_coef_diff[d$gain > 1e-6], na.rm = TRUE)))))
  write.csv(mlsum, file.path(out_dir, "cauchit_ml_summary.csv"), row.names = FALSE)
  print(mlsum, row.names = FALSE)
}
print(freq, row.names = FALSE)
print(tab, row.names = FALSE)
cat("\nR", paste(R.version$major, R.version$minor, sep = "."),
    "| brglm2", format(packageVersion("brglm2")),
    "| detectseparation", format(packageVersion("detectseparation")), "\n")
