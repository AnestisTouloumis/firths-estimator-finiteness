# Run from sim/: Rscript sim_run.R <scheme> [quick] [R=<replicates>] [task=<i>]
# Schemes: main, sensitivity, rare, bias_n, heavy, all.
# quick: two settings, ten replicates each, saved under results_quick/.
# list: print the number of settings; task=i: run one setting (job arrays).
# Full runs save settings.rds and raw_<setting_id>.rds in results/<scheme>/.
# Each setting has its own random stream, so jobs can be run independently.

source("sim_functions.R")
library(parallel)

args <- commandArgs(trailingOnly = TRUE)
scheme <- if (length(args) == 0) "main" else args[1]
quick <- "quick" %in% args
R_arg <- grep("^R=", args, value = TRUE)
task <- grep("^task=", args, value = TRUE)
task <- if (length(task)) as.integer(sub("task=", "", task)) else NA
list_only <- "list" %in% args

base_seed <- 20261124
n_cores <- max(1, detectCores() - 1)
# Use socket workers on Windows, or when SIM_PSOCK=1.
use_psock <- .Platform$OS.type == "windows" || Sys.getenv("SIM_PSOCK") == "1"
links <- c("logit", "probit", "cloglog", "loglog", "cauchit")
n_grid <- c(30, 40, 50, 60, 70, 80, 90, 100, 200, 300, 400, 500)
designs <- data.frame(design = c("low", "high"), pi_d = c(0.5, 0.3), alpha_L = c(-0.5, -1.5))

scheme_spec <- function(scheme) {
  grid <- function(...) expand.grid(..., stringsAsFactors = FALSE)
  switch(scheme,
    main = list(
      settings = merge(grid(n = n_grid, p = c(3, 5), design = designs$design, link = links),
                       designs, by = "design", sort = FALSE),
      R = 1000, opts = list(n_starts = 4, profile = TRUE, reflect = TRUE)),
    sensitivity = list(
      settings = merge(grid(n = n_grid, p = c(3, 5), design = designs$design, link = links),
                       designs, by = "design", sort = FALSE),
      R = 200, opts = list(n_starts = 4, profile = FALSE, reflect = FALSE, sens_starts = 20)),
    rare = list(
      settings = transform(grid(n = n_grid, p = 3, target_rate = c(0.02, 0.05), link = links),
                           design = paste0("rate", 100 * target_rate), pi_d = 0.5, alpha_L = NA),
      R = 1000, opts = list(n_starts = 4, profile = TRUE, reflect = TRUE)),
    bias_n = list(
      settings = transform(grid(n = n_grid, p = 3, link = links),
                           design = "low", pi_d = 0.5, alpha_L = -0.5),
      R = 2000, opts = list(n_starts = 2, profile = FALSE, reflect = FALSE)),
    heavy = list(
      settings = transform(merge(grid(n = n_grid, p = 3, design = designs$design, link = links),
                                 designs, by = "design", sort = FALSE), covdist = "cauchy"),
      R = 1000, opts = list(n_starts = 4, profile = TRUE, reflect = TRUE)),
    stop("unknown scheme: ", scheme))
}

run_scheme <- function(scheme, scheme_index) {
  sp <- scheme_spec(scheme)
  settings <- sp$settings
  if (is.null(settings$covdist))     settings$covdist <- "normal"
  if (is.null(settings$target_rate)) settings$target_rate <- NA
  R <- if (quick) 10 else if (length(R_arg)) as.integer(sub("R=", "", R_arg)) else sp$R
  if (quick) settings <- settings[c(match("logit", settings$link), match("cloglog", settings$link)), ]
  settings$setting_id <- sprintf("%s_%s_n%d_p%d_%s", scheme, settings$link, settings$n,
                                 settings$p, settings$design)
  ints <- t(mapply(matched_intercept, settings$link, settings$p, settings$pi_d,
                   settings$alpha_L, settings$covdist, settings$target_rate))
  settings$alpha <- ints[, "alpha"]
  settings$event_rate <- ints[, "event_rate"]
  rownames(settings) <- NULL

  if (list_only) {
    cat(scheme, ":", nrow(settings), "settings\n")
    return(invisible())
  }
  out_dir <- file.path(if (quick) "results_quick" else "results", scheme)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\nScheme", scheme, ":", nrow(settings), "settings x", R, "replicates\n")
  if (is.na(task)) print(settings[, c("setting_id", "alpha", "event_rate")], digits = 4)

  # Separate L'Ecuyer-CMRG streams by scheme and setting, independent of scheduling.
  RNGkind("L'Ecuyer-CMRG")
  set.seed(base_seed + scheme_index)
  streams <- vector("list", nrow(settings))
  s <- .Random.seed
  for (i in seq_len(nrow(settings))) {
    streams[[i]] <- s
    s <- nextRNGStream(s)
  }

  # Check the script hashes, replicates, options and seed before resuming.
  # Even formatting changes require a new results folder.
  fp <- list(code = unname(tools::md5sum(c("sim_functions.R", "sim_run.R"))),
             R = R, opts = sp$opts, seed = base_seed + scheme_index)
  fp_file <- file.path(out_dir, "fingerprint.rds")
  if (file.exists(fp_file)) {
    if (!identical(readRDS(fp_file), fp))
      stop(out_dir, " holds results from different code or options. ",
           "Move it away or delete it, or run into a new results folder.")
  } else {
    if (length(list.files(out_dir, pattern = "^raw_.*[.]rds$"))) {
      stop(out_dir, " holds raw checkpoints without a fingerprint. ",
           "Preserve them and use a new results folder.")
    }
    tmp <- paste0(fp_file, ".tmp", Sys.getpid())
    saveRDS(fp, tmp)
    file.rename(tmp, fp_file)
  }
  sfile <- file.path(out_dir, "settings.rds")
  # Write metadata via a temporary file to avoid partial writes by array tasks.
  tmp <- tempfile(tmpdir = out_dir, fileext = ".rds")
  saveRDS(list(settings = settings, opts = sp$opts, R = R), tmp)
  file.rename(tmp, sfile)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

  run_setting <- function(i) {
    st <- settings[i, ]
    f <- file.path(out_dir, paste0("raw_", st$setting_id, ".rds"))
    if (file.exists(f)) return(f)  # Resume from completed settings.
    assign(".Random.seed", streams[[i]], envir = globalenv())
    t0 <- Sys.time()
    res <- do.call(rbind, lapply(seq_len(R), function(r) one_replicate(st, r, sp$opts)))
    res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    # Publish a checkpoint only after its RDS file has been written.
    tmp <- paste0(f, ".tmp", Sys.getpid())
    saveRDS(res, tmp)
    file.rename(tmp, f)
    message(sprintf("%-36s done in %.0f s", st$setting_id, res$seconds[1]))
    f
  }
  if (!is.na(task)) {
    if (task < 1 || task > nrow(settings)) stop("task must be between 1 and ", nrow(settings))
    run_setting(task)
  } else if (use_psock && n_cores > 1) {
    # Socket workers load the same functions and receive whole settings.
    cl <- makeCluster(min(n_cores, nrow(settings)), outfile = "")
    on.exit(stopCluster(cl), add = TRUE)
    clusterCall(cl, setwd, getwd())
    clusterEvalQ(cl, {
      source("sim_functions.R")
      RNGkind("L'Ecuyer-CMRG")
      NULL
    })
    invisible(parLapplyLB(cl, seq_len(nrow(settings)), run_setting))
  } else {
    invisible(mclapply(seq_len(nrow(settings)), run_setting,
                       mc.cores = n_cores, mc.preschedule = FALSE))
  }
}

all_schemes <- c("main", "sensitivity", "rare", "bias_n", "heavy")
todo <- if (scheme == "all") all_schemes else scheme
for (sc in todo) run_scheme(sc, match(sc, all_schemes))

cat("\nR ", R.version$major, ".", R.version$minor,
    ", brglm2 ", as.character(packageVersion("brglm2")),
    ", detectseparation ", as.character(packageVersion("detectseparation")), "\n", sep = "")
