# Sections 4.2 and S2.8: random-design searches.
# Run from the repository root with Rscript R/sec4_search.R or source().
# Results are printed; session information goes to output/sec4_search/.

source("R/setup.R")

search_dir <- output_dir("sec4_search")
writeLines(capture.output(sessionInfo()), file.path(search_dir, "sessionInfo.txt"))

library(parallel)
# Table S4: 3500 logit data sets with 160 starts and an independent grid scan,
# plus 500 probit data sets. FIRTH_QUICK=TRUE reduces the random-design search;
# Each data set has its own seed, independent of the number of workers.

library(brglm2)
library(nleqslv)

QUICK <- as.logical(Sys.getenv("FIRTH_QUICK", "FALSE"))   # 20 data sets per class and 40 starts
DO_GRID <- !QUICK  # Skip the independent grid scan in a quick run.
NCORES <- as.integer(Sys.getenv("FIRTH_NCORES", max(1, detectCores() - 1)))
SEED <- 2026

nsets <- if (QUICK) c(A = 20, B = 20, C = 20, D = 20) else c(A = 500, B = 500, C = 2000, D = 500)
nstarts <- if (QUICK) 40 else 160
nprobit <- if (QUICK) 20 else 500

# links, l_J and U_F
links <- list(
  logit  = list(G = function(u) plogis(u), g = function(u) dlogis(u),
                lG = function(u) plogis(u, log.p = TRUE),
                l1G = function(u) plogis(-u, log.p = TRUE),
                dlg = function(u) 1 - 2 * plogis(u)),           # g'/g
  probit = list(G = function(u) pnorm(u), g = function(u) dnorm(u),
                lG = function(u) pnorm(u, log.p = TRUE),
                l1G = function(u) pnorm(-u, log.p = TRUE),
                dlg = function(u) -u)
)

# Log-scale weights reduce underflow in omega = g^2 / {G (1 - G)}.
log_omega <- function(u, L) 2 * log(L$g(u)) - L$lG(u) - L$l1G(u)

lJ <- function(beta, X, m, y, L) {
  eta <- drop(X %*% beta)
  w <- m * exp(log_omega(eta, L))
  ll <- sum(y * L$lG(eta) + (m - y) * L$l1G(eta))
  ld <- determinant(crossprod(X, w * X))$modulus
  if (!is.finite(ld)) return(-1e300)
  ll + 0.5 * ld
}

# Firth's adjusted score U_F = U_ML + A_F (expected-information form)
UF <- function(beta, X, m, y, L) {
  eta <- drop(X %*% beta)
  w <- m * exp(log_omega(eta, L))
  Fi <- tryCatch(solve(crossprod(X, w * X)), error = function(e) NULL)
  if (is.null(Fi)) return(rep(NA_real_, ncol(X)))
  h <- w * rowSums((X %*% Fi) * X)
  kappa <- exp(log(L$g(eta)) - L$lG(eta) - L$l1G(eta))   # g / {G(1 - G)}
  drop(crossprod(X, kappa * (y - m * L$G(eta)) + 0.5 * h * L$dlg(eta)))
}

# For the logit link, U_F is the gradient of l_J.
grad_lJ_logit <- function(beta, X, m, y) UF(beta, X, m, y, links$logit)

# Central differences followed by symmetrization.
num_hess <- function(f, b, e = 1e-5) {
  p <- length(b)
  H <- matrix(0, p, p)
  for (j in 1:p) {
    ej <- replace(numeric(p), j, e)
    H[, j] <- (f(b + ej) - f(b - ej)) / (2 * e)
  }
  (H + t(H)) / 2
}

merge_points <- function(P, tol = 1e-4) {
  if (nrow(P) == 0) return(P)
  keep <- P[1, , drop = FALSE]
  for (i in seq_len(nrow(P))[-1])
    if (all(apply(keep, 1, function(k) max(abs(k - P[i, ]))) > tol))
      keep <- rbind(keep, P[i, ])
  keep
}

# local maxima of l_J (logit)
bfgs_max <- function(start, X, m, y) {
  r <- tryCatch(optim(start, function(b) -lJ(b, X, m, y, links$logit),
                      function(b) -grad_lJ_logit(b, X, m, y), method = "BFGS",
                      control = list(maxit = 2000, reltol = 1e-14)),
                error = function(e) NULL)
  if (is.null(r)) return(NULL)
  b <- r$par
  # refine with a few Newton steps on the gradient
  for (k in 1:20) {
    gr <- grad_lJ_logit(b, X, m, y)
    if (any(!is.finite(gr)) || max(abs(b)) > 50) return(NULL)
    if (sqrt(sum(gr^2)) < 1e-10) break
    H <- num_hess(function(z) grad_lJ_logit(z, X, m, y), b)
    step <- tryCatch(solve(H, gr), error = function(e) NULL)
    if (is.null(step)) break
    b <- b - step
  }
  gr <- grad_lJ_logit(b, X, m, y)
  if (any(!is.finite(gr)) || sqrt(sum(gr^2)) >= 1e-7 || max(abs(b)) > 50) return(NULL)
  H <- num_hess(function(z) grad_lJ_logit(z, X, m, y), b)
  if (max(eigen(H, symmetric = TRUE, only.values = TRUE)$values) >= -1e-8) return(NULL)
  b
}

maxima_multistart <- function(X, m, y, nstart) {
  p <- ncol(X)
  starts <- rbind(numeric(p), matrix(rnorm((nstart - 1) * p, 0, 3), ncol = p))
  sols <- lapply(seq_len(nrow(starts)), function(i) bfgs_max(starts[i, ], X, m, y))
  first <- sols[[1]]                             # the start at beta = 0
  collect <- function(L) {
    M <- do.call(rbind, Filter(Negate(is.null), L))
    if (is.null(M)) matrix(nrow = 0, ncol = p) else merge_points(M)
  }
  list(max = collect(sols),                      # all starts
       max40 = collect(sols[seq_len(min(40, length(sols)))]),  # first 40 starts
       from_zero = first)
}

# grid scan in scaled coordinates u_j = beta_j * max_i |x_ij|, |u_j| <= 200
grid_axis <- function(k) {          # k points, spacing increasing away from 0
  s <- seq(-1, 1, length.out = k)
  200 * sign(s) * abs(s)^2
}
maxima_grid <- function(X, m, y) {
  p <- ncol(X)
  sc <- apply(abs(X), 2, max)
  ax <- grid_axis(if (p == 2) 241 else 41)
  idx <- as.matrix(expand.grid(rep(list(seq_along(ax)), p)))
  B <- sweep(matrix(ax[idx], ncol = p), 2, sc, "/")
  v <- apply(B, 1, function(b) lJ(b, X, m, y, links$logit))
  dims <- rep(length(ax), p)
  V <- array(v, dims)
  # grid points that exceed all their axis neighbours
  is_peak <- function(ii) {
    for (j in 1:p) for (d in c(-1, 1)) {
      jj <- ii
      jj[j] <- jj[j] + d
      if (jj[j] >= 1 && jj[j] <= dims[j] && V[t(jj)] >= V[t(ii)]) return(FALSE)
    }
    TRUE
  }
  peaks <- which(apply(idx, 1, is_peak))
  sols <- lapply(peaks, function(k) bfgs_max(B[k, ], X, m, y))
  sols <- do.call(rbind, Filter(Negate(is.null), sols))
  if (is.null(sols)) matrix(nrow = 0, ncol = p) else merge_points(sols)
}

# separation
# Separation: the linear program of Konis (2007) as implemented in detectseparation
if (!requireNamespace("detectseparation", quietly = TRUE))
  stop("this script needs the detectseparation package: install.packages(\"detectseparation\")")
is_separated <- function(X, y, m) {
  isTRUE(suppressWarnings(glm(cbind(y, m - y) ~ X - 1, family = binomial(),
                              method = detectseparation::detect_separation))$outcome)
}

# design classes (Section S2.8)
sim_design <- function(class) {
  if (class %in% c("A", "B")) {
    n <- sample(8:30, 1)
    x <- if (class == "A") rnorm(n) else rcauchy(n)
    X <- cbind(1, x)
    m <- rep(1, n)
  } else if (class == "C") {
    n <- sample(3:6, 1)
    x <- c(runif(n - 1, -1, 1), runif(1, 5, 30))
    X <- cbind(1, x)
    m <- sample(1:5, n, replace = TRUE)
  } else {
    n <- sample(10:30, 1)
    X <- cbind(1, rnorm(n), rcauchy(n))
    m <- rep(1, n)
  }
  beta <- c(runif(1, -3, 1), runif(ncol(X) - 1, -3, 3))
  list(X = X, m = m, beta = beta)
}
sim_data <- function(class, link = "logit") {
  d <- sim_design(class)
  d$y <- rbinom(length(d$m), d$m, links[[link]]$G(drop(d$X %*% d$beta)))
  d
}

# logit search, one data set
same_set <- function(A, B, tol = 1e-4) {
  nrow(A) == nrow(B) &&
    all(apply(A, 1, function(a) any(apply(B, 1, function(b) max(abs(a - b)) < tol))))
}
search_logit <- function(d) {
  ms <- maxima_multistart(d$X, d$m, d$y, nstarts)
  gr <- if (DO_GRID) maxima_grid(d$X, d$m, d$y) else ms$max
  allmax <- merge_points(rbind(ms$max, gr))     # union of the two searches
  allmax40 <- merge_points(rbind(ms$max40, gr))   # same, first 40 starts only
  vals <- apply(allmax, 1, function(b) lJ(b, d$X, d$m, d$y, links$logit))
  # Compare with the highest detected maximum, not a certified global maximum.
  zero_not_global <- nrow(allmax) >= 2 && !is.null(ms$from_zero) &&
    lJ(ms$from_zero, d$X, d$m, d$y, links$logit) < max(vals) - 1e-8
  # Check stationarity and curvature of retained maxima.
  gnorm <- if (nrow(allmax)) max(apply(allmax, 1, function(b)
    sqrt(sum(grad_lJ_logit(b, d$X, d$m, d$y)^2)))) else NA
  maxeig <- if (nrow(allmax)) max(apply(allmax, 1, function(b)
    max(eigen(num_hess(function(z) grad_lJ_logit(z, d$X, d$m, d$y), b),
              symmetric = TRUE, only.values = TRUE)$values))) else NA
  c(separated = is_separated(d$X, d$y, d$m),
    multiple = nrow(allmax) >= 2,
    zero_not_global = zero_not_global,
    searches_agree = same_set(ms$max, gr),
    count_changed_40 = nrow(allmax40) != nrow(allmax),
    class_changed_40 = (nrow(allmax40) >= 2) != (nrow(allmax) >= 2),
    max_grad_norm = gnorm, max_hess_eig = maxeig)
}

# probit root search, one data set
search_probit <- function(d, nstart) {
  L <- links$probit
  p <- ncol(d$X)
  starts <- rbind(numeric(p), matrix(rnorm((nstart - 1) * p, 0, 3), ncol = p))
  sols <- t(apply(starts, 1, function(s) {
    r <- tryCatch(nleqslv(s, UF, X = d$X, m = d$m, y = d$y, L = L,
                          method = "Newton", global = "dbldog",
                          control = list(ftol = 1e-12, xtol = 1e-14, maxit = 500)),
                  error = function(e) NULL)
    if (is.null(r) || any(!is.finite(r$fvec)) || max(abs(r$fvec)) >= 1e-8 ||
        max(abs(r$x)) > 50) rep(NA, p) else r$x
  }))
  sols <- merge_points(sols[complete.cases(sols), , drop = FALSE])
  stable <- if (nrow(sols) == 0) logical(0) else apply(sols, 1, function(b) {
    J <- num_hess(function(z) UF(z, d$X, d$m, d$y, L), b, e = 1e-6)  # Symmetrized Jacobian, as in the original search.
    all(Re(eigen(J, only.values = TRUE)$values) < 0)
  })
  resid <- if (nrow(sols)) max(apply(sols, 1, function(b)
    sqrt(sum(UF(b, d$X, d$m, d$y, L)^2)))) else NA
  c(roots_ge2 = nrow(sols) >= 2, stable_ge2 = sum(stable) >= 2, max_resid = resid)
}

# Parallel random-design search
# Simulate in the main session and use per-data-set seeds on PSOCK workers.
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
cl <- makeCluster(NCORES)
invisible(clusterEvalQ(cl, library(nleqslv)))
clusterExport(cl, c("links", "log_omega", "lJ", "UF", "grad_lJ_logit", "num_hess",
                    "merge_points", "bfgs_max", "maxima_multistart", "grid_axis",
                    "maxima_grid", "is_separated", "search_logit",
                    "search_probit", "same_set", "nstarts", "DO_GRID"))
clusterSetRNGStream(cl, SEED)
par_map <- function(x, f) {
  parLapply(cl, x, function(d, g) {
    set.seed(d$seed)
    g(d)
  }, g = f)
}

run_class <- function(class) {
  data_sets <- lapply(seq_len(nsets[class]), function(i) {
    d <- sim_data(class)
    d$seed <- SEED + 100000 * match(class, LETTERS) + i
    d
  })
  res <- do.call(rbind, par_map(data_sets, search_logit))
  cbind(class = class, as.data.frame(res))
}

t0 <- Sys.time()
all_res <- do.call(rbind, lapply(c("A", "B", "C", "D"), run_class))
tab <- do.call(rbind, lapply(split(all_res, all_res$class), function(r)
  data.frame(Class = r$class[1], `Data sets` = nrow(r),
             Separated = sum(r$separated),
             `>=2 maxima` = sum(r$multiple),
             `of which separated` = sum(r$multiple & r$separated),
             `Start at 0 not global` = sum(r$zero_not_global),
             check.names = FALSE)))
cat("\nSeparation check: detectseparation", format(packageVersion("detectseparation")), "\n")
cat("\nLogit link: data sets with at least two local maxima of l_J (cf. Table S4)\n")
print(tab, row.names = FALSE)

show_vals <- function(v) print(noquote(sapply(v, format, digits = 3)))
cat("\nDiagnostics for Section S2.8 (all logit data sets)\n")
show_vals(c(
  data_sets = nrow(all_res),
  grid_and_multistart_agree = if (DO_GRID) sum(all_res$searches_agree) else NA,
  grid_and_multistart_differ = if (DO_GRID) sum(!all_res$searches_agree) else NA,
  first40_changes_count = sum(all_res$count_changed_40),
  first40_changes_classification = sum(all_res$class_changed_40),
  max_grad_norm_at_retained = max(all_res$max_grad_norm, na.rm = TRUE),
  max_hessian_eig_at_retained = max(all_res$max_hess_eig, na.rm = TRUE)))

probit_sets <- lapply(seq_len(nprobit), function(i) {
  d <- sim_data("C", link = "probit")
  d$seed <- SEED + 900000 + i
  d
})
# The 40-start probit run draws new starts after the full run.
pr <- do.call(rbind, par_map(probit_sets, function(d)
  c(separated = is_separated(d$X, d$y, d$m),
    search_probit(d, nstarts),
    roots_ge2_40 = unname(search_probit(d, 40)["roots_ge2"]))))
cat("\nProbit link, class C\n")
show_vals(c(data_sets = nrow(pr), separated = sum(pr[, "separated"]),
        at_least_two_roots = sum(pr[, "roots_ge2"]),
        at_least_two_stable_roots = sum(pr[, "stable_ge2"]),
        of_which_separated = sum(pr[, "stable_ge2"] & pr[, "separated"]),
        at_least_two_roots_40_starts = sum(pr[, "roots_ge2_40"]),
        max_residual_at_retained_root = max(pr[, "max_resid"], na.rm = TRUE)))

stopCluster(cl)
cat("\nElapsed:", format(Sys.time() - t0), "\n")
print(c(R = as.character(getRversion()),
        brglm2 = as.character(packageVersion("brglm2")),
        nleqslv = as.character(packageVersion("nleqslv"))))
