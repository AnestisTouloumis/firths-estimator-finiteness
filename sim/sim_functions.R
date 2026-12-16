# Simulation functions for ML, Firth mean bias reduction and Jeffreys
# penalized likelihood in binomial regression with five links.
# Requires brglm2 and detectseparation.

suppressPackageStartupMessages(library(brglm2))
if (!requireNamespace("detectseparation", quietly = TRUE))
  stop("the simulation needs the detectseparation package: install.packages(\"detectseparation\")")

# G is the inverse link, Gc its complement, g the density and gp its derivative.
# Compute Gc directly to avoid cancellation. The log-log family is defined below.
link_funs <- list(
  logit = list(
    G  = function(u) plogis(u),  Gc = function(u) plogis(-u),
    g  = function(u) dlogis(u),  gp = function(u) dlogis(u) * (1 - 2 * plogis(u))),
  probit = list(
    G  = function(u) pnorm(u),   Gc = function(u) pnorm(-u),
    g  = function(u) dnorm(u),   gp = function(u) -u * dnorm(u)),
  cloglog = list(
    G  = function(u) -expm1(-exp(u)), Gc = function(u) exp(-exp(u)),
    g  = function(u) exp(u - exp(u)), gp = function(u) exp(u - exp(u)) * (1 - exp(u))),
  loglog = list(
    G  = function(u) exp(-exp(-u)),   Gc = function(u) -expm1(-exp(-u)),
    g  = function(u) exp(-u - exp(-u)), gp = function(u) exp(-u - exp(-u)) * (exp(-u) - 1)),
  cauchit = list(
    G  = function(u) pcauchy(u), Gc = function(u) pcauchy(-u),
    g  = function(u) dcauchy(u), gp = function(u) -2 * u / (1 + u^2) * dcauchy(u))
)

# All four link quantities in one pass, sharing the exponentials
link_all <- list(
  logit = function(u) {
    G <- plogis(u)
    Gc <- plogis(-u)
    g <- G * Gc
    list(G = G, Gc = Gc, g = g, gp = g * (Gc - G))
  },
  probit = function(u) {
    g <- dnorm(u)
    list(G = pnorm(u), Gc = pnorm(-u), g = g, gp = -u * g)
  },
  cloglog = function(u) {
    e <- exp(u)
    g <- exp(u - e)
    list(G = -expm1(-e), Gc = exp(-e), g = g, gp = g * (1 - e))
  },
  loglog = function(u) {
    e <- exp(-u)
    g <- exp(-u - e)
    list(G = exp(-e), Gc = -expm1(-e), g = g, gp = g * (e - 1))
  },
  cauchit = function(u) {
    g <- dcauchy(u)
    list(G = pcauchy(u), Gc = pcauchy(-u), g = g, gp = -2 * u / (1 + u^2) * g)
  }
)

make_family <- function(link) {
  if (link != "loglog") {
    fam <- binomial(link)
  } else {
    lk <- structure(list(
      linkfun  = function(mu) -log(-log(mu)),
      linkinv  = function(eta) pmax(pmin(exp(-exp(-eta)), 1 - .Machine$double.eps),
                                    .Machine$double.eps),
      mu.eta   = function(eta) pmax(exp(-eta - exp(-eta)), .Machine$double.eps),
      valideta = function(eta) TRUE,
      name     = "loglog"), class = "link-glm")
    fam <- binomial(lk)
  }
  lf <- link_funs[[link]]
  fam$d2mu.deta <- lf$gp
  fam
}

# Scores, expected information and penalized log-likelihood.
# Floor probabilities and densities at double.xmin to reduce tail underflow.
.tiny <- .Machine$double.xmin

quantities <- function(beta, X, y, m, link, what = c("full", "ml")) {
  what <- match.arg(what)
  eta <- drop(X %*% beta)
  lq  <- link_all[[link]](eta)
  G   <- pmax(lq$G, .tiny)
  Gc <- pmax(lq$Gc, .tiny)
  g   <- pmax(lq$g, .tiny)
  gp <- lq$gp
  kap <- g / (G * Gc)
  U_ML <- drop(crossprod(X, kap * (y - m * G)))
  ll   <- sum(y * log(G) + (m - y) * log(Gc))
  if (what == "ml") return(list(U_ML = U_ML, loglik = ll))
  w   <- m * g * kap
  I   <- crossprod(X, w * X)
  Rc  <- tryCatch(chol(I), error = function(e) NULL)
  if (is.null(Rc)) return(NULL)
  Z   <- t(backsolve(Rc, t(X), transpose = TRUE))   # X R^{-1}
  h   <- w * rowSums(Z^2)                            # leverages
  A_F <- 0.5 * drop(crossprod(X, h * gp / g))
  # A_J = gradient of 0.5 log|X'WX|, with 1 - 2G computed as Gc - G
  A_J <- 0.5 * drop(crossprod(X, h * (2 * gp / g - g * (Gc - G) / (G * Gc))))
  list(eta = eta, pi = G, I = I, Iinv = chol2inv(Rc), h = h,
       U_ML = U_ML, U_F = U_ML + A_F, U_J = U_ML + A_J,
       loglik = ll, lJ = ll + sum(log(diag(Rc))))
}

# Scale-aware residual (Remark S1): max_r |U_r(beta)| * (1 + ||beta||_2)
scaled_resid <- function(U, beta) max(abs(U)) * (1 + sqrt(sum(beta^2)))

# Numerical Jacobian of an estimating function, central differences
num_jacobian <- function(fun, beta, eps = 1e-6) {
  p <- length(beta)
  J <- matrix(NA_real_, p, p)
  for (r in seq_len(p)) {
    e <- numeric(p)
    e[r] <- eps * max(1, abs(beta[r]))
    J[, r] <- (fun(beta + e) - fun(beta - e)) / (2 * e[r])
  }
  J
}

# Refine candidates by damped Newton or Fisher scoring until the scaled
# residual is small. The software's own convergence criteria need not ensure
# a small score, and Fisher scoring can fail near narrow penalized peaks.
polish <- function(b, X, y, m, link, which = c("U_ML", "U_F", "U_J"),
                   tol = 1e-10, maxit = 100, method = c("newton", "fisher")) {
  method <- match.arg(method)
  which <- match.arg(which)
  q <- quantities(b, X, y, m, link)
  if (is.null(q)) return(b)
  r <- scaled_resid(q[[which]], b)
  r_check <- r
  nb_check <- sqrt(sum(b^2))
  for (it in seq_len(maxit)) {
    if (!is.finite(r) || r < tol) break
    # Stop a diverging path if the residual has not halved and the coefficient
    # norm has more than doubled over 20 iterations (Remark S1).
    if (it %% 20 == 0) {
      nb <- sqrt(sum(b^2))
      if (r > 0.5 * r_check && nb > 2 * max(nb_check, 1)) break
      r_check <- r
      nb_check <- nb
    }
    Uf <- function(bb) {
      qq <- quantities(bb, X, y, m, link)
      if (is.null(qq)) rep(NA_real_, length(bb)) else qq[[which]]
    }
    fisher <- drop(q$Iinv %*% q[[which]])
    newton <- if (method == "newton") {
      J <- num_jacobian(Uf, b)
      tryCatch(-drop(solve(J, q[[which]])), error = function(e) NULL)
    }
    steps <- Filter(function(z) !is.null(z) && all(is.finite(z)), list(newton, fisher))
    acc <- FALSE
    for (step in steps) {
      for (k in 0:20) {
        bn <- b + step / 2^k
        qn <- quantities(bn, X, y, m, link)
        if (!is.null(qn)) {
          rn <- scaled_resid(qn[[which]], bn)
          if (is.finite(rn) && rn < r) {
            b <- bn
            q <- qn
            r <- rn
            acc <- TRUE
            break
          }
        }
      }
      if (acc) break
    }
    if (!acc) break
  }
  b
}

# Detect separation with the linear program of Konis (2007).
is_separated <- function(X, y, m) {
  isTRUE(suppressWarnings(glm(cbind(y, m - y) ~ X - 1, family = binomial(),
                              method = detectseparation::detect_separation))$outcome)
}

# Maximum likelihood. Reported as NA when the data are separated, because the
# estimate then has infinite components; glm.fit would return a large finite
# value that is an artefact of its stopping rule.
fit_ml <- function(X, y, m, link, separated) {
  if (separated) return(list(coef = rep(NA_real_, ncol(X)), status = "separated"))
  f <- tryCatch(suppressWarnings(
         glm.fit(X, y / m, weights = m, family = make_family(link),
                 control = glm.control(epsilon = 1e-10, maxit = 200))),
       error = function(e) NULL)
  if (is.null(f) || !f$converged) return(list(coef = rep(NA_real_, ncol(X)), status = "failed"))
  b <- polish(unname(f$coefficients), X, y, m, link, "U_ML")
  q <- quantities(b, X, y, m, link)
  ok <- !is.null(q) && scaled_resid(q$U_ML, b) < 1e-6
  list(coef = b, status = if (ok) "ok" else "failed")
}

# One brglmFit call from a given start, returning a candidate root or NULL.
brglm_candidate <- function(X, y, m, link, type, start, slowit = 1, maxit = 1000) {
  f <- tryCatch(suppressWarnings(
         brglmFit(x = X, y = y / m, weights = m, family = make_family(link),
                  start = start,
                  control = brglmControl(type = type, epsilon = 1e-10,
                                         maxit = maxit, slowit = slowit))),
       error = function(e) NULL)
  if (is.null(f)) return(NULL)
  b <- unname(f$coefficients)
  if (any(!is.finite(b))) return(NULL)
  b
}

# Starting values: brglm2's default (NULL) and n_starts N(0, I_p) draws on the
# scale of the design columns. Shared by Firth and Jeffreys, and mirrored for
# the reflection check.
make_starts <- function(X, n_starts) {
  scl <- pmax(apply(abs(X), 2, max), 1e-8)
  c(list(NULL), lapply(seq_len(n_starts), function(k) rnorm(ncol(X)) / scl))
}

# Two candidates are the same root if every coordinate agrees to within a
# relative tolerance: max_j |b_j - b'_j| / max(1, |b_j|, |b'_j|) < tol.
same_root <- function(b1, b2, tol = 1e-5)
  max(abs(b1 - b2) / pmax(1, abs(b1), abs(b2))) < tol

# Merge candidates that are the same root. Within each group the one with the
# largest l_J is kept, and it is flagged as reached from the default start if
# any member of the group was. The result is sorted by decreasing l_J.
distinct_candidates <- function(cands, tol = 1e-5) {
  cands <- cands[order(vapply(cands, `[[`, numeric(1), "lJ"), decreasing = TRUE)]
  kept <- list()
  for (cd in cands) {
    hit <- which(vapply(kept, function(k) same_root(k$b, cd$b, tol), logical(1)))
    if (length(hit)) kept[[hit[1]]]$default <- kept[[hit[1]]]$default || cd$default
    else kept[[length(kept) + 1]] <- cd
  }
  kept
}

# Select the detected candidate with highest l_J (Section 4.3).
# Accept roots by their scaled residual, without bounding the coefficients.
# For Jeffreys, also require a negative definite numerical Hessian.
# Retry the default brglm2 call with half steps if no finite candidate is returned.
# The multistart search is not a certificate of completeness or global optimality.
fit_br <- function(X, y, m, link, estimator = c("firth", "jeffreys"),
                   n_starts = 4, tol = 1e-6, starts = NULL) {
  estimator <- match.arg(estimator)
  type <- if (estimator == "firth") "AS_mean" else "MPL_Jeffreys"
  Ufun <- function(b) {
    q <- quantities(b, X, y, m, link)
    if (is.null(q)) rep(NA_real_, length(b))
    else if (estimator == "firth") q$U_F else q$U_J
  }
  if (is.null(starts)) starts <- make_starts(X, n_starts)
  which <- if (estimator == "firth") "U_F" else "U_J"
  cands <- list()
  default_ok <- FALSE
  for (k in seq_along(starts)) {
    if (k == 1) {
      # brglm2 from its default start: records what the software returns
      b <- brglm_candidate(X, y, m, link, type, NULL)
      if (is.null(b)) b <- brglm_candidate(X, y, m, link, type, NULL, slowit = 0.5, maxit = 5000)
      if (is.null(b)) next
      b <- polish(b, X, y, m, link, which)
    } else {
      # random starts, solved directly (much faster than brglmFit), alternating
      # damped Newton and damped Fisher scoring (the quasi-Fisher update that
      # brglm2 uses). The two have different basins of attraction, so using
      # both widens the search. A Fisher-scoring limit is finished by Newton.
      if (k %% 2 == 0) {
        b <- polish(starts[[k]], X, y, m, link, which, maxit = 300)
      } else {
        b <- polish(starts[[k]], X, y, m, link, which, maxit = 1000, tol = 1e-6, method = "fisher")
        b <- polish(b, X, y, m, link, which)
      }
    }
    q <- quantities(b, X, y, m, link)
    if (is.null(q)) next
    U <- if (estimator == "firth") q$U_F else q$U_J
    if (!is.finite(scaled_resid(U, b)) || scaled_resid(U, b) > tol) next
    if (estimator == "jeffreys") {
      # local-maximum check; a Hessian with non-finite entries (seen for the
      # log-log link with rare events, where the density underflows) rejects
      # the candidate instead of stopping the run
      H <- num_jacobian(Ufun, b)
      if (any(!is.finite(H))) next
      ev <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
      if (any(!is.finite(ev)) || max(ev) >= 0) next
    }
    if (k == 1) default_ok <- TRUE
    cands[[length(cands) + 1]] <- list(b = b, lJ = q$lJ, default = (k == 1))
  }
  if (length(cands) == 0)
    return(list(coef = rep(NA_real_, ncol(X)), status = "failed",
                n_roots = 0L, default = "failed", cands = NULL))
  cands <- distinct_candidates(cands)
  best <- 1L    # distinct_candidates() returns them by decreasing l_J
  list(coef = cands[[best]]$b, status = "ok", cands = cands,
       n_roots = length(cands),
       # what brglm2 from its default start gave: "selected" (the selected
       # root), "other_root" (a different valid root) or "failed" (no valid
       # root, even after polishing and half steps)
       default = if (!default_ok) "failed"
                 else if (isTRUE(cands[[best]]$default)) "selected" else "other_root")
}

# Expected-information standard errors and calibration-in-the-large.
summaries_at <- function(b, X, y, m, link) {
  p <- ncol(X)
  if (any(is.na(b))) return(list(se = rep(NA_real_, p), cal = NA_real_))
  q <- quantities(b, X, y, m, link)
  if (is.null(q)) return(list(se = rep(NA_real_, p), cal = NA_real_))
  list(se  = sqrt(pmax(diag(q$Iinv), 0)),
       cal = (sum(m * q$pi) - sum(y)) / sum(m))   # fitted minus observed event rate
}

# Random designs (Section S8). Redraw only rank-deficient designs;
# retain data sets with constant responses.
gen_covariates <- function(n, p, pi_d, covdist = "normal") {
  # p = 3: d1 continuous, d2 ~ Bern(pi_d); p = 5 adds d3 continuous, d4 ~ Bern(pi_d).
  # Continuous covariates are N(0,1) ("normal") or standard Cauchy ("cauchy",
  # the heavy-tailed scheme, which produces occasional outlying design points).
  rc <- if (covdist == "cauchy") rcauchy else rnorm
  D <- cbind(rc(n), rbinom(n, 1, pi_d))
  if (p == 5) D <- cbind(D, rc(n), rbinom(n, 1, pi_d))
  D
}

true_slopes <- function(p) if (p == 3) c(1, -1) else c(1, -1, 0.5, -0.5)

# Intercept for `link` that matches the marginal event probability of the
# logistic model with intercept alpha_L (event-rate matching across links).
# Expectations approximated over n_mc covariate vectors drawn with a fixed seed.
# If target_rate is given, alpha_L is first chosen so that the logistic model
# has that marginal event probability (rare-events scheme).
matched_intercept <- function(link, p, pi_d, alpha_L, covdist = "normal",
                              target_rate = NA, n_mc = 2e5, seed = 1) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  D <- gen_covariates(n_mc, p, pi_d, covdist)
  lin <- drop(D %*% true_slopes(p))
  if (!is.na(target_rate))
    alpha_L <- uniroot(function(a) mean(plogis(a + lin)) - target_rate, c(-30, 30), tol = 1e-10)$root
  target <- mean(plogis(alpha_L + lin))
  if (link == "logit") return(c(alpha = alpha_L, event_rate = target))
  G <- link_funs[[link]]$G
  a <- uniroot(function(a) mean(G(a + lin)) - target, c(-30, 30), tol = 1e-10)$root
  c(alpha = a, event_rate = target)
}

# First-order bias at the true parameter: -I^{-1} A_F for ML,
# I^{-1}(A_J - A_F) for Jeffreys and zero for Firth (equation (5)).
predicted_bias <- function(beta0, X, m, link) {
  q <- quantities(beta0, X, rep(0, nrow(X)), m, link)
  if (is.null(q)) return(list(ML = NA, Jeffreys = NA))
  A_F <- q$U_F - q$U_ML
  A_J <- q$U_J - q$U_ML
  list(ML = -drop(q$Iinv %*% A_F), Jeffreys = drop(q$Iinv %*% (A_J - A_F)))
}

# Profile likelihood-ratio confidence set for coefficient j, using l_J or l.
# Include the coordinates of detected alternative maxima in the grid and
# extend it until the statistic exceeds the cutoff in each direction.
# Optimize nuisance coefficients from a warm start (or bhat) and up to two
# alternative maxima. Refine grid crossings with uniroot; on failure use the
# bracket midpoint. Report disconnected components and any higher value found.
# This numerical procedure need not find every component. An unclosed grid
# is flagged as "open"; ML profiles are used only for nonseparated data.

profile_set <- function(X, y, m, link, j, bhat, cands = NULL,
                        objective = c("lJ", "l"), level = 0.95, n_grid = 41) {
  objective <- match.arg(objective)
  p <- ncol(X)
  cut <- qchisq(level, 1)
  insert <- function(t, psi) {
    b <- numeric(p)
    b[j] <- psi
    b[-j] <- t
    b
  }
  fn <- function(b) {
    q <- quantities(b, X, y, m, link, if (objective == "lJ") "full" else "ml")
    if (is.null(q)) return(list(v = -Inf, g = rep(0, p)))
    if (objective == "lJ") list(v = q$lJ, g = q$U_J)
    else list(v = q$loglik, g = q$U_ML)
  }
  qh <- quantities(bhat, X, y, m, link)
  if (is.null(qh)) return(list(status = "failed"))
  vmax <- if (objective == "lJ") qh$lJ else qh$loglik
  se_j <- sqrt(qh$Iinv[j, j])

  # other local maxima, highest first
  others <- if (is.null(cands)) list() else
    cands[order(-vapply(cands, `[[`, numeric(1), "lJ"))]
  others <- Filter(function(cc) max(abs(cc$b - bhat)) > 1e-6, others)
  # starts for the nuisance maximization besides the warm start: the other
  # local maxima (guards against branch switching)
  nuis_fixed <- lapply(head(others, 2), function(cc) cc$b[-j])

  prof <- function(psi, warm = NULL) {
    if (p == 1) return(list(v = fn(psi)$v, t = numeric(0)))
    st <- c(list(if (is.null(warm)) bhat[-j] else warm), nuis_fixed)
    best <- list(v = -Inf, t = st[[1]])
    for (t0 in st) {
      o <- tryCatch(optim(t0, function(t) -fn(insert(t, psi))$v,
                          function(t) -fn(insert(t, psi))$g[-j],
                          method = "BFGS", control = list(maxit = 500, reltol = 1e-12)),
                    error = function(e) NULL)
      if (!is.null(o) && is.finite(o$value) && -o$value > best$v) best <- list(v = -o$value, t = o$par)
    }
    best
  }
  stat <- function(v) 2 * (vmax - v) - cut

  # Walk outwards with warm starts, including the coordinates of other
  # detected maxima and doubling the range as needed.
  cand_psi <- vapply(others, function(cc) cc$b[j], numeric(1))
  half <- max(4 * se_j, abs(cand_psi - bhat[j]))
  status <- "ok"
  vals <- c()
  nuis <- list()
  grid <- c()
  for (dir in c(1, -1)) {
    pts <- c()
    v <- c()
    tt <- list()
    warm <- bhat[-j]
    reach <- 0
    h <- half
    repeat {
      new_pts <- seq(reach, h, length.out = ceiling(n_grid / 2) + 1)[-1]
      new_pts <- sort(unique(c(new_pts, (cand_psi - bhat[j])[dir * (cand_psi - bhat[j]) > reach &
                                                            dir * (cand_psi - bhat[j]) <= h] * dir)))
      for (d in new_pts) {
        pr <- prof(bhat[j] + dir * d, warm)
        pts <- c(pts, bhat[j] + dir * d)
        v <- c(v, pr$v)
        tt[[length(tt) + 1]] <- pr$t
        warm <- pr$t
      }
      reach <- h
      if (stat(tail(v, 1)) > 0) break
      if (h > 1e6) {
        status <- "open"
        break
      }
      h <- 2 * h
    }
    grid <- c(grid, pts)
    vals <- c(vals, v)
    nuis <- c(nuis, tt)
  }
  pr0 <- prof(bhat[j], bhat[-j])
  grid <- c(grid, bhat[j])
  vals <- c(vals, pr0$v)
  nuis <- c(nuis, list(pr0$t))
  o <- order(grid)
  grid <- grid[o]
  vals <- vals[o]
  nuis <- nuis[o]
  # Use the highest value found, flagging any improvement over bhat.
  higher_max <- any(vals > vmax + 1e-6)
  vmax <- max(vmax, vals)
  sv <- stat(vals)
  inside <- sv <= 0
  if (!any(inside)) return(list(status = "empty", higher_max = higher_max))
  # Refine each crossing
  cross <- function(i) {   # crossing between grid[i] and grid[i+1]
    f <- function(psi) stat(prof(psi, nuis[[i]])$v)
    tryCatch(uniroot(f, c(grid[i], grid[i + 1]), f.lower = sv[i], f.upper = sv[i + 1],
                     tol = 1e-8)$root, error = function(e) (grid[i] + grid[i + 1]) / 2)
  }
  r <- rle(inside)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  comps <- t(vapply(which(r$values), function(k) {
    a <- starts[k]
    b <- ends[k]
    c(if (a == 1) grid[1] else cross(a - 1), if (b == length(grid)) grid[b] else cross(b))
  }, numeric(2)))
  if (inside[1] || inside[length(inside)]) status <- "open"
  list(status = status, comps = comps, n_comp = nrow(comps),
       lower = min(comps), upper = max(comps), higher_max = higher_max)
}

# Generate and fit one replicate, returning one row per estimator and coefficient.
# opts controls multistart searches, profiling, reflection and sensitivity fits.
default_opts <- list(n_starts = 4, profile = TRUE, profile_coef = "d2",
                     reflect = TRUE, sens_starts = 0, level = 0.95)

one_replicate <- function(setting, rep_id, opts = default_opts) {
  opts <- modifyList(default_opts, opts)
  n <- setting$n
  p <- setting$p
  link <- setting$link
  covdist <- if (is.null(setting$covdist)) "normal" else setting$covdist
  beta0 <- c(setting$alpha, true_slopes(p))
  cn <- c("(Intercept)", paste0("d", seq_len(p - 1)))
  redraws <- 0L
  repeat {
    X <- cbind(1, gen_covariates(n, p, setting$pi_d, covdist))
    if (qr(X)$rank == p) break
    redraws <- redraws + 1L
  }
  m <- rep(1, n)
  y <- rbinom(n, m, link_funs[[link]]$G(drop(X %*% beta0)))
  sep <- is_separated(X, y, m)
  starts <- make_starts(X, opts$n_starts)

  safe_fit <- function(expr) tryCatch(expr, error = function(e)
    list(coef = rep(NA_real_, p), status = "error", n_roots = 0L, default = "failed"))
  fits <- list(
    ML       = safe_fit(fit_ml(X, y, m, link, sep)),
    Firth    = safe_fit(fit_br(X, y, m, link, "firth", starts = starts)),
    Jeffreys = safe_fit(fit_br(X, y, m, link, "jeffreys", starts = starts)))
  pb <- predicted_bias(beta0, X, m, link)
  pred <- list(ML = pb$ML, Firth = rep(0, p), Jeffreys = pb$Jeffreys)

  # profile sets for one coefficient
  jprof <- match(opts$profile_coef, cn)
  prof <- list()
  if (opts$profile && !is.na(jprof)) {
    # errors inside a profile computation are recorded as status "error"
    safe_prof <- function(...) tryCatch(profile_set(...), error = function(e) list(status = "error"))
    if (fits$Jeffreys$status == "ok")
      prof$Jeffreys <- safe_prof(X, y, m, link, jprof, fits$Jeffreys$coef,
                                 fits$Jeffreys$cands, "lJ", opts$level)
    if (fits$ML$status == "ok")
      prof$ML <- safe_prof(X, y, m, link, jprof, fits$ML$coef, NULL, "l", opts$level)
  }

  # reflection check: complementary log-log data, refitted as log-log on
  # y' = m - y with mirrored starting values. Exact equivariance gives
  # beta_hat_loglog(y') = -beta_hat_cloglog(y).
  refl <- list()
  if (opts$reflect && link == "cloglog") {
    yr <- m - y
    st_r <- lapply(starts, function(s) if (is.null(s)) NULL else -s)
    na_c <- rep(NA_real_, p)
    refl$ML       <- tryCatch(fit_ml(X, yr, m, "loglog", sep)$coef, error = function(e) na_c)
    refl$Firth    <- tryCatch(fit_br(X, yr, m, "loglog", "firth", starts = st_r)$coef, error = function(e) na_c)
    refl$Jeffreys <- tryCatch(fit_br(X, yr, m, "loglog", "jeffreys", starts = st_r)$coef, error = function(e) na_c)
  }

  # sensitivity: many more starts, and the standardized design
  sens <- list()
  if (opts$sens_starts > 0) {
    sc <- c(1, apply(X[, -1, drop = FALSE], 2, sd))
    Xs <- sweep(X, 2, sc, "/")
    for (est in c("Firth", "Jeffreys")) {
      e <- tolower(est)
      f20 <- fit_br(X, y, m, link, e, starts = make_starts(X, opts$sens_starts))
      fst <- fit_br(Xs, y, m, link, e, starts = make_starts(Xs, opts$n_starts))
      lJ_of <- function(b) if (any(is.na(b))) NA else quantities(b, X, y, m, link)$lJ
      sens[[est]] <- list(est_many = f20$coef, est_std = fst$coef / sc,
                          lJ_gain_many = lJ_of(f20$coef) - lJ_of(fits[[est]]$coef))
    }
  }

  na_p <- rep(NA_real_, p)
  rows <- lapply(names(fits), function(est) {
    f <- fits[[est]]
    s <- summaries_at(f$coef, X, y, m, link)
    pr <- prof[[est]]
    is_j <- seq_len(p) == jprof
    pv <- function(field) if (is.null(pr) || is.null(pr[[field]])) na_p else ifelse(is_j, pr[[field]], NA)
    covers <- if (is.null(pr) || is.null(pr$comps)) na_p else
      ifelse(is_j, any(beta0[jprof] >= pr$comps[, 1] & beta0[jprof] <= pr$comps[, 2]), NA)
    sn <- sens[[est]]
    data.frame(setting_id = setting$setting_id, rep = rep_id,
               separated = sep, constant_y = length(unique(y)) == 1,
               redraws = redraws, estimator = est, coef = cn,
               true = beta0, estimate = f$coef, se = s$se, status = f$status,
               n_roots = if (is.null(f$n_roots)) NA_integer_ else f$n_roots,
               default = if (is.null(f$default)) NA_character_ else f$default,
               cal = s$cal, event_rate = mean(y),
               pred_bias = if (any(is.na(pred[[est]]))) na_p else pred[[est]],
               prof_status = if (is.null(pr)) NA_character_ else ifelse(is_j, pr$status, NA),
               prof_ncomp = pv("n_comp"), prof_lower = pv("lower"), prof_upper = pv("upper"),
               prof_cover = covers,
               prof_hull_cover = if (is.null(pr) || is.null(pr$lower)) na_p else
                 ifelse(is_j, beta0[jprof] >= pr$lower & beta0[jprof] <= pr$upper, NA),
               prof_higher_max = if (is.null(pr) || is.null(pr$higher_max)) NA else
                 ifelse(is_j, pr$higher_max, NA),
               refl_diff = if (is.null(refl[[est]])) na_p else refl[[est]] + f$coef,
               est_many = if (is.null(sn)) na_p else sn$est_many,
               est_std = if (is.null(sn)) na_p else sn$est_std,
               lJ_gain_many = if (is.null(sn)) NA_real_ else sn$lJ_gain_many,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
