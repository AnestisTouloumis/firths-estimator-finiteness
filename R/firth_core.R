# Shared functions for the manuscript examples.
# core: scores, likelihoods, root searches and pseudo-data iteration.
# use(core) loads the functions into an analysis section.

suppressPackageStartupMessages({
  library(brglm2)
  library(nleqslv)
})

use <- function(...) {
  pf <- parent.frame()
  for (env in list(...)) {
    for (nm in ls(env, all.names = TRUE)) {
      assign(nm, get(nm, envir = env), envir = pf)
    }
  }
  invisible(NULL)
}
part <- function(title, expr) {
  cat("\n", strrep("=", 78), "\n", title, "\n", strrep("=", 78), "\n", sep = "")
  env <- new.env(parent = globalenv())
  t0 <- Sys.time()
  ok <- tryCatch({
    eval(substitute(expr), env)
    TRUE
  }, error = function(e) {
    cl <- conditionCall(e)
    cat("PART FAILED:", conditionMessage(e), "\n")
    if (!is.null(cl)) cat("  in:", deparse(cl, nlines = 1), "\n")
    FALSE
  })
  cat(sprintf("[%s, %.1f s]\n", if (ok) "done" else "failed",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(ok)
}

core <- local({
  # The five inverse links in Table 1, their complements, densities and g'/g.

  firth_links <- list(
    logit = list(G = plogis, Gc = function(u) plogis(-u), g = dlogis,
                 dlg = function(u) 1 - 2 * plogis(u)),
    probit = list(G = pnorm, Gc = function(u) pnorm(-u), g = dnorm,
                  dlg = function(u) -u),
    cloglog = list(G = function(u) -expm1(-exp(u)), Gc = function(u) exp(-exp(u)),
                   g = function(u) exp(u - exp(u)), dlg = function(u) 1 - exp(u)),
    loglog = list(G = function(u) exp(-exp(-u)), Gc = function(u) -expm1(-exp(-u)),
                  g = function(u) exp(-u - exp(-u)), dlg = function(u) exp(-u) - 1),
    cauchit = list(G = pcauchy, Gc = function(u) pcauchy(-u), g = dcauchy,
                   dlg = function(u) -2 * u / (1 + u^2))
  )

  links <- firth_links      # short name used by the scripts

  # Custom log-log link for glm and brglm2; clip probabilities and derivatives
  # to avoid numerical boundary values.
  loglog_link <- structure(list(
    linkfun = function(mu) -log(-log(mu)),
    linkinv = function(eta) pmin(pmax(exp(-exp(-eta)), .Machine$double.eps),
                                 1 - .Machine$double.eps),
    mu.eta = function(eta) pmax(exp(-eta - exp(-eta)), .Machine$double.eps),
    valideta = function(eta) TRUE, name = "loglog"), class = "link-glm")
  family_of <- function(link)
    if (link == "loglog") binomial(link = loglog_link) else binomial(link = link)

  # X is the design matrix; y and m are successes and binomial totals.
  model <- function(X, y, m, link = "logit")
    list(X = as.matrix(X), y = y, m = m, link = link, lk = firth_links[[link]])

  pieces <- function(beta, d) {
    eta <- drop(d$X %*% beta)
    p <- d$lk$G(eta)
    q <- d$lk$Gc(eta)
    g <- d$lk$g(eta)

    w <- d$m * g^2 / (p * q)                 # working weights m_i omega(eta_i)
    I <- crossprod(d$X * sqrt(w))            # expected information
    Ii <- solve(I)
    h <- w * rowSums((d$X %*% Ii) * d$X)     # leverages
    kappa <- g / (p * q)
    list(eta = eta, p = p, q = q, g = g, w = w, I = I, Ii = Ii, h = h,
         kappa = kappa, a = d$lk$dlg(eta))
  }

  # ordinary score, Firth's adjusted score and the gradient of l_J
  UML <- function(beta, d) {
    pc <- pieces(beta, d)
    drop(crossprod(d$X, pc$kappa * (d$y - d$m * pc$p)))
  }

  UF <- function(beta, d) {
    pc <- pieces(beta, d)
    drop(crossprod(d$X, pc$kappa * (d$y - d$m * pc$p) +
                     0.5 * pc$h * pc$a))
  }

  UJ <- function(beta, d) {
    pc <- pieces(beta, d)
    psi <- 2 * pc$a + pc$kappa * (pc$p - pc$q)  # (log omega)'
    drop(crossprod(d$X, pc$kappa * (d$y - d$m * pc$p) +
                     0.5 * pc$h * psi))
  }

  # log-likelihood and Jeffreys-penalized log-likelihood
  loglik <- function(beta, d) {
    eta <- drop(d$X %*% beta)
    sum(d$y * log(d$lk$G(eta)) + (d$m - d$y) * log(d$lk$Gc(eta)))
  }
  lJ <- function(beta, d)
    loglik(beta, d) + 0.5 * as.numeric(determinant(pieces(beta, d)$I, logarithm = TRUE)$modulus)

  # central-difference Jacobian
  jac <- function(f, b, eps = 1e-6)
    matrix(sapply(seq_along(b), function(j) {
      e <- replace(numeric(length(b)), j, eps)
      (f(b + e) - f(b - e)) / (2 * eps)
    }),
      length(b))

  # Damped Newton with the scaled residual of Remark S1.
  # Return NULL if the search fails or an accepted step exceeds bound.
  newton <- function(b, f, tol = 1e-10, maxit = 300, bound = 50) {
    safe <- function(x) tryCatch(f(x), error = function(e) rep(NA_real_, length(x)))
    for (it in seq_len(maxit)) {
      fb <- safe(b)
      if (!all(is.finite(fb))) return(NULL)
      if (max(abs(fb)) * (1 + sqrt(sum(b^2))) < tol) return(b)
      J <- tryCatch(jac(safe, b), error = function(e) NULL)
      if (is.null(J) || !all(is.finite(J))) return(NULL)
      step <- tryCatch(solve(J, -fb), error = function(e) NULL)
      if (is.null(step)) return(NULL)
      t <- 1
      repeat {
        bn <- b + t * step
        fn <- safe(bn)
        if (all(is.finite(fn)) && sum(fn^2) < sum(fb^2)) break
        t <- t / 2
        if (t < 1e-10) return(NULL)
      }
      b <- bn
      if (max(abs(b)) > bound) return(NULL)
    }
    NULL
  }

  merge_points <- function(P, tol = 1e-5) {
    out <- list()
    for (b in P) {
      if (!any(vapply(out, function(o) max(abs(o - b)) < tol, TRUE))) {
        out[[length(out) + 1]] <- b
      }
    }
    out
  }

  # Detected roots, sorted by first coordinate; multistart is not exhaustive.
  find_roots <- function(f, starts, ...) {
    R <- merge_points(Filter(Negate(is.null), lapply(starts, newton, f = f, ...)))
    R[order(vapply(R, function(b) b[1], 0))]
  }
  random_starts <- function(p, n = 200, sd = 3, seed = 2026) {
    set.seed(seed)
    c(list(rep(0, p)), replicate(n - 1, rnorm(p, sd = sd), simplify = FALSE))
  }

  # description of each root: l_J, eigenvalues of the Jacobian of U_F, and
  # stability for the flow d beta / dt = U_F(beta)
  describe_roots <- function(R, d, f = function(b) UF(b, d)) {
    do.call(rbind, lapply(R, function(b) {
      ev <- eigen(jac(f, b), only.values = TRUE)$values
      data.frame(t(setNames(round(b, 4), paste0("beta", seq_along(b) - 1))),
                 lJ = round(lJ(b, d), 4),
                 eigen = paste(signif(Re(ev), 4), collapse = ", "),
                 stable = all(Re(ev) < 0))
    }))
  }

  # local maxima of l_J: BFGS with the analytic gradient, refined by Newton
  # steps on U_J, kept if the Jacobian of U_J (the Hessian of l_J) is negative
  # definite; sorted by first coordinate
  find_maxima <- function(d, starts, tol = 1e-10) {
    # BFGS needs finite objective and gradient values even far from the data.
    nl <- function(b) {
      v <- tryCatch(-lJ(b, d), error = function(e) NaN)
      if (is.finite(v)) v else 1e300
    }
    gr <- function(b) {
      g <- tryCatch(-UJ(b, d), error = function(e) NaN)
      if (all(is.finite(g))) g else rep(0, length(b))
    }
    fJ <- function(b) UJ(b, d)
    M <- lapply(starts, function(b0) {
      o <- tryCatch(optim(b0, nl, gr, method = "BFGS",
                          control = list(reltol = 1e-15, maxit = 5000)),
                    error = function(e) NULL)
      if (is.null(o) || !is.finite(o$value) || o$value >= 1e299 || !all(is.finite(o$par))) return(NULL)
      b <- newton(o$par, fJ, tol = tol)
      if (is.null(b)) return(NULL)
      H <- tryCatch(jac(fJ, b), error = function(e) NA)
      H <- (H + t(H)) / 2
      if (!all(is.finite(H)) || max(eigen(H, symmetric = TRUE, only.values = TRUE)$values) >= 0) return(NULL)
      b
    })
    M <- merge_points(Filter(Negate(is.null), M), tol = 1e-5)
    M[order(vapply(M, function(b) b[1], 0))]
  }

  # Separation (Section 2): linear programming via detectseparation
  # (Konis, 2007; Albert and Anderson, 1984).
  is_separated <- function(X, y, m) {
    isTRUE(suppressWarnings(glm(cbind(y, m - y) ~ X - 1, family = binomial(),
                                method = detectseparation::detect_separation))$outcome)
  }

  # Proposition 2: extra successes and failures, plus balanced pairs.
  # lambda: "none" (minimum), "h" (leverages), "sep" (equation (5)), or a vector.
  # Returns the counts, augmented data, total extra trials and score discrepancy.
  pseudo_counts <- function(beta, d, lambda = "none") {
    pc <- pieces(beta, d)
    # Cancel one factor of g to avoid underflow in g^2; zero leverages
    # receive no extra successes or failures.
    s <- ifelse(pc$h > 0, 0.5 * pc$h * pmax(pc$a, 0) * pc$p / pc$g, 0)
    f <- ifelse(pc$h > 0, 0.5 * pc$h * pmax(-pc$a, 0) * pc$q / pc$g, 0)
    lam <- if (is.numeric(lambda)) lambda else
      switch(lambda, none = 0 * pc$h, h = pc$h,
             sep = pc$h / (2 * pmax(pmin(pc$p, pc$q), .Machine$double.xmin)))
    yt <- d$y + s + lam * pc$p
    mt <- d$m + s + f + lam
    dt <- d
    dt$y <- yt
    dt$m <- mt
    list(s = s, f = f, lambda = lam, y = yt, m = mt,
         extra_trials = sum(s + f + lam),
         check = max(abs(UML(beta, dt) - UF(beta, d))))
  }

  # Section 5.1: repeatedly fit fixed pseudo-data by maximum likelihood.
  # lambda accepts the choices in pseudo_counts(), or a function(h, pi, pic)
  # with pic = 1 - pi, positive whenever h > 0.
  # halving shortens steps that give non-finite scores. Different starts or
  # augmentations may reach different roots; convergence is not guaranteed.
  # Returns coefficients, convergence status, iterations and augmentation sizes.
  firth_pseudo <- function(y, m, X,
                           link = c("logit", "probit", "cloglog", "loglog", "cauchit"),
                           lambda = "sep",
                           start = NULL, tol = 1e-8, maxit = 1000,
                           halving = TRUE, max_halvings = 40) {
    link <- match.arg(link)
    d <- model(X, y, m, link)
    fam <- family_of(link)
    p <- ncol(d$X)
    beta <- if (is.null(start)) rep(0, p) else start
    lam_at <- function(beta) {
      if (!is.function(lambda)) return(lambda)
      pc <- pieces(beta, d)
      lambda(pc$h, pc$p, pc$q)
    }
    score <- function(b) tryCatch(UF(b, d), error = function(e) rep(NA_real_, p))
    conv <- FALSE
    status <- "maxit reached"
    for (it in 0:maxit) {
      U <- score(beta)
      if (!all(is.finite(U))) {
        status <- "diverged: non-finite score or leverages"
        break
      }
      if (max(abs(U)) * (1 + sqrt(sum(beta^2))) < tol) {
        conv <- TRUE
        status <- "converged"
        break
      }
      if (it == maxit) break
      # Hold the pseudo-data fixed during the inner fit.
      ps <- pseudo_counts(beta, d, lam_at(beta))
      # Retry problematic warm starts from glm's defaults; retain the better fit.
      inner <- function(st) suppressWarnings(tryCatch(
        glm.fit(x = d$X, y = ps$y / ps$m, weights = ps$m, family = fam, start = st,
                control = glm.control(epsilon = 1e-12, maxit = 100)),
        error = function(e) NULL))
      fit <- inner(beta)
      bad <- function(f) is.null(f) || !f$converged || !all(is.finite(f$coefficients))
      if (bad(fit) || any(abs(d$X %*% fit$coefficients) > 30)) {
        fit2 <- inner(NULL)
        if (!bad(fit2) && (bad(fit) || fit2$deviance < fit$deviance)) fit <- fit2
      }
      if (is.null(fit)) {
        status <- "diverged: inner maximum likelihood fit failed"
        break
      }
      step <- fit$coefficients - beta
      if (all(step == 0)) {                    # fixed point to machine precision
        conv <- TRUE
        status <- "converged: step below machine precision"
        break
      }
      if (!halving) {
        if (!all(is.finite(step))) {
          status <- "diverged: non-finite maximum likelihood step"
          break
        }
        beta <- beta + step
        next
      }
      # Shorten the step only if needed to obtain a finite score.
      if (!all(is.finite(step))) {
        step <- ifelse(is.finite(step), 0, sign(step))
        step <- step * sqrt(sum(beta^2) + 1) / sqrt(sum(step^2))
      }
      if (!all(is.finite(step))) {
        status <- "diverged: non-finite maximum likelihood step"
        break
      }
      alpha <- 1
      accepted <- FALSE
      for (k in 0:max_halvings) {
        cand <- beta + alpha * step
        if (all(is.finite(score(cand)))) {
          accepted <- TRUE
          break
        }
        alpha <- alpha / 2
      }
      if (!accepted) {
        status <- "stalled: no shortened step gave a finite score"
        break
      }
      beta <- cand
    }
    if (!conv) {
      warning("firth_pseudo: ", status, " after ", it, " iterations")
      return(list(coefficients = setNames(beta, colnames(d$X)), converged = FALSE,
                  iterations = it, status = status, score_norm = NA_real_,
                  extra_trials = NA_real_, extra_balanced = NA_real_, link = link))
    }
    ps0 <- pseudo_counts(beta, d, "none")
    list(coefficients = setNames(beta, colnames(d$X)),
         converged = conv, iterations = it, status = status,
         score_norm = max(abs(UF(beta, d))),
         extra_trials = ps0$extra_trials,     # Corollary 1: at most p/2 if G, 1-G log-concave
         extra_balanced = sum(pseudo_counts(beta, d, lam_at(beta))$lambda),
         link = link)
  }

  environment()
})
