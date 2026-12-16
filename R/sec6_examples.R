# Section 6 and Sections S3.3, S3.4 and S4.4: shrinkage, concavity and Example S1.
# From the repository root, run Rscript R/sec6_examples.R or source("R/sec6_examples.R").
# Results are printed; session information is saved in output/sec6/.

source("R/setup.R")

sec6_dir <- output_dir("sec6")
writeLines(capture.output(sessionInfo()), file.path(sec6_dir, "sessionInfo.txt"))
use(core)


part("Example S1: complementary log-log, one binomial observation", {
  # m = 10, y = 7, intercept only. I(beta) = m z^2 / (e^z - 1) with z = e^beta.
  m <- 10
  y <- 7
  G <- function(b) -expm1(-exp(b))
  info <- function(b) {
    z <- exp(b)
    m * z^2 / expm1(z)
  }
  U_ML <- function(b) exp(b) * (y / G(b) - m)
  U_F <- function(b) U_ML(b) + 0.5 * (1 - exp(b))
  U_J <- function(b) U_ML(b) + 1 - exp(b) / (2 * G(b))

  z_star <- uniroot(function(z) z / (1 - exp(-z)) - 2, c(0.25, 4), tol = 1e-13)$root
  b_ml <- log(-log(1 - y / m))
  b_f <- uniroot(U_F, c(0, b_ml), tol = 1e-13)$root
  b_j <- uniroot(U_J, c(b_ml, log(z_star)), tol = 1e-13)$root
  stopifnot(b_f < b_ml, b_ml < b_j, b_j < log(z_star))

  print(data.frame(
    estimator = c("Firth", "maximum likelihood", "Jeffreys"),
    beta = c(b_f, b_ml, b_j),
    fitted_probability = G(c(b_f, b_ml, b_j)),
    information = info(c(b_f, b_ml, b_j))
  ), digits = 5, row.names = FALSE)
  cat(sprintf("z* = %.4f; G(0) = %.3f, pi* = %.3f\n", z_star, G(0), G(log(z_star))))
})


part("Section S3.3: directional contraction is not componentwise shrinkage", {
  # (a) fitted probabilities need not shrink one by one
  d <- model(cbind(1, c(0, 1, 2, 4)), c(0, 2, 0, 0), rep(2, 4))
  b_ml <- newton(c(0, 0), function(b) UML(b, d))
  b_f <- newton(c(0, 0), function(b) UF(b, d))
  gamma_star <- optimize(function(g) loglik(g * b_f, d), c(1, 10),
                         maximum = TRUE, tol = 1e-12)$maximum
  cat(sprintf("(a) ML (%.4f, %.4f), Firth (%.4f, %.4f); pi_1: ML %.4f, Firth %.4f; gamma* = %.3f\n",
              b_ml[1], b_ml[2], b_f[1], b_f[2], plogis(b_ml[1]), plogis(b_f[1]), gamma_star))

  # (b) a single observation with x = 1 and m = y = 1
  d1 <- model(cbind(1), 1, 1)
  r <- uniroot(function(b) UF(b, d1), c(-5, 5), tol = 1e-14)$root
  increasing <- all(diff(sapply(seq(0.5, 20, 0.5),
                               function(g) loglik(g * log(3), d1))) > 0)
  cat(sprintf("(b) Firth root %.6f, log 3 = %.6f; l(gamma log 3) increasing on tested grid: %s\n",
              r, log(3), increasing))

  # (c) A_F and I are independent of y, so use y = 0 to evaluate the ML bias.
  X <- rbind(c(1, 0), c(1, 1))
  beta <- c(0.1, 1)
  pc <- pieces(beta, model(X, c(0, 0), c(1, 100)))
  A_F <- drop(crossprod(X, 0.5 * pc$h * pc$a))
  IA <- drop(pc$Ii %*% A_F)
  cat(sprintf("(c) leverages %s, I^{-1} A_F = (%.4f, %.4f), beta'I b = %.3f, beta'b = %.3f\n",
              paste(round(pc$h, 6), collapse = ", "), IA[1], IA[2], -sum(beta * A_F), -sum(beta * IA)))
})


part("Section S3.4: the cauchit example without a concave log-likelihood", {
  dc <- model(cbind(c(0.3, 5.8, 0.4, 2.2)), c(0, 1, 0, 0), c(2, 1, 5, 1), "cauchit")
  cat("separated:", is_separated(dc$X, dc$y, dc$m), "\n")
  # Upper bounds for beta >= 0, compared with the likelihood at beta = -6.
  Gc <- function(u) 0.5 + atan(u) / pi
  cat(sprintf("l <= %.4f on [0, 0.1], l <= %.4f for beta >= 0.1, l(-6) = %.4f\n",
              log(Gc(0.58)) + 8 * log(0.5),
              2 * log(1 - Gc(0.03)) + 5 * log(1 - Gc(0.04)) + log(1 - Gc(0.22)),
              loglik(-6, dc)))
  # Refine sign changes on a finite grid; roots without a sign change may be missed.
  grid_roots <- function(f, grid = seq(-20, 20, length.out = 40001)) {
    v <- sapply(grid, f)
    i <- which(v[-1] * v[-length(v)] < 0)
    sapply(i, function(k) uniroot(f, grid[c(k, k + 1)], tol = 1e-13)$root)
  }
  second <- function(f, b, e = 1e-5)
    (f(b + e) - 2 * f(b) + f(b - e)) / e^2

  s <- grid_roots(function(b) UML(b, dc))
  cat("detected stationary points of the log-likelihood:\n")
  print(data.frame(beta = round(s, 4),
                   type = ifelse(sapply(s, function(b) second(function(x) loglik(x, dc), b)) < 0,
                                 "maximum", "minimum")), row.names = FALSE)

  r <- grid_roots(function(b) UF(b, dc))
  slope <- sapply(r, function(b) (UF(b + 1e-6, dc) - UF(b - 1e-6, dc)) / 2e-6)
  cat("detected roots of U_F:\n")
  print(data.frame(beta = round(r, 4), lJ = round(sapply(r, lJ, d = dc), 4), stable = slope < 0),
        row.names = FALSE)

  # Check the likelihood curvature with pseudo-data held fixed at the middle root.
  for (lambda in c("none", "sep")) {
    pc <- pseudo_counts(r[2], dc, lambda)
    dt <- dc
    dt$y <- pc$y
    dt$m <- pc$m
    cat(sprintf("pseudo-data at beta(2), lambda = %s: second derivative of the log-likelihood %.2f\n",
                lambda, second(function(b) loglik(b, dt), r[2])))
  }
})
