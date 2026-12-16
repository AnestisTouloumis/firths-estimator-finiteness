# Section 4.1, Example 2, Figure 1 and the comparisons in Sections S2.4 and S2.7.
# From the repository root, run Rscript R/sec4_examples.R or source("R/sec4_examples.R").
# Results are printed and files are written to output/sec4/.
# logistf comparisons are skipped if the package is not installed.

source("R/setup.R")

sec4_dir <- output_dir("sec4")
writeLines(capture.output(sessionInfo()), file.path(sec4_dir, "sessionInfo.txt"))


# One coefficient, no intercept, with covariate values 1 and t (Example 1 and Section S2.3).
ex1 <- list(name = "Example 1", m = c(4, 1), y = c(4, 1))
nosep <- list(name = "Design without separation", m = c(6, 1), y = c(5, 1))

lJ_t <- function(b, t, ex) {
  x <- c(1, t)
  eta <- x * b
  p <- plogis(eta)
  sum(ex$y * plogis(eta, log.p = TRUE) + (ex$m - ex$y) * plogis(-eta, log.p = TRUE)) +
    0.5 * log(sum(ex$m * x^2 * p * (1 - p)))
}
UF_t <- function(b, t, ex) {
  x <- c(1, t)
  p <- plogis(x * b)
  w <- p * (1 - p)
  sum(x * (ex$y - ex$m * p)) + 0.5 * sum(ex$m * x^3 * w * (1 - 2 * p)) / sum(ex$m * x^2 * w)
}
# Refine sign changes on a grid that is dense near zero; completeness is not guaranteed.
roots_t <- function(t, ex) {
  grid <- c(-rev(10^seq(-8, 1, length.out = 20000)), 10^seq(-8, 1, length.out = 40000))
  s <- vapply(grid, UF_t, 0, t = t, ex = ex)
  i <- which(diff(sign(s)) != 0)
  vapply(i, function(k) uniroot(UF_t, grid[c(k, k + 1)], t = t, ex = ex, tol = 1e-14)$root, 0)
}
brglm2_t <- function(t, ex, ...) {
  dat <- data.frame(s = ex$y, f = ex$m - ex$y, x = c(1, t))
  suppressWarnings(glm(cbind(s, f) ~ x - 1, family = binomial, data = dat,
                       method = "brglmFit", type = "AS_mean", epsilon = 1e-12, ...))
}
# Expand the grouped observations into binary responses.
binary_t <- function(t, ex) {
  data.frame(yy = rep(c(1, 0, 1, 0), c(ex$y[1], ex$m[1] - ex$y[1], ex$y[2], ex$m[2] - ex$y[2])),
             x = rep(c(1, 1, t, t), c(ex$y[1], ex$m[1] - ex$y[1], ex$y[2], ex$m[2] - ex$y[2])))
}


part("Example 1, t* and Figure 1", {
  # Equal heights at the two outer detected stationary points.
  tstar <- uniroot(function(t) {
    r <- roots_t(t, ex1)
    lJ_t(r[1], t, ex1) - lJ_t(r[3], t, ex1)
  }, c(14, 20), tol = 1e-10)$root
  cat(sprintf("t* = %.6f\n", tstar))

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 to produce Figure 1.")
  }

  b <- seq(-0.3, 3.5, length.out = 800)
  ts <- c(14, tstar)
  panels <- c("t = 14", sprintf("t = t* = %.3f", tstar))

  curves <- vector("list", length(ts))
  stationary <- vector("list", length(ts))
  for (j in seq_along(ts)) {
    t <- ts[j]
    panel <- factor(panels[j], levels = panels)
    r <- roots_t(t, ex1)
    curves[[j]] <- data.frame(
      beta = b, lJ = sapply(b, lJ_t, t = t, ex = ex1), panel = panel
    )
    stationary[[j]] <- data.frame(
      beta = r, lJ = sapply(r, lJ_t, t = t, ex = ex1), panel = panel
    )
  }
  curves <- do.call(rbind, curves)
  stationary <- do.call(rbind, stationary)
  heights <- aggregate(lJ ~ panel, data = stationary, FUN = max)

  fig <- ggplot2::ggplot(curves, ggplot2::aes(beta, lJ)) +
    ggplot2::geom_line(linewidth = 0.35) +
    ggplot2::geom_hline(
      data = heights, ggplot2::aes(yintercept = lJ),
      linetype = "dotted", colour = "grey60", linewidth = 0.35
    ) +
    ggplot2::geom_point(data = stationary, shape = 21, fill = "white",
                        size = 1.8, stroke = 0.4) +
    ggplot2::facet_wrap(~ panel, nrow = 1) +
    ggplot2::coord_cartesian(ylim = c(-3.2, -0.7)) +
    ggplot2::labs(x = expression(beta), y = expression(l[J](beta * ";" ~ t))) +
    ggplot2::theme_classic(base_size = 8, base_family = "serif") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "plain", size = 8))

  ggplot2::ggsave(file.path(sec4_dir, "fig_lJ.pdf"), plot = fig,
                  width = 5.6, height = 2.1, units = "in", device = "pdf")
})


part("Table S3 and Section S2.7: roots, brglm2 and logistf", {
  have_logistf <- requireNamespace("logistf", quietly = TRUE)
  cat("brglm2", format(packageVersion("brglm2")),
      "| logistf", if (have_logistf) format(packageVersion("logistf")) else "not installed", "\n")
  logistf_t <- function(t, ex, maxit) {
    fit <- logistf::logistf(yy ~ x - 1, data = binary_t(t, ex), pl = FALSE,
                            control = logistf::logistf.control(maxit = maxit))
    b <- unname(coef(fit))
    sprintf("%.4f in %d iterations%s, |U_F| %.0e", b, fit$iter[1],
            if (fit$iter[1] >= maxit) " (limit reached)" else "", abs(UF_t(b, t, ex)))
  }
  for (ex in list(ex1, nosep)) {
    cat("\n", ex$name, ": t & roots & highest detected & brglm2 & brglm2 root\n", sep = "")
    ts <- if (identical(ex, ex1)) c(6, 8, 10, 14, 16, 16.5, 20, 40) else c(6, 7, 8, 8.5, 9, 10, 20, 40)
    for (t in ts) {
      r <- roots_t(t, ex)
      best <- r[which.max(sapply(r, lJ_t, t = t, ex = ex))]
      fit <- brglm2_t(t, ex, maxit = 5000)
      b <- unname(coef(fit))
      cat(sprintf("%g & %s & %.4f & %.4f & %s\n", t, paste(sprintf("%.4f", r), collapse = ", "),
                  best, b, if (abs(b - best) < 1e-6) "highest detected" else "other"))
      fit100 <- brglm2_t(t, ex)    # the default limit of 100 iterations
      cat(sprintf("    brglm2: %d iterations, |U_F| %.0e; with maxit = 100: %.4f, converged %s\n",
                  fit$iter, abs(UF_t(b, t, ex)), coef(fit100), fit100$converged))
      if (have_logistf)
        cat("    logistf: default", logistf_t(t, ex, 25), "| maxit = 5000", logistf_t(t, ex, 5000), "\n")
    }
  }
})


part("Section S2.7: the default limit of 100 iterations", {
  ts <- seq(1, 60, by = 0.25)
  for (ex in list(ex1, nosep)) {
    converged <- sapply(ts, function(t) brglm2_t(t, ex)$converged)
    first <- min(ts[!converged])
    cat(sprintf("%s: non-convergence from t = %g, and at every larger t of the grid: %s\n",
                ex$name, first, all(!converged[ts >= first])))
  }
})


part("Section S2.7: data entered as binary responses", {
  # brglm2's default start is the ML fit to the responses with p/n half-successes added,
  # so it depends on how many rows the data have
  brglm2_start <- function(x, y, w) {
    adj <- 1 / length(y)
    coef(suppressWarnings(glm.fit(cbind(x), (w * y + adj / 2) / (w + adj), weights = w + adj,
                                  family = binomial())))
  }
  b8 <- binary_t(8, nosep)
  cat(sprintf("default start, design without separation, t = 8: binomial %.3f, binary %.3f\n\n",
              brglm2_start(c(1, 8), nosep$y / nosep$m, nosep$m), brglm2_start(b8$x, b8$yy, rep(1, nrow(b8)))))
  for (ex in list(ex1, nosep)) {
    ts <- if (identical(ex, ex1)) c(8, 10, 14, 16, 16.5, 20, 40) else c(7, 8, 8.5, 9, 10, 20, 40)
    for (t in ts) {
      r <- roots_t(t, ex)
      best <- r[which.max(sapply(r, lJ_t, t = t, ex = ex))]
      fit <- suppressWarnings(glm(yy ~ x - 1, family = binomial, data = binary_t(t, ex),
                                  method = "brglmFit", type = "AS_mean", epsilon = 1e-12, maxit = 5000))
      b <- unname(coef(fit))
      cat(sprintf("%-26s t = %4g: %s\n", ex$name, t,
                  if (!fit$converged) "no convergence in 5000 iterations"
                  else sprintf("%.4f, %s", b, if (abs(b - best) < 1e-3) "highest detected" else "other")))
    }
  }
})


part("Example 2 and Section S2.4: symmetric data with an intercept", {
  use(core)
  X <- cbind(1, c(-1, 0, 1))
  m <- c(1, 101, 1)
  y <- c(1, 100, 1)
  d <- model(X, y, m)

  ml <- unname(coef(glm(cbind(y, m - y) ~ X[, 2], family = binomial)))
  cat(sprintf("ML estimate (%.6f, %.1e), log 102 = %.6f\n", ml[1], ml[2], log(102)))
  cat(sprintf("saddle (log 51.5, 0) = (%.4f, 0), l_J = %.4f\n", log(51.5), lJ(c(log(51.5), 0), d)))
  cat("Detected local maxima of l_J:\n")
  print(describe_roots(find_maxima(d, random_starts(2, n = 200)), d), row.names = FALSE)

  # Quasi-Fisher scoring stays on the axis in exact arithmetic. Started with a slope of
  # 1e-15, the size of the computed ML slope, it leaves the axis.
  b <- c(log(102), 1e-15)
  for (it in 1:20000) {
    u <- UF(b, d)
    if (max(abs(u)) < 1e-12) break
    b <- b + solve(pieces(b, d)$I, u)
  }
  cat(sprintf("scoring from (log 102, 1e-15) reaches (%.4f, %.4f) after %d iterations\n", b[1], b[2], it))

  # Which root the software returns, for m = (1, m2, 1), y = (1, m2 - 1, 1)
  have_logistf <- requireNamespace("logistf", quietly = TRUE)
  cat("\nm2: brglm2 default | brglm2 with tolerance 1e-12 and maxit 5000 | logistf default | logistf maxit 5000\n")
  for (m2 in c(16, 17, 20, 25, 30, 40, 50, 75, 101)) {
    mm <- c(1, m2, 1)
    yy <- c(1, m2 - 1, 1)
    dm <- model(X, yy, mm)
    saddle <- c(qlogis((m2 + 2) / (m2 + 4)), 0)   # (beta0 circ, 0) of Example 2
    which_root <- function(b) {
      if (max(abs(b - saddle)) < 1e-4) "saddle"
      else if (abs(b[2]) > 1e-3 && max(abs(UF(b, dm))) < 1e-6) "off-axis root" else "other"
    }
    dat <- data.frame(x = c(-1, 0, 1), s = yy, f = mm - yy)
    fit <- function(...) suppressWarnings(glm(cbind(s, f) ~ x, family = binomial, data = dat,
                                              method = "brglmFit", type = "AS_mean", ...))
    f0 <- fit()
    f1 <- fit(epsilon = 1e-12, maxit = 5000)
    out <- sprintf("%3d: %s after %d | %s after %d", m2, which_root(coef(f0)), f0$iter,
                   which_root(coef(f1)), f1$iter)
    if (have_logistf) {
      bin <- data.frame(x = rep(c(-1, 0, 1), mm), y = unlist(Map(function(s, n) rep(1:0, c(s, n - s)), yy, mm)))
      l0 <- logistf::logistf(y ~ x, data = bin, pl = FALSE)
      l1 <- logistf::logistf(y ~ x, data = bin, pl = FALSE, control = logistf::logistf.control(maxit = 5000))
      out <- paste(out, "|", which_root(coef(l0)), "|", which_root(coef(l1)))
    }
    cat(out, "\n")
  }

  # The same data under the complementary log-log and probit links
  for (link in c("cloglog", "probit")) {
    dl <- model(X, y, m, link)
    cat("\nroots of U_F,", link, "link:\n")
    print(describe_roots(find_roots(function(b) UF(b, dl), random_starts(2, n = 200)), dl), row.names = FALSE)
  }
})


part("Section 8 and Section S5.2: profile set for Example 1 at t = 60", {
  # With one coefficient the profile set is {beta : 2 [max l_J - l_J(beta)] <= chi2_1(0.95)}
  t <- 60
  r <- roots_t(t, ex1)
  top <- max(sapply(r, lJ_t, t = t, ex = ex1))
  f <- function(b) 2 * (top - lJ_t(b, t, ex1)) - qchisq(0.95, 1)
  grid <- seq(-3, 10, length.out = 130001)
  v <- vapply(grid, f, 0)
  i <- which(diff(sign(v)) != 0)
  ends <- vapply(i, function(k) uniroot(f, grid[c(k, k + 1)], tol = 1e-12)$root, 0)
  cat("roots of U_F:", paste(sprintf("%.4f", r), collapse = ", "), "\n")
  cat("nominal 95% set:", paste(sprintf("[%.4f, %.4f]", ends[c(TRUE, FALSE)], ends[c(FALSE, TRUE)]),
                                collapse = " U "), "\n")
})


part("Section 4.3: largest l_J against the root closest to the Jeffreys estimate, noncanonical links", {
  # Measure distance using the information at the highest detected maximum of l_J.
  use(core)
  cases <- list(
    list("Example 2 data, complementary log-log", model(cbind(1, c(-1, 0, 1)), c(1, 100, 1), c(1, 101, 1), "cloglog"),
         list(c(1.406, 0), c(1.455, 0.878), c(1.455, -0.878))),
    list("Section S2.5, y = (0, 4, 4), complementary log-log", model(cbind(1, c(-1, 0, 1)), c(0, 4, 4), c(4, 4, 4), "cloglog"), list()),
    list("Section S3.4, cauchit", model(cbind(c(0.3, 5.8, 0.4, 2.2)), c(0, 1, 0, 0), c(2, 1, 5, 1), "cauchit"),
         list(-2.685, -1.085, 0.0139)))
  for (cs in cases) {
    d <- cs[[2]]
    p <- ncol(d$X)
    st <- c(random_starts(p, n = 200), cs[[3]])
    R <- find_roots(function(b) UF(b, d), st, tol = 1e-8)
    M <- find_maxima(d, st)
    bJ <- M[[which.max(sapply(M, lJ, d = d))]]
    IJ <- pieces(bJ, d)$I
    dist <- sapply(R, function(b) drop(t(b - bJ) %*% IJ %*% (b - bJ)))
    fmt <- function(b) paste0("(", paste(sprintf("%.3f", b), collapse = ", "), ")")
    cat(cs[[1]], "\n  roots:", paste(sapply(R, fmt), collapse = ", "),
        "\n  Jeffreys estimate:", fmt(bJ),
        "\n  largest l_J:", fmt(R[[which.max(sapply(R, lJ, d = d))]]),
        "| closest to the Jeffreys estimate:", fmt(R[[which.min(dist)]]), "\n")
  }
})
