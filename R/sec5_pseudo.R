# Section 5.1 and Sections S3.5 and S3.6: pseudo-data iteration.
# From the repository root, run Rscript R/sec5_pseudo.R or source("R/sec5_pseudo.R").
# Results are written to output/sec5/ without changing the working directory.

source("R/setup.R")

sec5_dir <- output_dir("sec5")
writeLines(capture.output(sessionInfo()), file.path(sec5_dir, "sessionInfo.txt"))
use(core)
suppressPackageStartupMessages(library(brglm2))

# The three choices of lambda in Table S5
lambdas <- c("lambda = 0" = "none", "lambda = h" = "h", "equation (5)" = "sep")

data("endometrial", package = "brglm2")
data("lizards", package = "brglm2")
endo <- list(
  X = model.matrix(~ NV + PI + EH, data = endometrial),
  y = endometrial$HG, m = rep(1, nrow(endometrial))
)
liz <- list(
  X = model.matrix(~ height + diameter + light + time, data = lizards),
  y = lizards$grahami, m = lizards$grahami + lizards$opalinus
)
# Example 1 (t = 14) and the cauchit example in Section S3.4.
ex1 <- list(X = matrix(c(1, 14)), y = c(4, 1), m = c(4, 1))
cauchit_ex <- list(
  X = matrix(c(0.3, 5.8, 0.4, 2.2)),
  y = c(0, 1, 0, 0), m = c(2, 1, 5, 1)
)

# D contains the design matrix X, success counts y and binomial totals m.
pseudo_fit <- function(D, link, lambda, start = NULL)
  suppressWarnings(firth_pseudo(D$y, D$m, D$X, link = link,
                               lambda = lambda, start = start, maxit = 2000))


part("Section 5.1 and Table S5: outer iterations from beta = 0", {
  show <- function(label, D, link, start = NULL) {
    out <- sapply(lambdas, function(l) {
      f <- pseudo_fit(D, link, l, start)
      if (!f$converged) "failed" else if (ncol(D$X) == 1)
        sprintf("%.3f in %d", f$coefficients, f$iterations) else
          as.character(f$iterations)
    })
    cat(sprintf("%-28s %-8s %s\n", label, link,
                paste(names(lambdas), out, sep = ": ", collapse = " | ")))
  }
  for (link in names(links)) show("endometrial", endo, link)
  for (link in names(links)) show("lizards", liz, link)
  show("Section S3.4 example", cauchit_ex, "cauchit")
  show("Example 1, t = 14", ex1, "logit")
  show("Example 1, t = 14, from -2", ex1, "logit", start = -2)
})


part("Section S3.5: local convergence factors", {
  # Compare the scalar factor 1 + U_F'(root) / I_lambda with the observed
  # error ratio after one iteration from root + 1e-4.
  # I_lambda is the negative likelihood curvature with the pseudo-data held fixed.
  factor_at <- function(D, link, lambda, start) {
    d <- model(D$X, D$y, D$m, link)
    root <- newton(start, function(b) UF(b, d), tol = 1e-13)
    frozen <- function(b) {
      pc <- pseudo_counts(b, d, lambda)
      d$y <- pc$y
      d$m <- pc$m
      d
    }
    e <- 1e-4
    dr <- frozen(root)
    I_lambda <- -(loglik(root + e, dr) - 2 * loglik(root, dr) + loglik(root - e, dr)) / e^2
    dU <- (UF(root + 1e-6, d) - UF(root - 1e-6, d)) / 2e-6
    d0 <- frozen(root + e)
    step <- glm.fit(D$X, d0$y / d0$m, weights = d0$m,
                    family = family_of(link), start = root + e,
                    control = glm.control(epsilon = 1e-14, maxit = 200))$coefficients
    c(root = root, factor = 1 + dU / I_lambda, observed = (step - root) / e)
  }
  for (case in list(list("Example 1, t = 14", ex1, "logit", 0.1),
                    list("Example 1, t = 14", ex1, "logit", 3),
                    list("Section S3.4 example", cauchit_ex, "cauchit", 0.014))) {
    for (l in names(lambdas)) {
      r <- factor_at(case[[2]], case[[3]], lambdas[[l]], case[[4]])
      cat(sprintf("%-22s root %7.4f  %-13s factor %7.4f  observed %7.4f\n",
                  case[[1]], r["root"], l, r["factor"], r["observed"]))
    }
  }
})


part("Section S3.6: the pseudo-data iteration on 212 data sets", {
  # The lizards data, the 206 response vectors of Section S2.5, four separated
  # data sets and the example in Section S3.3.
  sets <- list(
    lizards = liz,
    endometrial = endo,
    complete = list(X = cbind(1, 1:8), y = rep(0:1, each = 4), m = rep(1, 8)),
    quasi_complete = list(X = cbind(1, c(0, 0, 0, 0, 1, 1, 1)),
                          y = c(0, 1, 0, 1, 1, 1, 1), m = rep(1, 7)),
    intercept_all_failures = list(X = matrix(1, 5, 1), y = rep(0, 5), m = rep(1, 5)),
    noshrink = list(X = cbind(1, c(0, 1, 2, 4)), y = c(0, 2, 0, 0), m = rep(2, 4))
  )
  for (y in split(as.matrix(expand.grid(0:4, 0:4, 0:4)), 1:125))
    sets[[paste0("slope3_", paste(y, collapse = ""))]] <-
      list(X = cbind(1, c(-1, 0, 1)), y = y, m = rep(4, 3))
  for (y in split(as.matrix(expand.grid(0:2, 0:2, 0:2, 0:2)), 1:81))
    sets[[paste0("twobytwo_", paste(y, collapse = ""))]] <-
      list(X = cbind(1, c(0, 1, 0, 1), c(0, 0, 1, 1)), y = y, m = rep(2, 4))

  direct <- function(D, link, start) {
    d <- model(D$X, D$y, D$m, link)
    nleqslv::nleqslv(start, function(b) UF(b, d),
                     control = list(xtol = 1e-14, ftol = 1e-12, maxit = 500))$x
  }
  # Fit log-log by reflection (y -> m - y, beta -> -beta) using cloglog.
  # Retry fits with a coefficient beyond 50 using half-size steps.
  brglm2_fit <- function(D, link) {
    flip <- link == "loglog"
    y <- if (flip) D$m - D$y else D$y
    fit <- function(...)
      suppressWarnings(glm(cbind(y, D$m - y) ~ D$X - 1,
                           family = binomial(if (flip) "cloglog" else link),
                           method = "brglmFit", type = "AS_mean", epsilon = 1e-12, ...))
    b <- coef(fit(maxit = 2000))
    if (max(abs(b)) > 50) b <- coef(fit(maxit = 5000, slowit = 0.5))
    if (flip) -unname(b) else unname(b)
  }

  res <- do.call(rbind, lapply(names(sets), function(nm) do.call(rbind, lapply(names(links), function(link) {
    D <- sets[[nm]]
    s <- pseudo_fit(D, link, "sep")
    h <- pseudo_fit(D, link, "h")
    gap_direct <- gap_brglm2 <- NA
    if (s$converged) {
      gap_direct <- max(abs(direct(D, link, s$coefficients) - s$coefficients))
      gap_brglm2 <- max(abs(brglm2_fit(D, link) - s$coefficients))
    }
    data.frame(
      set = nm, link = link,
      conv_sep = s$converged, it_sep = s$iterations,
      conv_h = h$converged, it_h = h$iterations,
      gap_direct = gap_direct, gap_brglm2 = gap_brglm2,
      same_root = if (isTRUE(h$converged) && s$converged)
        max(abs(h$coefficients - s$coefficients)) < 1e-6 else NA
    )
  }))))
  write.csv(res, file.path(sec5_dir, "item4_pseudo_iteration.csv"), row.names = FALSE)

  cat(sprintf("equation (5): %d data sets, %d of %d fits converged, at most %d iterations\n",
              length(sets), sum(res$conv_sep), nrow(res), max(res$it_sep)))
  cat(sprintf("largest difference from a direct solution %.1e, from brglm2 %.1e\n",
              max(res$gap_direct), max(res$gap_brglm2)))
  r <- res
  cat(sprintf("\nlambda = h on %d data sets: %d of %d fits converged\n", nrow(r) / 5, sum(r$conv_h), nrow(r)))
  cat(sprintf("outer iterations, lambda = h against equation (5): at most %d and %d, medians %g and %g\n",
              max(r$it_h), max(r$it_sep), median(r$it_h), median(r$it_sep)))
  cat(sprintf("lambda = h needed fewer iterations in %d fits, as many in %d and more in %d; same root in %d of %d\n",
              sum(r$it_h < r$it_sep), sum(r$it_h == r$it_sep), sum(r$it_h > r$it_sep), sum(r$same_root), nrow(r)))
})
