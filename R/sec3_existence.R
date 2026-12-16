# Section 3, Table S1 and Sections S1.5 and S2.5: endometrial data and several roots under the complementary log-log link.
# From the repository root, run Rscript R/sec3_existence.R or source("R/sec3_existence.R").
# Results are written to output/sec3/ without changing the working directory.

source("R/setup.R")

sec3_dir <- output_dir("sec3")
writeLines(capture.output(sessionInfo()), file.path(sec3_dir, "sessionInfo.txt"))


part("Section 3 and Table S1: endometrial cancer data", {
  # All 13 patients with NV have high-grade histology (Heinze & Schemper, 2002).
  # The NV coefficient therefore has no finite ML estimate.
  use(core)
  suppressPackageStartupMessages(library(brglm2))
  data("endometrial", package = "brglm2")
  X <- model.matrix(~ NV + PI + EH, data = endometrial)
  y <- endometrial$HG
  m <- rep(1, nrow(X))

  starts <- random_starts(ncol(X), n = 60)   # beta = 0 plus 59 N(0, 9I) draws, seed 2026

  one_link <- function(link) {
    d <- model(X, y, m, link)
    roots <- find_roots(function(b) UF(b, d), starts, tol = 1e-7)
    maxima <- find_maxima(d, starts)
    # Select the detected candidate with the largest l_J.
    b_firth <- roots[[which.max(sapply(roots, lJ, d = d))]]
    b_jeff <- maxima[[which.max(sapply(maxima, lJ, d = d))]]
    data.frame(link = link,
               firth = b_firth[2], se_firth = sqrt(pieces(b_firth, d)$Ii[2, 2]),
               jeffreys = b_jeff[2], se_jeffreys = sqrt(pieces(b_jeff, d)$Ii[2, 2]),
               roots_F = length(roots), maxima_J = length(maxima))
  }
  tab <- do.call(rbind, lapply(names(links), one_link))
  print(format(tab, digits = 3), row.names = FALSE)
  write.csv(tab, file.path(sec3_dir, "table_S1_endometrial.csv"), row.names = FALSE)

  cat("\nLogit odds ratio for NV:", round(exp(tab$firth[tab$link == "logit"]), 2), "\n")

  # brglm2 under the cauchit link. With default settings both fits report convergence
  # far out along the separating direction. Half-size steps recover the finite Firth
  # root but not the Jeffreys one.
  cauchit_fit <- function(type, ...) {
    suppressWarnings(glm(HG ~ NV + PI + EH, family = family_of("cauchit"), data = endometrial,
                         method = "brglmFit", type = type, ...))
  }
  cat("\nbrglm2, cauchit link\n")
  for (type in c("AS_mean", "MPL_Jeffreys")) {
    for (slow in c(FALSE, TRUE)) {
      # slowit and maxit go to glm() directly: a `control` list would drop `type`
      fit <- if (slow) cauchit_fit(type, slowit = 0.5, maxit = 1000) else cauchit_fit(type)
      cat(sprintf("  %-12s %-14s converged %-5s  max|beta| %-9s  NV %s\n",
                  type, if (slow) "slowit = 0.5" else "default", fit$converged,
                  format(max(abs(coef(fit))), digits = 3), format(coef(fit)["NV"], digits = 5)))
    }
  }
  cat(sprintf("  direct solver: Firth NV %.4f, Jeffreys NV %.4f\n",
              tab$firth[tab$link == "cauchit"], tab$jeffreys[tab$link == "cauchit"]))
})


part("Section S2.5: several roots under the complementary log-log link", {
  # Search each response vector from 200 starts; the search need not find every root.
  use(core)
  designs <- list(list(X = cbind(1, c(-1, 0, 1)), m = 4, Y = as.matrix(expand.grid(0:4, 0:4, 0:4))),
                  list(X = cbind(1, c(0, 1, 0, 1), c(0, 0, 1, 1)), m = 2,
                       Y = as.matrix(expand.grid(0:2, 0:2, 0:2, 0:2))))
  several <- list()
  for (D in designs) {
    starts <- random_starts(ncol(D$X), n = 200)
    for (i in seq_len(nrow(D$Y))) {
      d <- model(D$X, D$Y[i, ], rep(D$m, nrow(D$X)), "cloglog")
      roots <- find_roots(function(b) UF(b, d), starts)
      if (length(roots) > 1) {
        from_zero <- newton(rep(0, ncol(D$X)), function(b) UF(b, d))
        best <- roots[[which.max(sapply(roots, lJ, d = d))]]
        bb <- suppressWarnings(glm(cbind(d$y, d$m - d$y) ~ d$X - 1, family = binomial("cloglog"),
                                   method = "brglmFit", type = "AS_mean", epsilon = 1e-12, maxit = 5000))
        several[[length(several) + 1]] <- data.frame(
          y = paste(D$Y[i, ], collapse = ","), roots = length(roots),
          separated = is_separated(d$X, d$y, d$m),
          zero_reaches_best = !is.null(from_zero) && max(abs(from_zero - best)) < 1e-6,
          brglm2_same_as_zero = !is.null(from_zero) && max(abs(coef(bb) - from_zero)) < 1e-6)
      }
    }
  }
  several <- do.call(rbind, several)
  print(several, row.names = FALSE)
  cat(sprintf("%d response vectors with several roots, all separated: %s; from beta = 0 the root with the largest l_J is not reached in %d\n",
              nrow(several), all(several$separated), sum(!several$zero_reaches_best)))
  cat(sprintf("in those %d, brglm2 returns the root reached from beta = 0 in %d\n",
              sum(!several$zero_reaches_best),
              sum(several$brglm2_same_as_zero[!several$zero_reaches_best])))

  d <- model(cbind(1, c(-1, 0, 1)), c(0, 4, 4), rep(4, 3), "cloglog")
  roots <- find_roots(function(b) UF(b, d), random_starts(2, n = 200))
  cat("\nroots for y = (0, 4, 4):\n")
  print(describe_roots(roots, d), row.names = FALSE)
  # the log-log link with the reflected data has the same roots with the sign changed
  dl <- model(cbind(1, c(-1, 0, 1)), c(4, 0, 0), rep(4, 3), "loglog")
  cat("log-log, y = (4, 0, 0), largest |U_F| at minus these roots:",
      signif(max(sapply(roots, function(b) max(abs(UF(-b, dl))))), 2), "\n")
})
