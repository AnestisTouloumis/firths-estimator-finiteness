# Design-to-design SD of predicted first-order bias (Section S5.5).
# For each link and sample size, draw 2000 low-separation designs (p = 3).
# Compare with empirical SDs in bias_n/coef_summary.csv.
# Run from the repository root: Rscript R/check_pred_bias_sd.R
source("sim/sim_functions.R")
set.seed(20261205)
alpha <- c(
  logit = -0.5,
  probit = -0.246227691727944,
  cauchit = -0.535709480135457,
  cloglog = -0.796116853565148,
  loglog = 0.181438861815455
)
for (n in c(30, 60, 200)) for (lk in names(alpha)) {
  b0 <- c(alpha[[lk]], true_slopes(3))
  B <- t(replicate(2000, {
    X <- cbind(1, gen_covariates(n, 3, 0.5))
    pb <- predicted_bias(b0, X, rep(1, n), lk)
    c(pb$ML, pb$Jeffreys)
  }))
  cat(sprintf("n = %3d  %-8s  sd(b_ML) = %s  sd(b_J) = %s\n", n, lk,
              paste(round(apply(B[, 1:3], 2, sd), 4), collapse = " "),
              paste(round(apply(B[, 4:6], 2, sd), 4), collapse = " ")))
}
