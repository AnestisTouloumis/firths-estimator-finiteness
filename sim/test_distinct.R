## Regression test for distinct_candidates() in sim_functions.R.
## Run from the sim folder: Rscript test_distinct.R
source("sim_functions.R")

cd <- function(b, lJ, default = FALSE)
  list(b = b, lJ = lJ, default = default)

# distinct roots with large coefficients must not be merged
r <- distinct_candidates(list(cd(c(2, 5), -3), cd(c(3, 7), -2), cd(c(10, -4), -4)))
stopifnot(length(r) == 3, identical(r[[1]]$b, c(3, 7)))

# numerical duplicates are merged, the largest l_J is kept, and the default
# flag survives the merge
r <- distinct_candidates(list(
  cd(c(3, 7), -2.1, default = TRUE),
  cd(c(3 + 1e-7, 7 - 1e-7), -2)
))
stopifnot(length(r) == 1, r[[1]]$lJ == -2, isTRUE(r[[1]]$default))

# small coefficients: absolute tolerance 1e-5
r <- distinct_candidates(list(cd(c(0.1, 0.2), -1), cd(c(0.1 + 2e-5, 0.2), -1.5)))
stopifnot(length(r) == 2)
r <- distinct_candidates(list(cd(c(0.1, 0.2), -1), cd(c(0.1 + 2e-6, 0.2), -1.5)))
stopifnot(length(r) == 1)

# The old rule merged the first two vectors despite their distinct values.
old <- rbind(c(2, 5), c(3, 7), c(10, -4))
stopifnot(sum(!duplicated(round(old / pmax(1, abs(old)), 5))) == 2)
cat("distinct_candidates: all tests passed\n")
