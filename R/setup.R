# Shared initialization for the manuscript scripts. Run from code/.

find_firth_root <- function(start = getwd()) {
  root <- normalizePath(start, mustWork = TRUE)

  while (!file.exists(file.path(root, "R", "firth_core.R"))) {
    parent <- dirname(root)
    if (parent == root) {
      stop("Cannot find R/firth_core.R. Set the working directory to the repository root.")
    }
    root <- parent
  }

  root
}

FIRTH_ROOT <- find_firth_root()
source(file.path(FIRTH_ROOT, "R", "firth_core.R"))

output_dir <- function(section) {
  path <- file.path(FIRTH_ROOT, "output", section)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}
