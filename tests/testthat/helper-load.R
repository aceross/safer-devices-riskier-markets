### Test helper: load repository modules relative to repository root
### (works when invoked from test_dir() or Rscript).

repo_root <- if (file.exists("R/load.R")) {
  "."
} else if (file.exists("../../R/load.R")) {
  "../.."
} else {
  stop("Cannot locate repository root from working directory: ", getwd())
}

source(file.path(repo_root, "config/scenarios.R"))
source(file.path(repo_root, "R/loss.R"))
source(file.path(repo_root, "R/updates.R"))
source(file.path(repo_root, "R/queue.R"))
source(file.path(repo_root, "R/simulation.R"))
source(file.path(repo_root, "R/experiments.R"))
source(file.path(repo_root, "R/gsa.R"))
source(file.path(repo_root, "R/structural.R"))
source(file.path(repo_root, "R/extensions.R"))
source(file.path(repo_root, "R/results.R"))
source(file.path(repo_root, "R/figures.R"))

#' Principal Lambert W_0 function via Halley's method
#'
#' Independent solver on \eqn{z \ge -1/e} used for closed-form verification of
#' Proposition 2 without adding extra package dependencies.
#'
#' @param z Numeric scalar \eqn{\ge -1/e}.
#' @param tol Relative convergence tolerance on the Halley step.
#' @param max_iter Positive integer maximum iteration count.
#' @return Numeric scalar \eqn{W_0(z)}.
lambert_w0 <- function(z, tol = 1e-14, max_iter = 100L) {
  stopifnot(length(z) == 1L, is.finite(z), z >= -exp(-1))
  if (z == 0) return(0)
  w <- if (z > 3) {
    log(z) - log(log(z))
  } else if (z > -0.2) {
    z / (1 + z)
  } else {
    -1 + sqrt(2 * (exp(1) * z + 1))
  }
  for (iter in seq_len(max_iter)) {
    ew <- exp(w)
    f <- w * ew - z
    denom <- ew * (w + 1) - (w + 2) * f / (2 * w + 2)
    step <- f / denom
    w <- w - step
    if (abs(step) <= tol * (1 + abs(w))) return(w)
  }
  stop("lambert_w0 did not converge for z = ", z)
}

#' Independent factorial Erlang-C delay probability (small server counts)
#'
#' @param c Positive integer server count.
#' @param a Offered traffic load (\eqn{0 \le a < c}).
#' @return Scalar Erlang-C delay probability \eqn{C(c, a)}.
erlang_c_exact <- function(c, a) {
  tail_term <- (a^c / factorial(c)) * (c / (c - a))
  sum_terms <- sum(a^(0:(c - 1L)) / factorial(0:(c - 1L)))
  tail_term / (sum_terms + tail_term)
}

baseline_dir <- file.path(repo_root, "tests/fixtures/baseline")
cpp_kernel_path <- file.path(repo_root, "src/fcfs_queue.cpp")
load_fcfs_cpp(cpp_kernel_path)
