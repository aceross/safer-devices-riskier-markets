### Reproducible benchmark script comparing pure-R reference vs Rcpp kernels,
### sequential vs parallel Monte Carlo DES, and individual experiment timings.
### Run from the repository root: Rscript scripts/benchmark.R

source("R/load.R")
load_fcfs_cpp("src/fcfs_queue.cpp")

#' Measure median elapsed wall-clock runtime across repeated evaluations
#'
#' @param fn Zero-argument function to benchmark.
#' @param runs Positive integer number of timed evaluations.
#' @return List with `median` elapsed seconds and numeric vector `all`.
time_median <- function(fn, runs = 3L) {
  stopifnot(is.function(fn))
  vals <- numeric(runs)
  for (i in seq_len(runs)) {
    t0 <- proc.time()[["elapsed"]]
    invisible(fn())
    vals[i] <- proc.time()[["elapsed"]] - t0
  }
  list(median = stats::median(vals), all = vals)
}

cat("=== 1. FCFS Kernel: Pure R vs Rcpp (n = 45,000, c = 3) ===\n")
withr::with_seed(42L, {
  n <- 45000L
  arr <- cumsum(stats::rexp(n, rate = 2.8125))
  svc <- stats::rexp(n) * ifelse(stats::runif(n) < 0.5, 0.60, 1.00)
})
t_k_r <- time_median(function() fcfs_waits_r(arr, svc, 3L), runs = 5L)
t_k_cpp <- time_median(
  function() fcfs_waits(arr, svc, 3L, engine = "rcpp"),
  runs = 20L
)
t_k_mean <- time_median(
  function() .DES_ENV$fcfs_mean_wait_cpp(arr, svc, 3L, 5000L),
  runs = 20L
)
cat(sprintf("  fcfs_waits_r        : %.4f s (median of 5)\n", t_k_r$median))
cat(sprintf("  fcfs_waits_cpp      : %.4f s (median of 20; %.1fx speedup)\n",
            t_k_cpp$median, t_k_r$median / t_k_cpp$median))
cat(sprintf("  fcfs_mean_wait_cpp  : %.4f s (median of 20; %.1fx speedup)\n",
            t_k_mean$median, t_k_r$median / t_k_mean$median))

cat(
  "\n=== 2. Full validate_queue() ",
  "(24 cells x 12 reps x 45k jobs = 12.96M jobs) ===\n",
  sep = ""
)
t_vq_r <- time_median(
  function() validate_queue(engine = "r", workers = 1L),
  runs = 3L
)
t_vq_c1 <- time_median(
  function() validate_queue(engine = "rcpp", workers = 1L),
  runs = 3L
)
t_vq_c2 <- time_median(
  function() validate_queue(engine = "rcpp", workers = 2L),
  runs = 3L
)
t_vq_c4 <- time_median(
  function() validate_queue(engine = "rcpp", workers = 4L),
  runs = 3L
)
t_vq_c8 <- time_median(
  function() validate_queue(engine = "rcpp", workers = 8L),
  runs = 3L
)
medians <- c(
  t_vq_r$median, t_vq_c1$median, t_vq_c2$median,
  t_vq_c4$median, t_vq_c8$median
)
vq_tbl <- data.frame(
  mode = c("pure_R_1w", "rcpp_1w", "rcpp_2w", "rcpp_4w", "rcpp_8w"),
  median_s = round(medians, 3),
  speedup_vs_pure_R = round(t_vq_r$median / medians, 2)
)
print(vq_tbl, row.names = FALSE)

cat("\n=== 3. Individual Experiment Timings (median of 3 runs) ===\n")
exps <- list(
  loss = function() run_loss_experiment(illustration),
  freeze = function() run_freeze_experiment(),
  fixed_wait = function() run_fixed_wait_checks(fixed_wait_cases),
  entry = function() run_entry_experiment(),
  review_curves = function() run_review_curves_experiment(),
  desk = function() run_desk_sensitivity_experiment(),
  controls = function() run_route_controls_experiment(),
  planner = function() run_planner_experiment()
)
exp_tbl <- do.call(rbind, lapply(names(exps), function(nm) {
  tm <- time_median(exps[[nm]], runs = 3L)
  data.frame(experiment = nm, median_s = round(tm$median, 4))
}))
print(exp_tbl, row.names = FALSE)
cat(sprintf("  Sum of non-DES experiments: %.3f s\n", sum(exp_tbl$median_s)))
cat(sprintf("  Full compute (exps + rcpp_1w DES): %.3f s\n",
            sum(exp_tbl$median_s) + t_vq_c1$median))
cat(sprintf("  Full compute (exps + rcpp_4w DES): %.3f s\n",
            sum(exp_tbl$median_s) + t_vq_c4$median))
