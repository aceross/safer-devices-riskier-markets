### Results processing, CSV persistence, output invariant validation,
### and baseline regression comparison helpers.

#' Write a data frame to CSV (tracked cleanly by targets format = "file")
#'
#' @param df Data frame to export.
#' @param path Output file path.
#' @return Character scalar `path` (for `targets` file targets).
write_table_csv <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(df, file = path, row.names = FALSE)
  path
}

#' Verify internal mathematical invariants across all experiment outputs
#'
#' Replaces the standalone `tests/outputs.R` script as a pure validation
#' function callable both from `_targets.R` and `testthat`.
#'
#' @param entry Entry-pressure data frame.
#' @param planner Fixed-adoption data frame.
#' @param review_curves Review-probability sweep data frame.
#' @param loss_finite_df Finite-population loss data frame.
#' @param controls Route-controls data frame.
#' @param desk Desk-sensitivity data frame.
#' @return One-row data frame summary of checked invariants (throws on error).
validate_experiment_outputs <- function(entry, planner, review_curves,
                                        loss_finite_df, controls, desk) {
  for (nm in c("entry", "planner", "review_curves")) {
    d <- switch(
      nm,
      entry = entry,
      planner = planner,
      review_curves = review_curves
    )
    stopifnot(
      all(is.finite(d$wait)),
      all(d$rho < 1 & d$rho >= 0),
      all(abs(d$residual) < 1e-8 * (1 + d$wait)),
      all(d$foc_error <= 1e-10),
      all(d$es + 1e-12 >= d$mean_loss),
      all(d$es <= 1),
      all(d$mean_loss >= 0)
    )
  }

  ## Mean loss must be invariant across the three dependence structures
  ## for fixed (n, nh).
  mean_span <- loss_finite_df |>
    dplyr::group_by(.data$n, .data$nh) |>
    dplyr::summarise(
      n_dep = dplyr::n(),
      span = max(.data$mean_loss) - min(.data$mean_loss),
      .groups = "drop"
    )
  stopifnot(
    all(mean_span$n_dep == 3L),
    all(mean_span$span < 1e-10),
    all(loss_finite_df$es + 1e-12 >= loss_finite_df$mean_loss),
    all(loss_finite_df$exceedance >= 0 & loss_finite_df$exceedance <= 1)
  )

  ## Reference rows in route_controls must match desk_sensitivity
  ## at desk in {9, 14}.
  matched <- controls |>
    dplyr::filter(.data$control == "reference") |>
    dplyr::inner_join(desk, by = c("lag", "desk"), suffix = c("_ctrl", "_desk"))
  ctrl_mismatch <- max(abs(matched$change_days_ctrl - matched$change_days_desk))
  stopifnot(
    nrow(matched) == 4L,
    ctrl_mismatch < 1e-8
  )

  data.frame(
    checked_tables = 6L,
    equilibrium_rows = nrow(entry) + nrow(planner) + nrow(review_curves),
    max_abs_residual = max(c(abs(entry$residual), abs(planner$residual),
                             abs(review_curves$residual))),
    max_foc_error = max(c(entry$foc_error, planner$foc_error,
                          review_curves$foc_error)),
    max_mean_dependence_span = max(mean_span$span),
    max_control_mismatch_days = ctrl_mismatch,
    status = "PASS",
    stringsAsFactors = FALSE
  )
}

#' Compare a data frame against a baseline CSV on shared numeric columns
#'
#' @param current Data frame produced by the refactored code.
#' @param baseline_path Path to the preserved baseline CSV.
#' @param key_cols Optional character vector of key columns to sort/align by.
#' @return Data frame summarizing row parity and max absolute numeric
#'   difference.
compare_to_baseline <- function(current, baseline_path, key_cols = NULL) {
  base <- utils::read.csv(baseline_path, stringsAsFactors = FALSE)
  cur <- as.data.frame(current)
  has_keys <- !is.null(key_cols) &&
    all(key_cols %in% names(base)) &&
    all(key_cols %in% names(cur))
  if (has_keys) {
    base <- dplyr::arrange(base, dplyr::across(dplyr::all_of(key_cols)))
    cur <- dplyr::arrange(cur, dplyr::across(dplyr::all_of(key_cols)))
  }
  shared_num <- intersect(
    names(base)[vapply(base, is.numeric, logical(1))],
    names(cur)[vapply(cur, is.numeric, logical(1))]
  )
  same_rows <- nrow(base) == nrow(cur)
  max_diff <- NA_real_
  worst_col <- NA_character_
  keys_match <- TRUE
  if (same_rows && has_keys) {
    keys_match <- isTRUE(all.equal(
      base[, key_cols, drop = FALSE],
      cur[, key_cols, drop = FALSE],
      tolerance = 1e-12,
      check.attributes = FALSE
    ))
  }
  if (same_rows && !keys_match) {
    max_diff <- Inf
    worst_col <- "key_cols"
  } else if (same_rows && length(shared_num) > 0L) {
    diffs <- vapply(shared_num, function(col) {
      x <- base[[col]]
      y <- cur[[col]]
      if (!identical(is.na(x), is.na(y))) return(Inf)
      if (!identical(is.infinite(x), is.infinite(y))) return(Inf)
      fin <- is.finite(x) & is.finite(y)
      if (!any(fin)) return(0)
      max(abs(x[fin] - y[fin]))
    }, numeric(1))
    max_diff <- max(diffs)
    worst_col <- names(which.max(diffs))
  }
  data.frame(
    table = basename(baseline_path),
    rows_base = nrow(base),
    rows_cur = nrow(cur),
    same_rows = same_rows,
    numeric_cols_checked = length(shared_num),
    max_abs_diff = max_diff,
    worst_col = worst_col,
    stringsAsFactors = FALSE
  )
}

#' Verify Phase 2 GSA regime accounting, tolerances, and dummy controls
#'
#' Checks that 100% of pooled draws are classified across `unique`,
#' `multi_root`, `overload`, and `solver_error`, that `solver_error == 0`,
#' that equilibrium residuals and FOC errors stay within tolerance, that every
#' Sobol and Borgonovo table includes the planted `dummy` control, and that all
#' Borgonovo `delta` values lie in `[0, 1]`.
#'
#' @param regimes Data frame of per-stratum regime counts.
#' @param sobol Data frame of Sobol-Jansen sensitivity indices.
#' @param borgonovo Data frame of Borgonovo delta indices.
#' @return One-row summary data frame with `status = "PASS"` (throws on error).
validate_gsa_outputs <- function(regimes, sobol, borgonovo) {
  stopifnot(
    is.data.frame(regimes), nrow(regimes) >= 1L,
    is.data.frame(sobol), nrow(sobol) >= 1L,
    is.data.frame(borgonovo), nrow(borgonovo) >= 1L
  )
  counted <- regimes$unique + regimes$multi_root +
    regimes$overload + regimes$solver_error
  stopifnot(
    all(counted == regimes$n_pool),
    all(regimes$solver_error == 0L)
  )
  res_vals <- regimes$max_abs_residual[is.finite(regimes$max_abs_residual)]
  foc_vals <- regimes$max_foc_error[is.finite(regimes$max_foc_error)]
  stopifnot(
    all(res_vals < 1e-8),
    all(foc_vals <= 1e-10),
    "dummy" %in% sobol$parameter,
    "dummy" %in% borgonovo$parameter,
    all(is.finite(borgonovo$delta) &
          borgonovo$delta >= 0 & borgonovo$delta <= 1)
  )
  ## Every Sobol and Borgonovo outcome block must include the dummy row.
  sob_chk <- sobol |>
    dplyr::group_by(
      .data$route, .data$lag, .data$family, .data$regime, .data$outcome
    ) |>
    dplyr::summarise(has_dummy = "dummy" %in% .data$parameter, .groups = "drop")
  borg_chk <- borgonovo |>
    dplyr::group_by(
      .data$route, .data$lag, .data$family, .data$regime, .data$outcome
    ) |>
    dplyr::summarise(has_dummy = "dummy" %in% .data$parameter, .groups = "drop")
  stopifnot(all(sob_chk$has_dummy), all(borg_chk$has_dummy))

  data.frame(
    strata = nrow(regimes),
    total_draws = sum(regimes$n_pool),
    total_solver_errors = sum(regimes$solver_error),
    max_abs_residual = if (length(res_vals)) max(res_vals) else NA_real_,
    max_foc_error = if (length(foc_vals)) max(foc_vals) else NA_real_,
    sobol_rows = nrow(sobol),
    borgonovo_rows = nrow(borgonovo),
    status = "PASS",
    stringsAsFactors = FALSE
  )
}
