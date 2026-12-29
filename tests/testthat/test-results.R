### Unit tests for results export, invariant checks, and baseline comparison
### (R/results.R).
### Failure modes tested first:
### - write_table_csv() fails on missing parent dirs or alters data/adds row
###   names on CSV round-trip.
### - validate_experiment_outputs() misses rho >= 1, large residual, large
###   foc_error, es < mean_loss, inconsistent mean loss across dependence
###   structures, missing dependence level, or control vs desk mismatch.
### - compare_to_baseline() fails to sort by key_cols, misses key-value
###   mismatch on equal row counts, misses row-count mismatch, misses NA or
###   Inf pattern mismatch, divides/errors on all-NA numeric columns, or
###   crashes when key_cols are absent.
### - validate_gsa_outputs() misses solver errors, incomplete regime sums,
###   high residual/FOC error, missing dummy controls, or Borgonovo out of
###   [0, 1].

testthat::test_that(
  "write_table_csv creates nested dirs, omits row names, and round-trips",
  {
    tmp_dir <- withr::local_tempdir()
    out_path <- file.path(tmp_dir, "nested", "sub", "sample.csv")
    df <- data.frame(
      label = c("a", "b"),
      value = c(0.25, 1.50),
      stringsAsFactors = FALSE
    )
    ret <- write_table_csv(df, out_path)
    testthat::expect_identical(ret, out_path)
    testthat::expect_true(file.exists(out_path))
    back <- utils::read.csv(out_path, stringsAsFactors = FALSE)
    testthat::expect_identical(names(back), names(df))
    testthat::expect_equal(back$label, df$label)
    testthat::expect_equal(back$value, df$value, tolerance = 1e-14)
  }
)

testthat::test_that(
  "validate_experiment_outputs passes valid input and rejects broken rules",
  {
    eq_ok <- data.frame(
      wait = c(0.2, 0.5),
      rho = c(0.4, 0.7),
      residual = c(1e-12, -2e-12),
      foc_error = c(0, 1e-14),
      mean_loss = c(0.03, 0.04),
      es = c(0.08, 0.10)
    )
    loss_ok <- data.frame(
      n = rep(50L, 3L),
      nh = rep(25L, 3L),
      dependence = c("H_only", "independent", "both_paths"),
      mean_loss = rep(0.035, 3L),
      es = c(0.09, 0.05, 0.12),
      exceedance = c(0.02, 0.001, 0.02)
    )
    desk_ok <- data.frame(
      lag = c("mean", "mean", "gate", "gate"),
      desk = c(9L, 14L, 9L, 14L),
      change_days = c(-7.5, 33.4, -6.2, 21.1)
    )
    ctrl_ok <- data.frame(
      lag = c("mean", "mean", "gate", "gate", "mean"),
      desk = c(9L, 14L, 9L, 14L, 9L),
      control = c(rep("reference", 4L), "equal_cost"),
      change_days = c(-7.5, 33.4, -6.2, 21.1, -1.0)
    )

    res <- validate_experiment_outputs(
      eq_ok, eq_ok, eq_ok, loss_ok, ctrl_ok, desk_ok
    )
    testthat::expect_identical(res$status, "PASS")
    testthat::expect_equal(res$equilibrium_rows, 6L)
    testthat::expect_equal(res$max_control_mismatch_days, 0)

    ## Each violated invariant must throw.
    bad_rho <- eq_ok
    bad_rho$rho[1L] <- 1.0
    testthat::expect_error(
      validate_experiment_outputs(
        bad_rho, eq_ok, eq_ok, loss_ok, ctrl_ok, desk_ok
      )
    )

    bad_res <- eq_ok
    bad_res$residual[1L] <- 1e-4
    testthat::expect_error(
      validate_experiment_outputs(
        eq_ok, bad_res, eq_ok, loss_ok, ctrl_ok, desk_ok
      )
    )

    bad_foc <- eq_ok
    bad_foc$foc_error[2L] <- 1e-8
    testthat::expect_error(
      validate_experiment_outputs(
        eq_ok, eq_ok, bad_foc, loss_ok, ctrl_ok, desk_ok
      )
    )

    bad_es <- eq_ok
    bad_es$es[1L] <- 0.01
    testthat::expect_error(
      validate_experiment_outputs(
        bad_es, eq_ok, eq_ok, loss_ok, ctrl_ok, desk_ok
      )
    )

    bad_span <- loss_ok
    bad_span$mean_loss[2L] <- 0.04
    testthat::expect_error(
      validate_experiment_outputs(
        eq_ok, eq_ok, eq_ok, bad_span, ctrl_ok, desk_ok
      )
    )

    missing_dep <- loss_ok[1:2, ]
    testthat::expect_error(
      validate_experiment_outputs(
        eq_ok, eq_ok, eq_ok, missing_dep, ctrl_ok, desk_ok
      )
    )

    bad_ctrl <- ctrl_ok
    bad_ctrl$change_days[1L] <- -5.0
    testthat::expect_error(
      validate_experiment_outputs(
        eq_ok, eq_ok, eq_ok, loss_ok, bad_ctrl, desk_ok
      )
    )
  }
)

testthat::test_that(
  "compare_to_baseline aligns keys and flags diffs, row, NA, and Inf errors",
  {
    tmp_dir <- withr::local_tempdir()
    base_path <- file.path(tmp_dir, "base.csv")
    base_df <- data.frame(
      id = c("b", "a"),
      x = c(2.0, 1.0),
      y = c(NA_real_, Inf),
      all_na = c(NA_real_, NA_real_),
      stringsAsFactors = FALSE
    )
    utils::write.csv(base_df, base_path, row.names = FALSE)

    ## Reversed order with matching key_cols yields zero difference.
    cur_same <- base_df[c(2L, 1L), ]
    cmp_same <- compare_to_baseline(cur_same, base_path, key_cols = "id")
    testthat::expect_true(cmp_same$same_rows)
    testthat::expect_equal(cmp_same$max_abs_diff, 0)

    ## Numeric perturbation reports exact magnitude and worst column.
    cur_pert <- cur_same
    cur_pert$x[1L] <- 1.005
    cmp_pert <- compare_to_baseline(cur_pert, base_path, key_cols = "id")
    testthat::expect_equal(cmp_pert$max_abs_diff, 0.005, tolerance = 1e-12)
    testthat::expect_identical(cmp_pert$worst_col, "x")

    ## Row-count mismatch flags same_rows = FALSE and NA diff.
    cmp_rows <- compare_to_baseline(
      cur_same[1L, , drop = FALSE], base_path, key_cols = "id"
    )
    testthat::expect_false(cmp_rows$same_rows)
    testthat::expect_true(is.na(cmp_rows$max_abs_diff))

    ## NA and Inf pattern mismatches yield Inf diff.
    cur_na <- cur_same
    cur_na$y[2L] <- 0.0
    testthat::expect_true(
      is.infinite(
        compare_to_baseline(cur_na, base_path, key_cols = "id")$max_abs_diff
      )
    )
    cur_inf <- cur_same
    cur_inf$y[1L] <- 1e9
    testthat::expect_true(
      is.infinite(
        compare_to_baseline(cur_inf, base_path, key_cols = "id")$max_abs_diff
      )
    )

    ## Mismatched key values with identical numeric columns must flag Inf.
    cur_bad_key <- cur_same
    cur_bad_key$id <- c("x", "y")
    cmp_bad_key <- compare_to_baseline(
      cur_bad_key, base_path, key_cols = "id"
    )
    testthat::expect_true(is.infinite(cmp_bad_key$max_abs_diff))
    testthat::expect_identical(cmp_bad_key$worst_col, "key_cols")

    ## Missing key_cols falls back to row order without throwing.
    cmp_nokey <- compare_to_baseline(base_df, base_path, key_cols = "missing")
    testthat::expect_true(cmp_nokey$same_rows)
    testthat::expect_equal(cmp_nokey$max_abs_diff, 0)
  }
)

testthat::test_that(
  "validate_gsa_outputs checks regime accounting, tolerances, and dummy rows",
  {
    reg_ok <- data.frame(
      route = "B", lag = "mean", family = "uniform", regime = "standard",
      base_n = 64L, n_pool = 128L,
      unique = 118L, multi_root = 1L, overload = 9L, solver_error = 0L,
      max_abs_residual = 1e-10, max_foc_error = 1e-13,
      stringsAsFactors = FALSE
    )
    sob_ok <- data.frame(
      route = "B", lag = "mean", family = "uniform", regime = "standard",
      outcome = "compact_wait_min", parameter = c("bh", "dummy"),
      S = c(0.5, 0), ST = c(0.6, 0),
      stringsAsFactors = FALSE
    )
    borg_ok <- data.frame(
      route = "B", lag = "mean", family = "uniform", regime = "standard",
      outcome = "wait", parameter = c("bh", "dummy"),
      delta = c(0.25, 0),
      stringsAsFactors = FALSE
    )
    res <- validate_gsa_outputs(reg_ok, sob_ok, borg_ok)
    testthat::expect_identical(res$status, "PASS")
    testthat::expect_equal(res$total_solver_errors, 0L)

    bad_err <- reg_ok
    bad_err$solver_error <- 1L
    testthat::expect_error(validate_gsa_outputs(bad_err, sob_ok, borg_ok))

    bad_sum <- reg_ok
    bad_sum$unique <- 100L
    testthat::expect_error(validate_gsa_outputs(bad_sum, sob_ok, borg_ok))

    bad_res <- reg_ok
    bad_res$max_abs_residual <- 1e-5
    testthat::expect_error(validate_gsa_outputs(bad_res, sob_ok, borg_ok))

    bad_foc <- reg_ok
    bad_foc$max_foc_error <- 1e-8
    testthat::expect_error(validate_gsa_outputs(bad_foc, sob_ok, borg_ok))

    no_dum <- sob_ok[1L, ]
    testthat::expect_error(validate_gsa_outputs(reg_ok, no_dum, borg_ok))

    bad_delta <- borg_ok
    bad_delta$delta[1L] <- 1.2
    testthat::expect_error(validate_gsa_outputs(reg_ok, sob_ok, bad_delta))
  }
)
