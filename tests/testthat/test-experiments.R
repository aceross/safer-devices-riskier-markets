### Unit tests for experiment runners and run_sweep() (R/experiments.R).
### Failure modes tested first:
### - run_sweep() drops failures silently, fails to record failing parameters
###   and error_message, fails on all-fail grids, or fails to throw when
###   strict = TRUE.
### - Loss experiment violates mean invariance across dependence structures or
###   drops sensitivity boundary points.
### - Freeze experiment omits factorial cells or confuses finite vs infinite
###   v = 0 freeze thresholds.
### - Fixed-wait checks fail r_onset + width == 1, wrongly treat imposed-share
###   inputs as equilibrium, or miss rapid fixed-wait rebound (elasticity > 1).
### - Entry, review-curve, desk, route-control, or planner experiments lose
###   substantive qualitative properties (monotone A vs B entry, 3 roots,
###   interior peaks, sign reversal, equalisation invariance, planner optima).

testthat::test_that(
  "run_sweep handles all-succeed, partial-fail, all-fail, and strict mode",
  {
    grid <- data.frame(desk = c(12L, 12L), servers = c(3L, 1L))
    solve_row <- function(d) {
      p <- scenario("B", "mean")
      p$desk <- d$desk
      p$servers <- d$servers
      equilibrium_table(p)
    }

    ## All succeed under strict = TRUE and strict = FALSE.
    ok_grid <- grid[1L, , drop = FALSE]
    ok_strict <- run_sweep(ok_grid, solve_row, strict = TRUE)
    testthat::expect_equal(nrow(ok_strict), 1L)
    ok_loose <- run_sweep(ok_grid, solve_row, strict = FALSE)
    testthat::expect_equal(nrow(ok_loose$results), 1L)
    testthat::expect_equal(nrow(ok_loose$failures), 0L)

    ## Partial failure isolates failing row with diagnostic message.
    res <- run_sweep(grid, solve_row, strict = FALSE)
    testthat::expect_equal(nrow(res$results), 1L)
    testthat::expect_equal(nrow(res$failures), 1L)
    testthat::expect_equal(res$failures$servers, 1L)
    testthat::expect_match(
      res$failures$error_message,
      "No resolved stationary equilibrium"
    )

    ## strict = TRUE throws summarizing failure count.
    testthat::expect_error(
      run_sweep(grid, solve_row, strict = TRUE),
      "failed for 1 of 2"
    )

    ## All-fail returns empty results data frame and full failures table.
    all_fail <- run_sweep(
      grid[2L, , drop = FALSE], solve_row, strict = FALSE
    )
    testthat::expect_equal(nrow(all_fail$results), 0L)
    testthat::expect_equal(nrow(all_fail$failures), 1L)
  }
)

testthat::test_that(
  "loss, freeze, and fixed-wait experiment runners preserve structural rules",
  {
    small_ill <- illustration
    small_ill$market_sizes <- 50L
    loss <- run_loss_experiment(small_ill)
    testthat::expect_named(loss, c("limit", "finite", "sensitivity"))
    spans <- loss$finite |>
      dplyr::group_by(.data$n, .data$nh) |>
      dplyr::summarise(
        n_dep = dplyr::n(),
        span = max(.data$mean_loss) - min(.data$mean_loss),
        .groups = "drop"
      )
    testthat::expect_true(all(spans$n_dep == 3L))
    testthat::expect_lt(max(spans$span), 1e-12)
    testthat::expect_true(all(loss$finite$es + 1e-12 >= loss$finite$mean_loss))
    testthat::expect_equal(
      range(loss$sensitivity$c_gap),
      c(0, (1 - small_ill$ph) * small_ill$phi),
      tolerance = 1e-14
    )

    freeze <- run_freeze_experiment()
    testthat::expect_equal(nrow(freeze), 16L)
    gate_v0 <- dplyr::filter(
      freeze,
      .data$lag == "gate", .data$v == 0,
      .data$omega_h == 0.4, .data$path == "H"
    )
    mean_v0 <- dplyr::filter(
      freeze,
      .data$lag == "mean", .data$v == 0,
      .data$omega_h == 0.4, .data$path == "H"
    )
    testthat::expect_true(is.infinite(gate_v0$freeze_wait))
    testthat::expect_true(is.finite(mean_v0$freeze_wait))

    bp <- run_fixed_wait_checks(fixed_wait_cases)
    testthat::expect_named(bp, c("onsets", "joint_check", "rapid_fixed_wait"))
    testthat::expect_equal(
      bp$onsets$r_onset + bp$onsets$width,
      rep(1, nrow(bp$onsets)),
      tolerance = 1e-12
    )
    testthat::expect_true(all(abs(bp$joint_check$residual) > 0.01))
    testthat::expect_gt(bp$rapid_fixed_wait$elasticity, 1)
  }
)

testthat::test_that(
  "equilibrium sweep runners satisfy qualitative findings across regimes",
  {
    entry <- run_entry_experiment()
    a_rows <- entry$entry_pressure |>
      dplyr::filter(.data$route == "A") |>
      dplyr::arrange(.data$renewal)
    b_rows <- entry$entry_pressure |>
      dplyr::filter(.data$route == "B") |>
      dplyr::arrange(.data$renewal)
    testthat::expect_gt(utils::tail(a_rows$share, 1L), a_rows$share[1L])
    testthat::expect_lt(utils::tail(b_rows$share, 1L), b_rows$share[1L])
    testthat::expect_equal(nrow(entry$multiple_roots), 3L)

    curves <- run_review_curves_experiment()
    testthat::expect_equal(
      nrow(dplyr::distinct(curves, .data$case, .data$lag)), 4L
    )
    testthat::expect_true(all(curves$rho >= 0 & curves$rho < 1))
    rapid_mean <- dplyr::filter(
      curves, .data$case == "rapid", .data$lag == "mean"
    )
    peak_wait_omega <- rapid_mean$omega_h[which.max(rapid_mean$wait)]
    testthat::expect_gt(peak_wait_omega, 0)
    testthat::expect_lt(peak_wait_omega, 0.80)

    desk <- run_desk_sensitivity_experiment()
    controls <- run_route_controls_experiment()
    for (lg in c("mean", "gate")) {
      d9 <- dplyr::filter(desk, .data$lag == lg, .data$desk == 9L)
      d14 <- dplyr::filter(desk, .data$lag == lg, .data$desk == 14L)
      testthat::expect_lt(d9$change_days, 0)
      testthat::expect_gt(d14$change_days, 0)
      eq3 <- dplyr::filter(
        controls,
        .data$lag == lg, .data$desk == 14L, .data$control == "all_three"
      )
      testthat::expect_equal(eq3$change_days, 0, tolerance = 1e-9)
    }

    planner <- run_planner_experiment()
    minima <- planner$planner_grid_minima
    a10 <- dplyr::filter(minima, .data$route == "A", .data$theta == 0.10)
    b10 <- dplyr::filter(minima, .data$route == "B", .data$theta == 0.10)
    a20 <- dplyr::filter(minima, .data$route == "A", .data$theta == 0.20)
    b20 <- dplyr::filter(minima, .data$route == "B", .data$theta == 0.20)
    testthat::expect_gt(a10$grid_share, 0)
    testthat::expect_lt(a10$grid_share, 1)
    testthat::expect_equal(b10$grid_share, 0, tolerance = 1e-12)
    testthat::expect_equal(a20$grid_share, 0, tolerance = 1e-12)
    testthat::expect_equal(b20$grid_share, 0, tolerance = 1e-12)
  }
)
