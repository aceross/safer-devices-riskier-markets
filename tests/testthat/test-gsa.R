### Unit tests for pure Base R GSA estimators and regime-safe evaluator
### (R/gsa.R).
### Failure modes tested first:
### - sobol_matrix() violates Joe & Kuo (2008) digital-net balance, overflows
###   32-bit bitwise arithmetic, loses seed determinism, or exceeds [0, 1).
### - sobol_radial_design() mismatches column-swapped AB matrices.
### - sobol_jansen() fails to recover analytical Ishigami (1990) S_i and S_Ti,
###   misreports dummy noise floor, or emits NaN on constant outcomes.
### - borgonovo_delta() fails analytical bivariate-normal benchmark, violates
###   strict monotonic-transform invariance (Y vs exp(Y)), gives inflated
###   dummy index after bias correction, or breaks on binary/correlated inputs.
### - morris_effects() fails to separate linear, interacting, and null effects.
### - evaluate_gsa_draw() silently averages multi-root branches or drops
###   overloaded/error draws instead of classifying 100% of inputs.
### - run_gsa_stratum() changes outputs across parallel worker counts.

testthat::test_that(
  "sobol_matrix generates balanced Joe-Kuo digital nets with CP shifts",
  {
    ## Unshifted first 5 points of dimensions 1..3 match textbook Joe-Kuo.
    s0 <- sobol_matrix(n = 5L, d = 3L, skip = 0L, seed = NULL)
    testthat::expect_equal(dim(s0), c(5L, 3L))
    testthat::expect_equal(s0[1L, ], c(0, 0, 0), tolerance = 1e-12)
    testthat::expect_equal(s0[2L, ], c(0.5, 0.5, 0.5), tolerance = 1e-12)
    testthat::expect_equal(s0[3L, ], c(0.75, 0.25, 0.25), tolerance = 1e-12)
    testthat::expect_equal(s0[4L, ], c(0.25, 0.75, 0.75), tolerance = 1e-12)
    testthat::expect_equal(s0[5L, ], c(0.375, 0.375, 0.625), tolerance = 1e-12)

    ## Exact 1D dyadic stratification across all 32 supported dimensions.
    s64 <- sobol_matrix(n = 64L, d = 32L, skip = 0L, seed = NULL)
    testthat::expect_true(all(is.finite(s64) & s64 >= 0 & s64 < 1))
    for (j in seq_len(32L)) {
      bins <- floor(s64[, j] * 8)
      testthat::expect_identical(
        as.integer(tabulate(bins + 1L, nbins = 8L)),
        rep(8L, 8L)
      )
    }

    ## Cranley-Patterson digital shift (base-2 XOR) is deterministic per seed,
    ## distinct across seeds, and preserves digital-net balance & orthogonality.
    a1 <- sobol_matrix(n = 32L, d = 6L, skip = 0L, seed = 42L)
    a2 <- sobol_matrix(n = 32L, d = 6L, skip = 0L, seed = 42L)
    b1 <- sobol_matrix(n = 32L, d = 6L, skip = 0L, seed = 99L)
    testthat::expect_identical(a1, a2)
    testthat::expect_false(isTRUE(all.equal(a1, b1)))
    testthat::expect_true(all(a1 >= 0 & a1 < 1))
    for (sd in c(1L, 2L, 42L)) {
      m_chk <- sobol_matrix(n = 512L, d = 28L, skip = 0L, seed = sd)
      c_ab <- stats::cor(m_chk[, 1:14], m_chk[, 15:28])
      testthat::expect_lt(max(abs(c_ab)), 0.06)
    }

    ## Invalid arguments rejected cleanly.
    testthat::expect_error(sobol_matrix(n = 0L, d = 2L))
    testthat::expect_error(sobol_matrix(n = 8L, d = 33L))
    testthat::expect_error(sobol_matrix(n = 8L, d = 2L, skip = -1L))
  }
)

testthat::test_that(
  "sobol_radial_design builds exact column-swapped (A, B, AB) matrices",
  {
    des <- sobol_radial_design(n = 16L, d = 4L, seed = 123L)
    testthat::expect_equal(dim(des$A), c(16L, 4L))
    testthat::expect_equal(dim(des$B), c(16L, 4L))
    testthat::expect_length(des$AB, 4L)
    for (i in seq_len(4L)) {
      testthat::expect_identical(des$AB[[i]][, i], des$B[, i])
      testthat::expect_identical(des$AB[[i]][, -i], des$A[, -i])
    }
    des2 <- sobol_radial_design(n = 16L, d = 4L, seed = 123L)
    testthat::expect_identical(des, des2)
  }
)

testthat::test_that(
  "sobol_jansen recovers analytical Ishigami indices and handles constant Y",
  {
    a <- 7
    b <- 0.1
    ishigami <- function(u) {
      x <- (u - 0.5) * 2 * pi
      sin(x[, 1L]) + a * sin(x[, 2L])^2 + b * x[, 3L]^4 * sin(x[, 1L])
    }
    ## Closed-form Ishigami (1990) analytical Sobol indices (+ dummy = 0).
    v1 <- 0.5 * (1 + b * pi^4 / 5)^2
    v2 <- a^2 / 8
    v13 <- (b^2 * pi^8 / 2) * (1 / 9 - 1 / 25)
    v_tot <- a^2 / 8 + b * pi^4 / 5 + b^2 * pi^8 / 18 + 0.5
    s_true <- c(v1 / v_tot, v2 / v_tot, 0, 0)
    st_true <- c((v1 + v13) / v_tot, v2 / v_tot, v13 / v_tot, 0)

    des <- sobol_radial_design(n = 2048L, d = 4L, seed = 2026L)
    y_a <- ishigami(des$A)
    y_b <- ishigami(des$B)
    y_ab <- lapply(des$AB, ishigami)
    res <- sobol_jansen(
      y_a, y_b, y_ab,
      param_names = c("x1", "x2", "x3", "dummy"),
      boot = 200L, conf = 0.95, seed = 7L
    )

    testthat::expect_equal(res$S, s_true, tolerance = 0.025)
    testthat::expect_equal(res$ST, st_true, tolerance = 0.025)
    testthat::expect_true(all(res$S_lo <= res$S & res$S <= res$S_hi))
    testthat::expect_true(all(res$ST_lo <= res$ST & res$ST <= res$ST_hi))
    testthat::expect_true(all(res$S_lo <= s_true & s_true <= res$S_hi))
    testthat::expect_true(all(res$ST_lo <= st_true & st_true <= res$ST_hi))
    testthat::expect_lt(res$ST[4L], 0.01)

    ## Constant output returns NA indices rather than NaN/Inf.
    zero_res <- sobol_jansen(
      rep(3, 16L), rep(3, 16L), list(rep(3, 16L)),
      param_names = "x1", boot = 10L
    )
    testthat::expect_true(is.na(zero_res$S))
    testthat::expect_true(is.na(zero_res$ST))
    testthat::expect_equal(zero_res$total_var, 0)

    ## Reject mismatched lengths or non-finite values.
    testthat::expect_error(sobol_jansen(c(1, 2), c(1), list(c(1, 2))))
    testthat::expect_error(
      sobol_jansen(c(1, NA), c(1, 2), list(c(1, 2)))
    )
  }
)

testthat::test_that(
  paste(
    "borgonovo_delta matches analytical Gaussian, is monotone-invariant,",
    "and handles binary and correlated inputs"
  ),
  {
    ## Analytical bivariate-normal Borgonovo delta via independent quadrature.
    rho <- 0.7
    sd_cond <- sqrt(1 - rho^2)
    inner_tv <- function(x) {
      f <- function(y) {
        0.5 * abs(stats::dnorm(y) - stats::dnorm(y, rho * x, sd_cond))
      }
      stats::integrate(f, -8, 8, rel.tol = 1e-6)$value * stats::dnorm(x)
    }
    delta_true <- stats::integrate(
      Vectorize(inner_tv), -6, 6, rel.tol = 1e-5
    )$value

    withr::with_seed(101L, {
      n <- 3000L
      x1 <- stats::rnorm(n)
      x2 <- stats::rnorm(n)
      y <- rho * x1 + sd_cond * stats::rnorm(n)
      x_mat <- cbind(signal = x1, dummy = x2)
    })
    d_raw <- borgonovo_delta(x_mat, y, boot = 100L, seed = 11L)
    d_exp <- borgonovo_delta(x_mat, exp(y), boot = 100L, seed = 11L)

    testthat::expect_equal(d_raw$delta[1L], delta_true, tolerance = 0.06)
    testthat::expect_lt(d_raw$delta[2L], 0.03)
    testthat::expect_true(all(d_raw$delta >= 0 & d_raw$delta <= 1))
    ## Centered bootstrap CIs contain every point estimate and cover 0 for dummy.
    testthat::expect_true(
      all(d_raw$delta >= d_raw$delta_lo - 1e-12 &
            d_raw$delta <= d_raw$delta_hi + 1e-12)
    )
    testthat::expect_equal(d_raw$delta_lo[2L], 0, tolerance = 1e-12)
    ## Strict monotonic transformation invariance.
    testthat::expect_equal(d_raw$delta, d_exp$delta, tolerance = 1e-12)
    testthat::expect_equal(d_raw$delta_raw, d_exp$delta_raw, tolerance = 1e-12)

    ## Exact binary threshold outcome separation = 0.5 for Y = 1(X1 > 0).
    y_bin <- as.numeric(x_mat[, 1L] > 0)
    d_bin <- borgonovo_delta(x_mat, y_bin, boot = 50L, seed = 11L)
    testthat::expect_equal(d_bin$delta[1L], 0.5, tolerance = 0.05)
    testthat::expect_lt(d_bin$delta[2L], 0.03)

    ## Correlated inputs stay bounded and rank the direct driver highest.
    withr::with_seed(202L, {
      n <- 1000L
      z1 <- stats::rnorm(n)
      z2 <- 0.9 * z1 + sqrt(1 - 0.81) * stats::rnorm(n)
      yc <- 2 * z1 + stats::rnorm(n)
      xc <- cbind(direct = z1, proxy = z2)
    })
    d_corr <- borgonovo_delta(xc, yc, boot = 50L, seed = 5L)
    testthat::expect_true(all(d_corr$delta >= 0 & d_corr$delta <= 1))
    testthat::expect_gt(d_corr$delta[1L], d_corr$delta[2L])
  }
)

testthat::test_that(
  "morris_effects separates linear, interacting, and null parameters",
  {
    fn <- function(x) {
      4 * x[1L] + 2 * x[2L] + 3 * x[3L] * x[4L] + 0 * x[5L]
    }
    res <- morris_effects(
      fn,
      lower = rep(0, 5L),
      upper = rep(1, 5L),
      param_names = c("lin_big", "lin_small", "int1", "int2", "dummy"),
      r = 30L, levels = 8L, seed = 17L
    )
    testthat::expect_equal(res$mu[1L], 4, tolerance = 1e-12)
    testthat::expect_equal(res$mu_star[1L], 4, tolerance = 1e-12)
    testthat::expect_equal(res$sigma[1L], 0, tolerance = 1e-12)
    testthat::expect_equal(res$mu[2L], 2, tolerance = 1e-12)
    testthat::expect_equal(res$sigma[2L], 0, tolerance = 1e-12)
    testthat::expect_gt(res$sigma[3L], 0.5)
    testthat::expect_gt(res$sigma[4L], 0.5)
    testthat::expect_equal(res$mu_star[5L], 0, tolerance = 1e-12)
    testthat::expect_equal(res$sigma[5L], 0, tolerance = 1e-12)
  }
)

testthat::test_that(
  "evaluate_gsa_draw classifies all regimes without averaging multi-roots",
  {
    ## 1. Unique Route B baseline.
    r_uniq <- evaluate_gsa_params(
      scenario("B", "mean"), c_gap_ratio = 0.25, compute_rebound = TRUE
    )
    testthat::expect_identical(r_uniq$status, "unique")
    testthat::expect_identical(r_uniq$is_overload, 0)
    testthat::expect_identical(r_uniq$is_multi_root, 0)
    testthat::expect_equal(
      r_uniq$compact_wait_min,
      r_uniq$wait / (1 + r_uniq$wait),
      tolerance = 1e-14
    )
    testthat::expect_equal(
      r_uniq$compact_wait_min, r_uniq$compact_wait_max, tolerance = 1e-14
    )
    testthat::expect_lt(r_uniq$residual, 1e-8 * (1 + r_uniq$wait))
    testthat::expect_lte(r_uniq$foc_error, 1e-10)
    testthat::expect_true(is.finite(r_uniq$change_days))

    ## 2. Multi-root stress case: NEVER silently averaged into scalar wait.
    r_multi <- evaluate_gsa_params(
      multiple_root_case(), c_gap_ratio = 0, compute_rebound = FALSE
    )
    testthat::expect_identical(r_multi$status, "multi_root")
    testthat::expect_identical(r_multi$is_multi_root, 1)
    testthat::expect_identical(r_multi$n_roots, 3L)
    testthat::expect_true(is.na(r_multi$wait))
    testthat::expect_true(is.na(r_multi$share))
    testthat::expect_lt(r_multi$wait_min, r_multi$wait_max)
    testthat::expect_lt(r_multi$compact_wait_min, r_multi$compact_wait_max)

    ## 3. Overloaded scenario (renewal = 0.90).
    p_ov <- scenario("B", "mean")
    p_ov$renewal <- 0.90
    r_ov <- evaluate_gsa_params(p_ov, c_gap_ratio = 0, compute_rebound = FALSE)
    testthat::expect_identical(r_ov$status, "overload")
    testthat::expect_identical(r_ov$is_overload, 1)
    testthat::expect_equal(r_ov$compact_wait_min, 1)
    testthat::expect_equal(r_ov$rho_capped_min, 1)

    ## 4. Route A excludes exemption rebound sensitivity.
    r_a <- evaluate_gsa_params(
      scenario("A", "mean"), c_gap_ratio = 0.5, compute_rebound = TRUE
    )
    testthat::expect_identical(r_a$status, "unique")
    testthat::expect_identical(r_a$rebound_status, "na_route_a")
    testthat::expect_true(is.na(r_a$change_days))

    ## 5. Wrapper evaluate_gsa_draw maps unit cube u cleanly.
    bounds_b <- gsa_parameter_bounds("B", include_dummy = TRUE)
    r_u <- evaluate_gsa_draw(
      rep(0.5, nrow(bounds_b)), bounds_b, "uniform", scenario("B", "mean"),
      compute_rebound = TRUE
    )
    testthat::expect_true(
      r_u$status %in% c("unique", "multi_root", "overload")
    )
  }
)

testthat::test_that(
  "audit_gsa_grid_resolution compares 801 vs 4001 with zero solver errors",
  {
    aud <- audit_gsa_grid_resolution(
      n = 16L, seed = 77L, grids = c(801L, 4001L)
    )
    testthat::expect_equal(aud$n_draws, 16L)
    testthat::expect_equal(aud$solver_errors, 0L)
    testthat::expect_true(
      aud$root_count_agreement >= 0 && aud$root_count_agreement <= 1
    )
    testthat::expect_true(is.finite(aud$max_wait_diff))
  }
)

testthat::test_that(
  "run_gsa_stratum is deterministic across sequential, fork, and PSOCK",
  {
    s1 <- run_gsa_stratum(
      route = "A", lag = "mean", family = "uniform",
      base_n = 16L, workers = 1L, boot = 20L, seed = 55L
    )
    s2 <- run_gsa_stratum(
      route = "A", lag = "mean", family = "uniform",
      base_n = 16L, workers = 2L, boot = 20L, seed = 55L
    )
    testthat::expect_identical(s1$regimes, s2$regimes)
    testthat::expect_equal(s1$sobol, s2$sobol, tolerance = 1e-12)
    testthat::expect_equal(s1$borgonovo, s2$borgonovo, tolerance = 1e-12)
    testthat::expect_equal(s1$regimes$solver_error, 0L)
    testthat::expect_true("dummy" %in% s1$sobol$parameter)
    testthat::expect_true("dummy" %in% s1$borgonovo$parameter)

    ## Explicitly exercise the PSOCK backend (Windows code path).
    bounds_a <- gsa_parameter_bounds("A", include_dummy = TRUE)
    base_a <- scenario("A", "mean")
    u_mat <- sobol_matrix(n = 4L, d = nrow(bounds_a), seed = 10L)
    seq_res <- gsa_dispatch(
      seq_len(4L),
      function(i) {
        evaluate_gsa_draw(
          u_mat[i, ], bounds_a, family = "uniform",
          base_p = base_a, grid = 801L, compute_rebound = FALSE
        )
      },
      workers = 1L
    )
    psock_res <- gsa_dispatch(
      seq_len(4L),
      function(i) {
        evaluate_gsa_draw(
          u_mat[i, ], bounds_a, family = "uniform",
          base_p = base_a, grid = 801L, compute_rebound = FALSE
        )
      },
      workers = 2L,
      backend = "psock"
    )
    testthat::expect_identical(
      do.call(rbind, seq_res),
      do.call(rbind, psock_res)
    )
  }
)
