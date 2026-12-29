### Unit tests for Layer 1 CCF loss functions (R/loss.R).

testthat::test_that(
  "asymptotic loss limit matches Proposition 1 identities and thresholds",
  {
    ## Fixed-risk illustration: p_H = 0.01, p_C = 0.05, q = 0.02, phi_0 = 0.50
    a <- loss_limit(
      c(0, 1), ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50, alpha = 0.90
    )
    testthat::expect_equal(a$mean_loss, c(0.05, 0.0199), tolerance = 1e-12)
    testthat::expect_equal(a$es, c(0.05, 0.109), tolerance = 1e-12)
    testthat::expect_equal(a$alpha_star, rep(0.7525, 2), tolerance = 1e-12)
    testthat::expect_equal(
      a$s_critical, rep(0.15 / 0.455, 2), tolerance = 1e-12
    )
    testthat::expect_equal(
      a$covariance, rep(0.02 * 0.98 * 0.495^2, 2), tolerance = 1e-12
    )

    ## Boundary alpha: 1 - q gives ES = mu_1(s); alpha* gives flat slope
    testthat::expect_equal(
      loss_limit(1, 0.01, 0.05, 0.02, 0.50, 0.98)$es, 0.505, tolerance = 1e-12
    )
    testthat::expect_equal(
      loss_limit(1, 0.01, 0.05, 0.02, 0.50, 0.7525)$es, 0.05, tolerance = 1e-12
    )
    ## Beyond 1 - q, ES stays equal to mu_1(s)
    testthat::expect_equal(
      loss_limit(0.6, 0.01, 0.05, 0.02, 0.50, 0.995)$es,
      loss_limit(0.6, 0.01, 0.05, 0.02, 0.50, 0.98)$es,
      tolerance = 1e-12
    )

    ## Failed Proposition 1 preconditions return NA for alpha_star, s_critical
    testthat::expect_true(
      is.na(loss_limit(0.4, 0.08, 0.05, 0.02, 0.50, 0.90)$alpha_star)
    )
    testthat::expect_true(
      is.na(loss_limit(0.4, 0.01, 0.05, 0.00, 0.50, 0.90)$alpha_star)
    )
    testthat::expect_true(
      is.na(
        loss_limit(0.4, 0.01, 0.05, 0.02, 0.50, 0.90, kappa = 0.04)$s_critical
      )
    )
    testthat::expect_true(
      is.na(
        loss_limit(0.4, 0.01, 0.05, 0.02, 0.50, 0.90, kappa = 0.80)$s_critical
      )
    )

    ## Out-of-domain parameters rejected
    testthat::expect_error(loss_limit(-0.1, 0.01, 0.05, 0.02, 0.50, 0.90))
    testthat::expect_error(loss_limit(1.1, 0.01, 0.05, 0.02, 0.50, 0.90))
    testthat::expect_error(loss_limit(0.5, 0.01, 0.05, 0.02, 0.50, 1.00))
    testthat::expect_error(
      loss_limit(0.5, 0.01, 0.05, 0.02, 0.50, 0.90, kappa = 0)
    )
    testthat::expect_error(loss_limit(NA_real_, 0.01, 0.05, 0.02, 0.50, 0.90))
  }
)

testthat::test_that(
  "upper_es handles point-mass splitting, ties, and degenerate support",
  {
    testthat::expect_equal(
      upper_es(c(0, 1), c(0.98, 0.02), 0.90), 0.20, tolerance = 1e-12
    )
    testthat::expect_equal(
      upper_es(c(1, 0), c(0.02, 0.98), 0.99), 1.00, tolerance = 1e-12
    )
    ## Duplicate support values should aggregate identical mass correctly
    testthat::expect_equal(
      upper_es(c(0.2, 0.2, 0.8, 0.0), c(0.1, 0.2, 0.05, 0.65), 0.90),
      (0.05 * 0.8 + 0.05 * 0.2) / 0.10,
      tolerance = 1e-12
    )
    ## Single-point degenerate distribution
    testthat::expect_equal(upper_es(0.37, 1.0, 0.95), 0.37, tolerance = 1e-12)
    ## Invalid probability mass rejected
    testthat::expect_error(upper_es(c(0, 1), c(0.5, 0.6), 0.90))
    testthat::expect_error(upper_es(c(0, 1), c(-0.1, 1.1), 0.90))
    testthat::expect_error(upper_es(c(0, 1), c(0.5, 0.5), 1.0))
  }
)

testthat::test_that(
  "exact finite-population PMF, moments, and dependence controls hold",
  {
    testthat::expect_equal(
      loss_pmf(1, 1, 0.01, 0.05, 0.02, 0.50),
      c(0.9801, 0.0199),
      tolerance = 1e-12
    )
    testthat::expect_equal(
      loss_pmf(5, 0, 0.01, 0.05, 0.02, 0.50),
      stats::dbinom(0:5, 5, 0.05),
      tolerance = 1e-12
    )
    testthat::expect_equal(
      loss_pmf(4, 4, 0.00, 0.05, 0.10, 1.00),
      c(0.9, 0, 0, 0, 0.1),
      tolerance = 1e-12
    )
    testthat::expect_equal(
      loss_pmf(8, 8, 0.01, 0.05, 0.02, 0.50, shared = FALSE),
      stats::dbinom(0:8, 8, 0.0199),
      tolerance = 1e-12
    )

    ## Verify analytical mean, variance (incl. covariance), and c_gap
    for (nh in c(0L, 1L, 13L, 31L)) {
      n <- 31L
      s <- nh / n
      pmf <- loss_pmf(n, nh, 0.01, 0.05, 0.02, 0.50)
      x <- (0:n) / n
      expected_mean <- s * 0.0199 + (1 - s) * 0.05
      expected_var <- (s * 0.0199 * 0.9801 + (1 - s) * 0.05 * 0.95) / n +
        s * (s - 1 / n) * 0.02 * 0.98 * 0.495^2

      testthat::expect_equal(sum(pmf), 1, tolerance = 1e-12)
      testthat::expect_equal(sum(x * pmf), expected_mean, tolerance = 1e-12)
      testthat::expect_equal(
        sum((x - expected_mean)^2 * pmf), expected_var, tolerance = 1e-12
      )

      ## Shared C trigger preserves marginal mean exactly
      pmf_both <- loss_pmf(n, nh, 0.01, 0.05, 0.02, 0.50, c_gap = 0.495)
      testthat::expect_equal(
        sum(x * pmf_both), expected_mean, tolerance = 1e-12
      )
      ## Binomial symmetry check: nh > nc branch in binomial_sum
      testthat::expect_equal(
        binomial_sum(nh, n - nh, 0.07, 0.13),
        binomial_sum(n - nh, nh, 0.13, 0.07),
        tolerance = 1e-14
      )
    }

    ## Shared-exposure slope hits zero at 66.2% of H gap (findings Section 1)
    h_gap <- 0.99 * 0.50
    sl <- common_exposure_slope(0.01, 0.05, 0.02, 0.50, 0.90, c(0, h_gap))
    testthat::expect_equal(
      sl$zero_slope_gap[1], 0.327777777777778, tolerance = 1e-10
    )
    testthat::expect_equal(sl$es_slope[2], sl$mean_slope[2], tolerance = 1e-12)

    ## Zero H gap or q = 0 (beta == q) returns NA for undefined threshold/ratio
    sl_zero <- common_exposure_slope(0.01, 0.05, 0.02, 0.0, 0.90, c(0, 0.01))
    testthat::expect_true(all(is.na(sl_zero$relative_gap)))
    testthat::expect_true(all(is.na(sl_zero$relative_threshold)))
    sl_q0 <- common_exposure_slope(0.01, 0.05, 0.0, 0.50, 0.90, c(0, 0.01))
    testthat::expect_true(all(is.na(sl_q0$zero_slope_gap)))
    testthat::expect_true(all(is.na(sl_q0$relative_threshold)))
    testthat::expect_error(
      common_exposure_slope(0.01, 0.05, c(0.02, 0.05), 0.50, 0.90, 0)
    )

    ## Invalid inputs rejected (binomial_sum, loss_pmf, loss_finite)
    testthat::expect_error(binomial_sum(-1, 2, 0.1, 0.2))
    testthat::expect_error(binomial_sum(1.5, 2, 0.1, 0.2))
    testthat::expect_error(binomial_sum(1, 2, 1.2, 0.2))
    testthat::expect_error(loss_pmf(5, 7, 0.01, 0.05, 0.02, 0.50))
    testthat::expect_error(
      loss_pmf(5, 2, 0.01, 0.05, 0.50, 0.50, c_gap = 0.30)
    )
    testthat::expect_error(
      loss_pmf(5, 2, 0.01, 0.05, 0.02, 0.50, c_gap = -0.01)
    )
    testthat::expect_error(
      loss_finite(5, 2, 0.01, 0.05, 0.02, 0.50, 0.90, kappa = 1)
    )
  }
)

testthat::test_that(
  "finite-population quantities converge asymptotically to loss_limit",
  {
    s <- 0.80
    lim <- loss_limit(s, 0.01, 0.05, 0.02, 0.50, 0.90, kappa = 0.20)
    fin_small <- loss_finite(50L, 40L, 0.01, 0.05, 0.02, 0.50, 0.90, 0.20)
    fin_large <- loss_finite(1000L, 800L, 0.01, 0.05, 0.02, 0.50, 0.90, 0.20)

    ## ES error shrinks monotonically toward limit at O(N^{-1/2}) rate
    testthat::expect_lt(abs(fin_large$es - lim$es), abs(fin_small$es - lim$es))
    testthat::expect_lt(abs(fin_large$es - lim$es), 0.008)
    testthat::expect_equal(
      fin_large$variance, s^2 * lim$covariance, tolerance = 1e-4
    )

    ## Exceedance phase transition (Prop. 1 Part 3): s < s_crit -> 0, else q
    testthat::expect_lt(
      loss_finite(1000L, 200L, 0.01, 0.05, 0.02, 0.50, 0.90, 0.20)$exceedance,
      1e-6
    )
    testthat::expect_equal(
      loss_finite(1000L, 500L, 0.01, 0.05, 0.02, 0.50, 0.90, 0.20)$exceedance,
      0.02,
      tolerance = 1e-6
    )
  }
)
