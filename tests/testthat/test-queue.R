### Unit tests for M/H2/c queueing kernel and coupled equilibrium solver
### (R/queue.R).
### Failure modes tested first:
### - queue_wait() disagrees with exact Pollaczek-Khinchine / Erlang-C, breaks
###   Lemma 2 monotonicity, mis-handles idle/overload boundaries, or accepts
###   negative rates, non-positive service means, or non-integer servers.
### - market() accepts fixed s outside [0, 1] or yields inconsistent arrivals.
### - residual() flips sign relative to W - implied or fails to map overload
###   to -1.
### - solve_near_freeze() silently solves far from any freeze boundary.
### - deduplicate_roots() breaks on empty/length-1 input or fails to collapse
###   numerical duplicates within rel_tol.
### - equilibria() / equilibrium_table() fail residuals, FOC, grid stability,
###   multi-root resolution, overload handling, or review-probability sign
###   reversal / control invariance.

testthat::test_that(
  "queue_wait matches Pollaczek-Khinchine, Erlang-C, and Lemma 2 monotonicity",
  {
    cases <- expand.grid(
      h = c(0.1, 0.25),
      custom = c(0.2, 0.4),
      bh = c(0.3, 0.6),
      bc = c(0.8, 1.1)
    )
    for (i in seq_len(nrow(cases))) {
      d <- cases[i, ]
      rho <- d$h * d$bh + d$custom * d$bc
      if (rho >= 1) next
      expected <- (d$h * d$bh^2 + d$custom * d$bc^2) / (1 - rho)
      got <- queue_wait(d$h, d$custom, d$bh, d$bc, servers = 1L)
      testthat::expect_equal(got$wait, expected, tolerance = 1e-13)
      testthat::expect_equal(got$rho, rho, tolerance = 1e-13)
    }

    for (c_srv in c(1L, 2L, 3L, 5L)) {
      for (rho in c(0.25, 0.50, 0.75, 0.90)) {
        b <- 0.80
        a <- rho * c_srv
        total_rate <- a / b
        ec <- erlang_c_exact(c_srv, a)
        expected <- ec * b / (c_srv * (1 - rho))
        got <- queue_wait(total_rate / 2, total_rate / 2, b, b, servers = c_srv)
        testthat::expect_equal(got$wait, expected, tolerance = 1e-12)
        testthat::expect_equal(got$rho, rho, tolerance = 1e-12)
      }
    }

    ## Strictly increasing in rho and decreasing in server count.
    rhos <- seq(0.1, 0.95, by = 0.05)
    ws <- queue_wait(rhos * 1.5, rhos * 1.0, 0.6, 1.0, servers = 3L)$wait
    testthat::expect_true(all(diff(ws) > 0))
    w_by_c <- vapply(
      2:6,
      function(c_srv) queue_wait(1.0, 0.8, 0.6, 1.0, c_srv)$wait,
      numeric(1)
    )
    testthat::expect_true(all(diff(w_by_c) < 0))
  }
)

testthat::test_that(
  "queue_wait handles idle, overload, and invalid inputs properly",
  {
    testthat::expect_equal(queue_wait(0, 0, 0.6, 1.0, 3L)$wait, 0)
    testthat::expect_true(is.infinite(queue_wait(1, 1, 1, 1, 2L)$wait))
    testthat::expect_true(is.infinite(queue_wait(0.5, 0.5, 1, 1, 1L)$wait))
    testthat::expect_equal(
      queue_wait(c(0, 0.2, 2), c(0, 0.3, 2), 0.6, 1.0, 2L)$wait[c(1, 3)],
      c(0, Inf)
    )

    testthat::expect_error(queue_wait(-0.1, 0.2, 0.6, 1.0, 2L))
    testthat::expect_error(queue_wait(0.1, 0.2, 0, 1.0, 2L))
    testthat::expect_error(queue_wait(0.1, 0.2, 0.6, 1.0, 0L))
    testthat::expect_error(queue_wait(0.1, 0.2, 0.6, 1.0, 2.5))
    testthat::expect_error(queue_wait(NA_real_, 0.2, 0.6, 1.0, 2L))
  }
)

testthat::test_that(
  "Allen-Cunneen agrees closely with DES on M/M/1, M/M/2, and M/H2/3 checks",
  {
    withr::with_seed(524L, {
      w1 <- simulate_wait(
        0.25, 0.25, 1.0, 1.0, 1L, warmup = 2000L, jobs = 80000L
      )
    })
    testthat::expect_equal(w1, 1.0, tolerance = 0.12)

    withr::with_seed(525L, {
      w2 <- simulate_wait(
        0.5, 0.5, 1.0, 1.0, 2L, warmup = 2000L, jobs = 80000L
      )
    })
    testthat::expect_equal(w2, 1 / 3, tolerance = 0.05)

    design <- queue_validation_design(
      servers = 3L, rho = 0.75, mix = "baseline"
    )
    res <- simulate_queue_cell(
      design, reps = 12L, warmup = 5000L, jobs = 40000L, seed = 20261220L
    )
    testthat::expect_lt(abs(res$rel_error), 0.05)
  }
)

testthat::test_that(
  "market, residual, solve_near_freeze, and deduplicate_roots contracts hold",
  {
    p <- scenario("B", "mean")
    testthat::expect_error(market(0.3, p, s = -0.05))
    testthat::expect_error(market(0.3, p, s = 1.05))

    m <- market(c(0, 0.3), p, s = 0.5)
    testthat::expect_equal(m$s, 0.5)
    testthat::expect_equal(
      m$implied,
      queue_wait(m$ah, m$ac, p$bh, p$bc, p$servers)$wait,
      tolerance = 1e-14
    )

    ## residual() preserves sign of W - implied and maps overload to -1.
    r_vals <- residual(c(0, 0.3), p, s = 0.5)
    testthat::expect_equal(sign(r_vals), sign(c(0, 0.3) - m$implied))
    p_ov <- p
    p_ov$servers <- 1L
    testthat::expect_identical(residual(0.5, p_ov, s = 0.5), -1)

    ## solve_near_freeze() rejects waits far from any freeze boundary.
    freeze <- c(freeze_wait(p, "H"), freeze_wait(p, "C"))
    testthat::expect_error(
      solve_near_freeze(0.1, p, s = NULL, freeze = freeze),
      "away from a freeze boundary"
    )

    ## deduplicate_roots() handles empty, singleton, duplicate, distinct roots.
    testthat::expect_identical(deduplicate_roots(numeric(0)), numeric(0))
    testthat::expect_identical(deduplicate_roots(0.5), 0.5)
    testthat::expect_equal(
      deduplicate_roots(c(0.9, 0.5, 0.5 + 1e-12, 0.9)),
      c(0.5, 0.9)
    )
  }
)

testthat::test_that(
  "coupled equilibria satisfy residuals, FOC, grid stability, and edge cases",
  {
    scenarios <- list(
      scenario("A"),
      scenario("B", "mean"),
      scenario("B", "gate"),
      rapid_scenario("mean"),
      rapid_scenario("gate"),
      multiple_root_case()
    )
    for (p in scenarios) {
      d <- equilibrium_table(p, grid = 801L)
      finer <- equilibrium_table(p, grid = 4001L)
      testthat::expect_equal(d$wait, finer$wait, tolerance = 1e-7)
      testthat::expect_equal(d$rate_c, finer$rate_c, tolerance = 1e-7)
      testthat::expect_true(all(d$rho >= 0 & d$rho < 1))
      testthat::expect_lt(max(abs(d$residual)), 1e-8 * (1 + max(d$wait)))
      testthat::expect_lte(max(d$foc_error), 1e-10)
      if (nrow(d) == 1L) {
        testthat::expect_equal(
          equilibrium_table(p, s = d$share)$wait,
          d$wait,
          tolerance = 1e-7
        )
      }
    }

    ## Multiple equilibria and near-freeze rate_C coordinate switch.
    mr <- equilibrium_table(multiple_root_case())
    testthat::expect_equal(nrow(mr), 3L)
    testthat::expect_true(all(diff(mr$wait) > 0.05))
    g <- equilibrium_table(scenario("B", "gate"))
    testthat::expect_equal(g$solver, "rate_C")
    testthat::expect_gt(g$rate_c, 0)
    testthat::expect_lt(g$rate_c, 0.01)

    ## Scenario A full adoption has zero queueing wait.
    testthat::expect_equal(
      equilibrium_table(scenario("A"), s = 1)$wait, 0, tolerance = 1e-15
    )

    ## Overload yields empty list from equilibria(); equilibrium_table errors.
    p_ov <- scenario("B", "mean")
    p_ov$servers <- 1L
    testthat::expect_length(equilibria(p_ov, s = 0), 0L)
    testthat::expect_length(equilibria(p_ov), 0L)
    testthat::expect_error(equilibrium_table(p_ov))
    testthat::expect_error(equilibria(scenario("B", "mean"), grid = 100.5))
    testthat::expect_error(equilibria(scenario("B", "mean"), s = 1.5))

    ## Review-probability sign reversal vanishes under combined route controls.
    for (lag in c("mean", "gate")) {
      for (n in c(9L, 14L)) {
        p <- scenario("B", lag)
        p$desk <- n
        base <- equilibrium_table(p)
        p$omega_h <- 0.70
        alt <- equilibrium_table(p)
        testthat::expect_equal(alt$wait > base$wait, n == 14L)
      }
    }
    p <- scenario("B", "mean")
    p$desk <- 14L
    p$sigma <- 1
    p$bh <- p$bc <- 0.80
    p$kh <- p$kc <- 175
    w80 <- equilibrium_table(p)$wait
    p$omega_h <- 0.70
    w70 <- equilibrium_table(p)$wait
    testthat::expect_equal(w70, w80, tolerance = 1e-12)
  }
)
