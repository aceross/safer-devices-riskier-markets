### Unit tests for Phase 2B structural sensitivity extensions (R/structural.R).
### Failure modes tested first:
### - loss_beta_binomial_pmf() fails to sum to 1, loses mean invariance, or
###   fails to converge to loss_pmf() as intra-class correlation rho_intra -> 0.
### - loss_multi_standard() fails to match loss_limit() when M = 1 or rho_z = 1,
###   breaks exact 1/M variance decay when rho_z = 0, or fails mean invariance.
### - rservice_general() misses target mean or squared CV across Gamma,
###   LogNormal, and Weibull distributions.
### - queue_wait_general() diverges from queue_wait() at cv2 = 1 or from exact
###   M/G/1 Pollaczek-Khinchine at c = 1.
### - simulate_wait_general() disagrees with exact M/G/1 Pollaczek-Khinchine
###   beyond MC uncertainty or diverges from simulate_wait() parity at cv2 = 1.
### - renewal_cycle_metrics() and simulate_release_timing() violate ergodic
###   risk bounds [p0, pmax] or fail renewal-reward identity.
### - adoption_share() breaks [0, 1] bounds, monotonicity, or parity with
###   stats::pnorm() when dist = "normal".

testthat::test_that(
  "loss_beta_binomial_pmf preserves mean and matches Binomial as rho -> 0",
  {
    pmf0 <- loss_beta_binomial_pmf(
      n = 50L, nh = 25L, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50,
      rho_intra = 0
    )
    pmf_ref <- loss_pmf(
      n = 50L, nh = 25L, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50,
      shared = TRUE, c_gap = 0
    )
    testthat::expect_equal(pmf0, pmf_ref, tolerance = 1e-12)

    pmf_tiny <- loss_beta_binomial_pmf(
      n = 50L, nh = 25L, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50,
      rho_intra = 1e-6
    )
    testthat::expect_equal(pmf_tiny, pmf_ref, tolerance = 1e-4)

    x <- (0:50) / 50
    m_ref <- sum(x * pmf_ref)
    var_prev <- sum((x - m_ref)^2 * pmf_ref)
    es_prev <- upper_es(x, pmf_ref, alpha = 0.90)
    for (ri in c(0.1, 0.3, 0.6)) {
      pmf_i <- loss_beta_binomial_pmf(
        n = 50L, nh = 25L, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50,
        rho_intra = ri
      )
      testthat::expect_equal(sum(pmf_i), 1, tolerance = 1e-12)
      testthat::expect_true(all(pmf_i >= 0))
      testthat::expect_equal(sum(x * pmf_i), m_ref, tolerance = 1e-12)
      ## Higher intra-class correlation strictly raises variance and does not
      ## decrease upper Expected Shortfall.
      var_i <- sum((x - m_ref)^2 * pmf_i)
      es_i <- upper_es(x, pmf_i, alpha = 0.90)
      testthat::expect_gt(var_i, var_prev)
      testthat::expect_gte(es_i + 1e-12, es_prev)
      var_prev <- var_i
      es_prev <- es_i
    }
    testthat::expect_error(
      loss_beta_binomial_pmf(50L, 25L, 0.01, 0.05, 0.02, 0.50, rho_intra = 1)
    )
    testthat::expect_error(
      loss_beta_binomial_pmf(50L, 25L, 0.01, 0.05, 0.02, 0.50, rho_intra = -0.1)
    )
  }
)

testthat::test_that(
  "loss_multi_standard reduces to loss_limit and obeys exact 1/M decay",
  {
    ref <- loss_limit(0.6, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50, 0.90)
    m1 <- loss_multi_standard(
      0.6, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50, 0.90,
      m_standards = 1L, rho_z = 0.3
    )
    r1 <- loss_multi_standard(
      0.6, ph = 0.01, pc = 0.05, q = 0.02, phi = 0.50, 0.90,
      m_standards = 5L, rho_z = 1.0
    )
    testthat::expect_equal(m1$mean_loss, ref$mean_loss, tolerance = 1e-12)
    testthat::expect_equal(m1$es, ref$es, tolerance = 1e-12)
    testthat::expect_equal(r1$mean_loss, ref$mean_loss, tolerance = 1e-12)
    testthat::expect_equal(r1$es, ref$es, tolerance = 1e-12)

    ## At rho_z = 0, shock variance decays strictly as 1 / M.
    v1 <- loss_multi_standard(
      0.6, 0.01, 0.05, 0.02, 0.50, 0.90, m_standards = 1L, rho_z = 0
    )
    v4 <- loss_multi_standard(
      0.6, 0.01, 0.05, 0.02, 0.50, 0.90, m_standards = 4L, rho_z = 0
    )
    testthat::expect_equal(v4$variance, v1$variance / 4, tolerance = 1e-12)
    testthat::expect_equal(v4$mean_loss, v1$mean_loss, tolerance = 1e-12)
    testthat::expect_error(
      loss_multi_standard(0.5, 0.01, 0.05, 0.02, 0.5, 0.9, m_standards = 0L)
    )
    testthat::expect_error(
      loss_multi_standard(0.5, 0.01, 0.05, 0.02, 0.5, 0.9, rho_z = 1.2)
    )
  }
)

testthat::test_that(
  "rservice_general matches target mean and squared CV across service laws",
  {
    for (dist in c("gamma", "lognormal", "weibull")) {
      for (cv2 in c(0.25, 1.0, 2.0, 4.0)) {
        withr::with_seed(123L, {
          s <- rservice_general(30000L, mean = 0.80, cv2 = cv2, dist = dist)
        })
        testthat::expect_true(all(is.finite(s) & s > 0))
        testthat::expect_equal(mean(s), 0.80, tolerance = 0.04)
        emp_cv2 <- stats::var(s) / mean(s)^2
        testthat::expect_equal(emp_cv2, cv2, tolerance = 0.25 * max(0.5, cv2))
      }
    }
    testthat::expect_error(rservice_general(10L, mean = -1, cv2 = 1))
    testthat::expect_error(rservice_general(10L, mean = 1, cv2 = 0))
  }
)

testthat::test_that(
  "queue_wait_general matches queue_wait at cv2 = 1 and exact M/G/1 PK",
  {
    ## Exact parity with queue_wait() when cv2_h = cv2_c = 1.
    q_ref <- queue_wait(0.5, 0.4, bh = 0.6, bc = 1.0, servers = 3L)
    q_gen <- queue_wait_general(
      0.5, 0.4, bh = 0.6, bc = 1.0, servers = 3L, cv2_h = 1, cv2_c = 1
    )
    testthat::expect_equal(q_gen$wait, q_ref$wait, tolerance = 1e-14)
    testthat::expect_equal(q_gen$rho, q_ref$rho, tolerance = 1e-14)

    ## Exact Pollaczek-Khinchine M/G/1 at c = 1 for arbitrary cv2.
    lh <- 0.4
    lc <- 0.3
    bh <- 0.6
    bc <- 1.0
    cv2_h <- 2.0
    cv2_c <- 0.25
    rho <- lh * bh + lc * bc
    pk_exact <- (lh * bh^2 * (1 + cv2_h) + lc * bc^2 * (1 + cv2_c)) /
      (2 * (1 - rho))
    q_pk <- queue_wait_general(
      lh, lc, bh, bc, servers = 1L, cv2_h = cv2_h, cv2_c = cv2_c
    )
    testthat::expect_equal(q_pk$wait, pk_exact, tolerance = 1e-14)

    ## DES simulation at c = 1 matches exact M/G/1 Pollaczek-Khinchine across
    ## light- and heavy-tailed service laws (Gamma, Weibull, LogNormal).
    pk_gam <- (lh * bh^2 + lc * bc^2) * (1 + 0.25) / (2 * (1 - rho))
    sims <- vapply(1:6, function(r) {
      withr::with_seed(900L + r, {
        simulate_wait_general(
          lh, lc, bh, bc, servers = 1L, warmup = 2000L, jobs = 15000L,
          cv2_h = 0.25, cv2_c = 0.25, dist = "gamma", engine = "rcpp"
        )
      })
    }, numeric(1))
    se <- stats::sd(sims) / sqrt(length(sims))
    testthat::expect_lt(abs(mean(sims) - pk_gam), 4 * se)

    r_ht <- 0.75 / (0.6 + 1.0)
    for (cfg in list(
      list(dist = "weibull", cv2 = 2.0),
      list(dist = "lognormal", cv2 = 4.0)
    )) {
      pk_ht <- queue_wait_general(
        r_ht, r_ht, 0.6, 1.0, servers = 1L,
        cv2_h = cfg$cv2, cv2_c = cfg$cv2
      )$wait
      s_ht <- vapply(1:12, function(r) {
        withr::with_seed(cell_rep_seed(20261224L, cfg$dist, r), {
          simulate_wait_general(
            r_ht, r_ht, 0.6, 1.0, servers = 1L, warmup = 5000L, jobs = 50000L,
            cv2_h = cfg$cv2, cv2_c = cfg$cv2, dist = cfg$dist, engine = "rcpp"
          )
        })
      }, numeric(1))
      se_ht <- stats::sd(s_ht) / sqrt(length(s_ht))
      half_ht <- stats::qt(0.975, df = length(s_ht) - 1L) * se_ht
      testthat::expect_lte(abs(mean(s_ht) - pk_ht), half_ht)
    }

    ## Pure-R and Rcpp engines produce identical results on fixed seed.
    w_cpp <- withr::with_seed(42L, {
      simulate_wait_general(
        0.3, 0.3, 0.6, 1.0, 2L, 100L, 500L,
        cv2_h = 2, cv2_c = 2, dist = "lognormal", engine = "rcpp"
      )
    })
    w_r <- withr::with_seed(42L, {
      simulate_wait_general(
        0.3, 0.3, 0.6, 1.0, 2L, 100L, 500L,
        cv2_h = 2, cv2_c = 2, dist = "lognormal", engine = "r"
      )
    })
    testthat::expect_equal(w_cpp, w_r, tolerance = 1e-12)
  }
)

testthat::test_that(
  "renewal_cycle_metrics and simulate_release_timing satisfy ergodic bounds",
  {
    ## Closed-form renewal cycle satisfies omega = 0 and d = 0 limits.
    rc0 <- renewal_cycle_metrics(
      T_int = 2.0, W = 1.0, delta = 0.35, omega = 0, b = 0.6,
      pmax = 0.15, delta_p = 0.13
    )
    x <- 0.35 * 2.0
    p_fresh <- 0.15 - 0.13 * (-expm1(-x)) / x
    testthat::expect_equal(rc0$cycle_len, 2.0, tolerance = 1e-14)
    testthat::expect_equal(rc0$risk, p_fresh, tolerance = 1e-14)

    ## Monte Carlo renewal_cycle matches closed-form renewal-reward ratio.
    rc_ex <- renewal_cycle_metrics(
      T_int = 2.0, W = 1.0, delta = 0.35, omega = 0.80, b = 0.60,
      pmax = 0.15, delta_p = 0.13
    )
    sim_rc <- simulate_release_timing(
      rate = 0.5, W = 1.0, delta = 0.35, omega = 0.80, b = 0.60,
      pmax = 0.15, delta_p = 0.13, n_events = 8000L,
      mode = "renewal_cycle", seed = 31L
    )
    testthat::expect_equal(sim_rc$mean_risk, rc_ex$risk, tolerance = 0.002)
    testthat::expect_equal(
      sim_rc$mean_cycle_len, rc_ex$cycle_len, tolerance = 0.03
    )

    ## Superseding, in-place slot replacement, and FIFO self-queue stay inside [p0, pmax].
    for (md in c("poisson_supersede", "fifo_self", "inplace_slot")) {
      sim <- simulate_release_timing(
        rate = 0.5, W = 1.0, delta = 0.35, omega = 0.80, b = 0.60,
        pmax = 0.15, delta_p = 0.13, n_events = 2000L,
        mode = md, seed = 44L
      )
      testthat::expect_true(sim$mean_risk >= 0.02 && sim$mean_risk <= 0.15)
      testthat::expect_true(is.finite(sim$mean_risk))
    }

    ## In-place queued-slot replacement at W = 3.0, omega_H = 0.80 strictly beats
    ## serial per-certificate blocking and sheds > 50% of reviewed server load,
    ## while W = 0 or omega = 0 yields 0% server shedding.
    sim_w0 <- simulate_release_timing(
      rate = 0.5, W = 0.0, delta = 0.35, omega = 0.80, b = 0.60,
      pmax = 0.15, delta_p = 0.13, n_events = 2000L,
      mode = "inplace_slot", seed = 51L
    )
    sim_om0 <- simulate_release_timing(
      rate = 0.5, W = 3.0, delta = 0.35, omega = 0.0, b = 0.60,
      pmax = 0.15, delta_p = 0.13, n_events = 2000L,
      mode = "inplace_slot", seed = 52L
    )
    testthat::expect_equal(sim_w0$server_shed_pct, 0.0, tolerance = 1e-12)
    testthat::expect_equal(sim_om0$server_shed_pct, 0.0, tolerance = 1e-12)

    tim_df <- run_structural_timing_experiment()
    row_3_80 <- tim_df[abs(tim_df$W - 3.0) < 1e-9 &
                         abs(tim_df$omega_h - 0.80) < 1e-9, ]
    testthat::expect_equal(nrow(row_3_80), 1L)
    testthat::expect_lt(row_3_80$inplace_slot_mc_risk, row_3_80$fifo_self_mc_risk)
    testthat::expect_gt(row_3_80$inplace_slot_mc_risk, row_3_80$supersede_mc_risk)
    testthat::expect_gt(row_3_80$server_shed_pct, 50.0)
    testthat::expect_equal(row_3_80$parallel_shed_pct, 0.0, tolerance = 1e-12)
    testthat::expect_equal(row_3_80$fifo_shed_pct, 0.0, tolerance = 1e-12)
    testthat::expect_identical(
      row_3_80$inplace_label, "In-place queued-slot replacement"
    )
    testthat::expect_identical(
      row_3_80$supersede_label, "Parallel overlapping review (M/M/inf)"
    )
    testthat::expect_identical(
      row_3_80$fifo_self_label, "Serial per-certificate blocking"
    )
  }
)

testthat::test_that(
  "adoption_share preserves [0, 1], monotonicity, and Normal parity",
  {
    gaps <- seq(-150, 250, by = 25)
    testthat::expect_identical(
      adoption_share(gaps, 40, 50, dist = "normal"),
      stats::pnorm(gaps, mean = 40, sd = 50)
    )
    for (dist in c("normal", "logistic", "student_t", "bimodal")) {
      s <- adoption_share(gaps, 40, 50, dist = dist)
      testthat::expect_true(all(is.finite(s) & s >= 0 & s <= 1))
      testthat::expect_true(all(diff(s) >= 0))
      ## All four families are symmetric around xi_mean = 40.
      testthat::expect_equal(
        adoption_share(40, 40, 50, dist = dist), 0.5, tolerance = 1e-12
      )
    }
    ## market() optional xi_dist hook matches Normal when unset.
    p_def <- scenario("B", "mean")
    p_norm <- p_def
    p_norm$xi_dist <- "normal"
    testthat::expect_identical(market(0.5, p_def), market(0.5, p_norm))
    p_bim <- p_def
    p_bim$xi_dist <- "bimodal"
    testthat::expect_false(
      identical(market(0.5, p_def)$s, market(0.5, p_bim)$s)
    )
    testthat::expect_error(adoption_share(40, 40, -1, dist = "normal"))
    testthat::expect_error(adoption_share(40, 40, 50, dist = "uniform"))
  }
)
