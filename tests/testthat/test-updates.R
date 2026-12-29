### Unit tests for Layer 2B update policies and thresholds (R/updates.R).

testthat::test_that(
  "optimal update policy agrees with independent numerical minimisation",
  {
    p <- scenario("B", "mean")
    for (path in c("H", "C")) {
      a <- path_parameters(p, path)
      for (w in c(0, 0.25, 0.50)) {
        z <- update_policy(w, p, path)
        age <- a$omega * (w + a$b)
        objective <- function(t) {
          risk <- stats::integrate(
            function(y) p$pmax - a$delta_p * exp(-p$delta * y),
            age, age + t
          )$value / t
          a$D * risk + (a$k + p$v * a$omega * w) / t + a$extra
        }
        opt <- stats::optimize(objective, c(0.1, 100), tol = 1e-10)
        testthat::expect_equal(opt$minimum, z$interval, tolerance = 2e-6)
        testthat::expect_equal(opt$objective, z$J, tolerance = 1e-9)
        ## Faustmann identity (Lemma 1 Part 3)
        faust <- a$D * (p$pmax - a$delta_p * exp(-p$delta * age - z$x)) +
          a$extra
        testthat::expect_equal(z$J, faust, tolerance = 1e-12)
      }
    }

    ## Same independent check for the alternative gate-delay model
    pg <- scenario("B", "gate")
    wf_gate <- freeze_wait(pg, "H")
    for (w in c(0, 0.40, 0.80)) {
      a <- path_parameters(pg, "H")
      z <- update_policy(w, pg, "H")
      delay <- w + a$b
      objective <- function(t) {
        r0 <- stats::integrate(
          function(y) pg$pmax - a$delta_p * exp(-pg$delta * y),
          0, t
        )$value / t
        r1 <- stats::integrate(
          function(y) pg$pmax - a$delta_p * exp(-pg$delta * y),
          delay, delay + t
        )$value / t
        risk <- (1 - a$omega) * r0 + a$omega * r1
        a$D * risk + (a$k + pg$v * a$omega * w) / t + a$extra
      }
      opt <- stats::optimize(objective, c(0.1, 100), tol = 1e-10)
      testthat::expect_equal(opt$minimum, z$interval, tolerance = 2e-6)
      testthat::expect_equal(opt$objective, z$J, tolerance = 1e-9)
    }
    ## Above gate-lag freeze threshold (~1.18 yr), policy freezes exactly
    zf <- update_policy(wf_gate + 0.05, pg, "H")
    ah <- path_parameters(pg, "H")
    testthat::expect_true(zf$frozen)
    testthat::expect_equal(zf$J, ah$D * pg$pmax + ah$extra, tolerance = 1e-12)
  }
)

testthat::test_that("envelope derivative matches Lemma 1 Part 4", {
  p <- scenario("B", "mean")
  w <- 0.35
  eps <- 1e-6
  j_hi <- update_policy(w + eps, p, "H")$J
  j_lo <- update_policy(w - eps, p, "H")$J
  num_deriv <- (j_hi - j_lo) / (2 * eps)
  a <- path_parameters(p, "H")
  z <- update_policy(w, p, "H")
  f <- freshness(w, p$delta, a$omega, a$b, "mean")
  exact_deriv <- a$omega * z$rate *
    (a$D * a$delta_p * f * (-expm1(-z$x)) + p$v)
  testthat::expect_equal(num_deriv, exact_deriv, tolerance = 1e-6)
})

testthat::test_that(
  "freeze thresholds match Proposition 2 and gate counterexample",
  {
    p <- scenario("B", "mean")
    ## Verify against independent Lambert W_0 formula (Prop. 2, v > 0)
    for (path in c("H", "C")) {
      a <- path_parameters(p, path)
      arg <- (a$D * a$delta_p / p$v) *
        exp(p$delta * a$k / p$v - p$delta * a$omega * a$b)
      w_closed <- (lambert_w0(arg) - p$delta * a$k / p$v) /
        (p$delta * a$omega)
      testthat::expect_equal(freeze_wait(p, path), w_closed, tolerance = 1e-12)
    }

    testthat::expect_equal(
      freeze_wait(p, "C"), 0.650059350843934, tolerance = 1e-11
    )
    testthat::expect_equal(
      freeze_wait(p, "H"), 1.07911036332927, tolerance = 1e-11
    )
    testthat::expect_false(update_policy(0.65, p, "C")$frozen)
    testthat::expect_true(update_policy(0.651, p, "C")$frozen)
    testthat::expect_equal(
      update_policy(100, p, "C")$risk, p$pmax, tolerance = 1e-12
    )

    ## v = 0 counterexample: finite freeze (mean), infinite (gate)
    p$omega_h <- 0.40
    testthat::expect_equal(
      freeze_wait(p, "H"), 2.43323874194842, tolerance = 1e-11
    )
    testthat::expect_equal(
      update_policy(0.65, p, "H")$r, 0.55438766234652, tolerance = 1e-11
    )
    p$v <- 0
    testthat::expect_equal(
      freeze_wait(p, "H"), 6.00528418829, tolerance = 1e-10
    )
    p$lag <- "gate"
    testthat::expect_true(is.infinite(freeze_wait(p, "H")))
    testthat::expect_gt(update_policy(1000, p, "H")$rate, 0)

    ## Finite gate-lag freeze when v = 0 and cost ratio > 1 - omega
    p_gf <- scenario("B", "gate")
    p_gf$v <- 0
    p_gf$omega_h <- 0.80
    wf_gf <- freeze_wait(p_gf, "H")
    testthat::expect_true(is.finite(wf_gf) && wf_gf > 0)
    testthat::expect_equal(
      update_policy(wf_gf, p_gf, "H")$r, 1, tolerance = 1e-12
    )

    ## Gate and mean coincide at omega = 0 and omega = 1; gate >= mean inside
    for (om in c(0, 1)) {
      testthat::expect_equal(
        freshness(0.5, 0.35, om, 0.6, "mean"),
        freshness(0.5, 0.35, om, 0.6, "gate"),
        tolerance = 1e-15
      )
    }
    testthat::expect_gt(
      freshness(0.5, 0.35, 0.4, 0.6, "gate"),
      freshness(0.5, 0.35, 0.4, 0.6, "mean")
    )
    testthat::expect_error(freshness(0.5, 0.35, 0.4, 0.6, "unknown"))
    testthat::expect_error(path_parameters(p, "X"))

    ## Degenerate omega_H = 0 (Scenario A) and immediate freeze at W = 0
    pa <- scenario("A")
    testthat::expect_equal(
      update_policy(c(0, 100), pa, "H")$rate,
      rep(update_policy(0, pa, "H")$rate, 2),
      tolerance = 1e-14
    )
    testthat::expect_true(is.infinite(freeze_wait(pa, "H")))
    pa$kh <- 1000
    testthat::expect_equal(freeze_wait(pa, "H"), 0)
    testthat::expect_true(update_policy(0.1, pa, "H")$frozen)
  }
)

testthat::test_that(
  "elasticity factor and rebound onset satisfy Proposition 5",
  {
    ## Continuity across Taylor cutoff at x = 1e-4
    testthat::expect_equal(elasticity_factor(0), 0.5, tolerance = 1e-15)
    testthat::expect_equal(
      elasticity_factor(9.99e-5),
      elasticity_factor(1.001e-4),
      tolerance = 1e-7
    )

    p <- rapid_scenario("mean")
    h <- update_policy(0.8, p, "H")
    e <- rebound_onset(0.7, 0.8, 0.7, 0.5, 0.8)
    testthat::expect_equal(e$r_onset, 0.478888110395264, tolerance = 1e-11)
    testthat::expect_equal(
      e$e2 * elasticity_factor(h$x), 1.50351214465, tolerance = 1e-9
    )

    ## Central finite difference of log(T_H*) wrt log(omega_H)
    log_t <- function(om) {
      p$omega_h <- om
      log(update_policy(0.8, p, "H")$interval)
    }
    fd <- 0.8 * (log_t(0.800001) - log_t(0.799999)) / 2e-6
    testthat::expect_equal(fd, e$e2 * elasticity_factor(h$x), tolerance = 1e-7)

    ## Edge cases: e2 = 0 -> Inf, e2 >= 2 -> 0, tiny e2 uses log-space safely
    testthat::expect_true(is.infinite(rebound_onset(0.2, 0.3, 0.4, 0, 0)$x))
    testthat::expect_equal(rebound_onset(2.0, 1.0, 1.0, 1.0, 1.0)$x, 0)
    testthat::expect_no_warning({
      tiny <- rebound_onset(0.35, 0, 0.6, 0, 1e-305)
      testthat::expect_true(is.finite(tiny$x) && tiny$x > 700)
      testthat::expect_equal(
        log(tiny$e2) + tiny$x - 2 * log(tiny$x), 0, tolerance = 1e-10
      )
    })
    ## Extreme omega that still fits in raw E_1(x) without hitting hi > 700
    testthat::expect_no_warning({
      tiny2 <- rebound_onset(0.35, 0, 0.6, 0, 1e-180)
      testthat::expect_equal(
        tiny2$e2 * elasticity_factor(tiny2$x), 1, tolerance = 1e-10
      )
    })
  }
)

testthat::test_that(
  "check_scenario enforces regularity assumptions R1-R3 and missing keys",
  {
    p <- scenario()
    testthat::expect_invisible(check_scenario(p))

    ## Missing key
    p_miss <- p
    p_miss$delta <- NULL
    testthat::expect_error(check_scenario(p_miss), "missing required")

    ## Assumption R2: eta_c + omega_c == 0 rejected
    p_zero <- p
    p_zero$eta_h <- p_zero$eta_c <- p_zero$omega_h <- p_zero$omega_c <- 0
    testthat::expect_error(check_scenario(p_zero))

    ## Invalid service ordering and non-integer servers
    p_bad <- p
    p_bad$bc <- 0.5
    testthat::expect_error(check_scenario(p_bad))
    p_bad2 <- p
    p_bad2$servers <- 1.5
    testthat::expect_error(check_scenario(p_bad2))
    p_bad3 <- p
    p_bad3$delta <- Inf
    testthat::expect_error(check_scenario(p_bad3), "finite numeric")

    ## Non-scalar / invalid route and lag
    p_bad4 <- p
    p_bad4$route <- 123
    testthat::expect_error(check_scenario(p_bad4))
    p_bad5 <- p
    p_bad5$route <- c("A", "B")
    testthat::expect_error(check_scenario(p_bad5))
    p_bad6 <- p
    p_bad6$lag <- c("mean", "gate")
    testthat::expect_error(check_scenario(p_bad6))

    ## Override x validation, negative W, and 0 * Inf guard in update_policy()
    testthat::expect_error(update_policy(-0.1, p, "H"))
    testthat::expect_error(update_policy(Inf, p, "H"))
    testthat::expect_error(update_policy(0.5, p, "H", x = -1))
    testthat::expect_error(update_policy(c(0.5, 1.0), p, "H", x = c(1, 2, 3)))
    z_zero <- update_policy(0.5, scenario("A"), "H", x = 0)
    testthat::expect_identical(z_zero$reviewed, 0)

    ## Invalid rebound_onset() inputs rejected
    testthat::expect_error(rebound_onset(0, 0.5, 0.6, 0.5, 0.5))
    testthat::expect_error(rebound_onset(0.35, -0.1, 0.6, 0.5, 0.5))
    testthat::expect_error(rebound_onset(0.35, 0.5, 0.6, 0.5, 1.2))
  }
)
