### Unit tests for scenario builders and parameter sets (config/scenarios.R).
### Failure modes tested first:
### - Built-in builders fail check_scenario() (Assumptions R1-R3).
### - Invalid route/lag arguments silently accepted.
### - Route A leaks H review load (eta_h, omega_h != 0 or omega_c != 1).
### - illustration or fixed_wait_cases violate domain bounds or uniqueness.
### - queue_validation_design() produces duplicate cell_id, wrong utilisation,
###   or inconsistent service mean under default or subset arguments.
### - gsa_parameter_bounds() includes omega_h in Route A, omits null
###   boundaries (bc_ratio = 1, kc_ratio = 1, v_over_k = 0, c_gap_ratio = 0),
###   or allows invalid bounds for log-uniform scaling or sigma in (0, 1].
### - clamp_c_gap() violates c0 >= 0 or c1 <= 1 or fails at q = 0 / phi = 0.
### - map_gsa_draw() accepts unknown prior families, out-of-cube u, mismatched
###   lengths, or produces scenarios failing check_scenario() at corners.

testthat::test_that(
  "scenario builders satisfy R1-R3, route rules, and reject invalid args",
  {
    built <- list(
      scenario("B", "mean"),
      scenario("B", "gate"),
      scenario("A", "mean"),
      scenario("A", "gate"),
      rapid_scenario("mean"),
      rapid_scenario("gate"),
      multiple_root_case()
    )
    for (p in built) {
      testthat::expect_invisible(check_scenario(p))
    }

    ## Route A removes all H-side queueing load and requires full C review.
    for (lag in c("mean", "gate")) {
      pa <- scenario("A", lag)
      testthat::expect_identical(pa$eta_h, 0)
      testthat::expect_identical(pa$omega_h, 0)
      testthat::expect_identical(pa$omega_c, 1)
    }

    ## Rapid and multiple-root builders preserve expected contrast structure.
    testthat::expect_gt(rapid_scenario("mean")$delta, scenario("B")$delta)
    testthat::expect_lt(
      multiple_root_case()$xi_sd, scenario("B", "mean")$xi_sd
    )

    ## Invalid route/lag choices rejected by match.arg().
    testthat::expect_error(scenario("Z", "mean"))
    testthat::expect_error(scenario("B", "exponential"))
    testthat::expect_error(rapid_scenario("invalid"))
  }
)

testthat::test_that(
  "illustration and fixed_wait_cases stay within valid model domains",
  {
    probs <- c(
      illustration$ph, illustration$pc, illustration$q,
      illustration$phi, illustration$alpha, illustration$kappa
    )
    testthat::expect_true(all(is.finite(probs) & probs > 0 & probs < 1))
    testthat::expect_true(
      length(illustration$market_sizes) >= 1L &&
        all(illustration$market_sizes > 0) &&
        all(illustration$market_sizes == floor(illustration$market_sizes))
    )

    req_cols <- c("case", "delta", "W", "bh", "v_over_k", "omega")
    testthat::expect_true(all(req_cols %in% names(fixed_wait_cases)))
    testthat::expect_false(anyDuplicated(fixed_wait_cases$case) > 0L)
    testthat::expect_true(all(fixed_wait_cases$delta > 0))
    testthat::expect_true(all(fixed_wait_cases$W >= 0))
    testthat::expect_true(all(fixed_wait_cases$bh > 0))
    testthat::expect_true(all(fixed_wait_cases$v_over_k >= 0))
    testthat::expect_true(
      all(fixed_wait_cases$omega >= 0 & fixed_wait_cases$omega <= 1)
    )
  }
)

testthat::test_that(
  "queue_validation_design yields unique keys, exact rho, and subsetting",
  {
    d <- queue_validation_design()
    testthat::expect_equal(nrow(d), 24L)
    testthat::expect_equal(anyDuplicated(d$cell_id), 0L)
    implied_rho <- d$each_rate * (d$bh + d$bc) / d$servers
    testthat::expect_equal(implied_rho, d$rho, tolerance = 1e-14)
    testthat::expect_equal(
      (d$bh + d$bc) / 2, rep(0.80, nrow(d)), tolerance = 1e-14
    )

    sub <- queue_validation_design(
      servers = c(2L, 4L), rho = 0.60, mix = "stress"
    )
    testthat::expect_equal(nrow(sub), 2L)
    testthat::expect_equal(
      sub$cell_id, c("c2_rho060_stress", "c4_rho060_stress")
    )
    testthat::expect_equal(
      sub$each_rate * (sub$bh + sub$bc) / sub$servers,
      sub$rho,
      tolerance = 1e-14
    )
  }
)

testthat::test_that(
  "gsa_parameter_bounds enforces route constraints, nulls, and valid ranges",
  {
    req_cols <- c("name", "lower", "upper", "role", "log_scale", "description")
    bb <- gsa_parameter_bounds(route = "B", regime = "standard")
    ba <- gsa_parameter_bounds(route = "A", regime = "standard")
    bs <- gsa_parameter_bounds(route = "B", regime = "surge")
    bd <- gsa_parameter_bounds(
      route = "B", regime = "standard", include_dummy = TRUE
    )

    for (b in list(bb, ba, bs, bd)) {
      testthat::expect_true(all(req_cols %in% names(b)))
      testthat::expect_equal(anyDuplicated(b$name), 0L)
      testthat::expect_true(all(is.finite(b$lower) & is.finite(b$upper)))
      testthat::expect_true(all(b$lower < b$upper))
      testthat::expect_true(all(b$lower[b$log_scale] > 0))
    }

    ## Route B includes omega_h; Route A excludes it (fixed by legal regime).
    testthat::expect_true("omega_h" %in% bb$name)
    testthat::expect_false("omega_h" %in% ba$name)
    testthat::expect_true("dummy" %in% bd$name)
    testthat::expect_false("dummy" %in% bb$name)
    testthat::expect_identical(bd$role[bd$name == "dummy"], "dummy")

    ## Null boundaries and sigma domain in (0, 1].
    get_row <- function(df, nm) df[df$name == nm, ]
    testthat::expect_equal(get_row(bb, "bc_ratio")$lower, 1.0)
    testthat::expect_equal(get_row(bb, "kc_ratio")$lower, 1.0)
    testthat::expect_equal(get_row(bb, "v_over_k")$lower, 0.0)
    testthat::expect_equal(get_row(bb, "c_gap_ratio")$lower, 0.0)
    testthat::expect_equal(get_row(bb, "c_gap_ratio")$upper, 1.0)
    testthat::expect_gt(get_row(bb, "sigma")$lower, 0.0)
    testthat::expect_lte(get_row(bb, "sigma")$upper, 1.0)
    testthat::expect_gt(
      get_row(bs, "renewal")$upper,
      get_row(bb, "renewal")$upper
    )
    testthat::expect_error(gsa_parameter_bounds(route = "Z"))
    testthat::expect_error(gsa_parameter_bounds(regime = "unknown"))
  }
)

testthat::test_that(
  "clamp_c_gap enforces c0 >= 0, c1 <= 1, and handles zero-trigger edge cases",
  {
    ## Interior value matches ratio * h_gap.
    h_gap <- (1 - 0.02) * 0.50
    testthat::expect_equal(
      clamp_c_gap(0.5, ph = 0.02, pc = 0.05, q = 0.02, phi = 0.50),
      0.5 * h_gap,
      tolerance = 1e-14
    )
    ## Binding pc / q constraint keeps c0 >= 0.
    cg_lo <- clamp_c_gap(1.0, ph = 0.01, pc = 0.02, q = 0.50, phi = 0.80)
    testthat::expect_equal(cg_lo, 0.04, tolerance = 1e-14)
    testthat::expect_gte(0.02 - 0.50 * cg_lo, -1e-15)
    ## Binding (1 - pc) / (1 - q) constraint keeps c1 <= 1.
    cg_hi <- clamp_c_gap(1.0, ph = 0.01, pc = 0.90, q = 0.20, phi = 0.90)
    testthat::expect_equal(cg_hi, 0.10 / 0.80, tolerance = 1e-14)
    testthat::expect_lte(0.90 + 0.80 * cg_hi, 1 + 1e-15)
    ## Zero trigger or zero susceptibility returns finite valid value.
    testthat::expect_equal(
      clamp_c_gap(1.0, ph = 0.02, pc = 0.05, q = 0.0, phi = 0.50),
      (1 - 0.02) * 0.50,
      tolerance = 1e-14
    )
    testthat::expect_equal(
      clamp_c_gap(1.0, ph = 0.02, pc = 0.05, q = 0.02, phi = 0.0),
      0.0,
      tolerance = 1e-14
    )
    testthat::expect_error(clamp_c_gap(-0.1, 0.02, 0.05, 0.02, 0.50))
    testthat::expect_error(clamp_c_gap(1.1, 0.02, 0.05, 0.02, 0.50))
  }
)

testthat::test_that(
  "map_gsa_draw validates inputs and passes check_scenario across priors",
  {
    for (rt in c("B", "A")) {
      bounds <- gsa_parameter_bounds(route = rt, include_dummy = TRUE)
      base_p <- scenario(rt, "mean")
      d <- nrow(bounds)

      ## Corners and midpoint across all three prior families.
      u_pts <- list(rep(0, d), rep(0.5, d), rep(1, d), seq(0.1, 0.9, len = d))
      for (fam in c("uniform", "concentrated", "log_uniform")) {
        for (u in u_pts) {
          mapped <- map_gsa_draw(u, bounds, family = fam, base_p = base_p)
          testthat::expect_invisible(check_scenario(mapped$p))
          testthat::expect_true(
            mapped$c_gap_ratio >= 0 && mapped$c_gap_ratio <= 1
          )
          if (rt == "A") {
            testthat::expect_identical(mapped$p$eta_h, 0)
            testthat::expect_identical(mapped$p$omega_h, 0)
            testthat::expect_identical(mapped$p$omega_c, 1)
          }
        }
      }

      ## Dummy column has zero effect on mapped parameters or c_gap_ratio.
      u1 <- rep(0.3, d)
      u2 <- u1
      u2[bounds$name == "dummy"] <- 0.95
      m1 <- map_gsa_draw(u1, bounds, family = "uniform", base_p = base_p)
      m2 <- map_gsa_draw(u2, bounds, family = "uniform", base_p = base_p)
      testthat::expect_identical(m1$p, m2$p)
      testthat::expect_identical(m1$c_gap_ratio, m2$c_gap_ratio)

      ## Log-uniform midpoint hits exact geometric mean on log_scale params.
      mid_log <- map_gsa_draw(
        rep(0.5, d), bounds, family = "log_uniform", base_p = base_p
      )
      dr <- bounds[bounds$name == "delta", ]
      testthat::expect_equal(
        mid_log$p$delta, sqrt(dr$lower * dr$upper), tolerance = 1e-13
      )
      ## Concentrated Beta(2,2) matches uniform at u = 0.5 and pulls in tails.
      u_lo <- rep(0.1, d)
      m_u <- map_gsa_draw(u_lo, bounds, family = "uniform", base_p = base_p)
      m_c <- map_gsa_draw(
        u_lo, bounds, family = "concentrated", base_p = base_p
      )
      testthat::expect_gt(m_c$p$delta, m_u$p$delta)

      ## Reject invalid family, length, or out-of-cube values.
      testthat::expect_error(
        map_gsa_draw(rep(0.5, d), bounds, family = "normal", base_p = base_p)
      )
      testthat::expect_error(
        map_gsa_draw(rep(0.5, d - 1L), bounds, "uniform", base_p)
      )
      testthat::expect_error(
        map_gsa_draw(c(-0.01, rep(0.5, d - 1L)), bounds, "uniform", base_p)
      )
      testthat::expect_error(
        map_gsa_draw(c(1.01, rep(0.5, d - 1L)), bounds, "uniform", base_p)
      )
      testthat::expect_error(
        map_gsa_draw(c(NA_real_, rep(0.5, d - 1L)), bounds, "uniform", base_p)
      )
    }
  }
)
