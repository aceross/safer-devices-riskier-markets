### Unit tests for extended analytical and sensitivity module (R/extensions.R).

testthat::test_that("regime classifiers detect pinning, double-freeze, and rebounds", {
  testthat::expect_identical(
    classify_equilibrium_regime(1.69, "wait", TRUE, TRUE, 1.43, 0.65),
    "both_frozen"
  )
  testthat::expect_identical(
    classify_equilibrium_regime(0.91007, "rate_C", FALSE, FALSE, 1.18, 0.91007),
    "pinned_C_wall"
  )
  testthat::expect_identical(
    classify_equilibrium_regime(1.14, "wait", FALSE, TRUE, 1.27, 0.65),
    "C_frozen_H_active"
  )
  testthat::expect_identical(
    classify_pair_regime("pinned_C_wall", "pinned_C_wall"),
    "Pinned at C wall"
  )
  testthat::expect_identical(
    classify_pair_regime("both_frozen", "both_frozen"),
    "Both frozen"
  )
  testthat::expect_identical(
    classify_pair_regime("C_frozen_H_active", "C_frozen_H_active"),
    "C frozen (rebound)"
  )
  testthat::expect_identical(
    classify_pair_regime("pinned_H_wall", "pinned_H_wall"),
    "Tracks H wall"
  )
  testthat::expect_identical(
    classify_pair_regime("pinned_H_wall", "C_frozen_H_active"),
    "Unpins H wall (rebound)"
  )
})

testthat::test_that("run_prop1_phase_experiment reproduces exact alpha thresholds", {
  ph <- run_prop1_phase_experiment()
  thr <- ph$thresholds
  testthat::expect_equal(thr$alpha, c(0.90, 0.95, 0.99))
  testthat::expect_equal(thr$relative_dc_pct[1L], 66.2177, tolerance = 1e-3)
  testthat::expect_equal(thr$relative_dc_pct[2L], 83.9979, tolerance = 1e-3)
  testthat::expect_equal(thr$relative_dc_pct[3L], 93.7951, tolerance = 1e-3)
  ## At 75% overlap, slope is negative at 0.90 but positive at 0.95.
  testthat::expect_lt(thr$slope_at_75pct[1L], 0)
  testthat::expect_gt(thr$slope_at_75pct[2L], 0)
})

testthat::test_that("run_coupling_shock_experiment decomposes CVaR95 additively", {
  sh <- run_coupling_shock_experiment()
  uniq <- sh[sh$status == "unique", ]
  testthat::expect_gt(nrow(uniq), 20L)
  testthat::expect_equal(
    uniq$dcvar95_total_pp,
    uniq$dcvar95_herding_pp + uniq$dcvar95_staleness_pp,
    tolerance = 1e-10
  )
  ## Contested bypass shows herding > 2 pp near high load; along renewal 0.15 -> 0.30 mean falls while CVaR95 rises.
  ac15 <- uniq[uniq$setting == "A_contested" & abs(uniq$renewal - 0.15) < 1e-9, ]
  ac <- uniq[uniq$setting == "A_contested" & abs(uniq$renewal - 0.30) < 1e-9, ]
  testthat::expect_gt(ac$dcvar95_herding_pp, 2.0)
  testthat::expect_lt(ac$mean_loss, ac15$mean_loss)
  testthat::expect_gt(ac$cvar95, ac15$cvar95)
  ac_low <- uniq[uniq$setting == "A_contested_low_disp" & abs(uniq$renewal - 0.30) < 1e-9, ]
  testthat::expect_lt(ac_low$dmean_pp, 0)
  bb <- uniq[uniq$setting == "B_shared_mdr" & abs(uniq$renewal - 0.25) < 1e-9, ]
  testthat::expect_gt(bb$dcvar95_staleness_pp, 1.0)
  testthat::expect_lt(bb$dshare_pp, 0)
})

testthat::test_that("run_flagged_controls_experiment flags all_three pinning and Nd=15 rebound", {
  fc <- run_flagged_controls_experiment(desks = c(12L, 14L, 15L))
  r14_eq <- fc[fc$lag == "mean" & fc$desk == 14L & fc$control == "all_three", ]
  testthat::expect_identical(r14_eq$pair_regime, "Pinned at C wall")
  testthat::expect_equal(r14_eq$change_days, 0, tolerance = 1e-8)

  r14_wt <- fc[fc$lag == "mean" & fc$desk == 14L & fc$control == "equal_weight", ]
  testthat::expect_identical(r14_wt$pair_regime, "Both frozen")

  r15_eq <- fc[fc$lag == "mean" & fc$desk == 15L & fc$control == "all_three", ]
  testthat::expect_identical(r15_eq$pair_regime, "C frozen (rebound)")
  testthat::expect_gt(r15_eq$change_days, 25)
})

testthat::test_that("run_coupling_gsa_experiment smoke run returns clean dcvar_95 Borgonovo", {
  cg <- run_coupling_gsa_experiment(base_n = 32L, workers = 1L, boot = 20L)
  testthat::expect_true("dcvar_95" %in% cg$borgonovo$outcome)
  testthat::expect_true("dummy" %in% cg$borgonovo$parameter)
  testthat::expect_true(all(is.finite(cg$borgonovo$delta)))
  testthat::expect_true(all(cg$borgonovo$delta >= 0 & cg$borgonovo$delta <= 1))
  testthat::expect_true(all(is.finite(cg$summary$q50)))
})

testthat::test_that("timescale, planner alpha grid, and finite-source checks pass", {
  tc <- run_timescale_and_checks_experiment()
  testthat::expect_true(all(c("active_cap", "clock_stop_2x") %in% tc$timescale_2026_977$label))
  testthat::expect_true(all(c(0.90, 0.95, 0.99) %in% tc$planner_alpha_grid$alpha))
  testthat::expect_equal(
    tc$planner_alpha_grid$at_zero,
    rep(0.15, nrow(tc$planner_alpha_grid)),
    tolerance = 1e-12
  )
  fs <- tc$finite_source_check
  testthat::expect_true(all(diff(fs$ratio_finite_to_open) > 0))
  testthat::expect_gt(fs$ratio_finite_to_open[nrow(fs)], 0.90)
})

testthat::test_that("multi-standard alpha grid matches CVaR tail-window mechanics", {
  mg <- run_multi_standard_alpha_grid()
  g90_m4_0 <- mg[mg$alpha == 0.90 & mg$m_standards == 4L & mg$rho_z == 0, ]
  g90_m8_0 <- mg[mg$alpha == 0.90 & mg$m_standards == 8L & mg$rho_z == 0, ]
  g95_m8_5 <- mg[mg$alpha == 0.95 & mg$m_standards == 8L & mg$rho_z == 0.50, ]
  g99_m8_5 <- mg[mg$alpha == 0.99 & mg$m_standards == 8L & mg$rho_z == 0.50, ]
  ## When P(any trigger) <= 1 - alpha, even independent standards give zero gain
  testthat::expect_lte(g90_m4_0$p_any_trigger, g90_m4_0$tail_window)
  testthat::expect_equal(g90_m4_0$pct_cvar_change_vs_m1, 0, tolerance = 1e-10)
  testthat::expect_lt(g90_m8_0$pct_cvar_change_vs_m1, -15)
  ## Partial diversification survives at alpha = 0.95, M = 8, rho_z = 0.50
  testthat::expect_lt(g95_m8_5$pct_cvar_change_vs_m1, -15)
  testthat::expect_gt(g95_m8_5$pct_cvar_change_vs_m1, -25)
  ## At alpha = 0.99, rho_z = 0.50, common shock mass == 1 - alpha restores M=1
  testthat::expect_equal(g99_m8_5$common_shock_mass, g99_m8_5$tail_window, tolerance = 1e-12)
  testthat::expect_equal(g99_m8_5$pct_cvar_change_vs_m1, 0, tolerance = 1e-10)
})

testthat::test_that("extended desk GSA smoke run detects Scenario A herding", {
  eg <- run_extended_desk_gsa_experiment(base_n = 64L, workers = 1L, boot = 20L)
  testthat::expect_true(all(c("all_unique", "busy_contested") %in% eg$summary$subset))
  testthat::expect_true(all(c("c_idx", "nd_per_c", "xi_mean", "dummy") %in% eg$borgonovo$parameter))
  sa_busy <- eg$summary[eg$summary$route == "A" & eg$summary$family == "uniform" &
                          eg$summary$subset == "busy_contested", ]
  testthat::expect_gt(sa_busy$frac_herding_ge_1pp, 0.20)
  testthat::expect_true(all(is.finite(eg$borgonovo$delta)))
})

testthat::test_that("clock-stop, Shapley decomposition, and subgroup checks hold", {
  cs <- run_clockstop_and_subgroup_checks()
  ck <- cs$clockstop
  act <- ck[ck$spec == "active_cap_only", ]
  off <- ck[ck$spec == "offserver_stop_no_hold", ]
  on2 <- ck[ck$spec == "onserver_rework_2x", ]
  testthat::expect_lt(off$wait_80, act$wait_80)
  testthat::expect_lt(off$rate_c_80, act$rate_c_80)
  testthat::expect_true(on2$frozen_h_80 && on2$frozen_c_80)

  dp <- cs$decomposition
  testthat::expect_equal(
    dp$shapley_herding_pp + dp$shapley_staleness_pp,
    dp$dcvar95_total_pp,
    tolerance = 1e-10
  )
  sg <- cs$subgroup
  sub90 <- sg[sg$group == "exposed_subgroup" & sg$alpha == 0.90, ]
  pop90 <- sg[sg$group == "population_mean" & sg$alpha == 0.90, ]
  testthat::expect_gt(sub90$dc_dh_zero_slope_pct, pop90$dc_dh_zero_slope_pct)
})

testthat::test_that("transient surge DES smoke run and EVPPI smoke run pass", {
  tr <- run_transient_surge_experiment(reps = 120L, warmup_yr = 25.0, horizon_yr = 6.0)
  iner <- tr$summary[tr$summary$mode == "inertial_unfrozen", ]
  testthat::expect_gt(iner$rho_post, 1.0)
  testthat::expect_true(is.na(iner$des_post_yr))

  ev <- run_evppi_decision_experiment(base_n = 48L, workers = 1L, bins = 8L, perm = 15L)
  testthat::expect_true(all(c("pccp_exemption", "capacity_relief") %in% ev$overview$decision))
  testthat::expect_true(all(ev$evppi$evppi_pp >= 0))
  testthat::expect_true(all(ev$overview$evpi_pp > 0))
})
