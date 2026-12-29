### Extended analytical, queueing, diversification, and value-of-information experiments.
### Pure mathematical and experimental functions with no file I/O side effects.
### Keeps all Phase 1 baseline functions in R/experiments.R and run_gsa_stratum()
### in R/gsa.R untouched so checks_baseline and cached DES/GSA targets remain
### valid.

#' Classify a single equilibrium relative to route freeze thresholds
#'
#' @param wait Equilibrium queueing wait (years).
#' @param solver Solver branch label (`"wait"`, `"rate_H"`, `"rate_C"`).
#' @param frozen_h,frozen_c Logical freeze indicators on routes H and C.
#' @param fw_h,fw_c Freeze threshold waits on routes H and C (years, possibly
#'   `Inf`).
#' @param tol Relative tolerance for identifying a pinned boundary equilibrium.
#' @return Character scalar regime label.
classify_equilibrium_regime <- function(wait, solver, frozen_h, frozen_c,
                                        fw_h, fw_c, tol = 1e-4) {
  if (isTRUE(frozen_h) && isTRUE(frozen_c)) {
    return("both_frozen")
  }
  if (identical(solver, "rate_C") ||
      (!isTRUE(frozen_c) && is.finite(fw_c) &&
       abs(wait - fw_c) <= tol * (1 + fw_c))) {
    return("pinned_C_wall")
  }
  if (identical(solver, "rate_H") ||
      (!isTRUE(frozen_h) && is.finite(fw_h) &&
       abs(wait - fw_h) <= tol * (1 + fw_h))) {
    return("pinned_H_wall")
  }
  if (isTRUE(frozen_c) && !isTRUE(frozen_h)) {
    return("C_frozen_H_active")
  }
  if (isTRUE(frozen_h) && !isTRUE(frozen_c)) {
    return("H_frozen_C_active")
  }
  "both_active"
}

#' Human-readable label for a paired omega_H: 0.80 -> 0.70 transition
#'
#' @param reg80,reg70 Character scalar regime labels from
#'   `classify_equilibrium_regime()`.
#' @return Character scalar paired regime label.
classify_pair_regime <- function(reg80, reg70) {
  if (reg80 == "both_frozen" && reg70 == "both_frozen") {
    return("Both frozen")
  }
  if (reg80 == "both_frozen" && reg70 != "both_frozen") {
    return("Unfreezes H")
  }
  if (reg80 == "pinned_C_wall" && reg70 == "pinned_C_wall") {
    return("Pinned at C wall")
  }
  if (reg70 == "pinned_C_wall" && reg80 %in% c("both_active", "C_frozen_H_active")) {
    return("Relief to C wall")
  }
  if (reg80 == "C_frozen_H_active" && reg70 == "C_frozen_H_active") {
    return("C frozen (rebound)")
  }
  if (reg80 == "both_active" && reg70 == "C_frozen_H_active") {
    return("Freezes C")
  }
  if (reg80 == "both_active" && reg70 == "both_active") {
    return("Both active")
  }
  if (reg80 == "pinned_H_wall" && reg70 == "pinned_H_wall") {
    return("Tracks H wall")
  }
  if (reg80 == "pinned_H_wall" && reg70 == "C_frozen_H_active") {
    return("Unpins H wall (rebound)")
  }
  paste0(reg80, " -> ", reg70)
}

#' Regime-flagged paired route controls across desk sizes
#'
#' Extends the Phase 1 route-control comparison to `desk in 6:16` with explicit
#' equilibrium-regime and freeze-wall pinning flags.
#'
#' @param desks Integer vector of desk clientele sizes (default `6L:16L`).
#' @return Data frame with waits, changes, rates, shares, freeze walls, and
#'   regime flags.
run_flagged_controls_experiment <- function(desks = 6L:16L) {
  grid <- tidyr::expand_grid(
    lag = c("mean", "gate"),
    desk = as.integer(desks),
    control = c(
      "reference", "equal_weight", "equal_service", "equal_cost", "all_three"
    )
  )
  run_sweep(grid, function(d) {
    p <- scenario("B", d$lag)
    p$desk <- as.integer(d$desk)
    if (d$control %in% c("equal_weight", "all_three")) p$sigma <- 1
    if (d$control %in% c("equal_service", "all_three")) p$bh <- p$bc <- 0.80
    if (d$control %in% c("equal_cost", "all_three")) p$kh <- p$kc <- 175
    fw_c <- freeze_wait(p, "C")
    fw_h80 <- freeze_wait(p, "H")
    a <- equilibrium_table(p)
    p$omega_h <- 0.70
    fw_h70 <- freeze_wait(p, "H")
    b <- equilibrium_table(p)
    stopifnot(nrow(a) == 1L, nrow(b) == 1L)
    reg80 <- classify_equilibrium_regime(
      a$wait, a$solver, a$frozen_h, a$frozen_c, fw_h80, fw_c
    )
    reg70 <- classify_equilibrium_regime(
      b$wait, b$solver, b$frozen_h, b$frozen_c, fw_h70, fw_c
    )
    data.frame(
      lag = d$lag,
      desk = as.integer(d$desk),
      control = d$control,
      sigma = p$sigma,
      bh = p$bh,
      bc = p$bc,
      kh = p$kh,
      kc = p$kc,
      wait_80 = a$wait,
      wait_70 = b$wait,
      change_days = 365.25 * (b$wait - a$wait),
      solver_80 = a$solver,
      solver_70 = b$solver,
      h_reviews_80 = a$reviewed_h,
      h_reviews_70 = b$reviewed_h,
      c_rate_80 = a$rate_c,
      c_rate_70 = b$rate_c,
      share_80 = a$share,
      share_70 = b$share,
      fw_c = fw_c,
      fw_h_80 = fw_h80,
      fw_h_70 = fw_h70,
      regime_80 = reg80,
      regime_70 = reg70,
      pair_regime = classify_pair_regime(reg80, reg70),
      stringsAsFactors = FALSE
    )
  })
}

#' Regime-flagged heterogeneity sensitivity table
#'
#' Re-runs the 4-distribution heterogeneity comparison across `desk in {9, 12,
#' 14}` with explicit freeze-wall pinning flags showing `N_d = 12, omega_H =
#' 0.70` sits at route C's freeze wall across all four families.
#'
#' @return Data frame with roots, waits, shares, changes, and regime labels.
run_flagged_heterogeneity_experiment <- function() {
  dists <- c("normal", "logistic", "student_t", "bimodal")
  desks <- c(9L, 12L, 14L)
  grid <- expand.grid(
    dist = dists,
    desk = desks,
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    p <- scenario("B", "mean")
    p$desk <- as.integer(grid$desk[i])
    p$xi_dist <- grid$dist[i]
    fw_c <- freeze_wait(p, "C")
    fw_h80 <- freeze_wait(p, "H")
    a <- equilibrium_table(p)
    p70 <- p
    p70$omega_h <- 0.70
    fw_h70 <- freeze_wait(p70, "H")
    b <- equilibrium_table(p70)
    stopifnot(nrow(a) == 1L, nrow(b) == 1L)
    reg80 <- classify_equilibrium_regime(
      a$wait, a$solver, a$frozen_h, a$frozen_c, fw_h80, fw_c
    )
    reg70 <- classify_equilibrium_regime(
      b$wait, b$solver, b$frozen_h, b$frozen_c, fw_h70, fw_c
    )
    data.frame(
      xi_dist = grid$dist[i],
      desk = as.integer(grid$desk[i]),
      roots_80 = a$roots,
      roots_70 = b$roots,
      wait_80 = a$wait,
      wait_70 = b$wait,
      share_80 = a$share,
      change_days = 365.25 * (b$wait - a$wait),
      solver_80 = a$solver,
      solver_70 = b$solver,
      fw_c = fw_c,
      regime_80 = reg80,
      regime_70 = reg70,
      pair_regime = classify_pair_regime(reg80, reg70),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Proposition 1 phase-diagram boundaries across tail confidence levels
#'
#' Computes zero-slope rays `d_H - d_C = (m_C - m_H) / (b - q)` for `alpha in
#' {0.90, 0.95, 0.99}` at `q = 0.02`, plus exact Layer 1 benchmark thresholds
#' (`relative_threshold` and `zero_slope_gap`).
#'
#' @param a Layer 1 illustration parameter list (defaults to `illustration`).
#' @param alphas Numeric vector of tail confidence levels.
#' @return List with `rays` and `thresholds` data frames.
run_prop1_phase_experiment <- function(a = illustration,
                                       alphas = c(0.90, 0.95, 0.99)) {
  dm_grid <- seq(0, 0.06, by = 0.001)
  h_gap <- (1 - a$ph) * a$phi
  rays <- purrr::map_dfr(alphas, function(al) {
    b_val <- min(1, a$q / (1 - al))
    slope <- 1 / (b_val - a$q)
    data.frame(
      alpha = al,
      b = b_val,
      q = a$q,
      delta_m = dm_grid,
      excess_d_boundary = dm_grid * slope,
      stringsAsFactors = FALSE
    )
  })
  thresholds <- purrr::map_dfr(alphas, function(al) {
    cs <- common_exposure_slope(a$ph, a$pc, a$q, a$phi, al, c(0, 0.75 * h_gap))
    data.frame(
      alpha = al,
      q = a$q,
      h_gap = h_gap,
      delta_m = a$pc - (a$ph + a$q * h_gap),
      zero_slope_dc = cs$zero_slope_gap[1L],
      excess_d_crit = h_gap - cs$zero_slope_gap[1L],
      relative_dc_pct = 100 * cs$relative_threshold[1L],
      slope_at_0 = cs$es_slope[1L],
      slope_at_75pct = cs$es_slope[2L],
      stringsAsFactors = FALSE
    )
  })
  list(rays = rays, thresholds = thresholds)
}

#' Institutional routing capacity-shock and CVaR decomposition experiment
#'
#' Evaluates equilibrium outcomes versus a frictionless zero-wait baseline
#' (`W_q = 0`) across four institutional settings: contested queue-bypass
#' (Scenario A, `xi_mean = 120, N_d = 18`), low-dispersion contested bypass
#' (`xi_sd = 25`), pre-saturated baseline bypass (Scenario A, `xi_mean = 40,
#' N_d = 12`), and shared-queue medical-device review (Scenario B, `xi_mean =
#' 40, N_d = 12`). Adds a channel-contraction shock (`c: 3 -> 2`) at `renewal =
#' 0.20` where feasible.
#'
#' @return Data frame with exact additive decomposition
#'   `dcvar95_total == dcvar95_herding + dcvar95_staleness`.
run_coupling_shock_experiment <- function() {
  specs <- data.frame(
    setting = c(
      "A_contested", "A_contested_low_disp", "A_presaturated", "B_shared_mdr"
    ),
    route = c("A", "A", "A", "B"),
    xi_mean = c(120, 120, 40, 40),
    xi_sd = c(50, 25, 50, 50),
    desk = c(18L, 18L, 12L, 12L),
    stringsAsFactors = FALSE
  )
  ren_seq <- seq(0.10, 0.30, by = 0.025)

  eval_one <- function(sp, ren, srv, shock_type) {
    p <- scenario(sp$route, "mean")
    p$xi_mean <- sp$xi_mean
    p$xi_sd <- sp$xi_sd
    p$desk <- as.integer(sp$desk)
    p$renewal <- ren
    p$servers <- as.integer(srv)
    m0 <- market(0, p)
    l0 <- loss_limit(m0$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha)
    st <- equilibria(p)
    if (length(st) != 1L) {
      return(data.frame(
        setting = sp$setting, route = sp$route, shock_type = shock_type,
        renewal = ren, servers = as.integer(srv),
        xi_mean = sp$xi_mean, xi_sd = sp$xi_sd, desk = as.integer(sp$desk),
        status = if (length(st) == 0L) "overload" else "multi_root",
        wait = NA_real_, rho = NA_real_,
        share_w0 = m0$s, share = NA_real_, dshare_pp = NA_real_,
        ph_w0 = m0$h$risk, ph = NA_real_, pc_w0 = m0$custom$risk, pc = NA_real_,
        mean_w0 = l0$mean_loss, mean_loss = NA_real_, dmean_pp = NA_real_,
        cvar95_w0 = l0$es, cvar95 = NA_real_,
        dcvar95_total_pp = NA_real_, dcvar95_herding_pp = NA_real_,
        dcvar95_staleness_pp = NA_real_,
        stringsAsFactors = FALSE
      ))
    }
    z <- st[[1L]]
    leq <- loss_limit(z$s, z$h$risk, z$custom$risk, p$q, p$phi, p$alpha)
    lh <- loss_limit(z$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha)
    dc_tot <- leq$es - l0$es
    dc_hrd <- lh$es - l0$es
    dc_stl <- leq$es - lh$es
    stopifnot(abs(dc_tot - (dc_hrd + dc_stl)) < 1e-12)
    data.frame(
      setting = sp$setting, route = sp$route, shock_type = shock_type,
      renewal = ren, servers = as.integer(srv),
      xi_mean = sp$xi_mean, xi_sd = sp$xi_sd, desk = as.integer(sp$desk),
      status = "unique",
      wait = z$W, rho = z$rho,
      share_w0 = m0$s, share = z$s, dshare_pp = 100 * (z$s - m0$s),
      ph_w0 = m0$h$risk, ph = z$h$risk, pc_w0 = m0$custom$risk, pc = z$custom$risk,
      mean_w0 = l0$mean_loss, mean_loss = leq$mean_loss,
      dmean_pp = 100 * (leq$mean_loss - l0$mean_loss),
      cvar95_w0 = l0$es, cvar95 = leq$es,
      dcvar95_total_pp = 100 * dc_tot,
      dcvar95_herding_pp = 100 * dc_hrd,
      dcvar95_staleness_pp = 100 * dc_stl,
      stringsAsFactors = FALSE
    )
  }

  rows <- list()
  for (i in seq_len(nrow(specs))) {
    sp <- specs[i, ]
    for (r in ren_seq) {
      rows[[length(rows) + 1L]] <- eval_one(sp, r, 3L, "arrival_sweep")
    }
    rows[[length(rows) + 1L]] <- eval_one(sp, 0.20, 2L, "channel_loss")
  }
  do.call(rbind, rows)
}

#' GSA on congestion-induced CVaR_0.95 shift (coupled equilibrium vs W_q = 0)
#'
#' Reuses the exact pooled `(A, B)` Sobol draws from `run_gsa_stratum()` across
#' `route in {B, A}`, `lag = "mean"`, and all three prior families, computing
#' Borgonovo delta indices on `dcvar_95 = CVaR_0.95(W_q*) - CVaR_0.95(0)` and
#' additive herding vs. staleness quantiles.
#'
#' @param base_n Base Sobol sample size per matrix (`A`, `B`).
#' @param workers Parallel worker count.
#' @param boot Bootstrap replications for Borgonovo CIs.
#' @param seed Master RNG seed matching `run_gsa_stratum()`.
#' @return Named list with `borgonovo` and `summary` data frames.
run_coupling_gsa_experiment <- function(base_n = default_gsa_base_n(),
                                        workers = 1L,
                                        boot = 200L,
                                        seed = 20261221L) {
  strata <- expand.grid(
    route = c("B", "A"),
    lag = "mean",
    family = c("uniform", "concentrated", "log_uniform"),
    regime = "standard",
    stringsAsFactors = FALSE
  )
  base_n <- as.integer(base_n)
  borg_list <- list()
  sum_list <- list()

  for (k in seq_len(nrow(strata))) {
    rt <- strata$route[k]
    lg <- strata$lag[k]
    fam <- strata$family[k]
    reg <- strata$regime[k]
    stratum_id <- paste(rt, lg, fam, reg, sep = "|")
    stratum_seed <- cell_rep_seed(seed, stratum_id, 1L)
    bounds <- gsa_parameter_bounds(rt, regime = reg, include_dummy = TRUE)
    pnames <- bounds$name
    base_p <- scenario(rt, lg)
    des <- sobol_radial_design(
      n = base_n, d = length(pnames), skip = 0L, seed = stratum_seed
    )
    x_pool <- rbind(des$A, des$B)
    colnames(x_pool) <- pnames
    n_pool <- nrow(x_pool)

    eval_idx <- function(i) {
      mapped <- map_gsa_draw(x_pool[i, ], bounds, family = fam, base_p = base_p)
      p <- mapped$p
      cg <- mapped$c_gap_ratio
      st <- tryCatch(equilibria(p, grid = 801L), error = function(e) e)
      if (inherits(st, "error")) {
        return(c(status = -1, dshare = NA_real_, dc_tot = NA_real_,
                 dc_hrd = NA_real_, dc_stl = NA_real_))
      }
      if (length(st) != 1L) {
        return(c(status = length(st), dshare = NA_real_, dc_tot = NA_real_,
                 dc_hrd = NA_real_, dc_stl = NA_real_))
      }
      z <- st[[1L]]
      m0 <- market(0, p)
      l0 <- layer1_metrics_cgap(
        m0$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha, cg
      )
      leq <- layer1_metrics_cgap(
        z$s, z$h$risk, z$custom$risk, p$q, p$phi, p$alpha, cg
      )
      lh <- layer1_metrics_cgap(
        z$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha, cg
      )
      c(
        status = 1,
        dshare = 100 * (z$s - m0$s),
        dc_tot = 100 * (leq$es - l0$es),
        dc_hrd = 100 * (lh$es - l0$es),
        dc_stl = 100 * (leq$es - lh$es)
      )
    }

    res_mat <- do.call(
      rbind, gsa_dispatch(seq_len(n_pool), eval_idx, workers = workers)
    )
    n_err <- sum(res_mat[, "status"] == -1, na.rm = TRUE)
    stopifnot(n_err == 0L)
    ok <- res_mat[, "status"] == 1 & is.finite(res_mat[, "dc_tot"])
    frac_uniq <- sum(ok) / n_pool

    q_probs <- c(0.05, 0.25, 0.50, 0.75, 0.95)
    mk_q <- function(metric_name, v) {
      qs <- unname(stats::quantile(v, q_probs))
      data.frame(
        route = rt, lag = lg, family = fam, regime = reg,
        n_pool = n_pool, n_unique = sum(ok), frac_unique = frac_uniq,
        metric = metric_name,
        q05 = qs[1L], q25 = qs[2L], q50 = qs[3L], q75 = qs[4L], q95 = qs[5L],
        stringsAsFactors = FALSE
      )
    }
    sum_list[[length(sum_list) + 1L]] <- dplyr::bind_rows(
      mk_q("dshare_pp", res_mat[ok, "dshare"]),
      mk_q("dcvar95_total_pp", res_mat[ok, "dc_tot"]),
      mk_q("dcvar95_herding_pp", res_mat[ok, "dc_hrd"]),
      mk_q("dcvar95_staleness_pp", res_mat[ok, "dc_stl"])
    )

    bd <- borgonovo_delta(
      x_pool[ok, , drop = FALSE],
      res_mat[ok, "dc_tot"],
      boot = boot,
      seed = cell_rep_seed(stratum_seed, "b_dcvar_95", 1L)
    )
    bd$route <- rt
    bd$lag <- lg
    bd$family <- fam
    bd$regime <- reg
    bd$outcome <- "dcvar_95"
    bd$sample_scope <- "unique_subset"
    bd$frac_unique <- frac_uniq
    borg_list[[length(borg_list) + 1L]] <- bd[
      , c("route", "lag", "family", "regime", "outcome", "sample_scope",
          "frac_unique", "parameter", "delta", "delta_raw", "bias",
          "delta_lo", "delta_hi", "n", "partitions", "y_bins")
    ]
  }

  list(
    borgonovo = do.call(rbind, borg_list),
    summary = do.call(rbind, sum_list)
  )
}

#' Exact M/M/c//K finite-source waiting time via birth-death Markov chain
#'
#' @param k_sources Integer number of independent sources.
#' @param servers Integer number of parallel review channels `c`.
#' @param b_mean Mean service duration (years).
#' @param target_rho Target server utilisation (matched via throughput).
#' @return Named list with `wq_open`, `wq_finite`, `ratio_finite_to_open`,
#'   and `idle_rate`.
finite_source_mmc_wait <- function(k_sources, servers, b_mean, target_rho) {
  stopifnot(
    k_sources > servers, servers >= 1, b_mean > 0,
    target_rho > 0, target_rho < 1
  )
  lam_tot <- target_rho * servers / b_mean
  wq_open <- queue_wait(lam_tot / 2, lam_tot / 2, b_mean, b_mean, servers)$wait
  solve_gamma <- function(g) {
    lp <- numeric(k_sources + 1L)
    for (n in seq_len(k_sources)) {
      lp[n + 1L] <- lp[n] + log((k_sources - n + 1) * g) -
        log(min(n, servers) / b_mean)
    }
    pr <- exp(lp - max(lp))
    pr <- pr / sum(pr)
    n_vec <- 0:k_sources
    lq <- sum(pmax(0, n_vec - servers) * pr)
    thru <- sum((k_sources - n_vec) * g * pr)
    list(wq = lq / thru, thru = thru)
  }
  lo <- 1e-6
  hi <- lam_tot
  while (solve_gamma(hi)$thru < lam_tot && hi < 1e4) hi <- hi * 2
  g_star <- stats::uniroot(
    function(g) solve_gamma(g)$thru - lam_tot,
    c(lo, hi), tol = 1e-13
  )$root
  fin <- solve_gamma(g_star)
  list(
    wq_open = wq_open,
    wq_finite = fin$wq,
    ratio_finite_to_open = fin$wq / wq_open,
    idle_rate = g_star
  )
}

#' Reg. 2026/977 time-scale check, planner alpha grid, and finite-source check
#'
#' Evaluates shorter active change-review service times, planner
#' optimal share across `alpha in {0.90, 0.95, 0.99}`, and finite-source
#' `M/M/3//K` vs. open `M/M/3`).
#'
#' @return Named list with `timescale_2026_977`, `planner_alpha_grid`, and
#'   `finite_source_check`.
run_timescale_and_checks_experiment <- function() {
  ## 1. Reg. 2026/977 active-cap service scale (140 d ~ 0.38 yr) + 2x clock-stop
  ts_grid <- rbind(
    expand.grid(
      bh = c(0.25, 0.38), desk = c(12L, 18L, 22L, 26L),
      label = "active_cap", stringsAsFactors = FALSE
    ),
    data.frame(
      bh = 0.76, desk = 12L, label = "clock_stop_2x", stringsAsFactors = FALSE
    )
  )
  timescale_df <- purrr::pmap_dfr(ts_grid, function(bh, desk, label) {
    p <- scenario("B", "mean")
    p$bh <- bh
    p$bc <- bh * (1.0 / 0.6)
    p$desk <- as.integer(desk)
    fw_c <- freeze_wait(p, "C")
    fw_h80 <- freeze_wait(p, "H")
    a <- tryCatch(equilibrium_table(p), error = function(e) NULL)
    p$omega_h <- 0.70
    fw_h70 <- freeze_wait(p, "H")
    b <- tryCatch(equilibrium_table(p), error = function(e) NULL)
    if (is.null(a) || is.null(b)) {
      return(data.frame(
        label = label, bh = bh, bc = p$bc, desk = as.integer(desk),
        rho_80 = NA_real_, fw_c = fw_c, fw_h_80 = fw_h80,
        wait_80 = NA_real_, wait_70 = NA_real_, change_days = NA_real_,
        pair_regime = "Overload", stringsAsFactors = FALSE
      ))
    }
    reg80 <- classify_equilibrium_regime(
      a$wait, a$solver, a$frozen_h, a$frozen_c, fw_h80, fw_c
    )
    reg70 <- classify_equilibrium_regime(
      b$wait, b$solver, b$frozen_h, b$frozen_c, fw_h70, fw_c
    )
    data.frame(
      label = label, bh = bh, bc = p$bc, desk = as.integer(desk),
      rho_80 = a$rho, fw_c = fw_c, fw_h_80 = fw_h80,
      wait_80 = a$wait, wait_70 = b$wait,
      change_days = 365.25 * (b$wait - a$wait),
      pair_regime = classify_pair_regime(reg80, reg70),
      stringsAsFactors = FALSE
    )
  })

  ## 2. Social-planner optima across alpha in {0.90, 0.95, 0.99}
  thetas <- c(0, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.50, 1)
  alphas <- c(0.90, 0.95, 0.99)
  planner_rows <- list()
  for (rt in c("A", "B")) {
    s_grid <- (0:100) / 100
    eq_list <- lapply(s_grid, function(sv) {
      p <- scenario(rt, "mean")
      equilibrium_table(p, s = sv)
    })
    eq_df <- do.call(rbind, eq_list)
    for (al in alphas) {
      es_vec <- loss_limit(
        eq_df$share, eq_df$ph, eq_df$pc, 0.02, 0.50, al
      )$es
      for (th in thetas) {
        risk <- (1 - th) * eq_df$mean_loss + th * es_vec
        idx <- which.min(risk)
        planner_rows[[length(planner_rows) + 1L]] <- data.frame(
          route = rt, alpha = al, theta = th,
          grid_share = eq_df$share[idx],
          min_risk = risk[idx],
          at_zero = risk[1L],
          at_one = risk[length(risk)],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  planner_alpha_df <- do.call(rbind, planner_rows)

  ## 3. Finite-source M/M/3//K vs. open M/M/3 check
  ks <- c(12L, 24L, 60L, 120L, 240L)
  fs_df <- purrr::map_dfr(ks, function(k) {
    res <- finite_source_mmc_wait(k, servers = 3L, b_mean = 0.80, target_rho = 0.75)
    data.frame(
      k_sources = as.integer(k),
      servers = 3L,
      b_mean = 0.80,
      target_rho = 0.75,
      wq_open = res$wq_open,
      wq_finite = res$wq_finite,
      ratio_finite_to_open = res$ratio_finite_to_open,
      idle_rate = res$idle_rate,
      stringsAsFactors = FALSE
    )
  })

  list(
    timescale_2026_977 = timescale_df,
    planner_alpha_grid = planner_alpha_df,
    finite_source_check = fs_df
  )
}

## ---------------------------------------------------------------------------
## Multi-standard diversification, extended GSA, clock-stops, transient DES, and EVPPI
## Appended below existing functions so earlier targets remain unaffected.
## ---------------------------------------------------------------------------

#' Multi-standard diversification grid across tail levels alpha
#'
#' Evaluates `loss_multi_standard()` at fixed adoption share `s = 0.60` across
#' `alpha in {0.90, 0.95, 0.99}`, `M in {1, 2, 4, 8}`, and pairwise trigger
#' correlation `rho_z in {0, 0.25, 0.50, 1.00}`, recording exact trigger-mass
#' diagnostics relative to the tail window `1 - alpha`.
#'
#' @param a Layer 1 illustration parameter list (defaults to `illustration`).
#' @param s Adoption share (default `0.60`).
#' @param alphas Numeric vector of CVaR confidence levels.
#' @param m_vals Integer vector of parallel standard counts.
#' @param rho_vals Numeric vector of pairwise trigger correlations.
#' @return Data frame with CVaR, variance, trigger probabilities, and % change
#'   relative to `M = 1` at the same `alpha`.
run_multi_standard_alpha_grid <- function(a = illustration,
                                          s = 0.60,
                                          alphas = c(0.90, 0.95, 0.99),
                                          m_vals = c(1L, 2L, 4L, 8L),
                                          rho_vals = c(0, 0.25, 0.50, 1.00)) {
  grid <- expand.grid(
    alpha = alphas,
    m_standards = as.integer(m_vals),
    rho_z = rho_vals,
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    al <- grid$alpha[i]
    m <- grid$m_standards[i]
    rz <- grid$rho_z[i]
    res <- loss_multi_standard(s, a$ph, a$pc, a$q, a$phi, al, m, rz)
    res$alpha <- al
    res$tail_window <- 1 - al
    res$p_any_trigger <- (1 - rz) * (1 - (1 - a$q)^m) + rz * a$q
    res$p_all_trigger <- (1 - rz) * (a$q^m) + rz * a$q
    res$common_shock_mass <- rz * a$q
    res
  })
  out <- do.call(rbind, rows)
  m1_es <- out$es[out$m_standards == 1L & out$rho_z == 0]
  names(m1_es) <- as.character(out$alpha[out$m_standards == 1L & out$rho_z == 0])
  out$es_m1 <- unname(m1_es[as.character(out$alpha)])
  out$pct_cvar_change_vs_m1 <- 100 * (out$es - out$es_m1) / out$es_m1
  out <- out[order(out$alpha, out$rho_z, out$m_standards), ]
  rownames(out) <- NULL
  out[, c("alpha", "tail_window", "rho_z", "m_standards", "variance_factor",
          "p_any_trigger", "p_all_trigger", "common_shock_mass",
          "mean_loss", "variance", "es", "pct_cvar_change_vs_m1")]
}

#' Extended desk-scale GSA varying channels c, clientele N_d/c, and xi_mu
#'
#' Samples discrete review channels `c in {1, 2, 3, 5}`, clientele per channel
#' `N_d / c in [2.5, 5.5]`, and mean adaptation cost `xi_mu in [20, 200]` EUR k/yr
#' alongside all baseline Scenario A/B parameters and a dummy control.
#' Reports both unconditioned herding/staleness quantiles and (for Scenario A)
#' prevalence conditioned on busy, contested frictionless desks (`s0 < 0.65`
#' and `rho0 > 0.50`).
#'
#' @param base_n Base Sobol sample size per half (`2 * base_n` draws per stratum).
#' @param workers Parallel worker count.
#' @param boot Bootstrap replications for Borgonovo CIs.
#' @param seed Master RNG seed.
#' @return Named list with `summary` and `borgonovo` data frames.
run_extended_desk_gsa_experiment <- function(base_n = 1024L,
                                             workers = 1L,
                                             boot = 100L,
                                             seed = 20261224L) {
  strata <- expand.grid(
    route = c("A", "B"),
    family = c("uniform", "concentrated"),
    stringsAsFactors = FALSE
  )
  c_vals <- c(1L, 2L, 3L, 5L)
  n_draws <- as.integer(2L * base_n)
  sum_rows <- list()
  borg_rows <- list()

  for (k in seq_len(nrow(strata))) {
    rt <- strata$route[k]
    fam <- strata$family[k]
    sid <- paste("ext", rt, fam, sep = "|")
    s_seed <- cell_rep_seed(seed, sid, 1L)
    bounds <- gsa_parameter_bounds(rt, regime = "standard", include_dummy = TRUE)
    base_names <- bounds$name
    ext_names <- c(base_names, "xi_mean", "nd_per_c", "c_idx")
    u_mat <- sobol_matrix(n_draws, length(ext_names), skip = 0L, seed = s_seed)
    colnames(u_mat) <- ext_names
    base_p <- scenario(rt, "mean")

    eval_one <- function(i) {
      m <- map_gsa_draw(u_mat[i, base_names], bounds, family = fam, base_p = base_p)
      p <- m$p
      cg <- m$c_gap_ratio
      t_xi <- if (fam == "concentrated") stats::qbeta(u_mat[i, "xi_mean"], 2, 2) else u_mat[i, "xi_mean"]
      t_nd <- if (fam == "concentrated") stats::qbeta(u_mat[i, "nd_per_c"], 2, 2) else u_mat[i, "nd_per_c"]
      p$xi_mean <- 20 + t_xi * (200 - 20)
      cv <- c_vals[min(4L, as.integer(floor(u_mat[i, "c_idx"] * 4)) + 1L)]
      p$servers <- cv
      p$desk <- max(cv + 1L, as.integer(round(cv * (2.5 + t_nd * 3.0))))

      m0 <- market(0, p)
      lam_h0 <- m0$s * p$desk * (p$eta_h * p$renewal + m0$h$reviewed)
      lam_c0 <- (1 - m0$s) * p$desk * (p$eta_c * p$renewal + m0$custom$reviewed)
      rho0 <- (lam_h0 * p$bh + lam_c0 * p$bc) / p$servers

      st <- tryCatch(equilibria(p, grid = 801L), error = function(e) e)
      if (inherits(st, "error")) {
        return(c(status = -1, s0 = m0$s, rho0 = rho0, wait = NA_real_,
                 dshare = NA_real_, dc_tot = NA_real_, dc_hrd = NA_real_,
                 dc_stl = NA_real_))
      }
      if (length(st) != 1L) {
        return(c(status = length(st), s0 = m0$s, rho0 = rho0, wait = NA_real_,
                 dshare = NA_real_, dc_tot = NA_real_, dc_hrd = NA_real_,
                 dc_stl = NA_real_))
      }
      z <- st[[1L]]
      l0 <- layer1_metrics_cgap(m0$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha, cg)
      leq <- layer1_metrics_cgap(z$s, z$h$risk, z$custom$risk, p$q, p$phi, p$alpha, cg)
      lh <- layer1_metrics_cgap(z$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha, cg)
      c(
        status = 1,
        s0 = m0$s,
        rho0 = rho0,
        wait = z$W,
        dshare = 100 * (z$s - m0$s),
        dc_tot = 100 * (leq$es - l0$es),
        dc_hrd = 100 * (lh$es - l0$es),
        dc_stl = 100 * (leq$es - lh$es)
      )
    }

    mat <- do.call(rbind, gsa_dispatch(seq_len(n_draws), eval_one, workers = workers))
    stopifnot(sum(mat[, "status"] == -1, na.rm = TRUE) == 0L)
    ok <- mat[, "status"] == 1 & is.finite(mat[, "dc_tot"])
    frac_uniq <- mean(ok)
    frac_ov <- mean(mat[, "status"] == 0, na.rm = TRUE)

    mk_sum <- function(subset_label, idx) {
      q_ds <- unname(stats::quantile(mat[idx, "dshare"], c(0.25, 0.50, 0.75, 0.90, 0.95)))
      q_tot <- unname(stats::quantile(mat[idx, "dc_tot"], c(0.25, 0.50, 0.75, 0.90, 0.95)))
      q_hrd <- unname(stats::quantile(mat[idx, "dc_hrd"], c(0.25, 0.50, 0.75, 0.90, 0.95)))
      q_stl <- unname(stats::quantile(mat[idx, "dc_stl"], c(0.25, 0.50, 0.75, 0.90, 0.95)))
      data.frame(
        route = rt, family = fam, subset = subset_label,
        n_draws = n_draws, n_subset = sum(idx),
        frac_subset_of_unique = sum(idx) / sum(ok),
        frac_unique = frac_uniq, frac_overload = frac_ov,
        dshare_q50 = q_ds[2L], dshare_q95 = q_ds[5L],
        frac_dshare_ge_10pp = mean(mat[idx, "dshare"] >= 10),
        dc_tot_q50 = q_tot[2L], dc_tot_q95 = q_tot[5L],
        dc_hrd_q50 = q_hrd[2L], dc_hrd_q75 = q_hrd[3L], dc_hrd_q90 = q_hrd[4L], dc_hrd_q95 = q_hrd[5L],
        frac_herding_ge_0_5pp = mean(mat[idx, "dc_hrd"] >= 0.5),
        frac_herding_ge_1pp = mean(mat[idx, "dc_hrd"] >= 1.0),
        dc_stl_q50 = q_stl[2L], dc_stl_q95 = q_stl[5L],
        stringsAsFactors = FALSE
      )
    }

    sum_rows[[length(sum_rows) + 1L]] <- mk_sum("all_unique", ok)
    if (rt == "A") {
      busy <- ok & mat[, "s0"] < 0.65 & mat[, "rho0"] > 0.50
      if (sum(busy) >= 20L) {
        sum_rows[[length(sum_rows) + 1L]] <- mk_sum("busy_contested", busy)
      }
    }

    outcomes <- if (rt == "A") c("dc_hrd", "wait") else c("wait", "dc_tot")
    for (oc in outcomes) {
      bd <- borgonovo_delta(
        u_mat[ok, , drop = FALSE],
        mat[ok, oc],
        boot = boot,
        seed = cell_rep_seed(s_seed, paste0("eb_", oc), 1L)
      )
      bd$route <- rt
      bd$family <- fam
      bd$outcome <- oc
      borg_rows[[length(borg_rows) + 1L]] <- bd[
        , c("route", "family", "outcome", "parameter", "delta", "delta_lo", "delta_hi", "n")
      ]
    }
  }

  list(
    summary = do.call(rbind, sum_rows),
    borgonovo = do.call(rbind, borg_rows)
  )
}

#' Off-server clock-stop check, reverse-order decomposition, and subgroup loss
#'
#' @param a Layer 1 illustration parameter list (defaults to `illustration`).
#' @return Named list with `clockstop`, `decomposition`, and `subgroup` data frames.
run_clockstop_and_subgroup_checks <- function(a = illustration) {
  ## (a) Off-server manufacturer clock-stops vs on-server reviewer rework
  solve_offserver <- function(p, stop_mult = 0, hold_on_stop = FALSE) {
    lh_stop <- stop_mult * p$bh
    lc_stop <- stop_mult * p$bc
    pol <- function(W, path) {
      pp <- path_parameters(p, path)
      l_stop <- if (path == "H") lh_stop else lc_stop
      f <- exp(-p$delta * pp$omega * (W + pp$b + l_stop))
      cost <- pp$k + p$v * pp$omega * (W + if (hold_on_stop) l_stop else 0)
      r <- p$delta * cost / (pp$D * pp$delta_p * f)
      x <- stats::qgamma(pmin(r, 1), shape = 2)
      rate <- p$delta / x
      rev <- if (pp$omega == 0) 0 else pp$omega * rate
      zeta <- ifelse(is.infinite(x), 0, (-expm1(-x)) / x)
      risk <- p$pmax - pp$delta_p * f * zeta
      j_val <- pp$D * risk + ifelse(is.infinite(x), 0, p$delta * cost / x) + pp$extra
      list(r = r, frozen = (r >= 1), rate = rate, rev = rev, risk = risk, J = j_val)
    }
    phi_map <- function(W) {
      uh <- pol(W, "H")
      uc <- pol(W, "C")
      vh <- uh$J + p$amort * (p$psi * p$eta_h * (W + p$bh + lh_stop))
      vc <- uc$J + p$amort * (p$initial_gap + p$psi * p$eta_c * (W + p$bc + lc_stop))
      s <- stats::pnorm(vc - vh, mean = p$xi_mean, sd = p$xi_sd)
      lam_h <- s * p$desk * (p$eta_h * p$renewal + uh$rev)
      lam_c <- (1 - s) * p$desk * (p$eta_c * p$renewal + uc$rev)
      qw <- queue_wait(lam_h, lam_c, p$bh, p$bc, p$servers)
      list(w_imp = qw$wait, rho = qw$rho, s = s, uh = uh, uc = uc)
    }
    grid <- seq(0, 5, length.out = 601L)
    vals <- vapply(grid, function(w) {
      out <- tryCatch(phi_map(w), error = function(e) NULL)
      if (is.null(out) || !is.finite(out$w_imp)) NA_real_ else (out$w_imp - w)
    }, numeric(1))
    ok <- which(is.finite(vals))
    idx <- which(vals[ok[-length(ok)]] * vals[ok[-1L]] <= 0)[1L]
    w_star <- stats::uniroot(
      function(w) phi_map(w)$w_imp - w,
      c(grid[ok[idx]], grid[ok[idx + 1L]]), tol = 1e-11
    )$root
    res <- phi_map(w_star)
    list(wait = w_star, rho = res$rho, share = res$s,
         rate_h = res$uh$rate, rate_c = res$uc$rate,
         frozen_h = res$uh$frozen, frozen_c = res$uc$frozen)
  }

  p_act <- scenario("B", "mean")
  p_act$bh <- 0.38
  p_act$bc <- 0.38 * (1.0 / 0.6)
  p_act$desk <- 12L

  p_on <- p_act
  p_on$bh <- 0.76
  p_on$bc <- 0.76 * (1.0 / 0.6)

  specs <- list(
    list(spec = "active_cap_only", p = p_act, stop_mult = 0, hold = FALSE),
    list(spec = "offserver_stop_no_hold", p = p_act, stop_mult = 1, hold = FALSE),
    list(spec = "offserver_stop_with_hold", p = p_act, stop_mult = 1, hold = TRUE),
    list(spec = "onserver_rework_2x", p = p_on, stop_mult = 0, hold = FALSE)
  )
  clockstop_df <- do.call(rbind, lapply(specs, function(sp) {
    p80 <- sp$p
    p70 <- sp$p
    p70$omega_h <- 0.70
    r80 <- solve_offserver(p80, sp$stop_mult, sp$hold)
    r70 <- solve_offserver(p70, sp$stop_mult, sp$hold)
    data.frame(
      spec = sp$spec,
      bh_server = p80$bh,
      bc_server = p80$bc,
      stop_mult = sp$stop_mult,
      hold_on_stop = sp$hold,
      rho_80 = r80$rho,
      share_80 = r80$share,
      wait_80 = r80$wait,
      wait_70 = r70$wait,
      change_days = 365.25 * (r70$wait - r80$wait),
      rate_h_80 = r80$rate_h,
      rate_c_80 = r80$rate_c,
      frozen_h_80 = r80$frozen_h,
      frozen_c_80 = r80$frozen_c,
      stringsAsFactors = FALSE
    )
  }))

  ## (b) Reverse-order and Shapley decomposition check
  cs <- run_coupling_shock_experiment()
  sub <- cs[cs$status == "unique" & cs$shock_type == "arrival_sweep" &
              cs$renewal %in% c(0.15, 0.25, 0.30), ]
  decomp_df <- do.call(rbind, lapply(seq_len(nrow(sub)), function(i) {
    r <- sub[i, ]
    l0 <- loss_limit(r$share_w0, r$ph_w0, r$pc_w0, 0.02, 0.50, 0.95)$es
    leq <- loss_limit(r$share, r$ph, r$pc, 0.02, 0.50, 0.95)$es
    l_s_first <- loss_limit(r$share, r$ph_w0, r$pc_w0, 0.02, 0.50, 0.95)$es
    l_p_first <- loss_limit(r$share_w0, r$ph, r$pc, 0.02, 0.50, 0.95)$es
    hrd1 <- 100 * (l_s_first - l0)
    stl1 <- 100 * (leq - l_s_first)
    stl2 <- 100 * (l_p_first - l0)
    hrd2 <- 100 * (leq - l_p_first)
    data.frame(
      setting = r$setting,
      renewal = r$renewal,
      dcvar95_total_pp = 100 * (leq - l0),
      ord1_herding_pp = hrd1,
      ord1_staleness_pp = stl1,
      ord2_herding_pp = hrd2,
      ord2_staleness_pp = stl2,
      shapley_herding_pp = 0.5 * (hrd1 + hrd2),
      shapley_staleness_pp = 0.5 * (stl1 + stl2),
      stringsAsFactors = FALSE
    )
  }))

  ## (c) Subgroup-conditional Layer 1 loss preserving population phi_0 = 0.50
  pi_sub <- 0.20
  phi_sub <- 0.85
  phi_maj <- (a$phi - pi_sub * phi_sub) / (1 - pi_sub)
  stopifnot(abs(pi_sub * phi_sub + (1 - pi_sub) * phi_maj - a$phi) < 1e-12)
  grps <- data.frame(
    group = c("population_mean", "exposed_subgroup", "majority_subgroup"),
    pop_share = c(1.0, pi_sub, 1 - pi_sub),
    phi_eff = c(a$phi, phi_sub, phi_maj),
    stringsAsFactors = FALSE
  )
  sg_rows <- list()
  for (g_i in seq_len(nrow(grps))) {
    ph_e <- grps$phi_eff[g_i]
    for (al in c(0.90, 0.95)) {
      l0 <- loss_limit(0, a$ph, a$pc, a$q, ph_e, al)
      l1 <- loss_limit(1, a$ph, a$pc, a$q, ph_e, al)
      cs_g <- common_exposure_slope(a$ph, a$pc, a$q, ph_e, al, 0)
      sg_rows[[length(sg_rows) + 1L]] <- data.frame(
        group = grps$group[g_i],
        pop_share = grps$pop_share[g_i],
        phi_eff = ph_e,
        alpha = al,
        mean_s0 = l0$mean_loss,
        mean_s1 = l1$mean_loss,
        cvar_s0 = l0$es,
        cvar_s1 = l1$es,
        cvar_diff_pp = 100 * (l1$es - l0$es),
        dc_dh_zero_slope_pct = 100 * cs_g$relative_threshold,
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    clockstop = clockstop_df,
    decomposition = decomp_df,
    subgroup = do.call(rbind, sg_rows)
  )
}

#' Bounding transient step-surge DES trajectories
#'
#' Reuses the FCFS multi-server kernel (zero C++ modifications) to bound
#' queue relaxation after a sustained arrival step (`Scenario B`: 0.15 -> 0.25;
#' `Contested Scenario A`: 0.15 -> 0.30). Compares anticipatory equilibrium
#' updating against inertial pre-surge updating (`rho_inertia > 1`).
#'
#' @param reps Independent Monte Carlo replications per scenario.
#' @param warmup_yr Pre-step warm-up horizon in years.
#' @param horizon_yr Post-step observation horizon in years.
#' @param seed Deterministic RNG seed.
#' @return Named list with `windows` and `summary` data frames.
run_transient_surge_experiment <- function(reps = 1500L,
                                           warmup_yr = 35.0,
                                           horizon_yr = 10.0,
                                           seed = 20261224L) {
  waits_fn <- if (exists("fcfs_waits_cpp", mode = "function")) {
    fcfs_waits_cpp
  } else {
    fcfs_waits_r
  }
  bins_t <- c(0.5, 1.0, 2.0, 3.0, 5.0, 10.0)

  desk_arrivals <- function(p, eq) {
    lh <- eq$s * p$desk * (p$eta_h * p$renewal + eq$h$reviewed)
    lc <- (1 - eq$s) * p$desk * (p$eta_c * p$renewal + eq$custom$reviewed)
    list(lam = lh + lc, mix_h = lh / (lh + lc),
         rho = (lh * p$bh + lc * p$bc) / p$servers)
  }

  sim_case <- function(name, p_pre, p_post, mode, case_seed) {
    e_pre <- equilibria(p_pre)[[1L]]
    e_post <- equilibria(p_post)[[1L]]
    a_pre <- desk_arrivals(p_pre, e_pre)
    if (mode == "anticipatory") {
      a_post <- desk_arrivals(p_post, e_post)
    } else {
      ## Firms keep pre-surge (s, lambda) while mandatory arrivals jump.
      lh <- e_pre$s * p_post$desk * (p_post$eta_h * p_post$renewal + e_pre$h$reviewed)
      lc <- (1 - e_pre$s) * p_post$desk * (p_post$eta_c * p_post$renewal + e_pre$custom$reviewed)
      a_post <- list(lam = lh + lc, mix_h = lh / (lh + lc),
                     rho = (lh * p_post$bh + lc * p_post$bc) / p_post$servers)
    }

    res <- withr::with_seed(
      as.integer(case_seed),
      {
        ## Long stationary DES benchmarks (80,000 jobs after 10,000 burn-in)
        n_st <- 80000L
        ia1 <- stats::rexp(n_st, a_pre$lam)
        sv1 <- stats::rexp(n_st, ifelse(stats::runif(n_st) < a_pre$mix_h, 1 / p_pre$bh, 1 / p_pre$bc))
        des_pre <- mean(waits_fn(cumsum(ia1), sv1, p_pre$servers)[10001L:n_st])
        des_post <- NA_real_
        if (a_post$rho < 1) {
          ia2 <- stats::rexp(n_st, a_post$lam)
          sv2 <- stats::rexp(n_st, ifelse(stats::runif(n_st) < a_post$mix_h, 1 / p_post$bh, 1 / p_post$bc))
          des_post <- mean(waits_fn(cumsum(ia2), sv2, p_post$servers)[10001L:n_st])
        }

        wb <- matrix(0, nrow = reps, ncol = length(bins_t))
        cb <- matrix(0, nrow = reps, ncol = length(bins_t))
        for (rp in seq_len(reps)) {
          n1 <- stats::rpois(1L, a_pre$lam * warmup_yr)
          n2 <- stats::rpois(1L, a_post$lam * horizon_yr)
          a1 <- sort(stats::runif(n1, 0, warmup_yr))
          a2 <- sort(stats::runif(n2, warmup_yr, warmup_yr + horizon_yr))
          arr <- c(a1, a2)
          ih <- c(stats::runif(n1) < a_pre$mix_h, stats::runif(n2) < a_post$mix_h)
          srv <- stats::rexp(n1 + n2, ifelse(ih, 1 / p_pre$bh, 1 / p_pre$bc))
          w <- waits_fn(arr, srv, p_pre$servers)[(n1 + 1L):(n1 + n2)]
          tr <- a2 - warmup_yr
          for (bi in seq_along(bins_t)) {
            lo <- if (bi == 1L) 0 else bins_t[bi - 1L]
            sel <- tr > lo & tr <= bins_t[bi]
            if (any(sel)) {
              wb[rp, bi] <- sum(w[sel])
              cb[rp, bi] <- sum(sel)
            }
          }
        }
        mw <- colSums(wb) / colSums(cb)
        list(mw = mw, des_pre = des_pre, des_post = des_post)
      },
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )

    pct_shift <- if (is.finite(res$des_post)) {
      100 * (res$mw - res$des_pre) / (res$des_post - res$des_pre)
    } else {
      rep(NA_real_, length(bins_t))
    }
    list(
      windows = data.frame(
        case = name, mode = mode,
        rho_pre = a_pre$rho, rho_post = a_post$rho,
        window_end_yr = bins_t,
        mean_wait_yr = res$mw,
        des_pre_yr = res$des_pre,
        des_post_yr = res$des_post,
        ac_pre_yr = e_pre$W,
        ac_post_yr = e_post$W,
        pct_of_stationary_shift = pct_shift,
        stringsAsFactors = FALSE
      ),
      summary = data.frame(
        case = name, mode = mode,
        rho_pre = a_pre$rho, rho_post = a_post$rho,
        ac_pre_yr = e_pre$W, ac_post_yr = e_post$W,
        des_pre_yr = res$des_pre, des_post_yr = res$des_post,
        wait_yr2 = res$mw[bins_t == 2.0],
        wait_yr5 = res$mw[bins_t == 5.0],
        wait_yr10 = res$mw[bins_t == 10.0],
        stringsAsFactors = FALSE
      )
    )
  }

  pb1 <- scenario("B", "mean"); pb1$renewal <- 0.15
  pb2 <- pb1; pb2$renewal <- 0.25
  pa1 <- scenario("A", "mean"); pa1$xi_mean <- 120; pa1$desk <- 18L; pa1$renewal <- 0.15
  pa2 <- pa1; pa2$renewal <- 0.30

  out1 <- sim_case("B_shared_0.15_to_0.25", pb1, pb2, "anticipatory", seed + 1L)
  out2 <- sim_case("B_shared_0.15_to_0.25", pb1, pb2, "inertial_unfrozen", seed + 2L)
  out3 <- sim_case("A_contested_0.15_to_0.30", pa1, pa2, "anticipatory", seed + 3L)

  list(
    windows = dplyr::bind_rows(out1$windows, out2$windows, out3$windows),
    summary = dplyr::bind_rows(out1$summary, out2$summary, out3$summary)
  )
}

#' Single-loop binned EVPPI for two zero-new-parameter policy choices
#'
#' Reuses the exact pooled `(A, B)` Sobol design from `run_coupling_gsa_experiment()`
#' across all three prior families (`uniform`, `concentrated`, `log_uniform`)
#' in Scenario B (`mean` delay), estimating permutation-debiased partial EVPI
#' (following the given-data PSA framework of Strong, Oakley & Brennan 2014)
#' for: (1) bright-line PCCP exemption (`omega_H = 0`) vs. status-quo review
#' (`omega_H` in `[0.20, 0.80]`) minimising equilibrium `CVaR_0.95`; and
#' (2) desk-capacity relief eliminating congestion tail shift `dcvar95_pp` at
#' benchmark cost `tau = median(dcvar95_pp)`.
#'
#' @param base_n Base Sobol sample size per half (`2 * base_n` pooled draws).
#' @param workers Parallel worker count.
#' @param bins Number of equal-frequency quantile bins along each parameter.
#' @param perm Permutation count for zero-bias subtraction.
#' @param seed Master RNG seed matching `run_gsa_stratum()`.
#' @return Named list with `evppi` and `overview` data frames.
run_evppi_decision_experiment <- function(base_n = default_gsa_base_n(),
                                          workers = 1L,
                                          bins = 16L,
                                          perm = 40L,
                                          seed = 20261221L) {
  families <- c("uniform", "concentrated", "log_uniform")
  base_n <- as.integer(base_n)
  bounds <- gsa_parameter_bounds("B", regime = "standard", include_dummy = TRUE)
  pnames <- bounds$name
  base_p <- scenario("B", "mean")

  calc_evppi <- function(x_mat, loss_mat, decision_seed) {
    prior_min <- min(colMeans(loss_mat))
    evpi <- prior_min - mean(do.call(pmin, as.data.frame(loss_mat)))
    d <- ncol(x_mat)
    n <- nrow(x_mat)
    raw_g <- numeric(d)
    bias_g <- numeric(d)
    withr::with_seed(
      as.integer(decision_seed),
      {
        for (j in seq_len(d)) {
          b <- quantile_bins(x_mat[, j], bins)
          k_max <- max(b)
          ep <- sum(vapply(seq_len(k_max), function(k) {
            idx <- which(b == k)
            (length(idx) / n) * min(colMeans(loss_mat[idx, , drop = FALSE]))
          }, numeric(1)))
          raw_g[j] <- prior_min - ep
          if (k_max > 1L && perm > 0L) {
            null_v <- numeric(perm)
            for (pm in seq_len(perm)) {
              bp <- b[sample.int(n)]
              ep_n <- sum(vapply(seq_len(k_max), function(k) {
                idx <- which(bp == k)
                (length(idx) / n) * min(colMeans(loss_mat[idx, , drop = FALSE]))
              }, numeric(1)))
              null_v[pm] <- prior_min - ep_n
            }
            bias_g[j] <- mean(null_v)
          }
        }
      },
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
    evppi <- pmax(0, raw_g - bias_g)
    list(evpi = evpi, evppi = evppi,
         rel_pct = if (evpi > 0) 100 * evppi / evpi else rep(0, d))
  }

  evppi_rows <- list()
  ov_rows <- list()

  for (fam in families) {
    sid <- paste("B", "mean", fam, "standard", sep = "|")
    s_seed <- cell_rep_seed(seed, sid, 1L)
    des <- sobol_radial_design(n = base_n, d = length(pnames), skip = 0L, seed = s_seed)
    x_pool <- rbind(des$A, des$B)
    colnames(x_pool) <- pnames
    n_pool <- nrow(x_pool)

    eval_idx <- function(i) {
      m <- map_gsa_draw(x_pool[i, ], bounds, family = fam, base_p = base_p)
      p <- m$p
      cg <- m$c_gap_ratio
      p0 <- p
      p0$omega_h <- 0
      s1 <- tryCatch(equilibria(p, grid = 801L), error = function(e) list())
      s0 <- tryCatch(equilibria(p0, grid = 801L), error = function(e) list())
      if (length(s1) != 1L || length(s0) != 1L) {
        return(c(ok = 0, l_sq = NA_real_, l_pccp = NA_real_, dc_pp = NA_real_))
      }
      z1 <- s1[[1L]]
      z0 <- s0[[1L]]
      m0 <- market(0, p)
      l_sq <- 100 * layer1_metrics_cgap(z1$s, z1$h$risk, z1$custom$risk, p$q, p$phi, p$alpha, cg)$es
      l_pccp <- 100 * layer1_metrics_cgap(z0$s, z0$h$risk, z0$custom$risk, p$q, p$phi, p$alpha, cg)$es
      l_w0 <- 100 * layer1_metrics_cgap(m0$s, m0$h$risk, m0$custom$risk, p$q, p$phi, p$alpha, cg)$es
      c(ok = 1, l_sq = l_sq, l_pccp = l_pccp, dc_pp = l_sq - l_w0)
    }

    mat <- do.call(rbind, gsa_dispatch(seq_len(n_pool), eval_idx, workers = workers))
    ok <- mat[, "ok"] == 1 & is.finite(mat[, "l_sq"]) & is.finite(mat[, "l_pccp"])
    x_ok <- x_pool[ok, , drop = FALSE]

    ## Decision 1: Bright-line PCCP (omega_H = 0) vs status quo minimising CVaR_0.95
    l1_mat <- cbind(sq = mat[ok, "l_sq"], pccp = mat[ok, "l_pccp"])
    ev1 <- calc_evppi(x_ok, l1_mat, cell_rep_seed(s_seed, "evppi_pccp", 1L))
    pccp_win_pct <- 100 * mean(l1_mat[, "pccp"] < l1_mat[, "sq"])
    ov_rows[[length(ov_rows) + 1L]] <- data.frame(
      decision = "pccp_exemption", family = fam, n = sum(ok),
      evpi_pp = ev1$evpi, threshold_pp = NA_real_,
      action_win_pct = pccp_win_pct,
      stringsAsFactors = FALSE
    )
    evppi_rows[[length(evppi_rows) + 1L]] <- data.frame(
      decision = "pccp_exemption", family = fam, parameter = pnames,
      evpi_pp = ev1$evpi, evppi_pp = ev1$evppi, evppi_pct = ev1$rel_pct,
      n = sum(ok), stringsAsFactors = FALSE
    )

    ## Decision 2: Capacity relief vs status quo at tau = median(dcvar95_pp)
    dc_ok <- mat[ok, "dc_pp"]
    tau <- stats::median(dc_ok)
    l2_mat <- cbind(no_expand = dc_ok, expand = rep(tau, length(dc_ok)))
    ev2 <- calc_evppi(x_ok, l2_mat, cell_rep_seed(s_seed, "evppi_cap", 1L))
    ov_rows[[length(ov_rows) + 1L]] <- data.frame(
      decision = "capacity_relief", family = fam, n = sum(ok),
      evpi_pp = ev2$evpi, threshold_pp = tau,
      action_win_pct = 100 * mean(dc_ok > tau),
      stringsAsFactors = FALSE
    )
    evppi_rows[[length(evppi_rows) + 1L]] <- data.frame(
      decision = "capacity_relief", family = fam, parameter = pnames,
      evpi_pp = ev2$evpi, evppi_pp = ev2$evppi, evppi_pct = ev2$rel_pct,
      n = sum(ok), stringsAsFactors = FALSE
    )
  }

  list(
    evppi = do.call(rbind, evppi_rows),
    overview = do.call(rbind, ov_rows)
  )
}

#' Decompose positive GSA CVaR_0.95 slopes into true mean-tail inversion vs.
#' congestion-induced mean-and-tail dominance reversal
#'
#' Reuses the exact pooled `(A, B)` Sobol design and seed (`20261221L`) across
#' all 10 GSA strata from `gsa_design_strata()` without modifying `R/gsa.R` or
#' invalidating cached `gsa_stratum_result` branches. Separates draws with
#' `d CVaR_0.95 / d s > 0` into:
#' - true Proposition 1 mean-tail inversion (`m_H < m_C` and `es_slope > 0`);
#' - congestion-induced mean-and-tail dominance reversal (`m_H >= m_C` and
#'   `es_slope > 0`, plus routine normal-year reversal `p_bar_H* > p_bar_C*`).
#'
#' @param base_n Base Sobol sample size per half (`2 * base_n` pooled draws).
#' @param workers Parallel worker count.
#' @param seed Master RNG seed matching `run_gsa_stratum()`.
#' @return Data frame with 10 rows (one per GSA stratum) reporting all-draw and
#'   unique-equilibrium proportions.
run_gsa_inversion_split_experiment <- function(base_n = default_gsa_base_n(),
                                               workers = 1L,
                                               seed = 20261221L) {
  strata <- gsa_design_strata()
  base_n <- as.integer(base_n)

  rows <- lapply(seq_len(nrow(strata)), function(k) {
    rt <- strata$route[k]
    lg <- strata$lag[k]
    fam <- strata$family[k]
    reg <- strata$regime[k]
    sid <- paste(rt, lg, fam, reg, sep = "|")
    s_seed <- cell_rep_seed(seed, sid, 1L)
    bounds <- gsa_parameter_bounds(rt, regime = reg, include_dummy = TRUE)
    pnames <- bounds$name
    base_p <- scenario(rt, lg)
    des <- sobol_radial_design(
      n = base_n, d = length(pnames), skip = 0L, seed = s_seed
    )
    x_pool <- rbind(des$A, des$B)
    n_pool <- nrow(x_pool)

    eval_idx <- function(i) {
      mapped <- map_gsa_draw(x_pool[i, ], bounds, family = fam, base_p = base_p)
      p <- mapped$p
      cg <- mapped$c_gap_ratio
      st <- tryCatch(equilibria(p, grid = 801L), error = function(e) e)
      if (inherits(st, "error")) {
        return(c(
          status = -1, es_pos = NA_real_,
          mh_lt_mc = NA_real_, mh_ge_mc = NA_real_, ph_gt_pc = NA_real_
        ))
      }
      if (length(st) == 0L) {
        return(c(
          status = 0, es_pos = 0,
          mh_lt_mc = 0, mh_ge_mc = 0, ph_gt_pc = 0
        ))
      }
      waits <- vapply(st, `[[`, numeric(1), "W")
      z <- st[[which.min(waits)]]
      ph <- z$h$risk
      pc <- z$custom$risk
      mh <- ph + p$q * (1 - ph) * p$phi
      mc <- pc
      l1 <- layer1_metrics_cgap(z$s, ph, pc, p$q, p$phi, p$alpha, cg)
      c(
        status = if (length(st) == 1L) 1 else 2,
        es_pos = l1$es_slope_positive,
        mh_lt_mc = as.numeric(mh < mc),
        mh_ge_mc = as.numeric(mh >= mc),
        ph_gt_pc = as.numeric(ph > pc)
      )
    }

    mat <- do.call(
      rbind, gsa_dispatch(seq_len(n_pool), eval_idx, workers = workers)
    )
    n_err <- sum(mat[, "status"] == -1, na.rm = TRUE)
    stopifnot(n_err == 0L)

    is_uniq <- mat[, "status"] == 1
    is_multi <- mat[, "status"] == 2
    is_over <- mat[, "status"] == 0
    es_pos <- mat[, "es_pos"] == 1
    m_lt <- mat[, "mh_lt_mc"] == 1
    m_ge <- mat[, "mh_ge_mc"] == 1
    p_gt <- mat[, "ph_gt_pc"] == 1

    es_all <- mean(es_pos)
    inv_all <- mean(es_pos & m_lt)
    dom_all <- mean(es_pos & m_ge)
    es_u <- mean(es_pos[is_uniq])
    inv_u <- mean((es_pos & m_lt)[is_uniq])
    dom_u <- mean((es_pos & m_ge)[is_uniq])
    stopifnot(
      abs((inv_all + dom_all) - es_all) < 1e-12,
      abs((inv_u + dom_u) - es_u) < 1e-12
    )

    data.frame(
      route = rt,
      lag = lg,
      family = fam,
      regime = reg,
      base_n = base_n,
      n_pool = as.integer(n_pool),
      unique = as.integer(sum(is_uniq)),
      multi_root = as.integer(sum(is_multi)),
      overload = as.integer(sum(is_over)),
      solver_error = as.integer(n_err),
      frac_unique = mean(is_uniq),
      frac_overload = mean(is_over),
      frac_es_positive_all = es_all,
      frac_true_inversion_all = inv_all,
      frac_dom_reversal_all = dom_all,
      frac_mh_ge_mc_all = mean(m_ge),
      frac_routine_ph_gt_pc_all = mean(p_gt),
      frac_es_positive_unique = es_u,
      frac_true_inversion_unique = inv_u,
      frac_dom_reversal_unique = dom_u,
      frac_mh_ge_mc_unique = mean(m_ge[is_uniq]),
      frac_routine_ph_gt_pc_unique = mean(p_gt[is_uniq]),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}
