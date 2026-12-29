### Experimental design and pure experiment runners.
### Uses tidyr for parameter grids, purrr for functional iteration, and dplyr
### for structured aggregation and comparison. Functions return data frames or
### lists with NO file I/O side effects; CSV export lives in R/results.R.

#' Execute an equilibrium parameter sweep with structured failure reporting
#'
#' Captures errors per parameter combination using `purrr::safely()`, attaching
#' the failing row's parameters so problematic combinations are diagnosed
#' explicitly rather than failing opaquely.
#'
#' @param grid Data frame or tibble of parameter combinations.
#' @param fn Function taking a single-row list of parameters and returning a
#'   data frame of results.
#' @param strict Logical; if `TRUE`, stops with a diagnostic summary listing
#'   all failing parameter rows. If `FALSE`, returns both `results` and
#'   `failures`.
#' @return Data frame (if `strict = TRUE`) or list `list(results, failures)`.
run_sweep <- function(grid, fn, strict = TRUE) {
  safe_fn <- purrr::safely(fn)
  row_args <- purrr::transpose(grid)
  outcomes <- purrr::map(row_args, safe_fn)
  ok_idx <- purrr::map_lgl(outcomes, \(x) is.null(x$error))
  res_list <- purrr::map(outcomes[ok_idx], "result")
  results <- if (length(res_list) > 0L) {
    dplyr::bind_rows(res_list)
  } else {
    data.frame()
  }
  if (all(ok_idx)) {
    if (strict) return(results)
    return(list(results = results, failures = data.frame()))
  }
  fail_grid <- grid[!ok_idx, , drop = FALSE]
  fail_grid$error_message <- purrr::map_chr(
    outcomes[!ok_idx],
    \(x) conditionMessage(x$error)
  )
  if (strict) {
    msg <- paste(
      sprintf("Parameter sweep failed for %d of %d combination(s):",
              nrow(fail_grid), nrow(grid)),
      paste(
        utils::capture.output(print(fail_grid, row.names = FALSE)),
        collapse = "\n"
      ),
      sep = "\n"
    )
    stop(msg, call. = FALSE)
  }
  list(results = results, failures = fail_grid)
}

#' Layer 1 experiment: limiting risk, finite-N distributions, shared exposure
#'
#' @param a Illustration parameter list (defaults to `illustration`).
#' @return List with `limit`, `finite`, and `sensitivity` data frames.
run_loss_experiment <- function(a = illustration) {
  limit <- loss_limit(
    seq(0, 1, by = 0.01),
    a$ph, a$pc, a$q, a$phi, a$alpha, a$kappa
  )

  finite_grid <- tidyr::expand_grid(
    n = a$market_sizes,
    dependence = c("H_only", "independent", "both_paths")
  ) |>
    dplyr::rowwise() |>
    dplyr::mutate(
      nh = list(unique(round(seq(0, .data$n, length.out = 51))))
    ) |>
    tidyr::unnest("nh") |>
    dplyr::ungroup() |>
    dplyr::mutate(
      shared = .data$dependence != "independent",
      c_gap = ifelse(.data$dependence == "both_paths", (1 - a$ph) * a$phi, 0)
    )

  finite <- purrr::pmap(
    finite_grid,
    function(n, dependence, nh, shared, c_gap) {
      row <- loss_finite(
        n, nh, a$ph, a$pc, a$q, a$phi, a$alpha, a$kappa,
        shared = shared, c_gap = c_gap
      )
      row$dependence <- dependence
      row[, c("dependence", "n", "nh", "share", "shared", "c_gap",
              "mean_loss", "variance", "es", "exceedance")]
    }
  ) |>
    dplyr::bind_rows()

  h_gap <- (1 - a$ph) * a$phi
  sensitivity <- common_exposure_slope(
    a$ph, a$pc, a$q, a$phi, a$alpha,
    c_gap = seq(0, h_gap, length.out = 101)
  )

  list(limit = limit, finite = finite, sensitivity = sensitivity)
}

#' Layer 2B experiment: update-freeze thresholds across lag, v, omega_H, path
#'
#' @return Data frame of freeze waits, reviewed turnarounds, and cost ratios
#'   across the full factorial design.
run_freeze_experiment <- function() {
  design <- tidyr::expand_grid(
    lag = c("mean", "gate"),
    v = c(0, 100),
    omega_h = c(0.4, 0.8),
    path = c("H", "C")
  )
  run_sweep(design, function(d) {
    p <- scenario("B", d$lag)
    p$v <- d$v
    p$omega_h <- d$omega_h
    a <- path_parameters(p, d$path)
    w <- freeze_wait(p, d$path)
    data.frame(
      lag = d$lag,
      v = d$v,
      omega_h = d$omega_h,
      path = d$path,
      omega_path = a$omega,
      freeze_wait = w,
      reviewed_turnaround = w + a$b,
      cost_ratio = p$delta * a$k / (a$D * a$delta_p),
      stringsAsFactors = FALSE
    )
  })
}

#' Fixed-wait diagnostic checks: rebound onsets, joint inputs, rapid fixed-wait
#'
#' @param cases Fixed-wait cases data frame (`fixed_wait_cases`).
#' @return List with `onsets`, `joint_check`, and `rapid_fixed_wait`.
run_fixed_wait_checks <- function(cases = fixed_wait_cases) {
  onsets <- purrr::pmap(
    cases,
    function(case, delta, W, bh, v_over_k, omega) {
      dplyr::bind_cols(
        data.frame(
          case = case, delta = delta, W = W, bh = bh,
          v_over_k = v_over_k, omega = omega,
          stringsAsFactors = FALSE
        ),
        rebound_onset(delta, W, bh, v_over_k, omega)
      )
    }
  ) |>
    purrr::list_rbind()

  ## Impose stated s = 0.50 and rescale arrival flows to force rho = 0.75.
  ## Non-zero residuals show imposed-share inputs are not a joint equilibrium.
  p <- scenario("B", "mean")
  p$omega_h <- 0.40
  w <- c(0.65, freeze_wait(p, "C") + 1e-8)
  z <- market(w, p, s = 0.50)
  scale <- 0.75 / z$rho
  q <- queue_wait(z$ah * scale, z$ac * scale, p$bh, p$bc, p$servers)
  joint_check <- data.frame(
    W = w,
    share = 0.50,
    rho = q$rho,
    r_h = z$h$r,
    rate_h = z$h$rate,
    r_c = z$custom$r,
    rate_c = z$custom$rate,
    implied_desk = p$desk * scale,
    implied_wait = q$wait,
    residual = w - q$wait
  )

  ## Rapid-drift fixed-wait elasticity evaluation.
  pr <- rapid_scenario("mean")
  w_r <- 0.80
  h_r <- update_policy(w_r, pr, "H")
  e2 <- pr$v * pr$omega_h * w_r / (pr$kh + pr$v * pr$omega_h * w_r) +
    pr$delta * pr$omega_h * (w_r + pr$bh)
  rapid_fixed <- data.frame(
    W = w_r,
    r = h_r$r,
    x = h_r$x,
    rate = h_r$rate,
    elasticity = elasticity_factor(h_r$x) * e2
  )

  list(
    onsets = onsets,
    joint_check = joint_check,
    rapid_fixed_wait = rapid_fixed
  )
}

#' Coupled entry/renewal pressure sweep (Scenarios A and B) and multi-root test
#'
#' @return List with `entry_pressure` and `multiple_roots` data frames.
run_entry_experiment <- function() {
  grid <- tidyr::expand_grid(
    route = c("A", "B"),
    renewal = seq(0.15, 0.25, by = 0.0025)
  )
  entry <- run_sweep(grid, function(d) {
    p <- scenario(d$route, "mean")
    p$renewal <- d$renewal
    equilibrium_table(p)
  })
  multiple_roots <- equilibrium_table(multiple_root_case())
  list(entry_pressure = entry, multiple_roots = multiple_roots)
}

#' Review-probability sweep (\eqn{\omega_H \in [0, 0.80]}) across lag and drift
#'
#' @return Data frame comparing fixed-wait and coupled-equilibrium outcomes
#'   across `omega_h`, `lag`, and drift `case`.
run_review_curves_experiment <- function() {
  meta <- tidyr::expand_grid(
    lag = c("mean", "gate"),
    case = c("moderate", "rapid")
  )
  purrr::pmap(meta, function(lag, case) {
    p <- if (case == "moderate") scenario("B", lag) else rapid_scenario(lag)
    ## Anchor W once at baseline omega_H = 0.80; re-optimise H at fixed W.
    baseline <- equilibrium_table(p)
    stopifnot(nrow(baseline) == 1L)
    omega_grid <- data.frame(omega_h = seq(0, 0.80, by = 0.01))
    run_sweep(omega_grid, function(d) {
      p$omega_h <- d$omega_h
      fixed <- update_policy(baseline$wait, p, "H")
      z <- equilibrium_table(p)
      data.frame(
        case = case,
        lag = lag,
        omega_h = d$omega_h,
        fixed_wait = baseline$wait,
        fixed_reviewed = fixed$reviewed,
        z[, c("roots", "root", "wait", "rho", "solver", "residual",
              "foc_error", "share", "rate_h", "rate_c", "reviewed_h",
              "reviewed_c", "mean_loss", "es")],
        stringsAsFactors = FALSE
      )
    })
  }) |>
    purrr::list_rbind()
}

#' Paired omega_H = 0.80 vs 0.70 desk-size sensitivity sweep
#'
#' @return Data frame of paired waits, wait changes (days), H review rates,
#'   and adoption shares across `lag` and `desk` in `6:15`.
run_desk_sensitivity_experiment <- function() {
  grid <- tidyr::expand_grid(
    lag = c("mean", "gate"),
    desk = 6L:15L
  )
  run_sweep(grid, function(d) {
    p <- scenario("B", d$lag)
    p$desk <- as.integer(d$desk)
    a <- equilibrium_table(p)
    p$omega_h <- 0.70
    b <- equilibrium_table(p)
    stopifnot(nrow(a) == 1L, nrow(b) == 1L)
    data.frame(
      lag = d$lag,
      desk = as.integer(d$desk),
      wait_80 = a$wait,
      wait_70 = b$wait,
      change_days = 365.25 * (b$wait - a$wait),
      h_reviews_80 = a$reviewed_h,
      h_reviews_70 = b$reviewed_h,
      share_80 = a$share,
      share_70 = b$share,
      stringsAsFactors = FALSE
    )
  })
}

#' Paired omega_H = 0.80 vs 0.70 route-advantage control comparisons
#'
#' @return Data frame of paired equilibrium outcomes under equal-weight,
#'   equal-service, equal-cost, and combined controls.
run_route_controls_experiment <- function() {
  grid <- tidyr::expand_grid(
    lag = c("mean", "gate"),
    desk = c(9L, 14L),
    control = c("reference", "equal_weight", "equal_service",
                "equal_cost", "all_three")
  )
  run_sweep(grid, function(d) {
    p <- scenario("B", d$lag)
    p$desk <- as.integer(d$desk)
    if (d$control %in% c("equal_weight", "all_three")) p$sigma <- 1
    if (d$control %in% c("equal_service", "all_three")) p$bh <- p$bc <- 0.80
    if (d$control %in% c("equal_cost", "all_three")) p$kh <- p$kc <- 175
    a <- equilibrium_table(p)
    p$omega_h <- 0.70
    b <- equilibrium_table(p)
    stopifnot(nrow(a) == 1L, nrow(b) == 1L)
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
      h_reviews_80 = a$reviewed_h,
      h_reviews_70 = b$reviewed_h,
      share_80 = a$share,
      share_70 = b$share,
      stringsAsFactors = FALSE
    )
  })
}

#' Planner imposed-adoption sweep (alpha = 0.99) and grid minima across theta
#'
#' @return List with `fixed_adoption` and `planner_grid_minima` data frames.
run_planner_experiment <- function() {
  grid <- tidyr::expand_grid(
    route = c("A", "B"),
    s = (0:100) / 100
  )
  fixed_adoption <- run_sweep(grid, function(d) {
    p <- scenario(d$route, "mean")
    p$alpha <- 0.99
    equilibrium_table(p, s = d$s)
  })

  thetas <- c(0, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.50, 1)
  minima_grid <- tidyr::expand_grid(
    route = c("A", "B"),
    theta = thetas
  )
  planner_grid_minima <- purrr::pmap(minima_grid, function(route, theta) {
    z <- dplyr::filter(fixed_adoption, .data$route == .env$route)
    risk <- (1 - theta) * z$mean_loss + theta * z$es
    i <- which.min(risk)
    data.frame(
      route = route,
      theta = theta,
      alpha = z$alpha[i],
      grid_share = z$share[i],
      min_risk = risk[i],
      at_zero = risk[1L],
      at_one = utils::tail(risk, 1L),
      stringsAsFactors = FALSE
    )
  }) |>
    purrr::list_rbind()

  list(
    fixed_adoption = fixed_adoption,
    planner_grid_minima = planner_grid_minima
  )
}
