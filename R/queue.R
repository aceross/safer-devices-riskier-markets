### Layer 2A & Layer 3: Multi-class M/H2/c queueing kernel and coupled
### steady-state regulatory equilibrium solver.
### Pure mathematical functions for queueing delay and equilibrium solving.

#' Expected wait via Pollaczek-Khinchine (c = 1) or Allen-Cunneen (c > 1)
#'
#' Implements Lemma 2: \eqn{W_q = M_2 \Psi_c(\rho)}
#' using the overflow-free Erlang-B recursion to obtain Erlang-C delay
#' probability \eqn{C(c, a)}. Exact for `M/H2/1` (`c = 1`) and `M/M/c`
#' (`bh == bc`). Assigns `Inf` to overloaded configurations (`rho >= 1`).
#'
#' @param h,custom Aggregate Poisson arrival rates for routes H and C (yr^-1).
#' @param bh,bc Mean service times \eqn{1/\mu_H, 1/\mu_C} (years).
#' @param servers Positive integer number of parallel review channels `c`.
#' @return List with numeric vectors `wait` (years) and `rho` (utilisation).
queue_wait <- function(h, custom, bh, bc, servers) {
  if (any(!is.finite(h)) || any(h < 0) ||
      any(!is.finite(custom)) || any(custom < 0) ||
      length(bh) != 1L || !is.finite(bh) || bh <= 0 ||
      length(bc) != 1L || !is.finite(bc) || bc <= 0 ||
      length(servers) != 1L || !is.finite(servers) ||
      servers < 1 || servers != floor(servers)) {
    stop("Invalid queueing inputs: rates must be >= 0, ",
         "service means > 0, servers integer >= 1.")
  }
  a <- h * bh + custom * bc
  rho <- a / servers
  m2 <- h * bh^2 + custom * bc^2
  wait <- rep(Inf, length(a))
  wait[a == 0] <- 0
  ok <- a > 0 & rho < 1
  if (any(ok)) {
    b <- 1
    a_ok <- a[ok]
    rho_ok <- rho[ok]
    for (j in seq_len(servers)) {
      b <- a_ok * b / (j + a_ok * b)
    }
    delay_prob <- b / (1 - rho_ok + rho_ok * b)
    wait[ok] <- (m2[ok] / a_ok) * delay_prob / (servers - a_ok)
  }
  list(wait = wait, rho = rho)
}

#' Evaluate best-response updates, adoption share, arrivals, and implied wait
#'
#' Implements the fixed-point map \eqn{\Phi(W)}.
#' Vectorised over `W`. Setting `s` imposes a fixed adoption share while
#' still optimising firm update rates endogenously.
#'
#' @param W Numeric vector of non-negative queueing waits (years).
#' @param p Scenario parameter list.
#' @param s Optional scalar adoption share in `[0, 1]`.
#' @param xh,xc Optional override intervals \eqn{x = \delta T} for near-freeze
#'   solving.
#' @return Named list describing the full market state at `W`.
market <- function(W, p, s = NULL, xh = NULL, xc = NULL) {
  h <- update_policy(W, p, "H", xh)
  custom <- update_policy(W, p, "C", xc)
  gap <- custom$J - h$J + p$amort * (
    p$initial_gap +
      p$psi * ((p$eta_c - p$eta_h) * W + p$eta_c * p$bc - p$eta_h * p$bh)
  )
  if (is.null(s)) {
    xi_dist <- if (is.null(p$xi_dist)) "normal" else p$xi_dist
    if (identical(xi_dist, "normal")) {
      s <- stats::pnorm(gap, mean = p$xi_mean, sd = p$xi_sd)
    } else {
      s <- adoption_share(gap, p$xi_mean, p$xi_sd, dist = xi_dist)
    }
  }
  if (any(s < 0 | s > 1)) {
    stop("Adoption share 's' must lie in [0, 1].")
  }
  ah <- s * p$desk * (p$eta_h * p$renewal + h$reviewed)
  ac <- (1 - s) * p$desk * (p$eta_c * p$renewal + custom$reviewed)
  z <- queue_wait(ah, ac, p$bh, p$bc, p$servers)
  list(
    W = W,
    s = s,
    rho = z$rho,
    implied = z$wait,
    gap = gap,
    ah = ah,
    ac = ac,
    h = h,
    custom = custom
  )
}

#' Bounded continuous residual through overload (rho = 1)
#'
#' Returns \eqn{(1 + W) / (1 + \Phi(W)) - 1}, preserving the exact zeros and
#' sign of \eqn{W - \Phi(W)} for finite waits and mapping overload to `-1`.
#'
#' @inheritParams market
#' @return Numeric residual vector matching length of `W`.
residual <- function(W, p, s = NULL) {
  wait <- market(W, p, s)$implied
  (1 + W) / (1 + wait) - 1
}

#' Refine an equilibrium near a freeze boundary via inverse-interval coordinate
#'
#' Near `r_j -> 1-`, small rounding changes in `W` induce steep swings in
#' `lambda_j*(W)` (Proposition 2: \eqn{(\lambda_j^*)' \to -\infty}). Inverting
#' the FOC to parameterise by `u = 1/x` yields a smooth root-finding problem.
#'
#' @param w Approximate queueing wait root (years).
#' @param p Scenario parameter list.
#' @param s Optional fixed adoption share.
#' @param freeze Length-2 numeric vector `c(W_freeze_H, W_freeze_C)`.
#' @return Market state list annotated with `solver = "rate_H"` or `"rate_C"`.
solve_near_freeze <- function(w, p, s, freeze) {
  j <- which.min(abs(freeze - w))
  edge <- freeze[j]
  path <- c("H", "C")[j]
  a <- path_parameters(p, path)
  if (!is.finite(edge) || edge == 0 || abs(edge - w) > 1e-4 * (1 + w)) {
    stop("Unresolved equilibrium away from a freeze boundary (w = ",
         signif(w, 6), ", nearest freeze = ", signif(edge, 6), ").")
  }
  at_rate <- function(u) {
    x <- if (u == 0) Inf else 1 / u
    target <- stats::pgamma(x, shape = 2)
    difference <- function(t) {
      p$delta * (a$k + p$v * a$omega * t) -
        target * a$D * a$delta_p * freshness(t, p$delta, a$omega, a$b, p$lag)
    }
    W_val <- if (target == 1 || difference(edge) <= 0) {
      edge
    } else {
      stats::uniroot(difference, c(0, edge), tol = 1e-14)$root
    }
    if (j == 1L) {
      market(W_val, p, s, xh = x)
    } else {
      market(W_val, p, s, xc = x)
    }
  }
  input <- update_policy(0, p, path)
  hi <- 1 / max(6, input$x + 0.1)
  objective <- function(u) {
    z <- at_rate(u)
    (1 + z$W) / (1 + z$implied) - 1
  }
  f0 <- objective(0)
  fhi <- objective(hi)
  if (f0 * fhi > 0) {
    stop("Near-freeze solver failed to bracket root on path ", path,
         " (f(0) = ", signif(f0, 4), ", f(hi) = ", signif(fhi, 4), ").")
  }
  u <- if (f0 == 0) {
    0
  } else if (fhi == 0) {
    hi
  } else {
    stats::uniroot(objective, c(0, hi), tol = 1e-14, maxiter = 300L)$root
  }
  z <- at_rate(u)
  z$solver <- paste0("rate_", path)
  z
}

#' Deduplicate nearly identical numeric roots using relative tolerance
#'
#' @param roots Numeric vector of candidate equilibrium waits.
#' @param rel_tol Positive relative tolerance controlling deduplication.
#' @return Sorted numeric vector of distinct roots.
deduplicate_roots <- function(roots, rel_tol = 1e-10) {
  if (length(roots) <= 1L) return(roots)
  r <- sort(roots)
  keep <- logical(length(r))
  keep[1L] <- TRUE
  for (i in seq.int(2L, length(r))) {
    if (abs(r[i] - r[i - 1L]) > rel_tol * (1 + abs(r[i - 1L]))) {
      keep[i] <- TRUE
    }
  }
  r[keep]
}

#' Find steady-state regulatory equilibria by sign-scan and bracketing
#'
#' Implements Lemma 3. Uses a log-spaced grid augmented
#' with explicit freeze boundaries. Never certifies global uniqueness from a
#' finite scan; returns an empty list when no stable equilibrium is resolved.
#'
#' @param p Scenario parameter list.
#' @param s Optional scalar adoption share in `[0, 1]`.
#' @param grid Integer grid resolution (>= 20) for non-monotone Scenario B
#'   scans.
#' @return List of equilibrium market-state lists (sorted by wait `W`).
equilibria <- function(p, s = NULL, grid = 801L) {
  check_scenario(p)
  stopifnot(
    is.null(s) || (length(s) == 1L && is.finite(s) && s >= 0 && s <= 1),
    length(grid) == 1L, is.finite(grid), grid >= 20, grid == floor(grid)
  )
  r_fn <- function(w) residual(w, p, s)
  if (!is.null(s)) {
    floor_load <- p$renewal * p$desk *
      (s * p$eta_h * p$bh + (1 - s) * p$eta_c * p$bc) / p$servers
    if (floor_load >= 1) return(list())
  }
  freeze <- c(freeze_wait(p, "H"), freeze_wait(p, "C"))
  f_fin <- freeze[is.finite(freeze)]
  high <- max(1, f_fin) + 1
  ## Beyond all finite freezes under mean lag, load is constant or decreasing.
  while (r_fn(high) < 0 && high < 1e6) {
    if (p$eta_h == p$eta_c && p$lag == "mean" &&
        market(high, p, s)$rho >= 1) {
      break
    }
    high <- high * 2
  }
  if (!is.null(s) || (p$eta_h == 0 && p$omega_h == 0)) {
    ## Lemma 3 Parts 1 & 3: fixed s and Scenario A are strictly monotone.
    if (r_fn(high) < 0) return(list())
    nodes <- c(0, high)
  } else {
    nodes <- sort(unique(c(
      0,
      expm1(seq(0, log1p(high), length.out = grid)),
      high,
      f_fin,
      pmax(0, f_fin - 1e-7),
      f_fin + 1e-7
    )))
  }
  y <- r_fn(nodes)
  cross <- which(utils::head(y, -1L) * utils::tail(y, -1L) < 0)
  roots <- c(
    nodes[y == 0],
    vapply(cross, function(i) {
      stats::uniroot(r_fn, nodes[i + 0:1], tol = 1e-14, maxiter = 300L)$root
    }, numeric(1))
  )
  roots <- deduplicate_roots(roots)
  lapply(roots, function(w) {
    z <- market(w, p, s)
    z$solver <- "wait"
    if (abs(w - z$implied) > 1e-9 * (1 + w)) {
      z <- solve_near_freeze(w, p, s, freeze)
    }
    foc <- function(a) abs(stats::pgamma(a$x, shape = 2) - min(1, a$r))
    z$foc_error <- max(foc(z$h), foc(z$custom))
    if (z$rho >= 1 ||
        abs(z$W - z$implied) > 1e-8 * (1 + z$W) ||
        z$foc_error > 1e-10) {
      stop("Equilibrium exceeds numerical tolerance (rho = ", signif(z$rho, 6),
           ", res = ", signif(z$W - z$implied, 4),
           ", foc = ", signif(z$foc_error, 4), ").")
    }
    z
  })
}

#' Format all resolved equilibria as a tidy data frame with limiting loss risk
#'
#' @inheritParams equilibria
#' @return Data frame with one row per resolved equilibrium root.
equilibrium_table <- function(p, s = NULL, grid = 801L) {
  states <- equilibria(p, s = s, grid = grid)
  if (!length(states)) {
    stop("No resolved stationary equilibrium in this specification.")
  }
  rows <- lapply(seq_along(states), function(i) {
    z <- states[[i]]
    loss <- loss_limit(
      z$s, z$h$risk, z$custom$risk, p$q, p$phi, p$alpha, p$kappa
    )
    data.frame(
      route = p$route,
      lag = p$lag,
      desk = p$desk,
      servers = p$servers,
      renewal = p$renewal,
      omega_h = p$omega_h,
      omega_c = p$omega_c,
      roots = length(states),
      root = i,
      wait = z$W,
      rho = z$rho,
      solver = z$solver,
      residual = z$W - z$implied,
      foc_error = z$foc_error,
      arrivals_h = z$ah,
      arrivals_c = z$ac,
      rate_h = z$h$rate,
      rate_c = z$custom$rate,
      reviewed_h = z$h$reviewed,
      reviewed_c = z$custom$reviewed,
      frozen_h = z$h$frozen,
      frozen_c = z$custom$frozen,
      ph = z$h$risk,
      pc = z$custom$risk,
      alpha = p$alpha,
      loss,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
