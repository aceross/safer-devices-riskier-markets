### Layer 2B: Distribution-shift decay, optimal update policy, freeze
### thresholds, and Proposition 5 elasticity / rebound onset.
### Pure mathematical functions covering standing assumptions R1-R3, optimal
### update policy, freeze thresholds, and fixed-wait rebound elasticity.

## Required numeric scalar parameter names for scenario validation.
## Declared explicitly so check_scenario() does not depend on scenario().
.SCENARIO_NUMERIC_KEYS <- c(
  "delta", "ph0", "pc0", "pmax", "bh", "bc", "kh", "kc", "v", "D",
  "q", "phi", "sigma", "eta_h", "eta_c", "omega_h", "omega_c",
  "renewal", "servers", "desk", "initial_gap", "psi", "amort",
  "xi_mean", "xi_sd", "alpha", "kappa"
)

#' Validate a scenario list against Standing Regularity Assumptions R1-R3
#'
#' Checks completeness, finiteness, positivity, ordering constraints, and
#' Assumption R2's non-trivial routing requirement (`eta_c + omega_c > 0`).
#' Allows boundary values `q = 0`, `phi = 0` for degenerate baseline tests.
#'
#' @param p Named list representing a scenario.
#' @return Invisibly returns `p` if valid; otherwise throws an informative
#'   error.
check_scenario <- function(p) {
  stopifnot(is.list(p))
  missing_keys <- setdiff(c("route", "lag", .SCENARIO_NUMERIC_KEYS), names(p))
  if (length(missing_keys) > 0L) {
    stop("Scenario is missing required parameter(s): ",
         paste(missing_keys, collapse = ", "))
  }
  is_valid_scalar <- vapply(
    p[.SCENARIO_NUMERIC_KEYS],
    function(x) is.numeric(x) && length(x) == 1L && is.finite(x),
    logical(1)
  )
  if (!all(is_valid_scalar)) {
    bad <- .SCENARIO_NUMERIC_KEYS[!is_valid_scalar]
    stop("Scenario parameter(s) must be finite numeric scalars: ",
         paste(bad, collapse = ", "))
  }
  stopifnot(
    is.character(p$route), length(p$route) == 1L,
    !is.na(p$route), nzchar(p$route),
    is.character(p$lag), length(p$lag) == 1L, !is.na(p$lag),
    p$lag %in% c("mean", "gate"),
    ## Assumption R1
    0 < p$ph0, p$ph0 <= p$pc0, p$pc0 < p$pmax, p$pmax < 1,
    p$delta > 0, p$D > 0, p$sigma > 0, p$sigma <= 1,
    p$kh > 0, p$kc > 0, p$v >= 0, p$amort > 0, p$psi > 0,
    ## Assumption R3 (Normal heterogeneity dispersion)
    p$xi_sd > 0,
    ## Assumption R2 (queueing sector; includes eta_c + omega_c > 0)
    p$servers >= 1, p$servers == floor(p$servers),
    p$desk >= 1, p$desk == floor(p$desk),
    p$renewal > 0,
    p$bh > 0, p$bc >= p$bh,
    p$eta_h >= 0, p$eta_h <= p$eta_c, p$eta_c <= 1,
    p$omega_h >= 0, p$omega_h <= p$omega_c, p$omega_c <= 1,
    p$eta_c + p$omega_c > 0,
    ## Layer 1 bounds (permits degenerate q = 0, phi = 0 boundary tests)
    p$q >= 0, p$q < 1,
    p$phi >= 0, p$phi <= 1,
    p$alpha > 0, p$alpha < 1,
    p$kappa > 0, p$kappa < 1
  )
  invisible(p)
}

#' Extract pathway-specific effective parameters
#'
#' Returns \eqn{(D_j, \Delta_j, b_j, K_j, \omega_j)} and the constant level
#' term \eqn{\mathbf{1}_{\{j=H\}}\sigma D q \phi_0}.
#'
#' @param p Scenario parameter list.
#' @param path Pathway indicator: `"H"` or `"C"`.
#' @return Named list of pathway-specific scalars.
path_parameters <- function(p, path) {
  if (path == "H") {
    list(
      D = p$sigma * p$D * (1 - p$q * p$phi),
      delta_p = p$pmax - p$ph0,
      b = p$bh,
      k = p$kh,
      omega = p$omega_h,
      extra = p$sigma * p$D * p$q * p$phi
    )
  } else if (path == "C") {
    list(
      D = p$D,
      delta_p = p$pmax - p$pc0,
      b = p$bc,
      k = p$kc,
      omega = p$omega_c,
      extra = 0
    )
  } else {
    stop("Unknown path: ", path)
  }
}

#' Delay-discounting freshness factor
#'
#' Computes the factor multiplying drift improvement \eqn{\Delta_j} at queue
#' wait `W` (supports `"mean"` and `"gate"` delay-assignment rules).
#'
#' @param W Numeric vector of non-negative queueing waits (years).
#' @param delta Drift decay rate (yr^-1).
#' @param omega Update review probability in `[0, 1]`.
#' @param b Mean review service time (years).
#' @param lag Either `"mean"` or `"gate"`.
#' @return Numeric vector of freshness factors in `(0, 1]`.
freshness <- function(W, delta, omega, b, lag) {
  if (lag == "mean") {
    return(exp(-delta * omega * (W + b)))
  }
  if (lag == "gate") {
    return(1 - omega + omega * exp(-delta * (W + b)))
  }
  stop("Unknown lag model: ", lag)
}

#' Optimal firm update policy given queueing wait W
#'
#' Implements Lemma 1: solves \eqn{g(x^*) = r_j(W)}
#' where \eqn{g(x) = 1 - (1 + x)e^{-x}} is the exact Gamma(2, 1) CDF.
#' Passing `x` directly overrides inversion, supporting near-freeze rate
#' continuation in `solve_near_freeze()`.
#'
#' @param W Numeric vector of non-negative queueing waits (years).
#' @param p Scenario parameter list.
#' @param path Pathway indicator: `"H"` or `"C"`.
#' @param x Optional pre-specified dimensionless interval \eqn{x = \delta T}.
#' @return Named list containing `r`, `x`, `frozen`, `interval`, `rate`,
#'   `reviewed`, `risk`, and `J` (annualised cost).
update_policy <- function(W, p, path, x = NULL) {
  if (any(!is.finite(W)) || any(W < 0)) {
    stop("Queueing wait 'W' must be finite and non-negative.")
  }
  a <- path_parameters(p, path)
  f <- freshness(W, p$delta, a$omega, a$b, p$lag)
  cost <- a$k + p$v * a$omega * W
  r <- p$delta * cost / (a$D * a$delta_p * f)
  ## g(x) = 1 - (1 + x) exp(-x) is the Gamma(2, 1) CDF; qgamma(1, 2) = Inf.
  if (is.null(x)) {
    x <- stats::qgamma(pmin(r, 1), shape = 2)
  } else {
    if (!is.numeric(x) || !(length(x) %in% c(1L, length(W))) ||
        any(is.na(x)) || any(x < 0)) {
      stop("Override interval 'x' must be non-negative numeric ",
           "with length 1 or length(W).")
    }
    if (length(x) == 1L && length(W) > 1L) x <- rep(x, length(W))
  }
  rate <- p$delta / x
  ## Avoid 0 * Inf = NaN when omega = 0 and x = 0.
  reviewed <- if (a$omega == 0) numeric(length(rate)) else a$omega * rate
  ## (-expm1(-x)) / x -> 0 as x -> Inf, and -> 1 as x -> 0+.
  decay_avg <- ifelse(x == 0, 1, (-expm1(-x)) / x)
  risk <- p$pmax - a$delta_p * f * decay_avg
  list(
    r = r,
    x = x,
    frozen = is.infinite(x),
    interval = x / p$delta,
    rate = rate,
    reviewed = reviewed,
    risk = risk,
    J = a$D * risk + cost * rate + a$extra
  )
}

#' Critical queueing wait at which optimal updating ceases
#'
#' Implements Proposition 2 for `"mean"` lag and the diagnostic counterexample
#' for `"gate"` lag. Returns `0` if frozen at zero wait and `Inf` if no finite
#' freeze threshold exists.
#'
#' @param p Scenario parameter list.
#' @param path Pathway indicator: `"H"` or `"C"`.
#' @return Scalar freeze threshold \eqn{W_q^{\mathrm{freeze}, j}} in years
#'   (possibly `Inf`).
freeze_wait <- function(p, path) {
  a <- path_parameters(p, path)
  benefit <- a$D * a$delta_p
  margin <- function(w) {
    p$delta * (a$k + p$v * a$omega * w) -
      benefit * freshness(w, p$delta, a$omega, a$b, p$lag)
  }
  if (margin(0) >= 0) return(0)
  if (a$omega == 0) return(Inf)
  if (p$v == 0) {
    ratio <- p$delta * a$k / benefit
    if (p$lag == "mean") {
      return(max(0, -log(ratio) / (p$delta * a$omega) - a$b))
    }
    ## Under gate lag with v = 0, a finite freeze requires ratio > 1 - omega.
    if (ratio <= 1 - a$omega) return(Inf)
    return(max(0, -log((ratio - (1 - a$omega)) / a$omega) / p$delta - a$b))
  }
  ## Since freshness <= 1, margin(upper) >= delta * k > 0 brackets the root.
  upper <- benefit / (p$delta * p$v * a$omega)
  stats::uniroot(margin, c(0, upper), tol = 1e-13)$root
}

#' Elasticity factor E_1(x) = (exp(x) - 1 - x) / x^2
#'
#' Elasticity factor entering the fixed-wait rebound onset condition. Uses a
#' third-order Taylor expansion near `x = 0` to avoid catastrophic cancellation.
#'
#' @param x Numeric vector of dimensionless intervals \eqn{x = \delta T}.
#' @return Numeric vector of `E_1(x)` values (`E_1(0) = 0.5`).
elasticity_factor <- function(x) {
  small <- abs(x) < 1e-4
  result <- numeric(length(x))
  result[small] <- 0.5 + x[small] / 6 + x[small]^2 / 24
  y <- x[!small]
  result[!small] <- (expm1(y) - y) / y^2
  result
}

#' Fixed-wait Jevons rebound onset threshold (mean-delay model)
#'
#' Solves \eqn{\mathcal{E}_1(x^*) \mathcal{E}_2(W, \omega) = 1}. Only applies
#' to the `"mean"` delay model with `W` held fixed.
#'
#' @param delta Drift decay rate (yr^-1).
#' @param W Fixed queueing wait (years).
#' @param bh Mean service time on route H (years).
#' @param v_over_k Ratio `v / K_H` (yr^-1).
#' @param omega Update review probability `omega_H` in `[0, 1]`.
#' @return One-row data frame containing `e2`, `x`, `interval`, `r_onset`, and
#'   `width`.
rebound_onset <- function(delta, W, bh, v_over_k, omega) {
  stopifnot(
    length(delta) == 1L, length(W) == 1L, length(bh) == 1L,
    length(v_over_k) == 1L, length(omega) == 1L,
    all(is.finite(c(delta, W, bh, v_over_k, omega))),
    delta > 0, W >= 0, bh > 0, v_over_k >= 0, omega >= 0, omega <= 1
  )
  e2 <- v_over_k * omega * W / (1 + v_over_k * omega * W) +
    delta * omega * (W + bh)
  if (e2 == 0) {
    x <- Inf
  } else if (e2 >= 2) {
    ## E_1(0+) = 0.5, so e2 >= 2 implies rebound across the full active domain.
    x <- 0
  } else {
    ## Cap hi <= 700 to prevent double overflow in expm1(hi) (> ~709.78).
    hi <- 100
    while (e2 * elasticity_factor(hi) - 1 < 0 && hi < 700) {
      hi <- min(700, hi * 2)
    }
    if (e2 * elasticity_factor(hi) - 1 >= 0) {
      x <- stats::uniroot(
        function(val) e2 * elasticity_factor(val) - 1,
        c(0, hi),
        tol = 1e-12
      )$root
    } else {
      ## For x >= 700, (1 + x) * exp(-x) < 1e-301 so log(E_1(x)) = x - 2*log(x)
      ## holds to full double precision without overflow.
      log_e2 <- log(e2)
      log_hi <- max(1000, -log_e2 + 20)
      x <- stats::uniroot(
        function(val) log_e2 + val - 2 * log(val),
        c(700, log_hi),
        tol = 1e-12
      )$root
    }
  }
  data.frame(
    e2 = e2,
    x = x,
    interval = x / delta,
    r_onset = stats::pgamma(x, shape = 2),
    width = stats::pgamma(x, shape = 2, lower.tail = FALSE)
  )
}
