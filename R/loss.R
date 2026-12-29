### Layer 1: Standard-induced common-cause failure (CCF) and tail risk.
### Pure mathematical functions with no file I/O or global mutable state.

#' Asymptotic market loss moments, Expected Shortfall (CVaR), and thresholds
#'
#' Implements the large-market limit (\eqn{N \to \infty}) of the OR-gate CCF
#' model (Eqs. for \eqn{p_H^{\mathrm{tot}}},
#' \eqn{\gamma}, \eqn{\tilde{L}(s)}, and \eqn{\mathrm{CVaR}_\alpha}) and
#' Proposition 1 (critical confidence level \eqn{\alpha^*} and phase-transition
#' share \eqn{s_{\mathrm{crit}}^*}). Path risks and trigger law are held fixed.
#'
#' @param s Numeric vector of standardisation shares in `[0, 1]`.
#' @param ph,pc Idiosyncratic failure probabilities on routes H and C in
#'   `[0, 1]`.
#' @param q Common-trigger probability in `[0, 1]`.
#' @param phi Conditional susceptibility \eqn{\phi_0} of H systems in `[0, 1]`.
#' @param alpha Tail confidence level in `(0, 1)`.
#' @param kappa Catastrophic loss threshold in `(0, 1)`.
#' @return Data frame with limiting mean, expected shortfall, conditional means,
#'   pairwise covariance, and Proposition 1 thresholds (`NA` when preconditions
#'   fail).
loss_limit <- function(s, ph, pc, q, phi, alpha, kappa = 0.20) {
  stopifnot(
    all(is.finite(c(s, ph, pc, q, phi, alpha, kappa))),
    all(s >= 0 & s <= 1),
    all(ph >= 0 & ph <= 1),
    all(pc >= 0 & pc <= 1),
    all(q >= 0 & q <= 1),
    all(phi >= 0 & phi <= 1),
    all(alpha > 0 & alpha < 1),
    all(kappa > 0 & kappa < 1)
  )
  ## phi_H - p_H = (1 - p_H) * phi_0
  increment <- (1 - ph) * phi
  ## p_H^tot = p_H + q * phi_0 * (1 - p_H)
  h_marginal <- ph + q * increment
  ## Conditional means mu_0(s) and mu_1(s) of two-point limit L_tilde(s)
  ordinary <- (1 - s) * pc + s * ph
  shock <- ordinary + s * increment
  ## Proposition 1 preconditions: (i) p_H^tot < p_C, (ii) phi_H > p_C, q > 0
  inversion <- q > 0 & h_marginal < pc & pc < ph + increment
  data.frame(
    share = s,
    mean_loss = (1 - s) * pc + s * h_marginal,
    es = ordinary + pmin(1, q / (1 - alpha)) * s * increment,
    ordinary = ordinary,
    shock = shock,
    h_marginal = h_marginal,
    covariance = q * (1 - q) * increment^2,
    alpha_star = ifelse(inversion, 1 - q * increment / (pc - ph), NA_real_),
    s_critical = ifelse(
      inversion & pc < kappa & kappa < ph + increment,
      (kappa - pc) / (ph + increment - pc),
      NA_real_
    )
  )
}

#' Exact discrete Expected Shortfall (upper CVaR) with point-mass splitting
#'
#' Computes \eqn{\mathrm{CVaR}_\alpha} for a discrete distribution
#' `(loss, mass)`. When the \eqn{\alpha}-quantile splits a point mass, only the
#' fraction needed to fill the upper tail mass \eqn{1 - \alpha} is included
#' (standard coherent ES representation).
#'
#' @param loss Numeric vector of support values (need not be sorted or unique).
#' @param mass Numeric vector of non-negative probabilities summing to 1.
#' @param alpha Scalar tail confidence level in `(0, 1)`.
#' @param mass_tol Tolerance for `sum(mass) == 1` validation.
#' @return Scalar expected shortfall in the upper `1 - alpha` tail.
upper_es <- function(loss, mass, alpha, mass_tol = 1e-10) {
  stopifnot(
    length(loss) >= 1L,
    length(mass) == length(loss),
    all(is.finite(loss)),
    all(is.finite(mass)),
    all(mass >= 0),
    abs(sum(mass) - 1) < mass_tol,
    length(alpha) == 1L,
    is.finite(alpha),
    alpha > 0,
    alpha < 1
  )
  idx <- order(loss, decreasing = TRUE)
  m <- mass[idx]
  tail_mass <- 1 - alpha
  prior_cum <- c(0, utils::head(cumsum(m), -1L))
  included <- pmin(m, pmax(0, tail_mass - prior_cum))
  sum(loss[idx] * included) / tail_mass
}

#' Exact non-negative convolution of two independent binomial distributions
#'
#' Computes the PMF of \eqn{B(n_H, p_H) + B(n_C, p_C)} on
#' \eqn{\{0, \dots, n_H + n_C\}} by direct non-negative summation, avoiding FFT
#' cancellation in extreme tails. Iterates over the shorter non-zero support
#' vector for efficiency.
#'
#' @param nh,nc Non-negative integer counts.
#' @param ph,pc Success probabilities in `[0, 1]`.
#' @return Numeric probability vector of length `nh + nc + 1`.
binomial_sum <- function(nh, nc, ph, pc) {
  stopifnot(
    length(nh) == 1L, length(nc) == 1L,
    is.finite(nh), is.finite(nc),
    nh >= 0, nc >= 0, nh == floor(nh), nc == floor(nc),
    length(ph) == 1L, length(pc) == 1L,
    is.finite(ph), is.finite(pc),
    ph >= 0, ph <= 1, pc >= 0, pc <= 1
  )
  if (nh > nc) {
    tmp_n <- nh
    nh <- nc
    nc <- tmp_n
    tmp_p <- ph
    ph <- pc
    pc <- tmp_p
  }
  h <- stats::dbinom(0:nh, nh, ph)
  custom <- stats::dbinom(0:nc, nc, pc)
  mass <- numeric(nh + nc + 1L)
  idx_h <- which(h > 0)
  span <- 0:nc
  for (i in idx_h) {
    j <- i + span
    mass[j] <- mass[j] + h[i] * custom
  }
  mass
}

#' Exact finite-population PMF of aggregate failures L
#'
#' Supports three dependence specifications:
#' - `shared = TRUE, c_gap = 0`: only H systems share trigger Z.
#' - `shared = FALSE`: independent triggers preserving marginal risks.
#' - `shared = TRUE, c_gap > 0`: both routes share Z with C conditional risk gap
#'   `c_gap`, preserving \eqn{\mathbb{E}[X_C] = p_C}.
#'
#' @param n Total deployed population (positive integer).
#' @param nh Number of H systems in `0:n`.
#' @param ph,pc Baseline/marginal probabilities in `[0, 1]`.
#' @param q Common-trigger probability in `[0, 1]`.
#' @param phi Conditional susceptibility \eqn{\phi_0} in `[0, 1]`.
#' @param shared Logical; if `FALSE`, replaces Z with independent triggers.
#' @param c_gap Non-negative increase in C failure probability under Z = 1.
#' @return Numeric probability vector of length `n + 1` for `L = 0, ..., n`.
loss_pmf <- function(n, nh, ph, pc, q, phi, shared = TRUE, c_gap = 0) {
  stopifnot(
    length(n) == 1L, length(nh) == 1L,
    is.finite(n), is.finite(nh),
    n > 0, n == floor(n),
    nh >= 0, nh <= n, nh == floor(nh),
    all(is.finite(c(ph, pc, q, phi, c_gap))),
    all(c(ph, pc, q, phi) >= 0 & c(ph, pc, q, phi) <= 1),
    is.logical(shared), length(shared) == 1L, !is.na(shared)
  )
  nc <- n - nh
  if (!shared) {
    return(binomial_sum(nh, nc, ph + q * (1 - ph) * phi, pc))
  }
  c0 <- pc - q * c_gap
  c1 <- pc + (1 - q) * c_gap
  stopifnot(c_gap >= 0, c0 >= 0, c1 <= 1)
  (1 - q) * binomial_sum(nh, nc, ph, c0) +
    q * binomial_sum(nh, nc, ph + (1 - ph) * phi, c1)
}

#' Exact finite-population loss summary (mean, variance, ES, exceedance)
#'
#' Implements exact finite-N counterparts for mean, variance, ES, and exceedance.
#'
#' @inheritParams loss_pmf
#' @param alpha Tail confidence level in `(0, 1)`.
#' @param kappa Exceedance threshold in `(0, 1)`.
#' @return One-row data frame of exact finite-population risk summaries.
loss_finite <- function(n, nh, ph, pc, q, phi, alpha, kappa,
                        shared = TRUE, c_gap = 0) {
  stopifnot(length(kappa) == 1L, is.finite(kappa), kappa > 0, kappa < 1)
  mass <- loss_pmf(n, nh, ph, pc, q, phi, shared = shared, c_gap = c_gap)
  x <- (0:n) / n
  m <- sum(x * mass)
  data.frame(
    n = as.integer(n),
    nh = as.integer(nh),
    share = nh / n,
    shared = shared,
    c_gap = c_gap,
    mean_loss = m,
    variance = sum((x - m)^2 * mass),
    es = upper_es(x, mass, alpha),
    exceedance = sum(mass[x >= kappa])
  )
}

#' Limiting expected-shortfall slope under shared C exposure
#'
#' Computes the slope of limiting ES with respect
#' to adoption share `s` when C shares the same binary trigger Z with
#' conditional risk gap `c_gap`, preserving marginal risks.
#'
#' @param ph,pc,q,phi,alpha Layer 1 parameters.
#' @param c_gap Non-negative vector of C conditional risk gaps.
#' @return Data frame with mean slope, ES slope, and zero-slope threshold.
common_exposure_slope <- function(ph, pc, q, phi, alpha, c_gap) {
  stopifnot(
    length(ph) == 1L, length(pc) == 1L, length(q) == 1L,
    length(phi) == 1L, length(alpha) == 1L,
    length(c_gap) >= 1L,
    all(is.finite(c(ph, pc, q, phi, alpha, c_gap))),
    ph >= 0, ph <= 1, pc >= 0, pc <= 1,
    q >= 0, q <= 1, phi >= 0, phi <= 1,
    all(c_gap >= 0),
    pc - max(c_gap) * q >= 0,
    pc + max(c_gap) * (1 - q) <= 1,
    alpha > 0, alpha < 1
  )
  beta <- min(1, q / (1 - alpha))
  h_gap <- (1 - ph) * phi
  threshold <- if (beta > q) {
    (ph + beta * h_gap - pc) / (beta - q)
  } else {
    NA_real_
  }
  rel_gap <- if (h_gap > 0) c_gap / h_gap else rep(NA_real_, length(c_gap))
  rel_thresh <- if (h_gap > 0 && is.finite(threshold)) {
    threshold / h_gap
  } else {
    NA_real_
  }
  data.frame(
    c_gap = c_gap,
    relative_gap = rel_gap,
    mean_slope = ph + q * h_gap - pc,
    es_slope = ph + beta * h_gap - pc - (beta - q) * c_gap,
    zero_slope_gap = threshold,
    relative_threshold = rel_thresh
  )
}
