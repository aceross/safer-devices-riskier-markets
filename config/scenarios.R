### Parameter definitions and scenario builders.
### Units: years, deployed systems, and thousands of euros (EUR k).
###
### Note: The Layer 1 fixed-risk illustration and the coupled behavioural
### exercise deliberately use distinct failure probabilities. Keep both
### visible and separate.

#' Fixed-risk Layer 1 illustration parameters
#'
#' @format Named list with scalar failure probabilities (`ph`, `pc`), common
#'   trigger probability (`q`), conditional susceptibility (`phi`), tail
#'   confidence level (`alpha`), catastrophic threshold (`kappa`), and integer
#'   vector `market_sizes`.
illustration <- list(
  ph = 0.01,
  pc = 0.05,
  q = 0.02,
  phi = 0.50,
  alpha = 0.90,
  kappa = 0.20,
  market_sizes = c(50L, 500L)
)

#' Construct a baseline scenario parameter list
#'
#' @param route Conformity-assessment regime: `"B"` (shared NB queue, MDR
#'   Rule 11 + AI Act Art. 43(3)) or `"A"` (direct route-switching, AI Act
#'   Art. 43(1) biometrics).
#' @param lag Delay assignment rule: `"mean"` (mean-delay discounting)
#'   or `"gate"` (diagnostic alternative weighting unreviewed and reviewed
#'   cycles).
#' @return Named list of validated scalar model parameters.
scenario <- function(route = c("B", "A"), lag = c("mean", "gate")) {
  route <- match.arg(route)
  lag <- match.arg(lag)
  p <- list(
    route = route,
    lag = lag,
    ## Baseline moderate drift scenario
    delta = 0.35,
    ph0 = 0.02,
    pc0 = 0.04,
    pmax = 0.15,
    bh = 0.60,
    bc = 1.00,
    kh = 150,
    kc = 200,
    v = 100,
    D = 140 / (0.15 - 0.04),
    q = 0.02,
    phi = 0.50,
    sigma = 0.80 / (1 - 0.02 * 0.50),
    eta_h = 1,
    eta_c = 1,
    omega_h = 0.80,
    omega_c = 0.80,
    renewal = 0.20,
    servers = 3L,
    ## Illustrative choices completing the equilibrium system (not empirical)
    desk = 12L,
    initial_gap = 0,
    psi = 100,
    amort = 0.20,
    xi_mean = 40,
    xi_sd = 50,
    alpha = 0.95,
    kappa = 0.20
  )
  if (route == "A") {
    p$eta_h <- 0
    p$omega_h <- 0
    p$omega_c <- 1
  }
  p
}

#' Construct the rapid-drift scenario
#'
#' Changes drift, service means, waiting penalty, D, and desk size relative
#' to `scenario("B", lag)`. Equilibrium wait is solved endogenously.
#'
#' @param lag Delay assignment rule: `"mean"` or `"gate"`.
#' @return Named list of scenario parameters for the rapid-drift case.
rapid_scenario <- function(lag = c("mean", "gate")) {
  lag <- match.arg(lag)
  p <- scenario("B", lag)
  p$delta <- 0.70
  p$bh <- 0.70
  p$bc <- 1.15
  p$v <- 75
  p$D <- 450.5 / ((p$pmax - p$ph0) * p$sigma * (1 - p$q * p$phi))
  p$desk <- 9L
  p
}

#' Fixed-wait rebound onset cases
#'
#' @format Data frame with columns `case`, `delta`, `W`, `bh`, `v_over_k`,
#'   and `omega`.
fixed_wait_cases <- data.frame(
  case = c("slow", "moderate", "rapid_no_penalty", "rapid_penalty"),
  delta = c(0.20, 0.35, 0.70, 0.70),
  W = c(0.30, 0.80, 0.80, 0.80),
  bh = c(0.40, 0.70, 0.70, 0.70),
  v_over_k = c(0, 0.50, 0, 0.50),
  omega = 0.80,
  stringsAsFactors = FALSE
)

#' Deliberate multiple-equilibrium stress test for root enumeration
#'
#' Concentrates firm adaptation-cost dispersion between the two freeze points.
#'
#' @return Named list of scenario parameters with three steady-state roots.
multiple_root_case <- function() {
  p <- scenario("B", "mean")
  p$omega_h <- 0.40
  p$xi_mean <- 50.4
  p$xi_sd <- 0.35
  p
}

#' Experimental design table for DES queue validation
#'
#' Each cell carries a stable string `cell_id` so substream RNG seeding does
#' not depend on row ordering or parallel worker count.
#'
#' @param servers Integer vector of parallel server counts.
#' @param rho Numeric vector of target traffic intensities in `(0, 1)`.
#' @param mix Character vector of service-time mix labels (`"baseline"`,
#'   `"stress"`).
#' @return Data frame with one row per `(servers, rho, mix)` design cell.
queue_validation_design <- function(servers = c(1L, 2L, 3L, 5L),
                                    rho = c(0.50, 0.75, 0.90),
                                    mix = c("baseline", "stress")) {
  design <- expand.grid(
    servers = as.integer(servers),
    rho = rho,
    mix = mix,
    stringsAsFactors = FALSE
  )
  design$bh <- ifelse(design$mix == "baseline", 0.60, 0.20)
  design$bc <- 1.60 - design$bh
  ## Equal arrival shares and mean service time of 0.80 yr across all cells.
  design$each_rate <- design$rho * design$servers / (design$bh + design$bc)
  design$cell_id <- sprintf(
    "c%d_rho%03d_%s",
    design$servers,
    as.integer(round(100 * design$rho)),
    design$mix
  )
  design
}

#' Bounded dimensionless parameter envelopes for Phase 2 GSA
#'
#' Defines defensible bounded intervals for global sensitivity analysis. Route A excludes `omega_h` because legal regime A fixes `eta_h = 0`,
#' `omega_h = 0`, and `omega_c = 1`. Includes null boundaries (`bc_ratio = 1`,
#' `kc_ratio = 1`, `v_over_k = 0`, `c_gap_ratio = 0`, `sigma = 1`) so GSA
#' directly tests whether assumed route asymmetries drive sign reversals.
#'
#' @param route Conformity-assessment regime: `"B"` or `"A"`.
#' @param regime Renewal-load regime: `"standard"` (`[0.15, 0.25]`) or
#'   `"surge"` (`[0.15, 0.35]`).
#' @param include_dummy Logical; if `TRUE`, appends an independent `dummy`
#'   control parameter on `[0, 1]` to measure the empirical finite-sample noise
#'   floor in Sobol and Borgonovo tables.
#' @return Data frame with columns `name`, `lower`, `upper`, `role`,
#'   `log_scale`, and `description`.
gsa_parameter_bounds <- function(route = c("B", "A"),
                                 regime = c("standard", "surge"),
                                 include_dummy = FALSE) {
  route <- match.arg(route)
  regime <- match.arg(regime)
  stopifnot(
    is.logical(include_dummy), length(include_dummy) == 1L,
    !is.na(include_dummy)
  )
  ren_hi <- if (regime == "standard") 0.25 else 0.35
  rows <- data.frame(
    name = c(
      "delta", "bh", "bc_ratio", "renewal", "cost_h_ratio", "kc_ratio",
      "v_over_k", "sigma", "xi_sd", "c_gap_ratio", "q", "phi"
    ),
    lower = c(
      0.15, 0.30, 1.00, 0.15, 0.10, 1.00,
      0.00, 0.50, 10.0, 0.00, 0.005, 0.20
    ),
    upper = c(
      0.80, 1.00, 2.00, ren_hi, 0.85, 1.60,
      1.00, 1.00, 80.0, 1.00, 0.05, 0.80
    ),
    role = c(
      "continuous", "continuous", "continuous", "continuous", "continuous",
      "continuous", "continuous", "continuous", "continuous", "layer1",
      "layer1", "layer1"
    ),
    log_scale = c(
      TRUE, TRUE, FALSE, TRUE, FALSE, FALSE,
      FALSE, FALSE, TRUE, FALSE, TRUE, FALSE
    ),
    description = c(
      "Drift decay rate (yr^-1)",
      "Route H mean review time (yr)",
      "Service time ratio b_C / b_H (1 = null)",
      "Entry and renewal rate per system (yr^-1)",
      "Dimensionless cost ratio a_{H,0}",
      "Update cost ratio K_C / K_H (1 = null)",
      "Delay penalty ratio v / K_H (0 = null)",
      "Private risk weight sigma in (0, 1]",
      "Adaptation cost dispersion xi_sd",
      "Shared C exposure ratio c_gap / h_gap",
      "Common-mode trigger probability q",
      "Conditional H susceptibility phi_0"
    ),
    stringsAsFactors = FALSE
  )
  if (route == "B") {
    rows <- rbind(
      rows,
      data.frame(
        name = "omega_h",
        lower = 0.20,
        upper = 0.80,
        role = "continuous",
        log_scale = FALSE,
        description = "Route H update review probability omega_H",
        stringsAsFactors = FALSE
      )
    )
  }
  if (include_dummy) {
    rows <- rbind(
      rows,
      data.frame(
        name = "dummy",
        lower = 0.0,
        upper = 1.0,
        role = "dummy",
        log_scale = FALSE,
        description = "Planted independent null control",
        stringsAsFactors = FALSE
      )
    )
  }
  rownames(rows) <- NULL
  rows
}

#' Clamp relative shared C exposure onto the valid probability domain
#'
#' Maps `c_gap_ratio` in `[0, 1]` onto
#' `[0, min(h_gap, pc / q, (1 - pc) / (1 - q))]` so conditional risks
#' `c0 = pc - q * c_gap >= 0` and `c1 = pc + (1 - q) * c_gap <= 1` hold
#' everywhere including extreme boundary draws.
#'
#' @param c_gap_ratio Numeric scalar or vector in `[0, 1]`.
#' @param ph,pc Idiosyncratic failure probabilities in `[0, 1]`.
#' @param q Common-trigger probability in `[0, 1]`.
#' @param phi Conditional susceptibility of H systems in `[0, 1]`.
#' @return Numeric scalar or vector of admissible `c_gap` values.
clamp_c_gap <- function(c_gap_ratio, ph, pc, q, phi) {
  stopifnot(
    all(is.finite(c(c_gap_ratio, ph, pc, q, phi))),
    all(c_gap_ratio >= 0 & c_gap_ratio <= 1),
    all(ph >= 0 & ph <= 1),
    all(pc >= 0 & pc <= 1),
    all(q >= 0 & q <= 1),
    all(phi >= 0 & phi <= 1)
  )
  h_gap <- (1 - ph) * phi
  cap_lo <- ifelse(q > 0, pc / q, Inf)
  cap_hi <- ifelse(q < 1, (1 - pc) / (1 - q), Inf)
  max_gap <- pmax(0, pmin(h_gap, cap_lo, cap_hi))
  c_gap_ratio * max_gap
}

#' Map a unit-cube draw into a validated scenario under a chosen prior family
#'
#' Supports three defensible prior families over the same bounded envelope:
#' `"uniform"`, `"concentrated"` (symmetric `Beta(2, 2)`), and `"log_uniform"`
#' (log-uniform on strictly positive scale/rate rows with `log_scale == TRUE`,
#' linear uniform elsewhere to preserve zero boundaries).
#'
#' @param u Numeric vector in `[0, 1]` of length `nrow(bounds)`.
#' @param bounds Data frame returned by `gsa_parameter_bounds()`.
#' @param family Prior family: `"uniform"`, `"concentrated"`, or
#'   `"log_uniform"`.
#' @param base_p Base scenario list (e.g. `scenario("B", "mean")`).
#' @return List with validated scenario `p`, scalar `c_gap_ratio`, and named
#'   numeric vector `drawn` of mapped parameter coordinates.
map_gsa_draw <- function(u, bounds,
                         family = c("uniform", "concentrated", "log_uniform"),
                         base_p = scenario("B", "mean")) {
  family <- match.arg(family)
  stopifnot(
    is.data.frame(bounds),
    all(c("name", "lower", "upper", "role", "log_scale") %in% names(bounds)),
    is.numeric(u),
    length(u) == nrow(bounds),
    all(is.finite(u)),
    all(u >= 0 & u <= 1)
  )
  if (family == "concentrated") {
    t_val <- stats::qbeta(u, shape1 = 2, shape2 = 2)
    vals <- bounds$lower + t_val * (bounds$upper - bounds$lower)
  } else if (family == "log_uniform") {
    vals <- bounds$lower + u * (bounds$upper - bounds$lower)
    is_log <- bounds$log_scale
    if (any(is_log)) {
      stopifnot(all(bounds$lower[is_log] > 0))
      log_lo <- log(bounds$lower[is_log])
      log_hi <- log(bounds$upper[is_log])
      vals[is_log] <- exp(log_lo + u[is_log] * (log_hi - log_lo))
    }
  } else {
    vals <- bounds$lower + u * (bounds$upper - bounds$lower)
  }
  names(vals) <- bounds$name
  p <- base_p
  p$delta <- unname(vals[["delta"]])
  p$bh <- unname(vals[["bh"]])
  p$bc <- p$bh * unname(vals[["bc_ratio"]])
  p$renewal <- unname(vals[["renewal"]])
  p$sigma <- unname(vals[["sigma"]])
  p$xi_sd <- unname(vals[["xi_sd"]])
  p$q <- unname(vals[["q"]])
  p$phi <- unname(vals[["phi"]])
  ## Solve K_H from dimensionless cost ratio a_{H,0} = delta*K_H/(D_H*Delta_H).
  dh <- p$sigma * p$D * (1 - p$q * p$phi)
  delta_h <- p$pmax - p$ph0
  p$kh <- unname(vals[["cost_h_ratio"]]) * dh * delta_h / p$delta
  p$kc <- p$kh * unname(vals[["kc_ratio"]])
  p$v <- p$kh * unname(vals[["v_over_k"]])
  if ("omega_h" %in% names(vals)) {
    p$omega_h <- unname(vals[["omega_h"]])
  }
  if (p$route == "A") {
    p$eta_h <- 0
    p$omega_h <- 0
    p$omega_c <- 1
  }
  check_scenario(p)
  list(
    p = p,
    c_gap_ratio = unname(vals[["c_gap_ratio"]]),
    drawn = vals
  )
}
