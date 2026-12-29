### Structural sensitivity extensions across all model layers.
### - Layer 1 CCF: Beta-Binomial continuous susceptibility and M >= 2
###   correlated harmonised standards (pairwise trigger correlation rho_Z).
### - Layer 2A service laws: Gamma, Log-Normal, and Weibull DES reusing
###   unchanged src/fcfs_queue.cpp plus generalised Allen-Cunneen / exact M/G/1.
### - Layer 2B release timing: closed-form & MC renewal-reward cycle,
###   Poisson superseding queue, and FIFO self-queue timing models.
### - Layer 3 heterogeneity: Normal, Logistic, Student-t (df = 3), and
###   mean/variance-matched symmetric bimodal mixtures.
### Default core code paths remain byte-identical.

#' Exact finite-population PMF under Beta-Binomial H susceptibility
#'
#' Replaces conditional independent Binomial susceptibility under trigger
#' `Z = 1` with an exchangeable Beta-Binomial distribution matching mean
#' `phi_H = ph + (1 - ph) * phi` and intra-class correlation
#' `rho_intra` in `[0, 1)`. Reduces identically to `loss_pmf()` when
#' `rho_intra == 0`.
#'
#' @param n Total deployed population (positive integer).
#' @param nh Number of H systems in `0:n`.
#' @param ph,pc Baseline/marginal failure probabilities in `[0, 1]`.
#' @param q Common-trigger probability in `[0, 1]`.
#' @param phi Conditional susceptibility of H systems in `[0, 1]`.
#' @param rho_intra Intra-class correlation during `Z = 1` in `[0, 1)`.
#' @return Numeric probability vector of length `n + 1` for `L = 0, ..., n`.
loss_beta_binomial_pmf <- function(n, nh, ph, pc, q, phi, rho_intra = 0) {
  stopifnot(
    length(n) == 1L, length(nh) == 1L,
    is.finite(n), is.finite(nh),
    n > 0, n == floor(n),
    nh >= 0, nh <= n, nh == floor(nh),
    all(is.finite(c(ph, pc, q, phi, rho_intra))),
    all(c(ph, pc, q, phi) >= 0 & c(ph, pc, q, phi) <= 1),
    rho_intra >= 0, rho_intra < 1
  )
  if (rho_intra == 0) {
    return(loss_pmf(n, nh, ph, pc, q, phi, shared = TRUE, c_gap = 0))
  }
  nc <- n - nh
  phi_h <- ph + (1 - ph) * phi
  pmf_ord <- binomial_sum(nh, nc, ph, pc)
  if (nh == 0L || phi_h == 0 || phi_h == 1) {
    pmf_shock <- binomial_sum(nh, nc, phi_h, pc)
    return((1 - q) * pmf_ord + q * pmf_shock)
  }
  ## Beta-Binomial parameters matching mean phi_h and correlation rho_intra.
  tau <- (1 - rho_intra) / rho_intra
  alpha_b <- phi_h * tau
  beta_b <- (1 - phi_h) * tau
  k <- 0:nh
  log_bb <- lchoose(nh, k) +
    lbeta(k + alpha_b, nh - k + beta_b) -
    lbeta(alpha_b, beta_b)
  h_mass <- exp(log_bb)
  h_mass <- h_mass / sum(h_mass)
  c_mass <- stats::dbinom(0:nc, nc, pc)
  pmf_shock <- numeric(n + 1L)
  idx_h <- which(h_mass > 0)
  span <- 0:nc
  for (i in idx_h) {
    j <- i + span
    pmf_shock[j] <- pmf_shock[j] + h_mass[i] * c_mass
  }
  (1 - q) * pmf_ord + q * pmf_shock
}

#' Limiting loss risk under M correlated harmonised standards
#'
#' Models `M >= 1` equal-share standards whose binary triggers `(Z_1, ..., Z_M)`
#' share exact marginal probability `q` and exact pairwise correlation `rho_z`
#' via a common-vs-independent Bernoulli mixture: with probability `rho_z` all
#' `M` standards trigger jointly; with probability `1 - rho_z` they trigger
#' independently. Mean loss is invariant across `(M, rho_z)`; shock variance
#' scales as `rho_z + (1 - rho_z) / M` (exact `1 / M` decay when `rho_z = 0`).
#' Reduces identically to `loss_limit()` when `M = 1` or `rho_z = 1`.
#'
#' @param s Scalar adoption share in `[0, 1]`.
#' @param ph,pc,q,phi,alpha Layer 1 parameters.
#' @param m_standards Positive integer count of harmonised standards `M`.
#' @param rho_z Pairwise trigger correlation in `[0, 1]`.
#' @return One-row data frame with `mean_loss`, `variance`, `es`,
#'   `m_standards`, `rho_z`, and `variance_factor`.
loss_multi_standard <- function(s, ph, pc, q, phi, alpha,
                                m_standards = 1L, rho_z = 1.0) {
  stopifnot(
    length(s) == 1L, is.finite(s), s >= 0, s <= 1,
    all(is.finite(c(ph, pc, q, phi, alpha, rho_z))),
    ph >= 0, ph <= 1, pc >= 0, pc <= 1,
    q >= 0, q <= 1, phi >= 0, phi <= 1,
    alpha > 0, alpha < 1,
    length(m_standards) == 1L, is.finite(m_standards),
    m_standards >= 1, m_standards == floor(m_standards),
    rho_z >= 0, rho_z <= 1
  )
  m_int <- as.integer(m_standards)
  k <- 0:m_int
  mass_ind <- stats::dbinom(k, size = m_int, prob = q)
  mass_com <- numeric(m_int + 1L)
  mass_com[1L] <- 1 - q
  mass_com[m_int + 1L] <- q
  mass <- (1 - rho_z) * mass_ind + rho_z * mass_com

  inc <- (1 - ph) * phi
  losses <- (1 - s) * pc + s * (ph + (k / m_int) * inc)
  mean_loss <- sum(losses * mass)
  var_loss <- sum((losses - mean_loss)^2 * mass)
  es_val <- upper_es(losses, mass, alpha)
  data.frame(
    share = s,
    m_standards = m_int,
    rho_z = rho_z,
    variance_factor = rho_z + (1 - rho_z) / m_int,
    mean_loss = mean_loss,
    variance = var_loss,
    es = es_val,
    stringsAsFactors = FALSE
  )
}

#' Solve Weibull shape parameter matching a target squared CV
#'
#' @param cv2 Positive scalar squared coefficient of variation.
#' @return Positive Weibull shape parameter `k`.
weibull_shape_from_cv2 <- function(cv2) {
  if (abs(cv2 - 1) < 1e-12) return(1.0)
  obj <- function(k) {
    exp(lgamma(1 + 2 / k) - 2 * lgamma(1 + 1 / k)) - 1 - cv2
  }
  lo <- 0.05
  hi <- 20.0
  while (obj(lo) < 0 && lo > 1e-4) lo <- lo / 2
  while (obj(hi) > 0 && hi < 500) hi <- hi * 2
  stats::uniroot(obj, c(lo, hi), tol = 1e-12)$root
}

#' Draw positive service durations matching exact mean and squared CV
#'
#' @param n Positive integer sample size.
#' @param mean Positive scalar mean service duration.
#' @param cv2 Positive scalar squared coefficient of variation `C_S^2`.
#' @param dist Distribution family: `"gamma"`, `"lognormal"`, or `"weibull"`.
#' @return Numeric vector of length `n` with positive durations.
rservice_general <- function(n, mean, cv2,
                             dist = c("gamma", "lognormal", "weibull")) {
  dist <- match.arg(dist)
  stopifnot(
    length(n) == 1L, is.finite(n), n >= 1, n == floor(n),
    length(mean) == 1L, is.finite(mean), mean > 0,
    length(cv2) == 1L, is.finite(cv2), cv2 > 0
  )
  n <- as.integer(n)
  if (dist == "gamma") {
    return(stats::rgamma(n, shape = 1 / cv2, scale = mean * cv2))
  }
  if (dist == "lognormal") {
    sig2 <- log1p(cv2)
    mu <- log(mean) - 0.5 * sig2
    return(stats::rlnorm(n, meanlog = mu, sdlog = sqrt(sig2)))
  }
  k <- weibull_shape_from_cv2(cv2)
  scale <- mean / exp(lgamma(1 + 1 / k))
  stats::rweibull(n, shape = k, scale = scale)
}

#' Generalised Allen-Cunneen / exact M/G/1 Pollaczek-Khinchine wait formula
#'
#' Replaces exponential second moment `b_j^2` with `0.5 * (1 + cv2_j) * b_j^2`.
#' Exact for `M/G/1` (`c = 1`) and identical to `queue_wait()` when
#' `cv2_h == 1` and `cv2_c == 1`.
#'
#' @param h,custom Aggregate Poisson arrival rates for routes H and C (yr^-1).
#' @param bh,bc Mean service times (years).
#' @param servers Positive integer server count `c`.
#' @param cv2_h,cv2_c Positive squared coefficients of variation
#'   \eqn{C_{S,j}^2}.
#' @return List with numeric vectors `wait` (years) and `rho` (utilisation).
queue_wait_general <- function(h, custom, bh, bc, servers,
                               cv2_h = 1, cv2_c = 1) {
  if (any(!is.finite(h)) || any(h < 0) ||
      any(!is.finite(custom)) || any(custom < 0) ||
      length(bh) != 1L || !is.finite(bh) || bh <= 0 ||
      length(bc) != 1L || !is.finite(bc) || bc <= 0 ||
      length(cv2_h) != 1L || !is.finite(cv2_h) || cv2_h <= 0 ||
      length(cv2_c) != 1L || !is.finite(cv2_c) || cv2_c <= 0 ||
      length(servers) != 1L || !is.finite(servers) ||
      servers < 1 || servers != floor(servers)) {
    stop("Invalid generalised queueing inputs.")
  }
  a <- h * bh + custom * bc
  rho <- a / servers
  m2 <- 0.5 * (1 + cv2_h) * h * bh^2 + 0.5 * (1 + cv2_c) * custom * bc^2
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

#' Simulate one replication of a two-class M/G/c FCFS queue
#'
#' Reuses unchanged `fcfs_mean_wait_cpp()` in `src/fcfs_queue.cpp`.
#'
#' @param h,custom Arrival rates for classes H and C (yr^-1).
#' @param bh,bc Mean service times (years).
#' @param servers Positive integer server count.
#' @param warmup Non-negative integer burn-in job count.
#' @param jobs Positive integer retained job count.
#' @param cv2_h,cv2_c Positive squared coefficients of variation.
#' @param dist Service law: `"gamma"`, `"lognormal"`, or `"weibull"`.
#' @param engine `"rcpp"` (default) or `"r"`.
#' @return Scalar post-warmup mean queueing wait (years).
simulate_wait_general <- function(h, custom, bh, bc, servers, warmup, jobs,
                                  cv2_h = 1, cv2_c = 1,
                                  dist = c("gamma", "lognormal", "weibull"),
                                  engine = c("rcpp", "r")) {
  dist <- match.arg(dist)
  engine <- match.arg(engine)
  total <- h + custom
  stopifnot(
    length(h) == 1L, length(custom) == 1L,
    is.finite(h), is.finite(custom), h >= 0, custom >= 0, total > 0,
    bh > 0, bc > 0, cv2_h > 0, cv2_c > 0,
    servers >= 1, servers == floor(servers),
    h * bh + custom * bc < servers,
    jobs > 0, jobs == floor(jobs), warmup >= 0, warmup == floor(warmup)
  )
  n <- as.integer(jobs + warmup)
  arrival <- cumsum(stats::rexp(n, rate = total))
  is_h <- stats::runif(n) < (h / total)
  service <- numeric(n)
  n_h <- sum(is_h)
  n_c <- n - n_h
  if (n_h > 0L) {
    service[is_h] <- rservice_general(n_h, bh, cv2_h, dist = dist)
  }
  if (n_c > 0L) {
    service[!is_h] <- rservice_general(n_c, bc, cv2_c, dist = dist)
  }
  if (engine == "rcpp") {
    load_fcfs_cpp()
    return(.DES_ENV$fcfs_mean_wait_cpp(
      arrival, service, as.integer(servers), as.integer(warmup)
    ))
  }
  waits <- fcfs_waits_r(arrival, service, as.integer(servers))
  mean(waits[as.integer(warmup) + seq_len(as.integer(jobs))])
}

#' Closed-form post-deployment renewal-reward cycle risk and freshness
#'
#' For candidate interval `T_int`, review probability `omega`, and review lag
#' `d = W + b`, the expected cycle length is `T_int + omega * d`. During a
#' reviewed cycle the prior version ages across `[T_int, T_int + d]` while the
#' fresh update runs across `[d, d + T_int]`.
#'
#' @param T_int Positive inter-update interval (years).
#' @param W Non-negative queueing wait (years).
#' @param delta Positive drift decay rate (yr^-1).
#' @param omega Review probability in `[0, 1]`.
#' @param b Positive mean service time (years).
#' @param pmax,delta_p Long-run risk ceiling and fresh-update improvement.
#' @return Named list with `cycle_len`, `freshness_eff`, and `risk`.
renewal_cycle_metrics <- function(T_int, W, delta, omega, b, pmax, delta_p) {
  stopifnot(
    all(is.finite(c(T_int, W, delta, omega, b, pmax, delta_p))),
    T_int > 0, W >= 0, delta > 0, omega >= 0, omega <= 1, b > 0,
    delta_p >= 0, pmax >= delta_p
  )
  d <- W + b
  cyc <- T_int + omega * d
  int_t <- (-expm1(-delta * T_int)) / delta
  int_d <- (-expm1(-delta * d)) / delta
  reward <- (1 - omega) * int_t +
    omega * (exp(-delta * d) * int_t + exp(-delta * T_int) * int_d)
  f_eff <- reward / cyc
  list(
    cycle_len = cyc,
    freshness_eff = f_eff,
    risk = pmax - delta_p * f_eff
  )
}

#' Simulate stochastic update release timing and ergodic failure risk
#'
#' Contrasts four stochastic deployment processes against deterministic
#' `mean` and `gate` delay models:
#' - `"renewal_cycle"`: exact renewal-reward cycles of length `T + Z*(W + b)`.
#' - `"inplace_slot"`: Poisson candidate stream where an arriving reviewed
#'   patch replaces any unstarted queued filing in its existing FCFS slot
#'   `[t_i, t_i + W)` before `Exp(1 / b)` active service, shedding obsolete
#'   server load while preserving queue order.
#' - `"poisson_supersede"`: parallel overlapping review (`M/M/inf`) where each
#'   reviewed patch faces independent `Exp(1 / (W + b))` lag (`0%` server load
#'   shed).
#' - `"fifo_self"`: serial per-certificate blocking where at most one reviewed
#'   filing may be pending across `W + b` at a time.
#'
#' @param rate Positive candidate update rate (yr^-1).
#' @param W Non-negative queueing wait (years).
#' @param delta Positive drift decay rate (yr^-1).
#' @param omega Review probability in `[0, 1]`.
#' @param b Positive mean service time (years).
#' @param pmax,delta_p Long-run risk ceiling and fresh-update improvement.
#' @param n_events Integer number of simulated update cycles/events.
#' @param mode Timing mechanism (`"renewal_cycle"`, `"poisson_supersede"`,
#'   `"fifo_self"`, or `"inplace_slot"`).
#' @param seed Integer RNG seed.
#' @return One-row data frame with `mode`, `mode_label`, `mean_risk`,
#'   `mean_cycle_len`, `n_deployed`, and `server_shed_pct`.
simulate_release_timing <- function(rate, W, delta, omega, b, pmax, delta_p,
                                    n_events = 2000L,
                                    mode = c(
                                      "renewal_cycle",
                                      "poisson_supersede",
                                      "fifo_self",
                                      "inplace_slot"
                                    ),
                                    seed = 1L) {
  mode <- match.arg(mode)
  stopifnot(
    length(n_events) == 1L, is.finite(n_events), n_events >= 100,
    rate > 0, W >= 0, delta > 0, omega >= 0, omega <= 1, b > 0,
    delta_p >= 0, pmax >= delta_p
  )
  mode_labels <- c(
    renewal_cycle = "Exact renewal-reward cycle",
    inplace_slot = "In-place queued-slot replacement",
    poisson_supersede = "Parallel overlapping review (M/M/inf)",
    fifo_self = "Serial per-certificate blocking"
  )
  m_label <- unname(mode_labels[mode])
  n_events <- as.integer(n_events)
  d <- W + b
  t_int <- 1 / rate

  withr::with_seed(
    as.integer(seed),
    {
      if (mode == "renewal_cycle") {
        z <- as.numeric(stats::runif(n_events) < omega)
        lens <- t_int + z * d
        int_t <- (-expm1(-delta * t_int)) / delta
        int_d <- (-expm1(-delta * d)) / delta
        rewards <- (1 - z) * int_t +
          z * (exp(-delta * d) * int_t + exp(-delta * t_int) * int_d)
        f_bar <- sum(rewards) / sum(lens)
        return(data.frame(
          mode = mode,
          mode_label = m_label,
          mean_risk = pmax - delta_p * f_bar,
          mean_cycle_len = mean(lens),
          n_deployed = n_events,
          server_shed_pct = 0.0,
          stringsAsFactors = FALSE
        ))
      }

      arr <- cumsum(stats::rexp(n_events, rate = rate))
      reviewed <- stats::runif(n_events) < omega
      if (mode == "inplace_slot") {
        srv <- stats::rexp(n_events, rate = 1 / b)
        rel <- numeric(n_events)
        keep <- rep(TRUE, n_events)
        has_unstarted <- FALSE
        unstarted_idx <- NA_integer_
        unstarted_start <- -Inf
        n_rev <- sum(reviewed)
        n_sup <- 0L
        for (i in seq_len(n_events)) {
          t_now <- arr[i]
          if (has_unstarted && t_now >= unstarted_start) {
            has_unstarted <- FALSE
          }
          if (!reviewed[i]) {
            rel[i] <- t_now
          } else if (has_unstarted && t_now < unstarted_start) {
            keep[unstarted_idx] <- FALSE
            n_sup <- n_sup + 1L
            unstarted_idx <- i
            rel[i] <- unstarted_start + srv[i]
          } else {
            has_unstarted <- TRUE
            unstarted_idx <- i
            unstarted_start <- t_now + W
            rel[i] <- unstarted_start + srv[i]
          }
        }
        arr_use <- arr[keep]
        rel_use <- rel[keep]
        shed_pct <- if (n_rev > 0L) 100.0 * n_sup / n_rev else 0.0
      } else {
        lags <- ifelse(reviewed, stats::rexp(n_events, rate = 1 / d), 0)
        if (mode == "poisson_supersede") {
          rel <- arr + lags
        } else {
          rel <- numeric(n_events)
          free_t <- 0
          for (i in seq_len(n_events)) {
            if (reviewed[i]) {
              start_t <- max(arr[i], free_t)
              rel[i] <- start_t + lags[i]
              free_t <- rel[i]
            } else {
              rel[i] <- arr[i]
            }
          }
        }
        arr_use <- arr
        rel_use <- rel
        shed_pct <- 0.0
      }
      n_use <- length(rel_use)
      ord <- order(rel_use)
      rel_s <- rel_use[ord]
      birth_s <- arr_use[ord]
      warmup <- as.integer(n_use %/% 5L)
      tot_reward <- 0
      tot_time <- 0
      n_dep <- 0L
      if (n_use >= 2L) {
        cur_birth <- birth_s[1L]
        cur_t <- rel_s[1L]
        for (k in seq.int(2L, n_use)) {
          t_next <- rel_s[k]
          if (birth_s[k] > cur_birth && t_next > cur_t) {
            if (k > warmup) {
              age0 <- max(0, cur_t - cur_birth)
              dt <- t_next - cur_t
              tot_reward <- tot_reward +
                exp(-delta * age0) * (-expm1(-delta * dt)) / delta
              tot_time <- tot_time + dt
              n_dep <- n_dep + 1L
            }
            cur_birth <- birth_s[k]
            cur_t <- t_next
          }
        }
      }
      f_bar <- if (tot_time > 0) tot_reward / tot_time else 0
      data.frame(
        mode = mode,
        mode_label = m_label,
        mean_risk = pmax - delta_p * f_bar,
        mean_cycle_len = if (n_dep > 0L) tot_time / n_dep else NA_real_,
        n_deployed = n_dep,
        server_shed_pct = shed_pct,
        stringsAsFactors = FALSE
      )
    },
    .rng_kind = "L'Ecuyer-CMRG",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
}

#' Adoption share CDF across alternative firm-heterogeneity distributions
#'
#' All four families share exact mean `xi_mean` and standard deviation `xi_sd`:
#' - `"normal"`: exact `stats::pnorm()` (Phase 1 parity).
#' - `"logistic"`: scale `xi_sd * sqrt(3) / pi`.
#' - `"student_t"`: `df = 3`, scale `xi_sd / sqrt(3)`.
#' - `"bimodal"`: symmetric 50/50 Normal mixture at `xi_mean +/- 0.8 * xi_sd`
#'   with component sd `0.6 * xi_sd` (`0.8^2 + 0.6^2 = 1`).
#'
#' @param gap Numeric vector of net cost advantage of route H over C.
#' @param xi_mean Scalar mean adaptation cost.
#' @param xi_sd Positive scalar standard deviation of adaptation cost.
#' @param dist Distribution family string.
#' @return Numeric vector of adoption shares in `[0, 1]`.
adoption_share <- function(gap, xi_mean, xi_sd,
                           dist = c(
                             "normal", "logistic", "student_t", "bimodal"
                           )) {
  dist <- match.arg(dist)
  stopifnot(
    is.numeric(gap), all(is.finite(gap)),
    length(xi_mean) == 1L, is.finite(xi_mean),
    length(xi_sd) == 1L, is.finite(xi_sd), xi_sd > 0
  )
  if (dist == "normal") {
    return(stats::pnorm(gap, mean = xi_mean, sd = xi_sd))
  }
  if (dist == "logistic") {
    return(stats::plogis(gap, location = xi_mean, scale = xi_sd * sqrt(3) / pi))
  }
  if (dist == "student_t") {
    return(stats::pt((gap - xi_mean) / (xi_sd / sqrt(3)), df = 3))
  }
  0.5 * stats::pnorm(gap, mean = xi_mean - 0.8 * xi_sd, sd = 0.6 * xi_sd) +
    0.5 * stats::pnorm(gap, mean = xi_mean + 0.8 * xi_sd, sd = 0.6 * xi_sd)
}

#' Structural experiment: non-exponential DES vs generalised Allen-Cunneen
#'
#' @param reps Independent replications per cell.
#' @param warmup Burn-in jobs discarded per replication.
#' @param jobs Retained jobs per replication.
#' @param seed Master RNG seed.
#' @return Data frame comparing `approx` against `simulated` across `dist`,
#'   `cv2`, and `servers`.
run_structural_service_experiment <- function(reps = 12L, warmup = 5000L,
                                              jobs = 60000L,
                                              seed = 20261224L) {
  grid <- expand.grid(
    servers = c(1L, 3L),
    cv2 = c(0.25, 1.0, 2.0, 4.0),
    dist = c("gamma", "lognormal", "weibull"),
    stringsAsFactors = FALSE
  )
  bh <- 0.60
  bc <- 1.00
  rho <- 0.75
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    each_rate <- rho * g$servers / (bh + bc)
    approx <- queue_wait_general(
      each_rate, each_rate, bh, bc, g$servers, g$cv2, g$cv2
    )$wait
    cid <- sprintf("c%d_cv%03d_%s", g$servers, as.integer(100 * g$cv2), g$dist)
    sims <- vapply(seq_len(reps), function(r) {
      rseed <- cell_rep_seed(seed, cid, r)
      withr::with_seed(
        rseed,
        simulate_wait_general(
          each_rate, each_rate, bh, bc, g$servers, warmup, jobs,
          cv2_h = g$cv2, cv2_c = g$cv2, dist = g$dist, engine = "rcpp"
        ),
        .rng_kind = "L'Ecuyer-CMRG",
        .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection"
      )
    }, numeric(1))
    avg <- mean(sims)
    se <- stats::sd(sims) / sqrt(reps)
    half <- stats::qt(0.975, df = reps - 1L) * se
    data.frame(
      servers = as.integer(g$servers),
      rho = rho,
      dist = g$dist,
      cv2 = g$cv2,
      approx = approx,
      simulated = avg,
      mc_se = se,
      lo = avg - half,
      hi = avg + half,
      rel_error = (approx - avg) / avg,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Structural experiment: Beta-Binomial CCF and M-standard correlation matrix
#'
#' @param a Illustration parameter list (defaults to `illustration`).
#' @return Data frame combining Beta-Binomial (`n = 500`, `s = 0.6`) and
#'   multi-standard limiting summaries across `m_standards` and `rho_z`.
run_structural_ccf_experiment <- function(a = illustration) {
  n <- 500L
  nh <- 300L
  x <- (0:n) / n
  bb_rows <- lapply(c(0, 0.05, 0.15, 0.30, 0.50), function(ri) {
    pmf <- loss_beta_binomial_pmf(
      n, nh, a$ph, a$pc, a$q, a$phi, rho_intra = ri
    )
    m <- sum(x * pmf)
    data.frame(
      spec = "beta_binomial",
      share = nh / n,
      param_name = "rho_intra",
      param_value = ri,
      m_standards = 1L,
      rho_z = NA_real_,
      mean_loss = m,
      variance = sum((x - m)^2 * pmf),
      es_90 = upper_es(x, pmf, alpha = a$alpha),
      stringsAsFactors = FALSE
    )
  })

  mg <- expand.grid(
    m_standards = c(1L, 2L, 4L, 8L),
    rho_z = c(0, 0.25, 0.50, 0.75, 1.0),
    stringsAsFactors = FALSE
  )
  ms_rows <- lapply(seq_len(nrow(mg)), function(i) {
    res <- loss_multi_standard(
      0.60, a$ph, a$pc, a$q, a$phi, a$alpha,
      m_standards = mg$m_standards[i],
      rho_z = mg$rho_z[i]
    )
    data.frame(
      spec = "multi_standard",
      share = res$share,
      param_name = "rho_z",
      param_value = res$rho_z,
      m_standards = res$m_standards,
      rho_z = res$rho_z,
      mean_loss = res$mean_loss,
      variance = res$variance,
      es_90 = res$es,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, c(bb_rows, ms_rows))
}

#' Structural experiment: stochastic release timing vs mean and gate delay
#'
#' @param seed Master RNG seed.
#' @return Data frame comparing mean failure risk across timing specifications.
run_structural_timing_experiment <- function(seed = 20261225L) {
  p <- scenario("B", "mean")
  delta_p <- p$pmax - p$ph0
  grid <- expand.grid(
    omega_h = c(0.40, 0.80),
    W = c(0.25, 0.75, 1.50, 3.00),
    stringsAsFactors = FALSE
  )
  rate <- 0.50
  x <- p$delta / rate
  decay_avg <- (-expm1(-x)) / x
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    om <- grid$omega_h[i]
    w <- grid$W[i]
    r_mean <- p$pmax - delta_p * freshness(w, p$delta, om, p$bh, "mean") *
      decay_avg
    r_gate <- p$pmax - delta_p * freshness(w, p$delta, om, p$bh, "gate") *
      decay_avg
    rc_ex <- renewal_cycle_metrics(
      1 / rate, w, p$delta, om, p$bh, p$pmax, delta_p
    )
    c_seed <- cell_rep_seed(seed, sprintf("w%.2f_om%.2f", w, om), 1L)
    s_rc <- simulate_release_timing(
      rate, w, p$delta, om, p$bh, p$pmax, delta_p,
      n_events = 4000L, mode = "renewal_cycle", seed = c_seed
    )
    s_sup <- simulate_release_timing(
      rate, w, p$delta, om, p$bh, p$pmax, delta_p,
      n_events = 4000L, mode = "poisson_supersede", seed = c_seed + 1L
    )
    s_fifo <- simulate_release_timing(
      rate, w, p$delta, om, p$bh, p$pmax, delta_p,
      n_events = 4000L, mode = "fifo_self", seed = c_seed + 2L
    )
    s_inp <- simulate_release_timing(
      rate, w, p$delta, om, p$bh, p$pmax, delta_p,
      n_events = 40000L, mode = "inplace_slot", seed = c_seed + 3L
    )
    data.frame(
      omega_h = om,
      W = w,
      rate = rate,
      mean_lag_risk = r_mean,
      gate_lag_risk = r_gate,
      renewal_exact_risk = rc_ex$risk,
      renewal_mc_risk = s_rc$mean_risk,
      supersede_mc_risk = s_sup$mean_risk,
      fifo_self_mc_risk = s_fifo$mean_risk,
      inplace_slot_mc_risk = s_inp$mean_risk,
      server_shed_pct = s_inp$server_shed_pct,
      parallel_shed_pct = s_sup$server_shed_pct,
      fifo_shed_pct = s_fifo$server_shed_pct,
      inplace_label = s_inp$mode_label,
      supersede_label = s_sup$mode_label,
      fifo_self_label = s_fifo$mode_label,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Structural experiment: alternative firm-heterogeneity distributions
#'
#' @return Data frame comparing coupled equilibrium and paired exemption step
#'   across `"normal"`, `"logistic"`, `"student_t"`, and `"bimodal"` `F_xi`.
run_structural_heterogeneity_experiment <- function() {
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
    st80 <- equilibria(p)
    p70 <- p
    p70$omega_h <- 0.70
    st70 <- equilibria(p70)
    w80 <- if (length(st80) == 1L) st80[[1L]]$W else NA_real_
    w70 <- if (length(st70) == 1L) st70[[1L]]$W else NA_real_
    sh80 <- if (length(st80) == 1L) st80[[1L]]$s else NA_real_
    data.frame(
      xi_dist = grid$dist[i],
      desk = as.integer(grid$desk[i]),
      roots_80 = length(st80),
      roots_70 = length(st70),
      wait_80 = w80,
      wait_70 = w70,
      share_80 = sh80,
      change_days = if (is.finite(w80) && is.finite(w70)) {
        365.25 * (w70 - w80)
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
