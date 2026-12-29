### Pure Base R Global Sensitivity Analysis (GSA) engine.
### Implements 30-bit digitally shifted (bitwise XOR) base-2 Sobol sequences
### (Joe & Kuo 2008 direction numbers), Morris (1991) elementary effects,
### Jansen (1999) / Saltelli et al. (2010) variance-based Sobol indices with
### bootstrap CIs, Plischke-Borgonovo-Smith (2013) given-data moment-
### independent delta indices with permutation bias subtraction, regime-safe
### equilibrium evaluation, and grid-resolution auditing.
### Keeps renv.lock lean with zero new CRAN dependencies.

## Official Joe & Kuo (2008) parameters (new-joe-kuo-6.21201, d = 2..32).
## Retrieved directly from https://web.maths.unsw.edu.au/~fkuo/sobol/.
## Dimension 1 uses the standard van der Corput base-2 sequence.
.JOE_KUO_PARAMS <- list(
  list(s = 1L, a = 0L, m = 1L),
  list(s = 2L, a = 1L, m = c(1L, 3L)),
  list(s = 3L, a = 1L, m = c(1L, 3L, 1L)),
  list(s = 3L, a = 2L, m = c(1L, 1L, 1L)),
  list(s = 4L, a = 1L, m = c(1L, 1L, 3L, 3L)),
  list(s = 4L, a = 4L, m = c(1L, 3L, 5L, 13L)),
  list(s = 5L, a = 2L, m = c(1L, 1L, 5L, 5L, 17L)),
  list(s = 5L, a = 4L, m = c(1L, 1L, 5L, 5L, 5L)),
  list(s = 5L, a = 7L, m = c(1L, 1L, 7L, 11L, 19L)),
  list(s = 5L, a = 11L, m = c(1L, 1L, 5L, 1L, 1L)),
  list(s = 5L, a = 13L, m = c(1L, 1L, 1L, 3L, 11L)),
  list(s = 5L, a = 14L, m = c(1L, 3L, 5L, 5L, 31L)),
  list(s = 6L, a = 1L, m = c(1L, 3L, 3L, 9L, 7L, 49L)),
  list(s = 6L, a = 13L, m = c(1L, 1L, 1L, 15L, 21L, 21L)),
  list(s = 6L, a = 16L, m = c(1L, 3L, 1L, 13L, 27L, 49L)),
  list(s = 6L, a = 19L, m = c(1L, 1L, 1L, 15L, 7L, 5L)),
  list(s = 6L, a = 22L, m = c(1L, 3L, 1L, 15L, 13L, 25L)),
  list(s = 6L, a = 25L, m = c(1L, 1L, 5L, 5L, 19L, 61L)),
  list(s = 7L, a = 1L, m = c(1L, 3L, 7L, 11L, 23L, 15L, 103L)),
  list(s = 7L, a = 4L, m = c(1L, 3L, 7L, 13L, 13L, 15L, 69L)),
  list(s = 7L, a = 7L, m = c(1L, 1L, 3L, 13L, 7L, 35L, 63L)),
  list(s = 7L, a = 8L, m = c(1L, 3L, 5L, 9L, 1L, 25L, 53L)),
  list(s = 7L, a = 14L, m = c(1L, 3L, 1L, 13L, 9L, 35L, 107L)),
  list(s = 7L, a = 19L, m = c(1L, 3L, 1L, 5L, 27L, 61L, 31L)),
  list(s = 7L, a = 21L, m = c(1L, 1L, 5L, 11L, 19L, 41L, 61L)),
  list(s = 7L, a = 28L, m = c(1L, 3L, 5L, 3L, 3L, 13L, 69L)),
  list(s = 7L, a = 31L, m = c(1L, 1L, 7L, 13L, 1L, 19L, 1L)),
  list(s = 7L, a = 32L, m = c(1L, 3L, 7L, 5L, 13L, 19L, 59L)),
  list(s = 7L, a = 37L, m = c(1L, 1L, 3L, 9L, 25L, 29L, 41L)),
  list(s = 7L, a = 41L, m = c(1L, 3L, 5L, 13L, 23L, 1L, 55L)),
  list(s = 7L, a = 42L, m = c(1L, 3L, 7L, 3L, 13L, 59L, 17L))
)

#' Compute base-2 Sobol direction numbers scaled to 30-bit integers
#'
#' @param dim_idx Dimension index in `1:32`.
#' @param bits Bit precision (defaults to `30L`, avoiding 32-bit overflow).
#' @return Integer vector of length `bits`.
sobol_direction_numbers <- function(dim_idx, bits = 30L) {
  v <- integer(bits)
  if (dim_idx == 1L) {
    for (j in seq_len(bits)) {
      v[j] <- bitwShiftL(1L, bits - j)
    }
    return(v)
  }
  spec <- .JOE_KUO_PARAMS[[dim_idx - 1L]]
  s <- spec$s
  a_val <- spec$a
  m <- spec$m
  for (j in seq_len(s)) {
    v[j] <- bitwShiftL(m[j], bits - j)
  }
  if (bits > s) {
    for (j in seq.int(s + 1L, bits)) {
      vj <- bitwXor(v[j - s], bitwShiftR(v[j - s], s))
      if (s > 1L) {
        for (k in seq_len(s - 1L)) {
          if (bitwAnd(bitwShiftR(a_val, s - 1L - k), 1L) != 0L) {
            vj <- bitwXor(vj, v[j - k])
          }
        }
      }
      v[j] <- vj
    }
  }
  v
}

#' Generate a digitally shifted base-2 Sobol matrix
#'
#' Uses official Joe & Kuo (2008) direction numbers up to 32 dimensions with
#' Gray-code sequencing and 30-bit Base R integer arithmetic (`2^30`). When
#' `seed` is non-`NULL`, applies a deterministic per-column 30-bit bitwise
#' digital shift (the base-2 Cranley-Patterson analogue for Sobol nets) under
#' `L'Ecuyer-CMRG`, preserving exact dyadic stratification and orthogonality.
#'
#' @param n Positive integer number of points.
#' @param d Positive integer dimension count (`1 <= d <= 32`).
#' @param skip Non-negative integer number of initial points to skip.
#' @param seed Optional integer seed for bitwise digital shift.
#' @return Numeric matrix of dimensions `c(n, d)` with entries in `[0, 1)`.
sobol_matrix <- function(n, d, skip = 0L, seed = NULL) {
  stopifnot(
    length(n) == 1L, is.finite(n), n >= 1, n == floor(n),
    length(d) == 1L, is.finite(d), d >= 1, d <= 32, d == floor(d),
    length(skip) == 1L, is.finite(skip), skip >= 0, skip == floor(skip)
  )
  n <- as.integer(n)
  d <- as.integer(d)
  skip <- as.integer(skip)
  bits <- 30L
  scale <- 1073741824.0
  total <- n + skip
  if (total >= scale) {
    stop("'n + skip' must be strictly less than 2^30.")
  }

  ## Precompute rightmost zero-bit index for each Gray-code transition.
  c_bits <- integer(max(0L, total - 1L))
  if (total > 1L) {
    idx <- seq.int(0L, total - 2L)
    pos <- rep(1L, length(idx))
    active <- bitwAnd(idx, 1L) != 0L
    while (any(active)) {
      idx[active] <- bitwShiftR(idx[active], 1L)
      pos[active] <- pos[active] + 1L
      active[active] <- bitwAnd(idx[active], 1L) != 0L
    }
    c_bits <- pos
  }

  out <- matrix(0.0, nrow = n, ncol = d)
  for (j in seq_len(d)) {
    v <- sobol_direction_numbers(j, bits = bits)
    x <- 0L
    if (skip == 0L) {
      out[1L, j] <- 0.0
    }
    if (total > 1L) {
      for (k in seq_len(total - 1L)) {
        x <- bitwXor(x, v[c_bits[k]])
        if (k >= skip) {
          out[k - skip + 1L, j] <- x / scale
        }
      }
    }
  }

  if (!is.null(seed)) {
    shifts <- withr::with_seed(
      as.integer(seed),
      as.integer(floor(stats::runif(d) * scale)),
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
    for (j in seq_len(d)) {
      xj <- as.integer(round(out[, j] * scale))
      out[, j] <- bitwXor(xj, shifts[j]) / scale
    }
  }
  out
}

#' Build a Saltelli-Jansen radial design (A, B, AB) from a 2d Sobol net
#'
#' @param n Positive integer base sample size per matrix.
#' @param d Positive integer parameter count (`1 <= d <= 16`).
#' @param skip Non-negative integer points skipped before sampling.
#' @param seed Optional integer seed for bitwise digital shift.
#' @return List with matrices `A` (`n x d`), `B` (`n x d`), and length-`d` list
#'   `AB` where `AB[[i]]` replaces column `i` of `A` with `B[, i]`.
sobol_radial_design <- function(n, d, skip = 0L, seed = NULL) {
  stopifnot(
    length(d) == 1L, is.finite(d), d >= 1, d <= 16, d == floor(d)
  )
  d <- as.integer(d)
  mat <- sobol_matrix(n, 2L * d, skip = skip, seed = seed)
  a_mat <- mat[, seq_len(d), drop = FALSE]
  b_mat <- mat[, seq.int(d + 1L, 2L * d), drop = FALSE]
  ab_list <- lapply(seq_len(d), function(i) {
    m <- a_mat
    m[, i] <- b_mat[, i]
    m
  })
  list(A = a_mat, B = b_mat, AB = ab_list)
}

#' Jansen (1999) / Saltelli et al. (2010) Sobol indices with bootstrap CIs
#'
#' Computes first-order (\eqn{S_i}) and total-effect (\eqn{S_{Ti}})
#' variance-based sensitivity indices:
#' \deqn{S_i = 1 - \frac{\frac{1}{2n}\sum (y_B - y_{A_B^{(i)}})^2}{V_Y}, \quad
#' S_{Ti} = \frac{\frac{1}{2n}\sum (y_A - y_{A_B^{(i)}})^2}{V_Y}.}
#' Returns `NA_real_` indices (with `total_var = 0`) when the output is
#' constant.
#'
#' @param y_a,y_b Numeric vectors of length `n` for matrices `A` and `B`.
#' @param y_ab List of `d` numeric vectors of length `n` for `AB[[i]]`.
#' @param param_names Optional character vector of length `d`.
#' @param boot Integer bootstrap replication count (`0L` disables CIs).
#' @param conf Confidence level in `(0, 1)`.
#' @param seed Integer seed for deterministic bootstrap resampling.
#' @return Data frame with `parameter`, `S`, `S_lo`, `S_hi`, `ST`, `ST_lo`,
#'   `ST_hi`, `n`, and `total_var`.
sobol_jansen <- function(y_a, y_b, y_ab, param_names = NULL,
                         boot = 200L, conf = 0.95, seed = 1L) {
  n <- length(y_a)
  d <- length(y_ab)
  stopifnot(
    is.numeric(y_a), is.numeric(y_b), is.list(y_ab),
    n >= 2L, length(y_b) == n, d >= 1L,
    all(is.finite(y_a)), all(is.finite(y_b)),
    all(vapply(y_ab, function(v) {
      is.numeric(v) && length(v) == n && all(is.finite(v))
    }, logical(1))),
    length(boot) == 1L, is.finite(boot), boot >= 0, boot == floor(boot),
    length(conf) == 1L, is.finite(conf), conf > 0, conf < 1
  )
  if (is.null(param_names)) {
    param_names <- paste0("x", seq_len(d))
  }
  stopifnot(length(param_names) == d)

  calc_pair <- function(ya, yb, yab_mat) {
    vy <- stats::var(c(ya, yb))
    if (!is.finite(vy) || vy <= 0) {
      return(list(s = rep(NA_real_, d), st = rep(NA_real_, d), vy = 0))
    }
    diff_b <- colMeans((yab_mat - yb)^2)
    diff_a <- colMeans((yab_mat - ya)^2)
    list(
      s = 1 - 0.5 * diff_b / vy,
      st = 0.5 * diff_a / vy,
      vy = vy
    )
  }

  yab_mat <- do.call(cbind, y_ab)
  est <- calc_pair(y_a, y_b, yab_mat)

  s_lo <- s_hi <- st_lo <- st_hi <- rep(NA_real_, d)
  if (boot > 0L && est$vy > 0) {
    boot <- as.integer(boot)
    s_boot <- matrix(NA_real_, nrow = boot, ncol = d)
    st_boot <- matrix(NA_real_, nrow = boot, ncol = d)
    withr::with_seed(
      as.integer(seed),
      {
        for (b in seq_len(boot)) {
          idx <- sample.int(n, size = n, replace = TRUE)
          res_b <- calc_pair(y_a[idx], y_b[idx], yab_mat[idx, , drop = FALSE])
          s_boot[b, ] <- res_b$s
          st_boot[b, ] <- res_b$st
        }
      },
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
    probs <- c((1 - conf) / 2, 1 - (1 - conf) / 2)
    for (j in seq_len(d)) {
      qs <- stats::quantile(s_boot[, j], probs = probs, na.rm = TRUE)
      qst <- stats::quantile(st_boot[, j], probs = probs, na.rm = TRUE)
      s_lo[j] <- unname(qs[1L])
      s_hi[j] <- unname(qs[2L])
      st_lo[j] <- unname(qst[1L])
      st_hi[j] <- unname(qst[2L])
    }
  }

  data.frame(
    parameter = as.character(param_names),
    S = est$s,
    S_lo = s_lo,
    S_hi = s_hi,
    ST = est$st,
    ST_lo = st_lo,
    ST_hi = st_hi,
    n = n,
    total_var = est$vy,
    stringsAsFactors = FALSE
  )
}

#' Compute class-based total-variation Borgonovo delta for one input vector
#'
#' Uses equal-frequency rank/quantile bins on continuous `y` (or exact unique
#' values for discrete/binary `y`), guaranteeing exact invariance under
#' strictly monotone transformations of `y`.
#'
#' @param x_bin Integer class membership vector of length `n`.
#' @param y_bin Integer outcome bin vector of length `n`.
#' @param p_y Unconditional outcome-bin probability vector.
#' @param k_y Number of outcome bins.
#' @return Scalar raw delta in `[0, 1]`.
borgonovo_raw_one <- function(x_bin, y_bin, p_y, k_y) {
  n <- length(x_bin)
  counts <- tabulate(x_bin, nbins = max(x_bin))
  keep <- which(counts > 0L)
  total <- 0.0
  for (m in keep) {
    idx <- which(x_bin == m)
    nm <- length(idx)
    p_cond <- tabulate(y_bin[idx], nbins = k_y) / nm
    total <- total + (nm / n) * 0.5 * sum(abs(p_y - p_cond))
  }
  total
}

#' Assign vector into approximately equal-frequency integer bins
#'
#' @param z Numeric vector of length `n`.
#' @param m Maximum target bin count.
#' @return Integer vector of bin codes in `1..K`.
quantile_bins <- function(z, m) {
  uniq <- sort(unique(z))
  if (length(uniq) <= 1L) {
    return(rep(1L, length(z)))
  }
  if (length(uniq) <= m) {
    return(match(z, uniq))
  }
  r <- rank(z, ties.method = "average")
  pmin(m, pmax(1L, as.integer(ceiling(m * r / length(z)))))
}

#' Plischke-Borgonovo-Smith (2013) given-data moment-independent delta indices
#'
#' Estimates \eqn{\delta_i = \frac{1}{2}\mathbb{E}_{X_i}[\int |f_Y -
#' f_{Y|X_i}|\,dy]} using quantile-binned empirical total variation on `y`
#' ranks (or exact classes for discrete/binary `y`). Strictly invariant to
#' strictly monotone transformations of `y` and valid under correlated inputs
#' or conditioned subsets. Applies permutation zero-bias subtraction when
#' `bias_correct = TRUE`.
#'
#' @param x Numeric matrix or data frame (`n x d`) of inputs.
#' @param y Numeric response vector of length `n`.
#' @param partitions Optional integer bin count along each `x_i`.
#' @param y_bins Optional integer bin count along `y` (ignored if discrete).
#' @param boot Integer bootstrap replication count (`0L` disables CIs).
#' @param perm Integer permutation count for zero-bias subtraction.
#' @param conf Confidence level in `(0, 1)`.
#' @param seed Integer seed for deterministic permutations and bootstrap.
#' @param bias_correct Logical; subtract permutation null mean and clamp to
#'   `[0, 1]`.
#' @return Data frame with `parameter`, `delta`, `delta_raw`, `bias`,
#'   `delta_lo`, `delta_hi`, `n`, `partitions`, and `y_bins`.
borgonovo_delta <- function(x, y, partitions = NULL, y_bins = NULL,
                            boot = 200L, perm = 40L, conf = 0.95,
                            seed = 1L, bias_correct = TRUE) {
  x_mat <- as.matrix(x)
  n <- nrow(x_mat)
  d <- ncol(x_mat)
  stopifnot(
    is.numeric(x_mat), is.numeric(y),
    n >= 10L, d >= 1L, length(y) == n,
    all(is.finite(x_mat)), all(is.finite(y)),
    length(boot) == 1L, is.finite(boot), boot >= 0, boot == floor(boot),
    length(perm) == 1L, is.finite(perm), perm >= 0, perm == floor(perm),
    length(conf) == 1L, is.finite(conf), conf > 0, conf < 1,
    is.logical(bias_correct), length(bias_correct) == 1L
  )
  param_names <- colnames(x_mat)
  if (is.null(param_names)) {
    param_names <- paste0("x", seq_len(d))
  }
  if (is.null(partitions)) {
    partitions <- max(4L, min(12L, as.integer(floor(n^0.26))))
  } else {
    partitions <- as.integer(partitions)
  }
  n_uniq_y <- length(unique(y))
  if (n_uniq_y <= 1L) {
    return(data.frame(
      parameter = as.character(param_names),
      delta = rep(0, d),
      delta_raw = rep(0, d),
      bias = rep(0, d),
      delta_lo = rep(0, d),
      delta_hi = rep(0, d),
      n = n,
      partitions = partitions,
      y_bins = n_uniq_y,
      stringsAsFactors = FALSE
    ))
  }
  if (is.null(y_bins)) {
    y_bins <- if (n_uniq_y <= 12L) {
      n_uniq_y
    } else {
      max(4L, min(8L, as.integer(floor(n^0.23))))
    }
  } else {
    y_bins <- as.integer(y_bins)
  }
  y_bin <- quantile_bins(y, y_bins)
  k_y <- max(y_bin)
  p_y <- tabulate(y_bin, nbins = k_y) / n

  raw <- numeric(d)
  bias <- numeric(d)
  delta_lo <- rep(NA_real_, d)
  delta_hi <- rep(NA_real_, d)
  x_bins_list <- lapply(seq_len(d), function(j) {
    quantile_bins(x_mat[, j], partitions)
  })
  for (j in seq_len(d)) {
    if (max(x_bins_list[[j]]) <= 1L) {
      raw[j] <- 0.0
    } else {
      raw[j] <- borgonovo_raw_one(x_bins_list[[j]], y_bin, p_y, k_y)
    }
  }

  withr::with_seed(
    as.integer(seed),
    {
      if (bias_correct && perm > 0L) {
        perm <- as.integer(perm)
        for (j in seq_len(d)) {
          xb <- x_bins_list[[j]]
          if (max(xb) <= 1L) {
            bias[j] <- 0.0
          } else {
            null_vals <- numeric(perm)
            for (r in seq_len(perm)) {
              null_vals[r] <- borgonovo_raw_one(
                xb, y_bin[sample.int(n)], p_y, k_y
              )
            }
            bias[j] <- mean(null_vals)
          }
        }
      }
      if (boot > 0L) {
        boot <- as.integer(boot)
        probs <- c((1 - conf) / 2, 1 - (1 - conf) / 2)
        b_mat <- matrix(0.0, nrow = boot, ncol = d)
        for (b in seq_len(boot)) {
          idx <- sample.int(n, size = n, replace = TRUE)
          yb_s <- y_bin[idx]
          py_s <- tabulate(yb_s, nbins = k_y) / n
          for (j in seq_len(d)) {
            xb_s <- x_bins_list[[j]][idx]
            b_mat[b, j] <- if (max(xb_s) <= 1L) {
              0.0
            } else {
              borgonovo_raw_one(xb_s, yb_s, py_s, k_y)
            }
          }
        }
        for (j in seq_len(d)) {
          if (max(x_bins_list[[j]]) <= 1L) {
            delta_lo[j] <- 0.0
            delta_hi[j] <- 0.0
          } else {
            ## Center resampled draws on the full-sample estimator to remove
            ## bootstrap-duplication convexity bias in binned total variation.
            center_j <- if (bias_correct) raw[j] - bias[j] else raw[j]
            b_adj <- pmin(
              1.0,
              pmax(0.0, center_j + (b_mat[, j] - mean(b_mat[, j])))
            )
            qs <- stats::quantile(b_adj, probs = probs, na.rm = TRUE)
            delta_lo[j] <- unname(qs[1L])
            delta_hi[j] <- unname(qs[2L])
          }
        }
      }
    },
    .rng_kind = "L'Ecuyer-CMRG",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )

  delta <- if (bias_correct) pmin(1.0, pmax(0.0, raw - bias)) else raw
  data.frame(
    parameter = as.character(param_names),
    delta = delta,
    delta_raw = raw,
    bias = bias,
    delta_lo = delta_lo,
    delta_hi = delta_hi,
    n = n,
    partitions = partitions,
    y_bins = k_y,
    stringsAsFactors = FALSE
  )
}

#' Morris (1991) elementary effects screening method
#'
#' Generates `r` random one-at-a-time trajectories on a `levels`-point grid
#' over `[lower, upper]` using the optimal step `p / (2 * (p - 1))` in unit
#' coordinates and reports `mu`, `mu_star` (Campolongo et al. 2007), and
#' `sigma`.
#'
#' @param fn Function mapping a numeric vector of length `d` in
#'   `[lower, upper]` to a finite scalar numeric value.
#' @param lower,upper Numeric bound vectors of length `d`.
#' @param param_names Optional character vector of length `d`.
#' @param r Positive integer number of trajectories.
#' @param levels Even integer number of grid levels (>= 4).
#' @param seed Integer RNG seed for trajectory generation.
#' @return Data frame with `parameter`, `mu`, `mu_star`, `sigma`, `r`, and
#'   `n_eval`.
morris_effects <- function(fn, lower, upper, param_names = NULL,
                           r = 24L, levels = 8L, seed = 1L) {
  d <- length(lower)
  stopifnot(
    is.function(fn),
    is.numeric(lower), is.numeric(upper),
    d >= 1L, length(upper) == d,
    all(is.finite(lower)), all(is.finite(upper)),
    all(lower < upper),
    length(r) == 1L, is.finite(r), r >= 2, r == floor(r),
    length(levels) == 1L, is.finite(levels), levels >= 4,
    levels == floor(levels), levels %% 2 == 0
  )
  r <- as.integer(r)
  levels <- as.integer(levels)
  if (is.null(param_names)) {
    param_names <- paste0("x", seq_len(d))
  }
  stopifnot(length(param_names) == d)

  step <- levels / (2 * (levels - 1))
  grid_pts <- seq(0, 1 - step, by = 1 / (levels - 1))
  ee <- matrix(NA_real_, nrow = r, ncol = d)
  span <- upper - lower

  withr::with_seed(
    as.integer(seed),
    {
      for (k in seq_len(r)) {
        u <- sample(grid_pts, size = d, replace = TRUE)
        perm <- sample.int(d)
        y_prev <- fn(lower + u * span)
        for (j in perm) {
          dir <- if (stats::runif(1) < 0.5) 1 else -1
          if (u[j] + dir * step > 1 + 1e-12 || u[j] + dir * step < -1e-12) {
            dir <- -dir
          }
          u[j] <- min(1, max(0, u[j] + dir * step))
          y_next <- fn(lower + u * span)
          ee[k, j] <- (y_next - y_prev) / (dir * step)
          y_prev <- y_next
        }
      }
    },
    .rng_kind = "L'Ecuyer-CMRG",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )

  data.frame(
    parameter = as.character(param_names),
    mu = colMeans(ee),
    mu_star = colMeans(abs(ee)),
    sigma = apply(ee, 2L, stats::sd),
    r = r,
    n_eval = r * (d + 1L),
    stringsAsFactors = FALSE
  )
}

#' Compute limiting expected shortfall and slope under shared C exposure
#'
#' @param s Adoption share in `[0, 1]`.
#' @param ph,pc Idiosyncratic failure probabilities in `[0, 1]`.
#' @param q Common-trigger probability in `[0, 1]`.
#' @param phi Conditional H susceptibility in `[0, 1]`.
#' @param alpha Tail confidence level in `(0, 1)`.
#' @param c_gap_ratio Relative C exposure ratio in `[0, 1]`.
#' @return Named list with `mean_loss`, `es`, `es_slope`, `es_slope_positive`,
#'   and clamped `c_gap`.
layer1_metrics_cgap <- function(s, ph, pc, q, phi, alpha, c_gap_ratio) {
  c_gap <- clamp_c_gap(c_gap_ratio, ph, pc, q, phi)
  h_gap <- (1 - ph) * phi
  beta <- min(1, q / (1 - alpha))
  mean_loss <- (1 - s) * pc + s * (ph + q * h_gap)
  es <- (1 - s) * (pc + (beta - q) * c_gap) +
    s * (ph + beta * h_gap)
  es_slope <- ph + beta * h_gap - pc - (beta - q) * c_gap
  list(
    mean_loss = mean_loss,
    es = es,
    es_slope = es_slope,
    es_slope_positive = as.numeric(es_slope > 0),
    c_gap = c_gap
  )
}

#' Regime-safe evaluation of a single scenario parameter list
#'
#' Classifies every draw into `"unique"`, `"multi_root"`, `"overload"`, or
#' `"solver_error"`. Never silently averages across multiple equilibrium
#' branches; multi-root draws set scalar `wait`, `share`, `rho`, `mean_loss`,
#' and `es_95` to `NA_real_` and expose explicit `min`/`max` branch summaries.
#' On `overload` draws, `es_slope_positive` is conservatively set to `0` so
#' unconditional Sobol indices track the joint event (feasible AND ES slope >
#' 0); Layer 1 tail-risk indices on unique equilibria are reported separately
#' via Borgonovo delta.
#'
#' @param p Scenario parameter list.
#' @param c_gap_ratio Relative shared C exposure ratio in `[0, 1]`.
#' @param grid Integer root-scan resolution passed to `equilibria()`.
#' @param compute_rebound Logical; if `TRUE` and `p$omega_h > 0`, evaluates
#'   local exemption step `omega_h -> max(0, omega_h - 0.10)`.
#' @return One-row data frame recording regime classification, bounded
#'   unconditional outcomes, and conditioned equilibrium outcomes.
evaluate_gsa_params <- function(p, c_gap_ratio = 0, grid = 801L,
                                compute_rebound = TRUE) {
  base_row <- list(
    status = "solver_error",
    n_roots = NA_integer_,
    is_overload = NA_real_,
    is_multi_root = NA_real_,
    is_frozen_h = NA_real_,
    is_frozen_c = NA_real_,
    wait = NA_real_,
    wait_min = NA_real_,
    wait_max = NA_real_,
    compact_wait_min = NA_real_,
    compact_wait_max = NA_real_,
    rho = NA_real_,
    rho_capped_min = NA_real_,
    rho_capped_max = NA_real_,
    share = NA_real_,
    reviewed_h = NA_real_,
    reviewed_c = NA_real_,
    ph = NA_real_,
    pc = NA_real_,
    mean_loss = NA_real_,
    es_95 = NA_real_,
    es_slope_positive = NA_real_,
    c_gap = NA_real_,
    change_days = NA_real_,
    rebound_wait_worsens = NA_real_,
    rebound_status = "not_computed",
    residual = NA_real_,
    foc_error = NA_real_,
    error_message = ""
  )

  states <- tryCatch(
    equilibria(p, grid = grid),
    error = function(e) e
  )
  if (inherits(states, "error")) {
    base_row$error_message <- conditionMessage(states)
    return(as.data.frame(base_row, stringsAsFactors = FALSE))
  }

  if (length(states) == 0L) {
    base_row$status <- "overload"
    base_row$n_roots <- 0L
    base_row$is_overload <- 1
    base_row$is_multi_root <- 0
    base_row$compact_wait_min <- 1
    base_row$compact_wait_max <- 1
    base_row$rho_capped_min <- 1
    base_row$rho_capped_max <- 1
    base_row$es_slope_positive <- 0
    base_row$rebound_wait_worsens <- if (p$omega_h > 0) 0 else NA_real_
    base_row$rebound_status <- if (p$omega_h > 0) "overload" else "na_route_a"
    return(as.data.frame(base_row, stringsAsFactors = FALSE))
  }

  if (length(states) > 1L) {
    waits <- vapply(states, `[[`, numeric(1), "W")
    rhos <- vapply(states, `[[`, numeric(1), "rho")
    z_lo <- states[[which.min(waits)]]
    z_hi <- states[[which.max(waits)]]
    l_lo <- layer1_metrics_cgap(
      z_lo$s, z_lo$h$risk, z_lo$custom$risk, p$q, p$phi, p$alpha, c_gap_ratio
    )
    base_row$status <- "multi_root"
    base_row$n_roots <- length(states)
    base_row$is_overload <- 0
    base_row$is_multi_root <- 1
    base_row$is_frozen_h <- as.numeric(z_lo$h$frozen)
    base_row$is_frozen_c <- as.numeric(z_lo$custom$frozen)
    base_row$wait_min <- min(waits)
    base_row$wait_max <- max(waits)
    base_row$compact_wait_min <- min(waits) / (1 + min(waits))
    base_row$compact_wait_max <- max(waits) / (1 + max(waits))
    base_row$rho_capped_min <- min(1, min(rhos))
    base_row$rho_capped_max <- min(1, max(rhos))
    base_row$es_slope_positive <- l_lo$es_slope_positive
    base_row$c_gap <- l_lo$c_gap
    base_row$residual <- max(
      vapply(states, function(z) abs(z$W - z$implied), numeric(1))
    )
    base_row$foc_error <- max(vapply(states, `[[`, numeric(1), "foc_error"))
    base_row$rebound_status <- if (p$omega_h > 0) "multi_root" else "na_route_a"
    return(as.data.frame(base_row, stringsAsFactors = FALSE))
  }

  z <- states[[1L]]
  l1 <- layer1_metrics_cgap(
    z$s, z$h$risk, z$custom$risk, p$q, p$phi, p$alpha, c_gap_ratio
  )
  cw <- z$W / (1 + z$W)
  base_row$status <- "unique"
  base_row$n_roots <- 1L
  base_row$is_overload <- 0
  base_row$is_multi_root <- 0
  base_row$is_frozen_h <- as.numeric(z$h$frozen)
  base_row$is_frozen_c <- as.numeric(z$custom$frozen)
  base_row$wait <- z$W
  base_row$wait_min <- z$W
  base_row$wait_max <- z$W
  base_row$compact_wait_min <- cw
  base_row$compact_wait_max <- cw
  base_row$rho <- z$rho
  base_row$rho_capped_min <- min(1, z$rho)
  base_row$rho_capped_max <- min(1, z$rho)
  base_row$share <- z$s
  base_row$reviewed_h <- z$h$reviewed
  base_row$reviewed_c <- z$custom$reviewed
  base_row$ph <- z$h$risk
  base_row$pc <- z$custom$risk
  base_row$mean_loss <- l1$mean_loss
  base_row$es_95 <- l1$es
  base_row$es_slope_positive <- l1$es_slope_positive
  base_row$c_gap <- l1$c_gap
  base_row$residual <- abs(z$W - z$implied)
  base_row$foc_error <- z$foc_error

  if (compute_rebound) {
    if (p$omega_h <= 0) {
      base_row$rebound_status <- "na_route_a"
    } else {
      p_drop <- p
      p_drop$omega_h <- max(0, p$omega_h - 0.10)
      st_drop <- tryCatch(
        equilibria(p_drop, grid = grid),
        error = function(e) e
      )
      if (inherits(st_drop, "error")) {
        base_row$rebound_status <- "solver_error"
      } else if (length(st_drop) == 0L) {
        base_row$rebound_status <- "overload"
        base_row$rebound_wait_worsens <- 1
      } else if (length(st_drop) > 1L) {
        base_row$rebound_status <- "multi_root"
      } else {
        w_drop <- st_drop[[1L]]$W
        base_row$rebound_status <- "unique"
        base_row$change_days <- 365.25 * (w_drop - z$W)
        base_row$rebound_wait_worsens <- as.numeric(w_drop > z$W)
      }
    }
  }
  as.data.frame(base_row, stringsAsFactors = FALSE)
}

#' Map a unit-cube vector and evaluate equilibrium regimes safely
#'
#' @param u Numeric vector in `[0, 1]` matching `nrow(bounds)`.
#' @param bounds Data frame from `gsa_parameter_bounds()`.
#' @param family Prior family (`"uniform"`, `"concentrated"`, `"log_uniform"`).
#' @param base_p Base scenario parameter list.
#' @param grid Integer root-scan resolution.
#' @param compute_rebound Logical; evaluate local exemption step on Route B.
#' @return One-row data frame from `evaluate_gsa_params()`.
evaluate_gsa_draw <- function(u, bounds, family, base_p,
                              grid = 801L, compute_rebound = TRUE) {
  mapped <- map_gsa_draw(u, bounds, family = family, base_p = base_p)
  evaluate_gsa_params(
    mapped$p,
    c_gap_ratio = mapped$c_gap_ratio,
    grid = grid,
    compute_rebound = compute_rebound
  )
}

#' Read default GSA base sample size from environment (`GSA_BASE_N`)
#'
#' Defaults to `2048L` per stratum; override via `GSA_BASE_N` (e.g., `512L`
#' for quick sweeps or `4096L` for higher precision).
#'
#' @return Positive integer base sample size.
default_gsa_base_n <- function() {
  raw <- Sys.getenv("GSA_BASE_N", unset = "2048")
  val <- suppressWarnings(as.integer(raw))
  if (is.na(val) || val < 16L) {
    stop("GSA_BASE_N must be an integer >= 16 (got '", raw, "').")
  }
  val
}

#' Audit root-scan grid resolution (`801` vs `4001`) enriched for low `xi_sd`
#'
#' Draws a stratified Route B sample with half of draws in the stiff low
#' `xi_sd` region `[0.25, 10]` and half in `[10, 80]`.
#'
#' @param n Even positive integer sample size (default `256L`).
#' @param seed Integer RNG seed.
#' @param grids Length-2 integer vector `c(coarse, fine)`.
#' @return One-row data frame summarizing agreement and discrepancy.
audit_gsa_grid_resolution <- function(n = 256L, seed = 20261222L,
                                      grids = c(801L, 4001L)) {
  stopifnot(
    length(n) == 1L, is.finite(n), n >= 4, n == floor(n),
    length(grids) == 2L, all(grids >= 20L)
  )
  n <- as.integer(n)
  n_low <- n %/% 2L
  bounds <- gsa_parameter_bounds("B", include_dummy = FALSE)
  u_mat <- sobol_matrix(n, nrow(bounds), skip = 0L, seed = seed)
  base_p <- scenario("B", "mean")

  n_match <- 0L
  solver_errs <- 0L
  max_w_diff <- 0.0
  max_res_c <- 0.0
  max_res_f <- 0.0

  for (i in seq_len(n)) {
    mapped <- map_gsa_draw(u_mat[i, ], bounds, "uniform", base_p)
    p <- mapped$p
    if (i <= n_low) {
      ## Enrich low xi_sd where multi-root bifurcations occur.
      p$xi_sd <- 0.25 + u_mat[i, which(bounds$name == "xi_sd")] * (10 - 0.25)
    }
    rc <- evaluate_gsa_params(
      p, c_gap_ratio = mapped$c_gap_ratio,
      grid = as.integer(grids[1L]), compute_rebound = FALSE
    )
    rf <- evaluate_gsa_params(
      p, c_gap_ratio = mapped$c_gap_ratio,
      grid = as.integer(grids[2L]), compute_rebound = FALSE
    )
    if (rc$status == "solver_error" || rf$status == "solver_error") {
      solver_errs <- solver_errs + 1L
      next
    }
    if (identical(rc$n_roots, rf$n_roots)) {
      n_match <- n_match + 1L
      if (rc$status == "unique") {
        max_w_diff <- max(max_w_diff, abs(rc$wait - rf$wait))
      } else if (rc$status == "multi_root") {
        max_w_diff <- max(
          max_w_diff,
          abs(rc$wait_min - rf$wait_min),
          abs(rc$wait_max - rf$wait_max)
        )
      }
    }
    if (is.finite(rc$residual)) max_res_c <- max(max_res_c, rc$residual)
    if (is.finite(rf$residual)) max_res_f <- max(max_res_f, rf$residual)
  }

  data.frame(
    n_draws = n,
    n_low_xi_sd = n_low,
    grid_coarse = as.integer(grids[1L]),
    grid_fine = as.integer(grids[2L]),
    n_matched = n_match,
    n_mismatched = n - solver_errs - n_match,
    root_count_agreement = n_match / n,
    max_wait_diff = max_w_diff,
    max_residual_coarse = max_res_c,
    max_residual_fine = max_res_f,
    solver_errors = solver_errs,
    stringsAsFactors = FALSE
  )
}

#' Execute a list of GSA rows sequentially or across parallel workers
#'
#' Uses fork (`parallel::mclapply()`) on Unix when `backend = "auto"`, and a
#' PSOCK cluster on non-Unix platforms (or when `backend = "psock"`),
#' exporting repository functions and dot-prefixed constants from the defining
#' environment so PSOCK workers match sequential results across `.GlobalEnv`,
#' `testthat`, and `targets` execution contexts.
#'
#' @param row_idx Integer vector of row indices.
#' @param eval_fn Pure function taking a single integer index.
#' @param workers Positive integer worker count.
#' @param backend Dispatch backend: `"auto"`, `"fork"`, or `"psock"`.
#' @return List of evaluation results aligned with `row_idx`.
gsa_dispatch <- function(row_idx, eval_fn, workers = 1L,
                         backend = c("auto", "fork", "psock")) {
  backend <- match.arg(backend)
  workers <- as.integer(workers)
  if (workers <= 1L || length(row_idx) <= 1L) {
    return(lapply(row_idx, eval_fn))
  }
  use_fork <- identical(backend, "fork") ||
    (identical(backend, "auto") && .Platform$OS.type == "unix")
  if (use_fork) {
    out <- parallel::mclapply(
      row_idx, eval_fn,
      mc.cores = workers, mc.preschedule = TRUE
    )
    errs <- vapply(out, inherits, logical(1), "try-error")
    if (any(errs)) {
      stop("Parallel GSA worker failed in ", sum(errs), " task(s).")
    }
    return(out)
  }
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  ## Export repo functions and dot-prefixed constants to PSOCK workers.
  repo_env <- environment(evaluate_gsa_params)
  if (!is.null(repo_env) && !identical(repo_env, emptyenv())) {
    nms <- ls(envir = repo_env, all.names = TRUE)
    keep <- vapply(nms, function(nm) {
      obj <- get(nm, envir = repo_env, inherits = FALSE)
      is.function(obj) || startsWith(nm, ".")
    }, logical(1))
    if (any(keep)) {
      parallel::clusterExport(cl, varlist = nms[keep], envir = repo_env)
    }
  }
  parallel::parLapply(cl, row_idx, eval_fn)
}

#' Run a single Phase 2A GSA stratum (regime map, Sobol-Jansen, Borgonovo)
#'
#' Reuses equilibrium solves for `dummy` and `c_gap_ratio` column swaps (which
#' do not alter `equilibria(p)`), ensuring exact invariance across worker count
#' and deterministic SHA-256 `L'Ecuyer-CMRG` substream seeding.
#'
#' @param route Conformity route: `"B"` or `"A"`.
#' @param lag Delay assignment rule: `"mean"` or `"gate"`.
#' @param family Prior family: `"uniform"`, `"concentrated"`, or
#'   `"log_uniform"`.
#' @param regime Renewal regime: `"standard"` or `"surge"`.
#' @param base_n Base Sobol sample size per matrix (`A`, `B`, `AB`).
#' @param workers Parallel worker count (`1L` sequential).
#' @param boot Bootstrap replication count for Sobol and Borgonovo CIs.
#' @param seed Master RNG seed.
#' @return Named list with `regimes`, `sobol`, and `borgonovo` data frames.
run_gsa_stratum <- function(route = c("B", "A"),
                            lag = c("mean", "gate"),
                            family = c(
                              "uniform", "concentrated", "log_uniform"
                            ),
                            regime = c("standard", "surge"),
                            base_n = default_gsa_base_n(),
                            workers = 1L,
                            boot = 200L,
                            seed = 20261221L) {
  route <- match.arg(route)
  lag <- match.arg(lag)
  family <- match.arg(family)
  regime <- match.arg(regime)
  base_n <- as.integer(base_n)
  stratum_id <- paste(route, lag, family, regime, sep = "|")
  stratum_seed <- cell_rep_seed(seed, stratum_id, 1L)

  bounds <- gsa_parameter_bounds(
    route = route, regime = regime, include_dummy = TRUE
  )
  pnames <- bounds$name
  d <- length(pnames)
  base_p <- scenario(route, lag)
  do_reb <- (route == "B")

  des <- sobol_radial_design(n = base_n, d = d, skip = 0L, seed = stratum_seed)
  eval_row <- function(u_vec) {
    evaluate_gsa_draw(
      u_vec, bounds, family = family, base_p = base_p,
      grid = 801L, compute_rebound = do_reb
    )
  }

  eval_mat <- function(u_mat) {
    idx <- seq_len(nrow(u_mat))
    rows <- gsa_dispatch(idx, function(i) eval_row(u_mat[i, ]), workers)
    do.call(rbind, rows)
  }

  df_a <- eval_mat(des$A)
  df_b <- eval_mat(des$B)

  ## Evaluate AB matrices; reuse df_a equilibrium for dummy & c_gap_ratio.
  ab_list <- vector("list", d)
  for (j in seq_len(d)) {
    nm <- pnames[j]
    if (nm == "dummy") {
      ab_list[[j]] <- df_a
    } else if (nm == "c_gap_ratio") {
      df_c <- df_a
      c_vals <- map_vec_col(des$AB[[j]][, j], bounds[j, ], family)
      for (i in seq_len(base_n)) {
        if (df_c$status[i] == "unique") {
          l1 <- layer1_metrics_cgap(
            df_c$share[i], df_c$ph[i], df_c$pc[i],
            map_vec_col(des$A[i, pnames == "q"],
                        bounds[pnames == "q", ], family),
            map_vec_col(des$A[i, pnames == "phi"],
                        bounds[pnames == "phi", ], family),
            base_p$alpha, c_vals[i]
          )
          df_c$es_95[i] <- l1$es
          df_c$es_slope_positive[i] <- l1$es_slope_positive
          df_c$c_gap[i] <- l1$c_gap
        } else if (df_c$status[i] == "multi_root") {
          ## Recompute only ES slope sign on min-branch draw.
          m_ab <- map_gsa_draw(des$AB[[j]][i, ], bounds, family, base_p)
          st_i <- evaluate_gsa_params(
            m_ab$p, c_gap_ratio = m_ab$c_gap_ratio,
            grid = 801L, compute_rebound = FALSE
          )
          df_c$es_slope_positive[i] <- st_i$es_slope_positive
          df_c$c_gap[i] <- st_i$c_gap
        }
      }
      ab_list[[j]] <- df_c
    } else {
      ab_list[[j]] <- eval_mat(des$AB[[j]])
    }
  }

  ## Pool unique (A, B) evaluations for regime counts and Borgonovo delta.
  df_ab_pool <- rbind(df_a, df_b)
  x_pool <- rbind(des$A, des$B)
  colnames(x_pool) <- pnames
  n_pool <- nrow(df_ab_pool)

  n_uniq <- sum(df_ab_pool$status == "unique")
  n_multi <- sum(df_ab_pool$status == "multi_root")
  n_over <- sum(df_ab_pool$status == "overload")
  n_err <- sum(df_ab_pool$status == "solver_error")
  max_res <- if (any(is.finite(df_ab_pool$residual))) {
    max(df_ab_pool$residual, na.rm = TRUE)
  } else {
    NA_real_
  }
  max_foc <- if (any(is.finite(df_ab_pool$foc_error))) {
    max(df_ab_pool$foc_error, na.rm = TRUE)
  } else {
    NA_real_
  }
  reb_ok <- is.finite(df_ab_pool$rebound_wait_worsens)
  regimes <- data.frame(
    route = route,
    lag = lag,
    family = family,
    regime = regime,
    base_n = base_n,
    n_pool = n_pool,
    unique = as.integer(n_uniq),
    multi_root = as.integer(n_multi),
    overload = as.integer(n_over),
    solver_error = as.integer(n_err),
    frac_unique = n_uniq / n_pool,
    frac_multi_root = n_multi / n_pool,
    frac_overload = n_over / n_pool,
    frac_es_positive = mean(df_ab_pool$es_slope_positive, na.rm = TRUE),
    frac_rebound_worsens = if (any(reb_ok)) {
      mean(df_ab_pool$rebound_wait_worsens[reb_ok])
    } else {
      NA_real_
    },
    max_abs_residual = max_res,
    max_foc_error = max_foc,
    stringsAsFactors = FALSE
  )

  ## Unconditional Sobol-Jansen across 100% of bounded radial tuples.
  sobol_outcomes <- c(
    "compact_wait_min", "compact_wait_max", "rho_capped_min",
    "is_overload", "is_multi_root", "es_slope_positive"
  )
  if (do_reb) {
    sobol_outcomes <- c(sobol_outcomes, "rebound_wait_worsens")
  }
  sobol_rows <- lapply(sobol_outcomes, function(oc) {
    ya <- df_a[[oc]]
    yb <- df_b[[oc]]
    yab <- lapply(ab_list, `[[`, oc)
    all_ok <- all(is.finite(ya)) && all(is.finite(yb)) &&
      all(vapply(yab, function(v) all(is.finite(v)), logical(1)))
    if (!all_ok) {
      return(NULL)
    }
    res <- sobol_jansen(
      ya, yb, yab, param_names = pnames,
      boot = boot, seed = cell_rep_seed(stratum_seed, oc, 1L)
    )
    res$route <- route
    res$lag <- lag
    res$family <- family
    res$regime <- regime
    res$outcome <- oc
    res$sample_scope <- "all_draws"
    res[, c("route", "lag", "family", "regime", "outcome", "sample_scope",
            "parameter", "S", "S_lo", "S_hi", "ST", "ST_lo", "ST_hi",
            "n", "total_var")]
  })
  sobol_df <- do.call(rbind, Filter(Negate(is.null), sobol_rows))

  ## Moment-independent Borgonovo delta on unique-equilibrium subset + pooled.
  uniq_idx <- which(df_ab_pool$status == "unique")
  borg_list <- list()
  if (length(uniq_idx) >= 20L) {
    x_u <- x_pool[uniq_idx, , drop = FALSE]
    d_u <- df_ab_pool[uniq_idx, , drop = FALSE]
    u_outcomes <- c("wait", "rho", "share", "reviewed_h", "mean_loss", "es_95")
    if (do_reb) u_outcomes <- c(u_outcomes, "change_days")
    for (oc in u_outcomes) {
      yv <- d_u[[oc]]
      ok <- is.finite(yv)
      if (sum(ok) < 20L) next
      bd <- borgonovo_delta(
        x_u[ok, , drop = FALSE], yv[ok],
        boot = boot, seed = cell_rep_seed(stratum_seed, paste0("b_", oc), 1L)
      )
      bd$route <- route
      bd$lag <- lag
      bd$family <- family
      bd$regime <- regime
      bd$outcome <- oc
      bd$sample_scope <- "unique_subset"
      bd$frac_unique <- regimes$frac_unique
      borg_list[[length(borg_list) + 1L]] <- bd[
        , c("route", "lag", "family", "regime", "outcome", "sample_scope",
            "frac_unique", "parameter", "delta", "delta_raw", "bias",
            "delta_lo", "delta_hi", "n", "partitions", "y_bins")
      ]
    }
  }
  for (oc in c("is_overload", "is_multi_root", "es_slope_positive")) {
    yv <- df_ab_pool[[oc]]
    ok <- is.finite(yv)
    if (sum(ok) < 20L) next
    bd <- borgonovo_delta(
      x_pool[ok, , drop = FALSE], yv[ok],
      boot = boot, seed = cell_rep_seed(stratum_seed, paste0("bp_", oc), 1L)
    )
    bd$route <- route
    bd$lag <- lag
    bd$family <- family
    bd$regime <- regime
    bd$outcome <- oc
    bd$sample_scope <- "all_draws"
    bd$frac_unique <- regimes$frac_unique
    borg_list[[length(borg_list) + 1L]] <- bd[
      , c("route", "lag", "family", "regime", "outcome", "sample_scope",
          "frac_unique", "parameter", "delta", "delta_raw", "bias",
          "delta_lo", "delta_hi", "n", "partitions", "y_bins")
    ]
  }
  borg_df <- do.call(rbind, borg_list)

  list(regimes = regimes, sobol = sobol_df, borgonovo = borg_df)
}

#' Map a single unit-cube column through a bound row and prior family
#'
#' @param u Numeric vector in `[0, 1]`.
#' @param bound_row One-row data frame from `gsa_parameter_bounds()`.
#' @param family Prior family string.
#' @return Numeric vector mapped onto `[lower, upper]`.
map_vec_col <- function(u, bound_row, family) {
  if (family == "concentrated") {
    t_val <- stats::qbeta(u, shape1 = 2, shape2 = 2)
    bound_row$lower + t_val * (bound_row$upper - bound_row$lower)
  } else if (family == "log_uniform" && isTRUE(bound_row$log_scale)) {
    lo <- log(bound_row$lower)
    hi <- log(bound_row$upper)
    exp(lo + u * (hi - lo))
  } else {
    bound_row$lower + u * (bound_row$upper - bound_row$lower)
  }
}

#' Design table of Phase 2A GSA strata
#'
#' Contrasts `"uniform"` vs `"concentrated"` (`Beta(2, 2)`) across all
#' `(route, lag)` pairs, plus `"log_uniform"` for `lag = "mean"`.
#'
#' @return Data frame with columns `stratum_id`, `route`, `lag`, `family`,
#'   and `regime`.
gsa_design_strata <- function() {
  primary <- expand.grid(
    route = c("B", "A"),
    lag = c("mean", "gate"),
    family = c("uniform", "concentrated"),
    regime = "standard",
    stringsAsFactors = FALSE
  )
  log_u <- data.frame(
    route = c("B", "A"),
    lag = c("mean", "mean"),
    family = c("log_uniform", "log_uniform"),
    regime = c("standard", "standard"),
    stringsAsFactors = FALSE
  )
  out <- rbind(primary, log_u)
  out$stratum_id <- paste(out$route, out$lag, out$family, out$regime, sep = "_")
  rownames(out) <- NULL
  out[, c("stratum_id", "route", "lag", "family", "regime")]
}

#' Separate fixed omega_H = 0.80 -> 0.70 rebound slice on Route B
#'
#' Evaluates the Phase 1 policy step `omega_H: 0.80 -> 0.70` across bounded
#' parameter draws so fixed-step exemption effects are reported separately from
#' the local sampled-`omega_H` step in `run_gsa_stratum()`.
#'
#' @param n Positive integer draws per `(lag, family)` cell.
#' @param seed Integer RNG seed.
#' @return Data frame summarizing paired regime counts and rebound prevalence.
run_gsa_rebound_slice <- function(n = 256L, seed = 20261223L) {
  bounds <- gsa_parameter_bounds("B", include_dummy = FALSE)
  bounds <- bounds[bounds$name != "omega_h", , drop = FALSE]
  grid <- expand.grid(
    lag = c("mean", "gate"),
    family = c("uniform", "concentrated"),
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(grid)), function(g) {
    lag <- grid$lag[g]
    fam <- grid$family[g]
    c_seed <- cell_rep_seed(seed, paste(lag, fam, sep = "|"), 1L)
    u_mat <- sobol_matrix(n, nrow(bounds), skip = 0L, seed = c_seed)
    base_p <- scenario("B", lag)
    n_both <- 0L
    n_worsen <- 0L
    n_err <- 0L
    diffs <- numeric(0)
    for (i in seq_len(n)) {
      ## Insert dummy midpoint for omega_h then overwrite to 0.80 / 0.70.
      full_b <- gsa_parameter_bounds("B", include_dummy = FALSE)
      u_full <- numeric(nrow(full_b))
      u_full[full_b$name != "omega_h"] <- u_mat[i, ]
      u_full[full_b$name == "omega_h"] <- 1.0
      p80 <- map_gsa_draw(u_full, full_b, fam, base_p)$p
      p80$omega_h <- 0.80
      p70 <- p80
      p70$omega_h <- 0.70
      r80 <- evaluate_gsa_params(p80, compute_rebound = FALSE)
      r70 <- evaluate_gsa_params(p70, compute_rebound = FALSE)
      if (r80$status == "solver_error" || r70$status == "solver_error") {
        n_err <- n_err + 1L
      } else if (r80$status == "unique" && r70$status == "unique") {
        n_both <- n_both + 1L
        d_days <- 365.25 * (r70$wait - r80$wait)
        diffs <- c(diffs, d_days)
        if (d_days > 0) n_worsen <- n_worsen + 1L
      }
    }
    data.frame(
      lag = lag,
      family = fam,
      n_draws = as.integer(n),
      n_both_unique = n_both,
      solver_errors = n_err,
      frac_worsens = if (n_both > 0L) n_worsen / n_both else NA_real_,
      median_change_days = if (n_both > 0L) stats::median(diffs) else NA_real_,
      q10_change_days = if (n_both > 0L) {
        unname(stats::quantile(diffs, 0.10))
      } else {
        NA_real_
      },
      q90_change_days = if (n_both > 0L) {
        unname(stats::quantile(diffs, 0.90))
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
