### Discrete-event simulation (DES) of an open FCFS M/H2/c queue with fixed
### Poisson arrivals and two exponential service classes.
### Used exclusively to cross-validate the Pollaczek-Khinchine / Allen-Cunneen
### formula (Lemma 2). No provider responds during a
### run.

## Cache compiled Rcpp kernels in a process-local environment so repeated calls
## do not recompile or pollute the global environment.
.DES_ENV <- new.env(parent = baseenv())

#' Compile and cache the Rcpp FCFS kernel (`src/fcfs_queue.cpp`)
#'
#' @param cpp_path Path to `src/fcfs_queue.cpp`. When `NULL`, reuses the
#'   previously loaded kernel path if available, else `"src/fcfs_queue.cpp"`.
#' @param force Logical; force recompilation if `TRUE`.
#' @return Invisibly returns `TRUE` when Rcpp kernels are ready.
load_fcfs_cpp <- function(cpp_path = NULL, force = FALSE) {
  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    stop("Package 'Rcpp' is required for engine = 'rcpp'.")
  }
  if (is.null(cpp_path)) {
    cpp_path <- if (!is.null(.DES_ENV$path)) {
      .DES_ENV$path
    } else {
      "src/fcfs_queue.cpp"
    }
  }
  norm_path <- normalizePath(cpp_path, mustWork = TRUE)
  mtime <- as.numeric(file.info(norm_path)$mtime)
  already <- isTRUE(.DES_ENV$loaded) &&
    identical(.DES_ENV$path, norm_path) &&
    identical(.DES_ENV$mtime, mtime) &&
    !force
  if (!already) {
    Rcpp::sourceCpp(norm_path, env = .DES_ENV)
    .DES_ENV$path <- norm_path
    .DES_ENV$mtime <- mtime
    .DES_ENV$loaded <- TRUE
  }
  invisible(TRUE)
}

#' Pure-R reference FCFS multi-server waiting-time kernel
#'
#' Retained as an inspectable mathematical reference and parity benchmark for
#' the compiled Rcpp implementation `fcfs_waits_cpp()`.
#'
#' @param arrival Non-decreasing numeric vector of arrival epochs.
#' @param service Non-negative numeric vector of service durations.
#' @param servers Positive integer number of parallel FCFS servers.
#' @return Numeric vector of waiting times before service starts.
fcfs_waits_r <- function(arrival, service, servers) {
  n <- length(arrival)
  stopifnot(
    length(service) == n,
    all(is.finite(arrival)),
    all(is.finite(service)),
    all(service >= 0),
    !is.unsorted(arrival),
    length(servers) == 1L,
    is.finite(servers),
    servers >= 1,
    servers == floor(servers)
  )
  free <- numeric(as.integer(servers))
  waits <- numeric(n)
  for (i in seq_len(n)) {
    j <- which.min(free)
    w <- free[j] - arrival[i]
    if (w < 0) w <- 0
    waits[i] <- w
    free[j] <- arrival[i] + w + service[i]
  }
  waits
}

#' Dispatch FCFS waiting-time computation to Rcpp or pure-R reference kernel
#'
#' @inheritParams fcfs_waits_r
#' @param engine Either `"rcpp"` (default) or `"r"`.
#' @return Numeric vector of waiting times of length `length(arrival)`.
fcfs_waits <- function(arrival, service, servers, engine = c("rcpp", "r")) {
  engine <- match.arg(engine)
  n <- length(arrival)
  if (length(service) != n) {
    stop("'arrival' and 'service' must have the same length.")
  }
  if (any(!is.finite(arrival)) || any(!is.finite(service)) ||
      any(service < 0)) {
    stop("'arrival' and 'service' must be finite, with service >= 0.")
  }
  if (is.unsorted(arrival)) {
    stop("'arrival' must be non-decreasing.")
  }
  if (length(servers) != 1L || !is.finite(servers) ||
      servers < 1 || servers != floor(servers)) {
    stop("'servers' must be a positive integer.")
  }
  if (engine == "r") {
    return(fcfs_waits_r(arrival, service, as.integer(servers)))
  }
  load_fcfs_cpp()
  .DES_ENV$fcfs_waits_cpp(arrival, service, as.integer(servers))
}

#' Simulate one replication of an open FCFS M/H2/c queue
#'
#' Draws `warmup + jobs` Poisson arrivals and two-phase hyperexponential service
#' times using the active R RNG stream, preserving exact draw order relative to
#' the original base-R implementation.
#'
#' @param h,custom Arrival rates for classes H and C (yr^-1).
#' @param bh,bc Mean service times (years).
#' @param servers Positive integer server count.
#' @param warmup Non-negative integer burn-in job count.
#' @param jobs Positive integer retained job count.
#' @param engine `"rcpp"` (compiled kernel, default) or `"r"` (reference).
#' @return Scalar post-warmup mean queueing wait (years).
simulate_wait <- function(h, custom, bh, bc, servers, warmup, jobs,
                          engine = c("rcpp", "r")) {
  engine <- match.arg(engine)
  total <- h + custom
  stopifnot(
    length(h) == 1L, length(custom) == 1L,
    is.finite(h), is.finite(custom),
    h >= 0, custom >= 0, total > 0,
    length(bh) == 1L, length(bc) == 1L,
    is.finite(bh), is.finite(bc), bh > 0, bc > 0,
    length(servers) == 1L, is.finite(servers),
    servers >= 1, servers == floor(servers),
    h * bh + custom * bc < servers,
    length(jobs) == 1L, is.finite(jobs), jobs > 0, jobs == floor(jobs),
    length(warmup) == 1L, is.finite(warmup), warmup >= 0,
    warmup == floor(warmup),
    jobs + warmup <= .Machine$integer.max
  )
  n <- as.integer(jobs + warmup)
  arrival <- cumsum(stats::rexp(n, rate = total))
  ## Preserve exact RNG draw order: rexp(n) first, then runif(n).
  ## Avoid ifelse() attribute/allocation overhead via direct indexed assignment.
  exp_draws <- stats::rexp(n)
  u_draws <- stats::runif(n)
  service <- rep(bc, n)
  service[u_draws < (h / total)] <- bh
  service <- exp_draws * service

  if (engine == "rcpp") {
    load_fcfs_cpp()
    return(.DES_ENV$fcfs_mean_wait_cpp(
      arrival, service, as.integer(servers), as.integer(warmup)
    ))
  }
  waits <- fcfs_waits_r(arrival, service, as.integer(servers))
  mean(waits[as.integer(warmup) + seq_len(as.integer(jobs))])
}

#' Derive a deterministic, order-independent integer seed per cell/rep
#'
#' Hashing `(master_seed, cell_id, rep_id)` guarantees identical RNG streams
#' regardless of parameter-grid row ordering or parallel worker count.
#'
#' @param master_seed Scalar integer seed.
#' @param cell_id Stable character identifier for the design cell.
#' @param rep_id Integer replication index.
#' @return Positive 31-bit integer seed suitable for `set.seed()`.
cell_rep_seed <- function(master_seed, cell_id, rep_id) {
  key <- sprintf(
    "%d|%s|%d",
    as.integer(master_seed),
    as.character(cell_id),
    as.integer(rep_id)
  )
  hex <- digest::digest(key, algo = "sha256", serialize = FALSE)
  ## Mask to positive 28-bit integer range [1, 2^28 - 1] (safe for 32-bit).
  raw_int <- strtoi(substr(hex, 1L, 7L), base = 16L)
  if (is.na(raw_int) || raw_int == 0L) 1L else raw_int
}

#' Run Monte Carlo queue validation for a single design cell
#'
#' Pure cell-level worker compatible with `targets` dynamic branching and
#' parallel worker pools. When `rng_mode = "substream"`, each replication uses
#' an independent deterministic seed derived from `(seed, cell_id, rep_id)`.
#'
#' @param cell One-row data frame containing `servers`, `rho`, `mix`, `bh`,
#'   `bc`, `each_rate`, and `cell_id`.
#' @param reps Number of independent replications (>= 2).
#' @param warmup Burn-in jobs discarded per replication.
#' @param jobs Retained jobs per replication.
#' @param seed Master RNG seed.
#' @param engine `"rcpp"` (default) or `"r"`.
#' @param rng_mode `"substream"` (order- & worker-invariant) or
#'   `"active_stream"`.
#' @return One-row data frame comparing Allen-Cunneen approx against DES mean.
simulate_queue_cell <- function(cell, reps = 12L, warmup = 5000L, jobs = 40000L,
                                seed = 20261220L, engine = c("rcpp", "r"),
                                rng_mode = c("substream", "active_stream")) {
  engine <- match.arg(engine)
  rng_mode <- match.arg(rng_mode)
  stopifnot(nrow(cell) == 1L, reps >= 2L)
  approx <- queue_wait(
    cell$each_rate, cell$each_rate, cell$bh, cell$bc, cell$servers
  )$wait
  sims <- numeric(as.integer(reps))
  for (r in seq_len(as.integer(reps))) {
    if (rng_mode == "substream") {
      rep_seed <- cell_rep_seed(seed, cell$cell_id, r)
      withr::with_seed(
        rep_seed,
        {
          sims[r] <- simulate_wait(
            cell$each_rate, cell$each_rate, cell$bh, cell$bc,
            cell$servers, warmup, jobs, engine = engine
          )
        },
        .rng_kind = "L'Ecuyer-CMRG",
        .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection"
      )
    } else {
      sims[r] <- simulate_wait(
        cell$each_rate, cell$each_rate, cell$bh, cell$bc,
        cell$servers, warmup, jobs, engine = engine
      )
    }
  }
  avg <- mean(sims)
  se <- stats::sd(sims) / sqrt(reps)
  half <- stats::qt(0.975, df = reps - 1L) * se
  data.frame(
    cell_id = cell$cell_id,
    servers = cell$servers,
    rho = cell$rho,
    mix = cell$mix,
    bh = cell$bh,
    bc = cell$bc,
    seed = as.integer(seed),
    rng_mode = rng_mode,
    engine = engine,
    reps = as.integer(reps),
    warmup = as.integer(warmup),
    jobs = as.integer(jobs),
    approx = approx,
    simulated = avg,
    mc_se = se,
    lo = avg - half,
    hi = avg + half,
    rel_error = (approx - avg) / avg,
    stringsAsFactors = FALSE
  )
}

#' Validate the M/H2/c approximation across a full design grid
#'
#' Supports sequential execution, `legacy_sequential` RNG parity with the
#' pre-refactoring baseline, and forked/socket parallel execution via base
#' `parallel` with order- and worker-invariant `"substream"` seeding.
#'
#' @param reps,warmup,jobs,seed Simulation parameters.
#' @param design Data frame from `queue_validation_design()`.
#' @param engine `"rcpp"` (default) or `"r"`.
#' @param rng_mode `"substream"` (default, parallel- & order-safe) or
#'   `"legacy_sequential"` (exact original single-stream RNG sequence).
#' @param workers Positive integer worker count (`1L` for sequential).
#' @param parallel_method Parallel backend when `workers > 1L` and
#'   `rng_mode = "substream"`: `"auto"` (fork on Unix, PSOCK on Windows),
#'   `"fork"` (Unix only), or `"psock"` (cross-platform socket cluster).
#' @return Data frame with one row per design cell.
validate_queue <- function(reps = 12L, warmup = 5000L, jobs = 40000L,
                           seed = 20261220L,
                           design = queue_validation_design(),
                           engine = c("rcpp", "r"),
                           rng_mode = c("substream", "legacy_sequential"),
                           workers = 1L,
                           parallel_method = c("auto", "fork", "psock")) {
  engine <- match.arg(engine)
  rng_mode <- match.arg(rng_mode)
  parallel_method <- match.arg(parallel_method)
  stopifnot(reps >= 2L, workers >= 1L, workers == floor(workers))
  if (parallel_method == "fork" && .Platform$OS.type != "unix") {
    stop("parallel_method = 'fork' is only supported on Unix platforms.")
  }
  if (engine == "rcpp") load_fcfs_cpp()

  if (rng_mode == "legacy_sequential") {
    if (workers > 1L) {
      stop("rng_mode = 'legacy_sequential' requires workers = 1L.")
    }
    return(withr::with_seed(
      seed,
      {
        rows <- lapply(seq_len(nrow(design)), function(i) {
          simulate_queue_cell(
            design[i, , drop = FALSE], reps = reps, warmup = warmup,
            jobs = jobs, seed = seed, engine = engine,
            rng_mode = "active_stream"
          )
        })
        out <- do.call(rbind, rows)
        out$rng_mode <- "legacy_sequential"
        out
      },
      .rng_kind = "Mersenne-Twister",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    ))
  }

  cell_list <- lapply(
    seq_len(nrow(design)),
    function(i) design[i, , drop = FALSE]
  )
  use_fork <- (parallel_method == "fork") ||
    (parallel_method == "auto" && .Platform$OS.type == "unix")

  if (workers == 1L) {
    rows <- lapply(
      cell_list, simulate_queue_cell,
      reps = reps, warmup = warmup, jobs = jobs,
      seed = seed, engine = engine, rng_mode = "substream"
    )
  } else if (use_fork) {
    rows <- parallel::mclapply(
      cell_list,
      simulate_queue_cell,
      reps = reps, warmup = warmup, jobs = jobs,
      seed = seed, engine = engine, rng_mode = "substream",
      mc.cores = as.integer(workers),
      mc.preschedule = TRUE
    )
    errs <- vapply(rows, inherits, logical(1), "try-error")
    if (any(errs)) {
      stop("Parallel queue simulation failed in cell(s): ",
           paste(design$cell_id[errs], collapse = ", "))
    }
  } else {
    cl <- parallel::makeCluster(as.integer(workers))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    ## Export functions from the environment where validate_queue was defined
    ## and initialise a fresh .DES_ENV per worker so no dead external pointers
    ## are serialised across socket connections.
    fn_env <- environment(validate_queue)
    parallel::clusterExport(
      cl,
      varlist = c("simulate_queue_cell", "simulate_wait", "fcfs_waits_r",
                  "fcfs_waits", "load_fcfs_cpp", "cell_rep_seed",
                  "queue_wait"),
      envir = fn_env
    )
    parallel::clusterEvalQ(cl, {
      .DES_ENV <- new.env(parent = baseenv())
      NULL
    })
    if (engine == "rcpp") {
      cpp_path <- .DES_ENV$path
      parallel::clusterExport(cl, varlist = "cpp_path", envir = environment())
      parallel::clusterEvalQ(cl, {
        load_fcfs_cpp(cpp_path)
        NULL
      })
    }
    rows <- parallel::parLapply(
      cl, cell_list, simulate_queue_cell,
      reps = reps, warmup = warmup, jobs = jobs,
      seed = seed, engine = engine, rng_mode = "substream"
    )
  }
  do.call(rbind, rows)
}
