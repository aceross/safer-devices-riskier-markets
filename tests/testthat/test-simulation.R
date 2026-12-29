### Unit tests for DES simulation helpers and parallel execution
### (R/simulation.R). Low-level C++ kernel contracts live in test-fcfs_queue.R.
### Failure modes tested first:
### - load_fcfs_cpp() fails on cached reuse (cpp_path = NULL), force reload, or
###   accepts missing file paths.
### - cell_rep_seed() is non-deterministic, out of positive 28-bit range, or
###   collides across distinct (master_seed, cell_id, rep_id).
### - fcfs_waits() / fcfs_waits_r() disagree or accept unsorted arrivals,
###   length mismatches, negative service, or invalid servers.
### - simulate_wait() loses R/Rcpp RNG parity, allows overload, or overflows
###   integer count (jobs + warmup).
### - simulate_queue_cell() accepts nrow != 1 or reps < 2 or breaks CI bounds.
### - validate_queue() depends on row ordering or worker count (fork/psock), or
###   allows invalid workers / legacy_sequential with workers > 1.

testthat::test_that(
  "load_fcfs_cpp and cell_rep_seed satisfy caching and seeding contracts",
  {
    testthat::expect_invisible(load_fcfs_cpp(cpp_kernel_path))
    testthat::expect_invisible(load_fcfs_cpp(NULL))
    testthat::expect_invisible(load_fcfs_cpp(cpp_kernel_path, force = TRUE))
    testthat::expect_error(load_fcfs_cpp("src/does_not_exist.cpp"))

    s1 <- cell_rep_seed(2026L, "c1_rho050_baseline", 1L)
    s2 <- cell_rep_seed(2026L, "c1_rho050_baseline", 1L)
    s3 <- cell_rep_seed(2026L, "c1_rho050_baseline", 2L)
    s4 <- cell_rep_seed(2026L, "c2_rho050_baseline", 1L)
    s5 <- cell_rep_seed(2027L, "c1_rho050_baseline", 1L)
    testthat::expect_identical(s1, s2)
    testthat::expect_true(all(c(s1, s3, s4, s5) >= 1L))
    testthat::expect_true(all(c(s1, s3, s4, s5) < 2L^28L))
    testthat::expect_equal(length(unique(c(s1, s3, s4, s5))), 4L)
  }
)

testthat::test_that(
  "fcfs_waits, fcfs_waits_r, and simulate_wait preserve parity and guards",
  {
    withr::with_seed(999L, {
      n <- 1000L
      arr <- cumsum(stats::rexp(n, rate = 2.0))
      svc <- stats::rexp(n, rate = 1.0)
    })
    for (srv in c(1L, 3L)) {
      testthat::expect_equal(
        fcfs_waits(arr, svc, srv, engine = "rcpp"),
        fcfs_waits_r(arr, svc, srv),
        tolerance = 1e-14
      )
    }

    w_r <- withr::with_seed(2026L, {
      simulate_wait(
        0.8, 0.8, 0.6, 1.0, 3L, warmup = 200L, jobs = 2000L, engine = "r"
      )
    })
    w_cpp <- withr::with_seed(2026L, {
      simulate_wait(
        0.8, 0.8, 0.6, 1.0, 3L, warmup = 200L, jobs = 2000L, engine = "rcpp"
      )
    })
    testthat::expect_equal(w_cpp, w_r, tolerance = 1e-14)

    ## Input validation guards.
    testthat::expect_error(simulate_wait(2, 1, 1, 1, 2L, 0L, 10L))
    testthat::expect_error(simulate_wait(0.1, 0.1, 1, 1, 1L, 2e9, 2e9))
    testthat::expect_error(fcfs_waits(c(0, 1), 1, 1L, "rcpp"))
    testthat::expect_error(fcfs_waits(c(0, 1), c(1, -0.5), 1L, "rcpp"))
    testthat::expect_error(fcfs_waits(c(2, 1, 0), c(1, 1, 1), 1L, "r"))
    testthat::expect_error(fcfs_waits(c(2, 1, 0), c(1, 1, 1), 1L, "rcpp"))
    testthat::expect_error(fcfs_waits(c(0, 1), c(1, 1), 0L, "rcpp"))
  }
)

testthat::test_that(
  "simulate_queue_cell validates inputs and produces coherent CI summaries",
  {
    design <- queue_validation_design(
      servers = 3L, rho = 0.50, mix = "baseline"
    )
    testthat::expect_error(
      simulate_queue_cell(
        queue_validation_design(
          servers = c(1L, 2L), rho = 0.50, mix = "baseline"
        )
      )
    )
    testthat::expect_error(simulate_queue_cell(design, reps = 1L))

    sub <- simulate_queue_cell(
      design, reps = 4L, warmup = 100L, jobs = 500L, seed = 42L,
      rng_mode = "substream"
    )
    act <- withr::with_seed(42L, {
      simulate_queue_cell(
        design, reps = 4L, warmup = 100L, jobs = 500L, seed = 42L,
        rng_mode = "active_stream"
      )
    })
    for (row in list(sub, act)) {
      testthat::expect_equal(nrow(row), 1L)
      testthat::expect_true(row$lo <= row$simulated && row$simulated <= row$hi)
      testthat::expect_equal(
        row$rel_error,
        (row$approx - row$simulated) / row$simulated,
        tolerance = 1e-14
      )
    }
  }
)

testthat::test_that(
  "validate_queue substream RNG is order- and worker-invariant across backends",
  {
    design <- queue_validation_design(
      servers = c(1L, 2L, 3L), rho = c(0.50, 0.75)
    )
    design_rev <- design[rev(seq_len(nrow(design))), ]

    res_seq <- validate_queue(
      reps = 3L, warmup = 200L, jobs = 1000L, seed = 12345L,
      design = design, engine = "rcpp", rng_mode = "substream", workers = 1L
    )
    res_rev <- validate_queue(
      reps = 3L, warmup = 200L, jobs = 1000L, seed = 12345L,
      design = design_rev, engine = "rcpp", rng_mode = "substream", workers = 1L
    )
    res_rev <- res_rev[match(res_seq$cell_id, res_rev$cell_id), ]
    testthat::expect_equal(res_rev$simulated, res_seq$simulated, tolerance = 0)
    testthat::expect_equal(res_rev$mc_se, res_seq$mc_se, tolerance = 0)

    res_par <- validate_queue(
      reps = 3L, warmup = 200L, jobs = 1000L, seed = 12345L,
      design = design, engine = "rcpp", rng_mode = "substream",
      workers = 2L, parallel_method = "fork"
    )
    testthat::expect_equal(res_par$simulated, res_seq$simulated, tolerance = 0)
    testthat::expect_equal(res_par$mc_se, res_seq$mc_se, tolerance = 0)

    ## Cross-platform PSOCK cluster must match sequential bit-for-bit without
    ## serialising dead external pointers from the parent process.
    res_psock <- validate_queue(
      reps = 3L, warmup = 200L, jobs = 1000L, seed = 12345L,
      design = design, engine = "rcpp", rng_mode = "substream",
      workers = 2L, parallel_method = "psock"
    )
    testthat::expect_equal(
      res_psock$simulated, res_seq$simulated, tolerance = 0
    )
    testthat::expect_equal(res_psock$mc_se, res_seq$mc_se, tolerance = 0)

    ## Validation errors.
    testthat::expect_error(validate_queue(reps = 1L))
    testthat::expect_error(validate_queue(workers = 0L))
    testthat::expect_error(validate_queue(workers = 1.5))
    testthat::expect_error(
      validate_queue(rng_mode = "legacy_sequential", workers = 2L)
    )
  }
)
