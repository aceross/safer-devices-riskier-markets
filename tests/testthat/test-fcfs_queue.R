### Unit tests for compiled Rcpp FCFS kernels (src/fcfs_queue.cpp).
### Failure modes tested first:
### - Length mismatch between arrival and service must error.
### - servers < 1 must error in both kernels.
### - warmup < 0, warmup >= length(arrival), or empty input in
###   fcfs_mean_wait_cpp() must error.
### - Empty, single-job, slack-arrival, and simultaneous-arrival cases must
###   match pure-R reference fcfs_waits_r() exactly.
### - Multi-server random streams and post-warmup mean must match reference.

testthat::test_that(
  "fcfs_waits_cpp handles edge cases and matches fcfs_waits_r identically",
  {
    load_fcfs_cpp(cpp_kernel_path)

    ## Empty and single-job edge cases across c = 1 and multi-server path.
    for (srv in c(1L, 3L)) {
      testthat::expect_equal(
        .DES_ENV$fcfs_waits_cpp(numeric(0), numeric(0), srv),
        numeric(0)
      )
      testthat::expect_equal(
        .DES_ENV$fcfs_waits_cpp(0.5, 1.2, srv),
        0.0,
        tolerance = 1e-15
      )
    }

    ## Zero-wait slack arrivals.
    testthat::expect_equal(
      .DES_ENV$fcfs_waits_cpp(c(0, 5, 10, 15), c(1, 1, 1, 1), 1L),
      rep(0, 4)
    )

    ## Simultaneous arrivals (exact tie-breaking parity).
    arr_tie <- rep(0.0, 10L)
    svc_tie <- seq(0.2, 2.0, by = 0.2)
    for (srv in c(1L, 2L, 3L, 5L)) {
      testthat::expect_equal(
        .DES_ENV$fcfs_waits_cpp(arr_tie, svc_tie, srv),
        fcfs_waits_r(arr_tie, svc_tie, srv),
        tolerance = 1e-15
      )
    }

    ## Random stream parity across single- and multi-server branches.
    withr::with_seed(999L, {
      n <- 2000L
      arr <- cumsum(stats::rexp(n, rate = 2.0))
      svc <- stats::rexp(n, rate = 1.0)
    })
    for (srv in c(1L, 2L, 3L, 5L, 10L)) {
      testthat::expect_equal(
        .DES_ENV$fcfs_waits_cpp(arr, svc, srv),
        fcfs_waits_r(arr, svc, srv),
        tolerance = 1e-14
      )
    }

    ## Contract errors.
    testthat::expect_error(.DES_ENV$fcfs_waits_cpp(c(0, 1), 1, 1L))
    testthat::expect_error(.DES_ENV$fcfs_waits_cpp(c(0, 1), c(1, 1), 0L))
  }
)

testthat::test_that(
  "fcfs_mean_wait_cpp matches post-warmup mean and rejects invalid args",
  {
    load_fcfs_cpp(cpp_kernel_path)

    withr::with_seed(1001L, {
      n <- 1500L
      arr <- cumsum(stats::rexp(n, rate = 2.0))
      svc <- stats::rexp(n, rate = 1.0)
    })
    for (srv in c(1L, 3L)) {
      full_w <- fcfs_waits_r(arr, svc, srv)
      for (warmup in c(0L, 400L)) {
        expected <- mean(full_w[(warmup + 1L):n])
        got <- .DES_ENV$fcfs_mean_wait_cpp(arr, svc, srv, warmup)
        testthat::expect_equal(got, expected, tolerance = 1e-14)
      }
    }

    ## Contract errors: length mismatch, invalid servers, invalid warmup.
    testthat::expect_error(.DES_ENV$fcfs_mean_wait_cpp(c(0, 1), 1, 1L, 0L))
    testthat::expect_error(
      .DES_ENV$fcfs_mean_wait_cpp(c(0, 1), c(1, 1), 0L, 0L)
    )
    testthat::expect_error(
      .DES_ENV$fcfs_mean_wait_cpp(c(0, 1), c(1, 1), 1L, -1L)
    )
    testthat::expect_error(
      .DES_ENV$fcfs_mean_wait_cpp(c(0, 1), c(1, 1), 1L, 2L)
    )
    testthat::expect_error(
      .DES_ENV$fcfs_mean_wait_cpp(numeric(0), numeric(0), 1L, 0L)
    )
  }
)
