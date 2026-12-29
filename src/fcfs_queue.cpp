#include <Rcpp.h>
#include <vector>
#include <cmath>

// Pure C++ FCFS multi-server queue waiting-time kernel.
// Given pre-generated arrival times (non-decreasing) and service durations,
// computes the queueing wait W_i for every job i = 0, ..., n - 1.
// Retains strict numerical parity with the pure-R reference fcfs_waits_r().
// Corresponds to Section 3.4A (M/H2/c FCFS open queue validation).

// [[Rcpp::export]]
Rcpp::NumericVector fcfs_waits_cpp(const Rcpp::NumericVector& arrival,
                                   const Rcpp::NumericVector& service,
                                   int servers) {
  const R_xlen_t n = arrival.size();
  if (service.size() != n) {
    Rcpp::stop("'arrival' and 'service' must have the same length.");
  }
  if (servers < 1) {
    Rcpp::stop("'servers' must be an integer >= 1.");
  }
  Rcpp::NumericVector waits(n);
  if (n == 0) {
    return waits;
  }

  if (servers == 1) {
    double free_time = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) {
      const double a = arrival[i];
      const double w = free_time > a ? (free_time - a) : 0.0;
      waits[i] = w;
      free_time = a + w + service[i];
    }
    return waits;
  }

  std::vector<double> free_time(static_cast<std::size_t>(servers), 0.0);
  for (R_xlen_t i = 0; i < n; ++i) {
    int best = 0;
    double best_time = free_time[0];
    for (int s = 1; s < servers; ++s) {
      if (free_time[s] < best_time) {
        best_time = free_time[s];
        best = s;
      }
    }
    const double a = arrival[i];
    const double w = best_time > a ? (best_time - a) : 0.0;
    waits[i] = w;
    free_time[best] = a + w + service[i];
  }
  return waits;
}

// Memory-light variant that accumulates post-warmup mean wait directly without
// allocating a vector of length n for the waiting times.
// [[Rcpp::export]]
double fcfs_mean_wait_cpp(const Rcpp::NumericVector& arrival,
                          const Rcpp::NumericVector& service,
                          int servers,
                          int warmup) {
  const R_xlen_t n = arrival.size();
  if (service.size() != n) {
    Rcpp::stop("'arrival' and 'service' must have the same length.");
  }
  if (servers < 1) {
    Rcpp::stop("'servers' must be an integer >= 1.");
  }
  if (warmup < 0 || warmup >= n) {
    Rcpp::stop("'warmup' must satisfy 0 <= warmup < length(arrival).");
  }
  const R_xlen_t kept = n - warmup;
  double sum_wait = 0.0;

  if (servers == 1) {
    double free_time = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) {
      const double a = arrival[i];
      const double w = free_time > a ? (free_time - a) : 0.0;
      if (i >= warmup) {
        sum_wait += w;
      }
      free_time = a + w + service[i];
    }
    return sum_wait / static_cast<double>(kept);
  }

  std::vector<double> free_time(static_cast<std::size_t>(servers), 0.0);
  for (R_xlen_t i = 0; i < n; ++i) {
    int best = 0;
    double best_time = free_time[0];
    for (int s = 1; s < servers; ++s) {
      if (free_time[s] < best_time) {
        best_time = free_time[s];
        best = s;
      }
    }
    const double a = arrival[i];
    const double w = best_time > a ? (best_time - a) : 0.0;
    if (i >= warmup) {
      sum_wait += w;
    }
    free_time[best] = a + w + service[i];
  }
  return sum_wait / static_cast<double>(kept);
}
