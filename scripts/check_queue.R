### Standalone queue-validation script.
### Run from the repository root:
###   Rscript scripts/check_queue.R
### Optional environment variable: DES_WORKERS (default 1).

source("R/load.R")
workers <- suppressWarnings(as.integer(Sys.getenv("DES_WORKERS", unset = "1")))
if (is.na(workers) || workers < 1L) workers <- 1L

d <- validate_queue(workers = workers)
write_table_csv(d, "results/tables/queue_validation.csv")
print(
  d[, c("servers", "rho", "mix", "approx", "simulated", "mc_se", "rel_error")],
  row.names = FALSE,
  digits = 4
)
