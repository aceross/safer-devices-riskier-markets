### Single-command entry point from the repository root:
###   Rscript run.R
###
### Runs the targets pipeline and executes the testthat suite. To rebuild only
### specific outputs (e.g. figures), call targets::tar_make(names = ...)
### directly.

if (!file.exists("_targets.R")) {
  stop("Run from the repository root.")
}

options(warn = 2)

message("Running targets pipeline ...")
targets::tar_make()

message("Output invariant checks:")
print(targets::tar_read(checks_outputs), row.names = FALSE)

message("Running testthat suite ...")
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)

message("Outputs written to results/tables and results/figures")
