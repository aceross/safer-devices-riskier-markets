# Safer Devices, Riskier Markets

Replication code, unit and end-to-end tests, locked environment manifest,
baseline regression fixtures, and generated numerical outputs for:

> **Safer Devices, Riskier Markets: Technical Standards, Review Congestion, and
> Systemic Risk in Medical Devices and AI** (Aaron Ceross, 2026).

This R and C++ (`Rcpp`) repository implements a three-layer probabilistic model
of harmonized technical standards, conformity-assessment queueing congestion,
and systemic risk:

1. **Layer 1 (Common-cause failure and tail risk):** Exact finite-population
   binomial convolution and large-market expected shortfall ($\mathrm{CVaR}_\alpha$)
   under shared, independent, and partially overlapping failure triggers, plus
   excess co-failure phase boundaries, subgroup-conditional loss,
   Beta–Binomial susceptibility, and multi-standard diversification grids.
2. **Layer 2 (Review queues, software drift, and update freezes):** Multi-class
   $M/H_2/c$ Pollaczek–Khinchine / Allen–Cunneen queueing kernel, compiled
   `Rcpp` FCFS discrete-event simulation (stationary and transient step-surge),
   exact finite-source $M/M/c//K$ birth–death Markov chain, optimal update
   intervals under `"mean"` and `"gate"` delay discounting, freeze thresholds,
   rebound elasticity, off-clock manufacturer stops, and stochastic release
   timing rules.
3. **Layer 3 (Endogenous adoption, global sensitivity, and value of
   information):** Equilibrium pathway-choice fixed-point solver, regime-flagged
   paired route controls, capacity-shock $\mathrm{CVaR}_{0.95}$ decompositions
   (including Shapley attribution), pure Base R Sobol–Jansen and Borgonovo delta
   global sensitivity analysis across three prior families (`uniform`,
   `concentrated`, `log_uniform`), alternative firm-heterogeneity distributions,
   and single-loop binned EVPPI.

All results are conditional model outputs evaluated over explicit parameter
ranges and institutional contrasts.

## System prerequisites

- **R `4.4.x`** (locked against R `4.4.1` in `renv.lock`).
- **C++ compiler** for `Rcpp` (Xcode Command Line Tools on macOS or
  `build-essential` on Linux).
- **TeX Live / MacTeX, Ghostscript, and Poppler** (`pdflatex` with `standalone`,
  `mathptmx`, `xcolor`, and `tikz`; `gs`; `pdftoppm`) to compile and rasterize
  the vector/raster architecture diagrams (`model_architecture` and
  `model_architecture_full`). On Debian/Ubuntu:

  ```sh
  sudo apt-get install -y --no-install-recommends \
    libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
    libharfbuzz-dev libfribidi-dev libfontconfig1-dev \
    libglpk-dev libxml2-dev libicu-dev \
    texlive-latex-base texlive-latex-extra texlive-pictures \
    texlive-fonts-recommended ghostscript poppler-utils
  ```

## Environment setup

From the repository root:

```r
install.packages("renv") # if not already installed
renv::restore(prompt = FALSE)
```

## Running the analysis

### Complete pipeline and test suite

```sh
Rscript run.R
```

This activates the project's `renv` library, executes the `targets` pipeline
(rebuilding only outdated targets), prints output invariant checks, and runs
the full `testthat` suite. Generated tables are written to `results/tables/`
(CSV) and figures to `results/figures/` (300-dpi PNG and vector PDF).

Default global sensitivity precision is `GSA_BASE_N=2048` (`10` strata,
`40,960` pooled base `(A, B)` evaluations, `317,440` total radial design
points). Override environment variables for rapid smoke runs or higher
precision:

```sh
GSA_BASE_N=512  GSA_WORKERS=4 Rscript run.R
GSA_BASE_N=4096 GSA_WORKERS=8 Rscript run.R
```

### Selective recomputation

```r
# Rebuild specific targets without rerunning upstream simulations
targets::tar_make(names = c(exp_desk, tbl_desk_sensitivity))
targets::tar_make(names = c(fig_exposure_plot, fig_exposure_files))

# Inspect cached checks and dependency graph
targets::tar_read(checks_outputs)
targets::tar_read(checks_gsa)
targets::tar_visnetwork()
```

### Tests only

```sh
Rscript tests/testthat.R
```

Every source file defining functions has a matching
`tests/testthat/test-<stem>.R` file. The end-to-end test (`test-e2e.R`) checks
baseline manifest integrity (15 tables), numerical equivalence against
`tests/fixtures/baseline/` (including legacy sequential DES), internal
mathematical invariants, compact GSA smoke checks, figure exports, and five
computational qualifications, emitting the deterministic verification artifact
at `results/e2e/verification-artifact.json` (override with `E2E_ARTIFACT_PATH`).

### Standalone DES validation and benchmarks

```sh
Rscript scripts/check_queue.R               # 1 worker (default)
DES_WORKERS=4 Rscript scripts/check_queue.R # parallel forked workers (Unix)
Rscript scripts/benchmark.R                 # R vs Rcpp, parallel & experiment timings
```

## Repository architecture

| Path | Responsibility |
| --- | --- |
| `R/load.R` | Convenience loader sourcing configuration and all `R/` modules for interactive use |
| `R/loss.R` | Pure Layer 1 math: OR-gate CCF limits, exact finite-$N$ binomial convolution, discrete ES, dependence controls |
| `R/updates.R` | Pure Layer 2B math: scenario validation (R1–R3), optimal update policies, freeze thresholds, rebound elasticity |
| `R/queue.R` | Pure Layer 2A & Layer 3 math: Pollaczek–Khinchine / Allen–Cunneen queue wait and coupled equilibrium solver |
| `R/simulation.R` | FCFS discrete-event queue simulation (`rcpp` + pure-R reference), deterministic substream RNG, parallel workers |
| `R/experiments.R` | Experiment runners (`dplyr`, `tidyr`, `purrr`) with structured failure reporting (`run_sweep`) |
| `R/gsa.R` | Pure Base R GSA engine: Joe–Kuo Sobol sequences (30-bit digital XOR shift), Morris, Sobol–Jansen, Borgonovo delta, grid audit |
| `R/structural.R` | Structural sensitivity: Beta–Binomial & $M$-standard CCF, non-exponential DES (`Gamma`/`LogNormal`/`Weibull`), stochastic release timing, alternative $F_\xi$ |
| `R/extensions.R` | Regime-flagged route controls & heterogeneity, phase boundaries, capacity-shock decompositions, finite-source $M/M/c//K$, clock-stop semantics, transient step-surge DES, multi-standard grids, extended desk-scale GSA, and EVPPI |
| `R/results.R` | CSV export, output/GSA invariant checks, and baseline regression comparison helpers |
| `R/figures.R` | Serif `ggplot2` theme (WCAG 2.1 contrast-checked Okabe–Ito palette), TikZ architecture diagrams, PNG/PDF export |
| `src/fcfs_queue.cpp` | Compiled `Rcpp` FCFS waiting-time kernels (`fcfs_waits_cpp`, `fcfs_mean_wait_cpp`) |
| `config/scenarios.R` | Parameter sets, scenario builders, GSA parameter bounds, and DES validation design |
| `scripts/` | Standalone CLI scripts (`check_queue.R`, `benchmark.R`) |
| `_targets.R` | Full `targets` orchestration DAG with dynamic branching for DES and GSA strata |
| `run.R` | Single-command entry point (`targets::tar_make()` + invariant checks + `testthat`) |
| `tests/testthat/` | 13 test files (12 matching source modules plus `test-e2e.R`) |
| `tests/fixtures/baseline/` | Preserved baseline CSV fixtures (commit `e8f5631`) with SHA-256 manifest |
| `results/tables/` | 43 generated CSV output tables |
| `results/figures/` | 10 generated figures (PNG at 300 dpi and vector PDF) |
| `results/e2e/verification-artifact.json` | Deterministic JSON artifact emitted by `test-e2e.R` |
| `renv.lock` | Locked R package versions for reproducible restoration |
| `.github/workflows/ci.yml` | Ubuntu CI workflow running tests, artifact checks, and `targets::tar_make()` |
| `LICENSE` | Dual license (MIT for software/code; CC BY 4.0 for numerical outputs/figures) |
| `CITATION.cff` | Citation metadata in Citation File Format (CFF 1.2.0) |

## Output inventory

### CSV tables (`results/tables/`, 43 files)

- **Layer 1 CCF & multi-standard diversification:** `loss_limit.csv`, `loss_finite.csv`, `common_exposure.csv`, `prop1_phase_diagram.csv`, `subgroup_loss.csv`, `multi_standard_alpha_grid.csv`, `structural_ccf.csv`
- **Layer 2 drift, freezes, timing & queueing validation:** `freeze_thresholds.csv`, `fixed_wait_onsets.csv`, `joint_input_check.csv`, `rapid_fixed_wait.csv`, `review_probability.csv`, `queue_validation.csv`, `finite_source_check.csv`, `structural_service.csv`, `structural_timing.csv`, `timescale_2026_977.csv`, `clockstop_semantics.csv`, `transient_surge_des.csv`
- **Layer 3 equilibrium, route controls & planner benchmarks:** `entry_pressure.csv`, `multiple_roots.csv`, `desk_sensitivity.csv`, `route_controls.csv`, `route_controls_flagged.csv`, `structural_heterogeneity.csv`, `heterogeneity_flagged.csv`, `fixed_adoption.csv`, `planner_grid_minima.csv`, `planner_alpha_grid.csv`, `coupling_shocks.csv`, `decomposition_shapley.csv`
- **Global sensitivity & value of information:** `gsa_regimes.csv`, `gsa_sobol.csv`, `gsa_borgonovo.csv`, `gsa_grid_audit.csv`, `gsa_rebound_slice.csv`, `gsa_inversion_split.csv`, `gsa_coupling.csv`, `gsa_coupling_summary.csv`, `gsa_extended_desk.csv`, `gsa_extended_summary.csv`, `evppi_decisions.csv`, `evppi_overview.csv`

### Figures (`results/figures/`, 10 PDF/PNG pairs)

- `model_architecture.{pdf,png}` and `model_architecture_full.{pdf,png}` (TikZ diagrams)
- `shared_exposure.{pdf,png}`
- `prop1_phase_diagram.{pdf,png}`
- `update_freeze.{pdf,png}` and `update_freeze_v100.{pdf,png}`
- `review_load.{pdf,png}`
- `exemption_regimes.{pdf,png}`
- `coupling_decomposition.{pdf,png}`
- `gsa_indices.{pdf,png}`

## Reproducibility and random-number generation

- By default (`rng_mode = "substream"`), `validate_queue()` and the `targets`
  DES branches seed each `(cell_id, rep_id)` independently using `L'Ecuyer-CMRG`
  with a deterministic integer derived from SHA-256 hashing
  `paste(seed, cell_id, rep_id, sep = "|")`, guaranteeing bit-identical outputs
  across grid reorderings and worker counts (`workers = 1, 2, 4, ...`).
- Passing `rng_mode = "legacy_sequential"` (`workers = 1L`) reproduces the
  original single-stream `Mersenne-Twister` sequence from baseline commit
  `e8f5631` for regression testing against
  `tests/fixtures/baseline/queue_validation.csv`.

## License and citation

- **Software and code:** MIT License (see [LICENSE](LICENSE)).
- **Numerical outputs, baseline fixtures, and figures:** Creative Commons
  Attribution 4.0 International (`CC BY 4.0`, see [LICENSE](LICENSE)).
- Citation metadata is provided in [CITATION.cff](CITATION.cff).
