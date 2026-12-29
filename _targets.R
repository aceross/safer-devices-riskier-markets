### Modular targets pipeline for:
###   Safer Devices, Riskier Markets: Technical Standards, Review Congestion, and Systemic Risk in Medical Devices and AI
###
### Run the complete workflow from the repository root:
###   Rscript run.R
### or interactively:
###   targets::tar_make()
###
### Key design properties:
### - Pure mathematical functions (R/loss.R, R/updates.R, R/queue.R) are
###   separated from experiments (R/experiments.R), DES (R/simulation.R),
###   results processing (R/results.R), and plotting (R/figures.R).
### - Dynamic branching over the 24 DES queue-validation cells supports
###   per-cell caching, failure isolation, and parallel workers via crew/future.
### - Modifying figure styling in R/figures.R only invalidates figure targets;
###   it does not trigger numerical simulations or equilibrium sweeps.
### - Baseline CSV fixtures and src/fcfs_queue.cpp are tracked explicitly as
###   file targets.

targets::tar_option_set(
  packages = c("dplyr", "tidyr", "purrr", "ggplot2", "scales", "ragg",
               "digest", "withr", "Rcpp"),
  format = "rds",
  memory = "transient",
  garbage_collection = TRUE,
  error = "stop"
)

## Source parameter definitions and pure library modules (excluding load.R
## which itself sources files).
source("config/scenarios.R")
targets::tar_source(files = c(
  "R/loss.R",
  "R/updates.R",
  "R/queue.R",
  "R/simulation.R",
  "R/experiments.R",
  "R/gsa.R",
  "R/structural.R",
  "R/extensions.R",
  "R/results.R",
  "R/figures.R"
))

list(
  ## Tracked external source and fixture files
  targets::tar_target(cpp_kernel_file, "src/fcfs_queue.cpp", format = "file"),
  targets::tar_target(
    baseline_manifest_file,
    "tests/fixtures/baseline/manifest.csv",
    format = "file"
  ),

  ## Independent numerical experiments (cached separately)
  targets::tar_target(exp_loss, run_loss_experiment(illustration)),
  targets::tar_target(exp_freeze, run_freeze_experiment()),
  targets::tar_target(exp_fixed_wait, run_fixed_wait_checks(fixed_wait_cases)),
  targets::tar_target(exp_entry, run_entry_experiment()),
  targets::tar_target(exp_review_curves, run_review_curves_experiment()),
  targets::tar_target(exp_desk, run_desk_sensitivity_experiment()),
  targets::tar_target(exp_controls, run_route_controls_experiment()),
  targets::tar_target(exp_planner, run_planner_experiment()),

  ## Discrete-event queue validation with dynamic branching across cells
  targets::tar_target(
    sim_config,
    list(
      reps = 12L, warmup = 5000L, jobs = 40000L,
      seed = 20261220L, engine = "rcpp", rng_mode = "substream"
    )
  ),
  targets::tar_target(
    sim_design_tbl,
    queue_validation_design()
  ),
  targets::tar_target(
    sim_cells,
    split(sim_design_tbl, seq_len(nrow(sim_design_tbl))),
    iteration = "list"
  ),
  targets::tar_target(
    sim_cell_result,
    {
      ## Explicit file dependency invalidates DES when fcfs_queue.cpp changes.
      load_fcfs_cpp(cpp_kernel_file)
      simulate_queue_cell(
        cell = sim_cells,
        reps = sim_config$reps,
        warmup = sim_config$warmup,
        jobs = sim_config$jobs,
        seed = sim_config$seed,
        engine = sim_config$engine,
        rng_mode = sim_config$rng_mode
      )
    },
    pattern = map(sim_cells),
    iteration = "list"
  ),
  targets::tar_target(
    exp_queue_validation,
    dplyr::bind_rows(sim_cell_result) |>
      dplyr::arrange(.data$mix, .data$rho, .data$servers)
  ),

  ## Phase 2A: Bounded prior-robust GSA (dynamic branching per stratum)
  targets::tar_target(gsa_base_n, default_gsa_base_n()),
  targets::tar_target(
    gsa_workers,
    {
      raw <- Sys.getenv("GSA_WORKERS", unset = "")
      if (nzchar(raw)) {
        max(1L, as.integer(raw))
      } else {
        nc <- parallel::detectCores(logical = FALSE)
        if (is.na(nc)) 1L else max(1L, min(4L, as.integer(nc)))
      }
    }
  ),
  targets::tar_target(gsa_design_tbl, gsa_design_strata()),
  targets::tar_target(
    gsa_strata,
    split(gsa_design_tbl, seq_len(nrow(gsa_design_tbl))),
    iteration = "list"
  ),
  targets::tar_target(
    gsa_stratum_result,
    run_gsa_stratum(
      route = gsa_strata$route,
      lag = gsa_strata$lag,
      family = gsa_strata$family,
      regime = gsa_strata$regime,
      base_n = gsa_base_n,
      workers = gsa_workers,
      boot = 200L,
      seed = 20261221L
    ),
    pattern = map(gsa_strata),
    iteration = "list"
  ),
  targets::tar_target(
    exp_gsa_regimes,
    dplyr::bind_rows(lapply(gsa_stratum_result, `[[`, "regimes"))
  ),
  targets::tar_target(
    exp_gsa_sobol,
    dplyr::bind_rows(lapply(gsa_stratum_result, `[[`, "sobol"))
  ),
  targets::tar_target(
    exp_gsa_borgonovo,
    dplyr::bind_rows(lapply(gsa_stratum_result, `[[`, "borgonovo"))
  ),
  targets::tar_target(
    exp_gsa_grid_audit,
    audit_gsa_grid_resolution(n = 256L, seed = 20261222L)
  ),
  targets::tar_target(
    exp_gsa_rebound_slice,
    run_gsa_rebound_slice(n = 256L, seed = 20261223L)
  ),
  targets::tar_target(
    checks_gsa,
    validate_gsa_outputs(
      regimes = exp_gsa_regimes,
      sobol = exp_gsa_sobol,
      borgonovo = exp_gsa_borgonovo
    )
  ),

  ## Phase 2B: Structural sensitivity experiments
  targets::tar_target(
    exp_structural_service,
    {
      load_fcfs_cpp(cpp_kernel_file)
      run_structural_service_experiment()
    }
  ),
  targets::tar_target(
    exp_structural_ccf,
    run_structural_ccf_experiment(illustration)
  ),
  targets::tar_target(
    exp_structural_timing,
    run_structural_timing_experiment()
  ),
  targets::tar_target(
    exp_structural_heterogeneity,
    run_structural_heterogeneity_experiment()
  ),

  ## Regime-flagged controls, phase boundaries, capacity shocks, and timescale checks
  targets::tar_target(
    exp_controls_flagged,
    run_flagged_controls_experiment(desks = 6L:16L)
  ),
  targets::tar_target(
    exp_het_flagged,
    run_flagged_heterogeneity_experiment()
  ),
  targets::tar_target(
    exp_prop1_phase,
    run_prop1_phase_experiment(illustration)
  ),
  targets::tar_target(
    exp_coupling_shocks,
    run_coupling_shock_experiment()
  ),
  targets::tar_target(
    exp_coupling_gsa,
    run_coupling_gsa_experiment(
      base_n = gsa_base_n,
      workers = gsa_workers,
      boot = 200L,
      seed = 20261221L
    )
  ),
  targets::tar_target(
    exp_timescale_checks,
    run_timescale_and_checks_experiment()
  ),

  ## Multi-standard diversification, extended desk-scale GSA, clock-stops, transient DES, and EVPPI
  targets::tar_target(
    exp_multi_std_grid,
    run_multi_standard_alpha_grid(illustration)
  ),
  targets::tar_target(
    exp_extended_desk_gsa,
    run_extended_desk_gsa_experiment(
      base_n = 1024L,
      workers = gsa_workers,
      boot = 100L,
      seed = 20261224L
    )
  ),
  targets::tar_target(
    exp_clockstop_subgroup,
    run_clockstop_and_subgroup_checks(illustration)
  ),
  targets::tar_target(
    exp_transient_surge,
    {
      load_fcfs_cpp(cpp_kernel_file)
      run_transient_surge_experiment(
        reps = 1500L, warmup_yr = 35.0, horizon_yr = 10.0, seed = 20261224L
      )
    }
  ),
  targets::tar_target(
    exp_evppi_decisions,
    run_evppi_decision_experiment(
      base_n = gsa_base_n,
      workers = gsa_workers,
      bins = 16L,
      perm = 40L,
      seed = 20261221L
    )
  ),
  targets::tar_target(
    exp_gsa_inversion_split,
    run_gsa_inversion_split_experiment(
      base_n = gsa_base_n,
      workers = gsa_workers,
      seed = 20261221L
    )
  ),

  ## Internal invariant and baseline regression checks
  targets::tar_target(
    checks_outputs,
    validate_experiment_outputs(
      entry = exp_entry$entry_pressure,
      planner = exp_planner$fixed_adoption,
      review_curves = exp_review_curves,
      loss_finite_df = exp_loss$finite,
      controls = exp_controls,
      desk = exp_desk
    )
  ),
  targets::tar_target(
    checks_baseline,
    {
      base_dir <- dirname(baseline_manifest_file)
      dplyr::bind_rows(
        compare_to_baseline(
          exp_loss$limit,
          file.path(base_dir, "loss_limit.csv"),
          "share"
        ),
        compare_to_baseline(
          exp_loss$finite,
          file.path(base_dir, "loss_finite.csv"),
          c("n", "dependence", "nh")
        ),
        compare_to_baseline(
          exp_loss$sensitivity,
          file.path(base_dir, "common_exposure.csv"),
          "c_gap"
        ),
        compare_to_baseline(
          exp_freeze,
          file.path(base_dir, "freeze_thresholds.csv"),
          c("lag", "v", "omega_h", "path")
        ),
        compare_to_baseline(
          exp_fixed_wait$onsets,
          file.path(base_dir, "fixed_wait_onsets.csv"),
          "case"
        ),
        compare_to_baseline(
          exp_fixed_wait$joint_check,
          file.path(base_dir, "joint_input_check.csv"),
          "W"
        ),
        compare_to_baseline(
          exp_fixed_wait$rapid_fixed_wait,
          file.path(base_dir, "rapid_fixed_wait.csv")
        ),
        compare_to_baseline(
          exp_entry$entry_pressure,
          file.path(base_dir, "entry_pressure.csv"),
          c("route", "renewal", "root")
        ),
        compare_to_baseline(
          exp_entry$multiple_roots,
          file.path(base_dir, "multiple_roots.csv"),
          "root"
        ),
        compare_to_baseline(
          exp_review_curves,
          file.path(base_dir, "review_probability.csv"),
          c("lag", "case", "omega_h", "root")
        ),
        compare_to_baseline(
          exp_desk,
          file.path(base_dir, "desk_sensitivity.csv"),
          c("lag", "desk")
        ),
        compare_to_baseline(
          exp_controls,
          file.path(base_dir, "route_controls.csv"),
          c("lag", "desk", "control")
        ),
        compare_to_baseline(
          exp_planner$fixed_adoption,
          file.path(base_dir, "fixed_adoption.csv"),
          c("route", "share")
        ),
        compare_to_baseline(
          exp_planner$planner_grid_minima,
          file.path(base_dir, "planner_grid_minima.csv"),
          c("route", "theta")
        ),
        compare_to_baseline(
          exp_queue_validation,
          file.path(base_dir, "queue_validation.csv"),
          c("mix", "rho", "servers")
        )
      )
    }
  ),

  ## Tracked CSV table exports
  targets::tar_target(
    tbl_loss_limit,
    write_table_csv(exp_loss$limit, "results/tables/loss_limit.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_loss_finite,
    write_table_csv(exp_loss$finite, "results/tables/loss_finite.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_common_exposure,
    write_table_csv(
      exp_loss$sensitivity,
      "results/tables/common_exposure.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_freeze_thresholds,
    write_table_csv(exp_freeze, "results/tables/freeze_thresholds.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_fixed_wait_onsets,
    write_table_csv(
      exp_fixed_wait$onsets,
      "results/tables/fixed_wait_onsets.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_joint_input_check,
    write_table_csv(
      exp_fixed_wait$joint_check,
      "results/tables/joint_input_check.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_rapid_fixed_wait,
    write_table_csv(
      exp_fixed_wait$rapid_fixed_wait,
      "results/tables/rapid_fixed_wait.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_entry_pressure,
    write_table_csv(
      exp_entry$entry_pressure,
      "results/tables/entry_pressure.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_multiple_roots,
    write_table_csv(
      exp_entry$multiple_roots,
      "results/tables/multiple_roots.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_review_probability,
    write_table_csv(
      exp_review_curves,
      "results/tables/review_probability.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_desk_sensitivity,
    write_table_csv(exp_desk, "results/tables/desk_sensitivity.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_route_controls,
    write_table_csv(exp_controls, "results/tables/route_controls.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_fixed_adoption,
    write_table_csv(
      exp_planner$fixed_adoption,
      "results/tables/fixed_adoption.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_planner_grid_minima,
    write_table_csv(
      exp_planner$planner_grid_minima,
      "results/tables/planner_grid_minima.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_queue_validation,
    write_table_csv(
      exp_queue_validation,
      "results/tables/queue_validation.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_regimes,
    write_table_csv(exp_gsa_regimes, "results/tables/gsa_regimes.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_sobol,
    write_table_csv(exp_gsa_sobol, "results/tables/gsa_sobol.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_borgonovo,
    write_table_csv(exp_gsa_borgonovo, "results/tables/gsa_borgonovo.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_grid_audit,
    write_table_csv(exp_gsa_grid_audit, "results/tables/gsa_grid_audit.csv"),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_rebound_slice,
    write_table_csv(
      exp_gsa_rebound_slice,
      "results/tables/gsa_rebound_slice.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_structural_service,
    write_table_csv(
      exp_structural_service,
      "results/tables/structural_service.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_structural_ccf,
    write_table_csv(
      exp_structural_ccf,
      "results/tables/structural_ccf.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_structural_timing,
    write_table_csv(
      exp_structural_timing,
      "results/tables/structural_timing.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_structural_heterogeneity,
    write_table_csv(
      exp_structural_heterogeneity,
      "results/tables/structural_heterogeneity.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_controls_flagged,
    write_table_csv(
      exp_controls_flagged,
      "results/tables/route_controls_flagged.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_het_flagged,
    write_table_csv(
      exp_het_flagged,
      "results/tables/heterogeneity_flagged.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_prop1_phase,
    write_table_csv(
      exp_prop1_phase$thresholds,
      "results/tables/prop1_phase_diagram.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_coupling_shocks,
    write_table_csv(
      exp_coupling_shocks,
      "results/tables/coupling_shocks.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_coupling,
    write_table_csv(
      exp_coupling_gsa$borgonovo,
      "results/tables/gsa_coupling.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_coupling_summary,
    write_table_csv(
      exp_coupling_gsa$summary,
      "results/tables/gsa_coupling_summary.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_timescale_2026_977,
    write_table_csv(
      exp_timescale_checks$timescale_2026_977,
      "results/tables/timescale_2026_977.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_planner_alpha_grid,
    write_table_csv(
      exp_timescale_checks$planner_alpha_grid,
      "results/tables/planner_alpha_grid.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_finite_source_check,
    write_table_csv(
      exp_timescale_checks$finite_source_check,
      "results/tables/finite_source_check.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_multi_std_grid,
    write_table_csv(
      exp_multi_std_grid,
      "results/tables/multi_standard_alpha_grid.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_extended_desk,
    write_table_csv(
      exp_extended_desk_gsa$borgonovo,
      "results/tables/gsa_extended_desk.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_extended_summary,
    write_table_csv(
      exp_extended_desk_gsa$summary,
      "results/tables/gsa_extended_summary.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_clockstop_semantics,
    write_table_csv(
      exp_clockstop_subgroup$clockstop,
      "results/tables/clockstop_semantics.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_decomp_shapley,
    write_table_csv(
      exp_clockstop_subgroup$decomposition,
      "results/tables/decomposition_shapley.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_subgroup_loss,
    write_table_csv(
      exp_clockstop_subgroup$subgroup,
      "results/tables/subgroup_loss.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_transient_surge,
    write_table_csv(
      exp_transient_surge$windows,
      "results/tables/transient_surge_des.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_evppi_decisions,
    write_table_csv(
      exp_evppi_decisions$evppi,
      "results/tables/evppi_decisions.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_evppi_overview,
    write_table_csv(
      exp_evppi_decisions$overview,
      "results/tables/evppi_overview.csv"
    ),
    format = "file"
  ),
  targets::tar_target(
    tbl_gsa_inversion_split,
    write_table_csv(
      exp_gsa_inversion_split,
      "results/tables/gsa_inversion_split.csv"
    ),
    format = "file"
  ),

  ## Figures: separated from upstream experiments (pure ggplot + export)
  targets::tar_target(
    fig_exposure_plot,
    build_exposure_figure(exp_loss$finite, illustration)
  ),
  targets::tar_target(fig_desk_plot, build_desk_figure(exp_desk)),
  targets::tar_target(fig_freeze_plot, build_freeze_figure()),
  targets::tar_target(
    fig_gsa_plot,
    build_gsa_figure(
      exp_gsa_sobol, exp_gsa_borgonovo,
      coupling_borg_df = exp_coupling_gsa$borgonovo,
      evppi_df = exp_evppi_decisions$evppi
    )
  ),
  targets::tar_target(fig_arch_plot, build_architecture_figure()),
  targets::tar_target(
    fig_phase_plot,
    build_phase_diagram_figure(exp_prop1_phase, multi_std_df = exp_multi_std_grid)
  ),
  targets::tar_target(fig_freeze_v100_plot, build_freeze_v100_figure()),
  targets::tar_target(
    fig_regimes_plot,
    build_exemption_regimes_figure(
      exp_controls_flagged,
      clockstop_df = exp_clockstop_subgroup$clockstop
    )
  ),
  targets::tar_target(
    fig_coupling_plot, build_coupling_figure(exp_coupling_shocks)
  ),

  targets::tar_target(
    fig_exposure_files,
    save_figure(fig_exposure_plot, "shared_exposure"),
    format = "file"
  ),
  targets::tar_target(
    fig_desk_files,
    save_figure(fig_desk_plot, "review_load"),
    format = "file"
  ),
  targets::tar_target(
    fig_freeze_files,
    save_figure(fig_freeze_plot, "update_freeze"),
    format = "file"
  ),
  targets::tar_target(
    fig_gsa_files,
    save_figure(fig_gsa_plot, "gsa_indices", width = 6.85, height = 4.15),
    format = "file"
  ),
  targets::tar_target(fig_arch_detail, "balanced"),
  targets::tar_target(
    fig_arch_files,
    save_architecture_tikz(
      "model_architecture", out_dir = "results/figures",
      detail = fig_arch_detail, dpi = 300L
    ),
    format = "file"
  ),
  targets::tar_target(
    fig_arch_full_files,
    save_architecture_tikz(
      "model_architecture_full", out_dir = "results/figures",
      detail = "detailed", dpi = 300L
    ),
    format = "file"
  ),
  targets::tar_target(
    fig_phase_files,
    save_figure(fig_phase_plot, "prop1_phase_diagram", width = 6.75, height = 3.65),
    format = "file"
  ),
  targets::tar_target(
    fig_freeze_v100_files,
    save_figure(fig_freeze_v100_plot, "update_freeze_v100", width = 6.30, height = 3.55),
    format = "file"
  ),
  targets::tar_target(
    fig_regimes_files,
    save_figure(fig_regimes_plot, "exemption_regimes", width = 6.75, height = 4.35),
    format = "file"
  ),
  targets::tar_target(
    fig_coupling_files,
    save_figure(fig_coupling_plot, "coupling_decomposition", width = 6.50, height = 3.70),
    format = "file"
  ),

  ## Runtime environment provenance
  targets::tar_target(
    session_info_file,
    {
      path <- "results/sessionInfo.txt"
      dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
      writeLines(utils::capture.output(utils::sessionInfo()), path)
      path
    },
    format = "file"
  )
)
