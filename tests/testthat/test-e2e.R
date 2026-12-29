### End-to-end verification test across the complete modelling workflow.
### Verifies preserved baseline provenance (commit e8f5631), runs all eight
### experiments, validates internal invariants, checks legacy sequential DES
### parity, exports all four core publication figures to a temp directory,
### checks all five computational qualifications, and emits a deterministic,
### repeatable JSON verification artifact only when every gate passes.

testthat::test_that(
  paste(
    "end-to-end workflow matches baseline, preserves qualifications,",
    "and writes repeatable artifact"
  ),
  {
    ## 1. Baseline fixture manifest integrity (commit e8f5631).
    manifest_path <- file.path(baseline_dir, "manifest.csv")
    manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
    manifest_rows_ok <- nrow(manifest) == 15L
    testthat::expect_true(manifest_rows_ok)
    actual_hashes <- vapply(
      file.path(baseline_dir, manifest$file),
      digest::digest, character(1), algo = "sha256", file = TRUE
    )
    manifest_hashes_ok <- identical(unname(actual_hashes), manifest$sha256)
    manifest_ok <- isTRUE(manifest_rows_ok) && isTRUE(manifest_hashes_ok)
    testthat::expect_equal(unname(actual_hashes), manifest$sha256)
    manifest_sha256 <- digest::digest(
      manifest_path, algo = "sha256", file = TRUE
    )

    ## 2. Run all eight deterministic experiment runners.
    loss <- run_loss_experiment(illustration)
    freeze <- run_freeze_experiment()
    bp <- run_fixed_wait_checks(fixed_wait_cases)
    entry <- run_entry_experiment()
    review_curves <- run_review_curves_experiment()
    desk <- run_desk_sensitivity_experiment()
    controls <- run_route_controls_experiment()
    planner <- run_planner_experiment()

    ## 3. Run legacy sequential DES queue validation against baseline.
    queue_val <- validate_queue(
      reps = 12L, warmup = 5000L, jobs = 40000L, seed = 20261220L,
      engine = "rcpp", rng_mode = "legacy_sequential", workers = 1L
    )

    ## 4. Verify internal mathematical invariants across outputs.
    inv <- validate_experiment_outputs(
      entry = entry$entry_pressure,
      planner = planner$fixed_adoption,
      review_curves = review_curves,
      loss_finite_df = loss$finite,
      controls = controls,
      desk = desk
    )
    inv_ok <- identical(inv$status, "PASS")
    testthat::expect_identical(inv$status, "PASS")

    ## 5. Compare all 15 tables against preserved baseline CSV fixtures.
    ## Deterministic tables allow 1e-11 for cross-platform BLAS/libm rounding
    ## (R 4.4.1 vs R 4.5.0); legacy DES allows 1e-10 (~1.7e-12 observed).
    det_checks <- dplyr::bind_rows(
      compare_to_baseline(
        loss$limit, file.path(baseline_dir, "loss_limit.csv"), "share"
      ),
      compare_to_baseline(
        loss$finite,
        file.path(baseline_dir, "loss_finite.csv"),
        c("n", "dependence", "nh")
      ),
      compare_to_baseline(
        loss$sensitivity,
        file.path(baseline_dir, "common_exposure.csv"),
        "c_gap"
      ),
      compare_to_baseline(
        freeze,
        file.path(baseline_dir, "freeze_thresholds.csv"),
        c("lag", "v", "omega_h", "path")
      ),
      compare_to_baseline(
        bp$onsets, file.path(baseline_dir, "fixed_wait_onsets.csv"), "case"
      ),
      compare_to_baseline(
        bp$joint_check, file.path(baseline_dir, "joint_input_check.csv"), "W"
      ),
      compare_to_baseline(
        bp$rapid_fixed_wait,
        file.path(baseline_dir, "rapid_fixed_wait.csv")
      ),
      compare_to_baseline(
        entry$entry_pressure,
        file.path(baseline_dir, "entry_pressure.csv"),
        c("route", "renewal", "root")
      ),
      compare_to_baseline(
        entry$multiple_roots,
        file.path(baseline_dir, "multiple_roots.csv"),
        "root"
      ),
      compare_to_baseline(
        review_curves,
        file.path(baseline_dir, "review_probability.csv"),
        c("lag", "case", "omega_h", "root")
      ),
      compare_to_baseline(
        desk, file.path(baseline_dir, "desk_sensitivity.csv"), c("lag", "desk")
      ),
      compare_to_baseline(
        controls,
        file.path(baseline_dir, "route_controls.csv"),
        c("lag", "desk", "control")
      ),
      compare_to_baseline(
        planner$fixed_adoption,
        file.path(baseline_dir, "fixed_adoption.csv"),
        c("route", "share")
      ),
      compare_to_baseline(
        planner$planner_grid_minima,
        file.path(baseline_dir, "planner_grid_minima.csv"),
        c("route", "theta")
      )
    )
    det_checks$tolerance <- 1e-11
    queue_check <- compare_to_baseline(
      queue_val,
      file.path(baseline_dir, "queue_validation.csv"),
      c("mix", "rho", "servers")
    )
    queue_check$tolerance <- 1e-10
    all_checks <- dplyr::bind_rows(det_checks, queue_check)
    all_checks$pass <- all_checks$same_rows &
      all_checks$max_abs_diff < all_checks$tolerance

    tables_ok <- isTRUE(all(all_checks$pass))
    testthat::expect_true(tables_ok)

    ## 6. Run compact deterministic Phase 2 smoke GSA (base_n = 64L) and
    ##    structural checks so testthat and tar_make() do not double-run full
    ##    production sweeps.
    gsa_u <- run_gsa_stratum(
      route = "B", lag = "mean", family = "uniform",
      base_n = 64L, workers = 1L, boot = 50L, seed = 20261221L
    )
    gsa_c <- run_gsa_stratum(
      route = "B", lag = "mean", family = "concentrated",
      base_n = 64L, workers = 1L, boot = 50L, seed = 20261221L
    )
    gsa_reg <- dplyr::bind_rows(gsa_u$regimes, gsa_c$regimes)
    gsa_sob <- dplyr::bind_rows(gsa_u$sobol, gsa_c$sobol)
    gsa_borg <- dplyr::bind_rows(gsa_u$borgonovo, gsa_c$borgonovo)
    gsa_inv <- validate_gsa_outputs(gsa_reg, gsa_sob, gsa_borg)
    gsa_aud <- audit_gsa_grid_resolution(n = 32L, seed = 20261222L)
    phase2_ok <- identical(gsa_inv$status, "PASS") &&
      gsa_aud$solver_errors == 0L &&
      gsa_aud$root_count_agreement == 1
    testthat::expect_true(phase2_ok)

    ## 7. Export all four publication figures to a clean temp dir and verify
    ##    non-empty binary PNG, serif PDF headers (Times, no Helvetica), and
    ##    absence of plot titles/subtitles/captions.
    fig_tmp <- withr::local_tempdir()
    figs <- list(
      shared_exposure = build_exposure_figure(loss$finite, illustration),
      review_load = build_desk_figure(desk),
      update_freeze = build_freeze_figure(),
      gsa_indices = build_gsa_figure(gsa_sob, gsa_borg)
    )
    fig_records <- lapply(names(figs), function(stem) {
      p <- figs[[stem]]
      no_titles_ok <- is.null(p$labels$title) &&
        is.null(p$labels$subtitle) &&
        is.null(p$labels$caption)
      paths <- save_figure(p, stem, out_dir = fig_tmp)
      png_path <- file.path(fig_tmp, paste0(stem, ".png"))
      pdf_path <- file.path(fig_tmp, paste0(stem, ".pdf"))
      png_sig <- readBin(png_path, what = "raw", n = 8L)
      pdf_bytes <- readBin(
        pdf_path, what = "raw", n = file.info(pdf_path)$size
      )
      pdf_txt <- rawToChar(pdf_bytes[pdf_bytes > 0L & pdf_bytes < 128L])
      png_ok <- identical(
        png_sig,
        as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
      )
      pdf_ok <- startsWith(pdf_txt, "%PDF-")
      serif_pdf_ok <- grepl("/Times", pdf_txt, fixed = TRUE) &&
        !grepl("/Helvetica", pdf_txt, fixed = TRUE)
      size_ok <- all(file.info(paths)$size > 0)
      testthat::expect_true(no_titles_ok)
      testthat::expect_true(png_ok && pdf_ok)
      testthat::expect_true(serif_pdf_ok)
      testthat::expect_true(size_ok)
      list(
        stem = stem,
        png_valid = png_ok,
        pdf_valid = pdf_ok,
        serif_pdf = serif_pdf_ok,
        no_titles = no_titles_ok,
        non_empty = size_ok
      )
    })
    figs_ok <- all(vapply(
      fig_records,
      function(r) {
        isTRUE(
          r$png_valid && r$pdf_valid && r$serif_pdf &&
            r$no_titles && r$non_empty
        )
      },
      logical(1)
    ))

    ## 8. Verify all five computational research qualifications end-to-end.
    sens <- loss$sensitivity
    q1_pass <- sens$es_slope[1L] > 0 &&
      sens$es_slope[nrow(sens)] < 0
    q2_gate_v0 <- dplyr::filter(
      freeze,
      .data$lag == "gate", .data$v == 0,
      .data$omega_h == 0.4, .data$path == "H"
    )
    q2_mean_v0 <- dplyr::filter(
      freeze,
      .data$lag == "mean", .data$v == 0,
      .data$omega_h == 0.4, .data$path == "H"
    )
    q2_pass <- is.finite(q2_mean_v0$freeze_wait) &&
      is.infinite(q2_gate_v0$freeze_wait)
    q3_pass <- all(
      dplyr::filter(desk, .data$desk == 9L)$change_days < 0
    ) && all(
      dplyr::filter(desk, .data$desk == 14L)$change_days > 0
    )
    q4_pass <- all(abs(bp$joint_check$residual) > 0.01) &&
      nrow(entry$multiple_roots) == 3L
    rapid_mean <- dplyr::filter(
      review_curves, .data$case == "rapid", .data$lag == "mean"
    )
    peak_w_om <- rapid_mean$omega_h[which.max(rapid_mean$wait)]
    q5_pass <- bp$rapid_fixed_wait$elasticity > 1 &&
      peak_w_om > 0 && peak_w_om < 0.80

    quals <- list(
      q1_shared_exposure = list(
        description = "ES slope flips sign as alternative route shares trigger",
        passed = q1_pass
      ),
      q2_v0_gate_freeze = list(
        description = "Finite v=0 freeze disappears under gate delay",
        passed = q2_pass
      ),
      q3_review_prob_reversal = list(
        description = "Lower omega_H reduces wait at desk 9, raises at desk 14",
        passed = q3_pass
      ),
      q4_non_uniqueness = list(
        description = "Imposed-share inputs non-equilibrium; stress case has 3 roots",
        passed = q4_pass
      ),
      q5_rebound_vs_congestion = list(
        description = "Rapid fixed-wait rebound vs interior coupled wait peak",
        passed = q5_pass
      )
    )
    quals_ok <- isTRUE(all(vapply(quals, `[[`, logical(1), "passed")))
    testthat::expect_true(quals_ok)

    ## 9. Emit deterministic, repeatable verification artifact (no timestamps,
    ##    PIDs, hostnames, or temp paths) only when every gate passed.
    overall_ok <- isTRUE(all(c(
      manifest_ok, inv_ok, tables_ok, phase2_ok, figs_ok, quals_ok
    )))
    if (!overall_ok) {
      stop(
        "Refusing to emit verification artifact: E2E gate(s) failed.",
        call. = FALSE
      )
    }

    artifact_path <- Sys.getenv(
      "E2E_ARTIFACT_PATH",
      unset = file.path(repo_root, "results/e2e/verification-artifact.json")
    )
    dir.create(dirname(artifact_path), showWarnings = FALSE, recursive = TRUE)
    table_records <- lapply(seq_len(nrow(all_checks)), function(i) {
      row <- all_checks[i, ]
      list(
        table = row$table,
        rows_base = row$rows_base,
        rows_cur = row$rows_cur,
        same_rows = row$same_rows,
        numeric_cols_checked = row$numeric_cols_checked,
        max_abs_diff = row$max_abs_diff,
        tolerance = row$tolerance,
        pass = row$pass
      )
    })
    artifact <- list(
      schema_version = "2.0",
      artifact_type = "e2e_verification",
      baseline_commit = "e8f5631",
      manifest_sha256 = manifest_sha256,
      manifest_entries_verified = nrow(manifest),
      baseline_tables = table_records,
      output_invariants = as.list(inv),
      phase2_gsa = list(
        smoke_base_n = 64L,
        strata = gsa_inv$strata,
        total_draws = gsa_inv$total_draws,
        solver_errors = gsa_inv$total_solver_errors,
        max_abs_residual = gsa_inv$max_abs_residual,
        max_foc_error = gsa_inv$max_foc_error,
        grid_audit_draws = gsa_aud$n_draws,
        grid_audit_agreement = gsa_aud$root_count_agreement,
        grid_audit_max_wait_diff = gsa_aud$max_wait_diff,
        status = gsa_inv$status
      ),
      qualifications = quals,
      figures = fig_records,
      overall_status = if (overall_ok) "PASS" else "FAIL"
    )
    jsonlite::write_json(
      artifact,
      path = artifact_path,
      auto_unbox = TRUE,
      pretty = TRUE,
      digits = NA
    )

    ## Verify artifact deserializes cleanly and matches contract.
    testthat::expect_true(file.exists(artifact_path))
    reloaded <- jsonlite::fromJSON(artifact_path, simplifyVector = FALSE)
    testthat::expect_identical(reloaded$overall_status, "PASS")
    testthat::expect_identical(reloaded$manifest_sha256, manifest_sha256)
    testthat::expect_equal(length(reloaded$baseline_tables), 15L)
    testthat::expect_equal(length(reloaded$figures), 4L)
    testthat::expect_identical(reloaded$phase2_gsa$status, "PASS")
    testthat::expect_equal(reloaded$phase2_gsa$solver_errors, 0L)
    testthat::expect_true(
      all(vapply(reloaded$baseline_tables, `[[`, logical(1), "pass"))
    )
    testthat::expect_true(
      all(vapply(reloaded$qualifications, `[[`, logical(1), "passed"))
    )
  }
)
