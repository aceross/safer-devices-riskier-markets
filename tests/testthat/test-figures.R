### Unit tests for ggplot2 theme, palette, builders, and exporters
### (R/figures.R).
### Failure modes tested first:
### - wcag_contrast_ratio() gives wrong luminance contrast, breaks symmetry,
###   ignores foreground alpha transparency (e.g. "transparent" or #RRGGBBAA),
###   or accepts NA/malformed/non-opaque background colours.
### - okabe_ito semantic colours (all except decorative grid) fail WCAG 2.1 AA
###   normal-text contrast (4.5:1) against white.
### - theme_risk_analysis() fails to return a valid ggplot theme, ignores
###   base_size, uses a non-serif font family, or sets low-contrast text or
###   axis/tick lines (< 3.0:1 non-text contrast).
### - build_exposure_figure(), build_desk_figure(), or build_freeze_figure()
###   fail ggplot_build(), clip out-of-range data to NA (e.g. N = 50 ES > 0.165,
###   partial share subsets dropping direct labels to NA, or synthetic
###   change_days outside default bounds), emit warnings or non-finite values,
###   add plot titles/subtitles/captions that are omitted from the plot canvas,
###   use non-serif text/annotation layers, or use colours (accounting for
###   layer alpha/fill) below WCAG 2.1 contrast thresholds (4.5:1 text, 3.0:1
###   graphical marks, including y = 0 reference lines).
### - build_freeze_figure() misses zero-rate freeze under mean lag or wrongly
###   hits zero under gate lag (v = 0).
### - build_gsa_figure() drops dummy control, clips bootstrap intervals,
###   uses non-serif text/strips, adds titles/captions, or fails WCAG AA.
### - save_figure() fails to create nested dirs, writes corrupt/empty PNG or
###   PDF files, or emits Helvetica/sans instead of serif/Times in the PDF.

testthat::test_that(
  "wcag_contrast_ratio computes exact WCAG 2.1 contrast and validates inputs",
  {
    testthat::expect_equal(wcag_contrast_ratio("#FFFFFF", "#FFFFFF"), 1)
    testthat::expect_equal(wcag_contrast_ratio("#000000", "#FFFFFF"), 21)
    testthat::expect_equal(
      wcag_contrast_ratio("#0072B2", "#FFFFFF"),
      wcag_contrast_ratio("#FFFFFF", "#0072B2"),
      tolerance = 1e-12
    )
    ## WCAG AA boundary reference: #767676 on white is ~4.54:1.
    testthat::expect_equal(
      wcag_contrast_ratio("#767676", "#FFFFFF"),
      4.54,
      tolerance = 0.02
    )
    ## Vectorised input returns one ratio per foreground colour.
    ratios <- wcag_contrast_ratio(c("#000000", "#FFFFFF"), "#FFFFFF")
    testthat::expect_equal(ratios, c(21, 1))

    ## Foreground alpha is composited over the opaque background.
    testthat::expect_equal(
      wcag_contrast_ratio("transparent", "#000000"),
      1,
      tolerance = 1e-12
    )
    testthat::expect_lt(wcag_contrast_ratio("#00000005", "#FFFFFF"), 1.1)
    testthat::expect_equal(
      wcag_contrast_ratio("#00000080", "#FFFFFF"),
      4.004,
      tolerance = 0.01
    )
    testthat::expect_equal(
      wcag_contrast_ratio(c("transparent", "#000000"), "#FFFFFF"),
      c(1, 21),
      tolerance = 1e-12
    )

    testthat::expect_error(wcag_contrast_ratio(NA_character_))
    testthat::expect_error(wcag_contrast_ratio("#FFFFFF", NA_character_))
    testthat::expect_error(wcag_contrast_ratio("#000000", "#FFFFFF80"))
    testthat::expect_error(wcag_contrast_ratio("not_a_colour"))
    testthat::expect_error(wcag_contrast_ratio(123))
  }
)

testthat::test_that(
  "palette and theme meet serif typography and WCAG 2.1 AA contrast standards",
  {
    semantic_cols <- okabe_ito[setdiff(names(okabe_ito), "grid")]
    ratios <- wcag_contrast_ratio(semantic_cols, "#FFFFFF")
    for (nm in names(ratios)) {
      testthat::expect_gte(
        unname(ratios[[nm]]), 4.5,
        label = sprintf("WCAG contrast for okabe_ito[['%s']]", nm)
      )
    }
    testthat::expect_equal(
      length(unique(tolower(unname(semantic_cols)))),
      length(semantic_cols)
    )

    th_small <- theme_risk_analysis(base_size = 10)
    th_large <- theme_risk_analysis(base_size = 14)
    testthat::expect_s3_class(th_small, "theme")
    testthat::expect_identical(th_small$text$family, "serif")
    testthat::expect_gt(th_large$text$size, th_small$text$size)

    ## Every styled text element in the theme must meet AA (>= 4.5:1) on white;
    ## meaningful structural lines/ticks must meet WCAG 1.4.11 (>= 3.0:1).
    for (el_nm in c("text", "axis.title", "axis.text", "legend.text")) {
      col <- th_small[[el_nm]]$colour
      if (!is.null(col)) {
        testthat::expect_gte(
          wcag_contrast_ratio(col, "#FFFFFF"), 4.5,
          label = sprintf("WCAG contrast for theme element '%s'", el_nm)
        )
      }
    }
    for (el_nm in c("axis.line.x", "axis.line.y", "axis.ticks")) {
      col <- th_small[[el_nm]]$colour
      if (!is.null(col)) {
        testthat::expect_gte(
          wcag_contrast_ratio(col, "#FFFFFF"), 3.0,
          label = sprintf("WCAG non-text contrast for theme '%s'", el_nm)
        )
      }
    }
  }
)

testthat::test_that(
  paste(
    "figure builders compile cleanly, omit titles/captions, use serif",
    "annotations, and pass WCAG contrast checks"
  ),
  {
    ## Compact synthetic inputs isolate figure builders from full sweeps.
    small_ill <- illustration
    small_ill$market_sizes <- 50L
    loss_df <- run_loss_experiment(small_ill)$finite
    desk_df <- data.frame(
      lag = rep(c("mean", "gate"), each = 3L),
      desk = rep(c(9L, 12L, 14L), 2L),
      change_days = c(-25.0, -2.0, 120.0, -15.0, 1.5, 95.0),
      stringsAsFactors = FALSE
    )

    p_exp <- build_exposure_figure(loss_df, small_ill)
    p_desk <- build_desk_figure(desk_df)
    p_frz <- build_freeze_figure()

    for (nm in c("exposure", "desk", "freeze")) {
      p <- switch(nm, exposure = p_exp, desk = p_desk, freeze = p_frz)
      testthat::expect_s3_class(p, "ggplot")
      testthat::expect_no_warning(built <- ggplot2::ggplot_build(p))

      ## Titles, subtitles, and captions are omitted from the plot canvas.
      testthat::expect_null(p$labels$title)
      testthat::expect_null(p$labels$subtitle)
      testthat::expect_null(p$labels$caption)
      testthat::expect_true(nzchar(p$labels$x))
      testthat::expect_true(nzchar(p$labels$y))
      testthat::expect_identical(p$theme$text$family, "serif")

      ## Check every plotted layer: finite coords, serif text layers, and
      ## WCAG 2.1 contrast (4.5:1 text, 3.0:1 non-text graphical elements).
      coord_checked <- 0L
      for (i in seq_along(built$data)) {
        layer_df <- built$data[[i]]
        geom_cls <- class(p$layers[[i]]$geom)[1L]
        testthat::expect_true(nrow(layer_df) > 0L)
        coord_cols <- intersect(
          c("x", "y", "yend", "yintercept"), names(layer_df)
        )
        for (col in coord_cols) {
          testthat::expect_true(all(is.finite(layer_df[[col]])))
          coord_checked <- coord_checked + 1L
        }
        is_text_layer <- geom_cls %in% c("GeomText", "GeomLabel")
        if (is_text_layer) {
          testthat::expect_true(all(layer_df$family == "serif"))
        }
        if ("colour" %in% names(layer_df)) {
          alpha_vals <- if ("alpha" %in% names(layer_df)) {
            ifelse(is.na(layer_df$alpha), 1, layer_df$alpha)
          } else {
            rep(1, nrow(layer_df))
          }
          eff_cols <- unique(mapply(
            function(col, a) {
              if (is.na(col)) NA_character_ else {
                grDevices::adjustcolor(col, alpha.f = a)
              }
            },
            layer_df$colour, alpha_vals,
            USE.NAMES = FALSE
          ))
          eff_cols <- stats::na.omit(eff_cols)
          min_ratio <- if (is_text_layer) 4.5 else 3.0
          for (col in eff_cols) {
            testthat::expect_gte(
              wcag_contrast_ratio(col, "#FFFFFF"), min_ratio,
              label = sprintf("%s layer %d (%s) %s", nm, i, geom_cls, col)
            )
          }
        }
        if ("fill" %in% names(layer_df)) {
          fills <- unique(stats::na.omit(layer_df$fill))
          for (col in fills) {
            testthat::expect_gte(
              wcag_contrast_ratio(col, "#FFFFFF"), 3.0,
              label = sprintf("%s layer %d (%s) fill %s", nm, i, geom_cls, col)
            )
          }
        }
      }
      testthat::expect_gt(coord_checked, 0L)
    }

    ## Exposure figure uses unboxed direct labels (no line-breaking boxes) and
    ## stays within [0, 1] with redundant colour/linetype/shape encodings.
    exp_built <- ggplot2::ggplot_build(p_exp)
    exp_geoms <- vapply(
      p_exp$layers, function(l) class(l$geom)[1L], character(1)
    )
    testthat::expect_false("GeomLabel" %in% exp_geoms)
    testthat::expect_true("GeomText" %in% exp_geoms)
    exp_y <- exp_built$data[[1L]]$y
    testthat::expect_true(all(exp_y >= 0 & exp_y <= 1))
    testthat::expect_equal(length(unique(exp_built$data[[1L]]$colour)), 4L)
    testthat::expect_equal(length(unique(exp_built$data[[1L]]$linetype)), 4L)
    testthat::expect_equal(length(unique(exp_built$data[[2L]]$shape)), 4L)
    testthat::expect_identical(p_exp$theme$legend.position, "none")

    ## Partial share subsets keep all direct labels finite without warnings.
    loss_sub <- dplyr::filter(loss_df, .data$share <= 0.3)
    p_exp_sub <- build_exposure_figure(loss_sub, small_ill)
    testthat::expect_no_warning(sub_built <- ggplot2::ggplot_build(p_exp_sub))
    testthat::expect_true(all(is.finite(sub_built$data[[3L]]$y)))

    ## Desk figure preserves all out-of-range change_days without clipping.
    desk_built <- ggplot2::ggplot_build(p_desk)
    testthat::expect_equal(nrow(desk_built$data[[3L]]), nrow(desk_df))
    testthat::expect_equal(
      sort(desk_built$data[[3L]]$y),
      sort(desk_df$change_days),
      tolerance = 1e-12
    )
    testthat::expect_equal(length(unique(desk_built$data[[3L]]$shape)), 2L)

    ## Freeze figure hits zero for mean lag, stays strictly positive for gate
    ## lag (Qualification 2), and uses direct serif curve labels.
    frz_built <- ggplot2::ggplot_build(p_frz)
    frz_data <- frz_built$data[[2L]]
    by_grp <- split(frz_data$y, frz_data$group)
    testthat::expect_length(by_grp, 2L)
    mins <- vapply(by_grp, min, numeric(1))
    testthat::expect_equal(min(mins), 0, tolerance = 1e-12)
    testthat::expect_gt(max(mins), 0)
    frz_geoms <- vapply(
      p_frz$layers, function(l) class(l$geom)[1L], character(1)
    )
    testthat::expect_true("GeomText" %in% frz_geoms)
    testthat::expect_identical(p_frz$theme$legend.position, "none")
  }
)

testthat::test_that(
  "save_figure creates output directory and writes valid serif PDF and PNG",
  {
    tmp_dir <- withr::local_tempdir()
    out_dir <- file.path(tmp_dir, "figs")
    p <- ggplot2::ggplot(
      data.frame(x = 1:3, y = 1:3),
      ggplot2::aes(x = .data$x, y = .data$y)
    ) +
      ggplot2::geom_point(colour = okabe_ito[["blue"]]) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$x),
        nudge_y = 0.2,
        family = "serif",
        colour = okabe_ito[["ink"]]
      ) +
      theme_risk_analysis()

    paths <- save_figure(p, "smoke", out_dir = out_dir, width = 4, height = 3)
    testthat::expect_true(all(file.exists(paths)))
    testthat::expect_true(all(file.info(paths)$size > 0))

    png_path <- file.path(out_dir, "smoke.png")
    pdf_path <- file.path(out_dir, "smoke.pdf")
    testthat::expect_true(png_path %in% paths)
    testthat::expect_true(pdf_path %in% paths)

    ## Verify binary PNG signature and ASCII %PDF- header with Times/serif.
    png_sig <- readBin(png_path, what = "raw", n = 8L)
    testthat::expect_identical(
      png_sig,
      as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
    )
    pdf_bytes <- readBin(
      pdf_path, what = "raw", n = file.info(pdf_path)$size
    )
    pdf_txt <- rawToChar(pdf_bytes[pdf_bytes > 0L & pdf_bytes < 128L])
    testthat::expect_true(startsWith(pdf_txt, "%PDF-"))
    testthat::expect_match(pdf_txt, "/Times")
    testthat::expect_no_match(pdf_txt, "/Helvetica")

    if (nzchar(Sys.which("gs")) && nzchar(Sys.which("pdffonts"))) {
      font_lines <- system2("pdffonts", pdf_path, stdout = TRUE)
      font_rows <- font_lines[-c(1L, 2L)]
      testthat::expect_gt(length(font_rows), 0L)
      emb_col <- sub(
        "^.*\\s+(yes|no)\\s+(yes|no)\\s+(yes|no)\\s+[0-9]+\\s+[0-9]+\\s*$",
        "\\1", font_rows
      )
      testthat::expect_true(all(emb_col == "yes"))
    }
  }
)

testthat::test_that(
  "build_gsa_figure omits titles, shows dummy, and passes WCAG AA checks",
  {
    params <- c("bh", "cost_h_ratio", "renewal", "q", "phi", "dummy")
    mk_sob <- function(fam, oc, vals) {
      data.frame(
        route = "B", lag = "mean", family = fam, regime = "standard",
        outcome = oc, sample_scope = "all_draws",
        parameter = params,
        S = vals * 0.8, S_lo = pmax(0, vals * 0.7), S_hi = pmin(1, vals * 0.9),
        ST = vals, ST_lo = pmax(0, vals - 0.04), ST_hi = pmin(1, vals + 0.04),
        n = 512L, total_var = 0.05,
        stringsAsFactors = FALSE
      )
    }
    mk_borg <- function(fam, oc, vals) {
      data.frame(
        route = "B", lag = "mean", family = fam, regime = "standard",
        outcome = oc, sample_scope = "unique_subset", frac_unique = 0.92,
        parameter = params,
        delta = vals, delta_raw = vals + 0.03, bias = 0.03,
        delta_lo = pmax(0, vals - 0.03), delta_hi = pmin(1, vals + 0.03),
        n = 940L, partitions = 6L, y_bins = 4L,
        stringsAsFactors = FALSE
      )
    }
    sob_df <- dplyr::bind_rows(
      mk_sob("uniform", "compact_wait_min", c(0.70, 0.18, 0.12, 0.02, 0.01, 0)),
      mk_sob(
        "concentrated", "compact_wait_min",
        c(0.66, 0.20, 0.14, 0.02, 0.01, 0)
      ),
      mk_sob(
        "uniform", "es_slope_positive", c(0.05, 0.04, 0.02, 0.35, 0.42, 0)
      ),
      mk_sob(
        "concentrated", "es_slope_positive", c(0.06, 0.03, 0.02, 0.32, 0.40, 0)
      )
    )
    borg_df <- dplyr::bind_rows(
      mk_borg("uniform", "wait", c(0.26, 0.15, 0.05, 0.01, 0.01, 0)),
      mk_borg("concentrated", "wait", c(0.24, 0.14, 0.06, 0.01, 0.01, 0)),
      mk_borg("uniform", "es_95", c(0.08, 0.05, 0.02, 0.22, 0.28, 0)),
      mk_borg("concentrated", "es_95", c(0.07, 0.06, 0.02, 0.20, 0.25, 0))
    )

    p <- build_gsa_figure(sob_df, borg_df)
    testthat::expect_s3_class(p, "ggplot")
    testthat::expect_no_warning(built <- ggplot2::ggplot_build(p))
    testthat::expect_null(p$labels$title)
    testthat::expect_null(p$labels$subtitle)
    testthat::expect_null(p$labels$caption)
    testthat::expect_identical(p$theme$text$family, "serif")
    testthat::expect_identical(p$theme$strip.text$family, "serif")

    ## Verify every layer's contrast and redundant encodings.
    for (i in seq_along(built$data)) {
      ldf <- built$data[[i]]
      testthat::expect_true(nrow(ldf) > 0L)
      for (col in intersect(c("x", "xmin", "xmax", "y"), names(ldf))) {
        testthat::expect_true(all(is.finite(ldf[[col]])))
      }
      if ("colour" %in% names(ldf)) {
        for (cc in unique(stats::na.omit(ldf$colour))) {
          testthat::expect_gte(wcag_contrast_ratio(cc, "#FFFFFF"), 3.0)
        }
      }
    }
    ## Distinct colours and shapes across uniform vs concentrated priors.
    pt_df <- built$data[[which(vapply(
      p$layers, function(l) class(l$geom)[1L] == "GeomPoint", logical(1)
    ))[1L]]]
    testthat::expect_equal(length(unique(pt_df$colour)), 2L)
    testthat::expect_equal(length(unique(pt_df$shape)), 2L)
    ## Dummy control appears on the y-axis labels.
    y_labs <- built$layout$panel_params[[1L]]$y$get_labels()
    testthat::expect_true(any(grepl("dummy", y_labs, ignore.case = TRUE)))

    ## 3-facet call with coupling_borg_df and all 3 prior families.
    cpl_df <- dplyr::bind_rows(
      mk_borg("uniform", "dcvar_95", c(0.14, 0.20, 0.03, 0.04, 0.01, 0)),
      mk_borg("concentrated", "dcvar_95", c(0.13, 0.19, 0.03, 0.03, 0.01, 0)),
      mk_borg("log_uniform", "dcvar_95", c(0.18, 0.16, 0.03, 0.01, 0.005, 0))
    )
    borg3_df <- dplyr::bind_rows(
      borg_df,
      mk_borg("log_uniform", "wait", c(0.31, 0.13, 0.04, 0.01, 0.01, 0)),
      mk_borg("log_uniform", "es_95", c(0.06, 0.03, 0.02, 0.28, 0.22, 0))
    )
    p3 <- build_gsa_figure(sob_df, borg3_df, coupling_borg_df = cpl_df)
    testthat::expect_no_warning(b3 <- ggplot2::ggplot_build(p3))
    testthat::expect_equal(length(unique(b3$layout$layout$PANEL)), 3L)
    pt3_idx <- which(vapply(
      p3$layers, function(l) class(l$geom)[1L] == "GeomPoint", logical(1)
    ))[1L]
    testthat::expect_equal(length(unique(b3$data[[pt3_idx]]$colour)), 3L)
    testthat::expect_equal(length(unique(b3$data[[pt3_idx]]$shape)), 3L)
    hl_idx <- which(vapply(
      p3$layers, function(l) class(l$geom)[1L] == "GeomHline", logical(1)
    ))
    testthat::expect_gte(length(hl_idx), 1L)

    ## Full 14-row (13 sampled + dummy) 3-facet plot with disclosure callouts.
    full_params <- c(
      "bh", "cost_h_ratio", "sigma", "kc_ratio", "delta", "renewal",
      "v_over_k", "bc_ratio", "omega_h", "xi_sd", "q", "phi", "c_gap_ratio",
      "dummy"
    )
    mk_borg_full <- function(fam, oc, vals) {
      data.frame(
        route = "B", lag = "mean", family = fam, regime = "standard",
        outcome = oc, sample_scope = "unique_subset", frac_unique = 0.92,
        parameter = full_params,
        delta = vals, delta_raw = vals + 0.02, bias = 0.02,
        delta_lo = pmax(0, vals - 0.02), delta_hi = pmin(1, vals + 0.02),
        n = 940L, partitions = 6L, y_bins = 4L,
        stringsAsFactors = FALSE
      )
    }
    vals_w <- c(0.28, 0.16, 0.01, 0.01, 0.01, 0.04, 0.01, 0.02, 0.01, 0.01, 0.01, 0.01, 0.00, 0.00)
    vals_c <- c(0.14, 0.20, 0.07, 0.04, 0.03, 0.03, 0.01, 0.00, 0.01, 0.01, 0.04, 0.02, 0.01, 0.00)
    vals_e <- c(0.02, 0.01, 0.05, 0.00, 0.01, 0.00, 0.03, 0.00, 0.00, 0.00, 0.30, 0.16, 0.06, 0.00)
    borg_full <- dplyr::bind_rows(
      lapply(c("uniform", "concentrated", "log_uniform"), function(f) {
        dplyr::bind_rows(mk_borg_full(f, "wait", vals_w), mk_borg_full(f, "es_95", vals_e))
      })
    )
    cpl_full <- dplyr::bind_rows(
      lapply(c("uniform", "concentrated", "log_uniform"), function(f) {
        mk_borg_full(f, "dcvar_95", vals_c)
      })
    )
    p_full <- build_gsa_figure(sob_df, borg_full, coupling_borg_df = cpl_full)
    testthat::expect_no_warning(b_full <- ggplot2::ggplot_build(p_full))
    testthat::expect_length(b_full$layout$panel_params[[1L]]$y$get_labels(), 14L)
    forbidden_cols <- tolower(unname(okabe_ito[c("blue", "vermilion")]))
    for (i in seq_along(b_full$data)) {
      ldf <- b_full$data[[i]]
      geom_cls <- class(p_full$layers[[i]]$geom)[1L]
      is_txt <- geom_cls %in% c("GeomText", "GeomLabel")
      if (is_txt) testthat::expect_true(all(ldf$family == "serif"))
      if ("colour" %in% names(ldf)) {
        cols_i <- unique(stats::na.omit(as.character(ldf$colour)))
        testthat::expect_false(any(tolower(cols_i) %in% forbidden_cols))
        for (cc in cols_i) {
          testthat::expect_gte(
            wcag_contrast_ratio(cc, "#FFFFFF"),
            if (is_txt) 4.5 else 3.0
          )
        }
      }
    }

    ## Unified 5-panel (Borgonovo + 3-prior EVPPI) call defaults to 9 rows
    ## (top-8 active parameters + Null dummy control) with tritanopia-safe
    ## {ink, purple, green} palette and stroke-only open square (shape = 0).
    mk_evp <- function(dec, fam, pcts) {
      data.frame(
        decision = dec, family = fam, parameter = full_params,
        evpi_pp = 0.50, evppi_pp = 0.50 * pcts / 100,
        evppi_pct = pcts, n = 940L,
        stringsAsFactors = FALSE
      )
    }
    p_pccp <- c(0, 0, 20, 0, 0, 0, 0, 0, 0, 0, 35, 18, 6, 0)
    p_cap <- c(18, 44, 10, 4, 1, 2, 0, 0, 1, 1, 1, 1, 0, 0)
    evp_full <- dplyr::bind_rows(
      lapply(c("uniform", "concentrated", "log_uniform"), function(f) {
        dplyr::bind_rows(
          mk_evp("pccp_exemption", f, p_pccp),
          mk_evp("capacity_relief", f, p_cap)
        )
      })
    )
    p_voi <- build_gsa_figure(
      sob_df, borg_full,
      coupling_borg_df = cpl_full,
      evppi_df = evp_full
    )
    testthat::expect_no_warning(b_voi <- ggplot2::ggplot_build(p_voi))
    testthat::expect_equal(length(unique(b_voi$layout$layout$PANEL)), 5L)
    testthat::expect_length(b_voi$layout$panel_params[[1L]]$y$get_labels(), 9L)
    pt_voi_idx <- which(vapply(
      p_voi$layers, function(l) class(l$geom)[1L] == "GeomPoint", logical(1)
    ))[1L]
    testthat::expect_true(0 %in% b_voi$data[[pt_voi_idx]]$shape)
    testthat::expect_true(
      tolower(okabe_ito[["green"]]) %in% tolower(b_voi$data[[pt_voi_idx]]$colour)
    )
    for (i in seq_along(b_voi$data)) {
      ldf <- b_voi$data[[i]]
      geom_cls <- class(p_voi$layers[[i]]$geom)[1L]
      is_txt <- geom_cls %in% c("GeomText", "GeomLabel")
      if ("colour" %in% names(ldf)) {
        cols_i <- unique(stats::na.omit(as.character(ldf$colour)))
        testthat::expect_false(any(tolower(cols_i) %in% forbidden_cols))
        for (cc in cols_i) {
          testthat::expect_gte(
            wcag_contrast_ratio(cc, "#FFFFFF"),
            if (is_txt) 4.5 else 3.0
          )
        }
      }
      if ("fill" %in% names(ldf)) {
        for (cc in unique(stats::na.omit(as.character(ldf$fill)))) {
          testthat::expect_gte(wcag_contrast_ratio(cc, "#FFFFFF"), 3.0)
        }
      }
    }
  }
)

testthat::test_that(
  "new revision figure builders compile, omit titles, use serif, and pass WCAG",
  {
    phase_obj <- run_prop1_phase_experiment()
    ms_df <- run_multi_standard_alpha_grid()
    fc_df <- run_flagged_controls_experiment(desks = c(9L, 12L, 14L, 15L))
    ck_df <- data.frame(
      spec = c(
        "active_cap_only", "offserver_stop_no_hold",
        "offserver_stop_with_hold", "onserver_rework_2x"
      ),
      bh_server = c(0.38, 0.38, 0.38, 0.76),
      bc_server = c(0.633, 0.633, 0.633, 1.267),
      stop_mult = c(0, 1, 1, 0),
      hold_on_stop = c(FALSE, FALSE, TRUE, FALSE),
      rho_80 = c(0.667, 0.622, 0.563, 0.817),
      share_80 = c(0.517, 0.570, 0.571, 0.484),
      wait_80 = c(0.234, 0.172, 0.119, 1.333),
      wait_70 = c(0.217, 0.160, 0.112, 1.333),
      change_days = c(-6.24, -4.65, -2.42, 0.0),
      rate_h_80 = c(0.197, 0.186, 0.160, 0.0),
      rate_c_80 = c(0.144, 0.117, 0.070, 0.0),
      frozen_h_80 = c(FALSE, FALSE, FALSE, TRUE),
      frozen_c_80 = c(FALSE, FALSE, FALSE, TRUE),
      stringsAsFactors = FALSE
    )
    sh_df <- run_coupling_shock_experiment()

    figs <- list(
      arch = build_architecture_figure(),
      phase = build_phase_diagram_figure(phase_obj, ms_df),
      freeze_v100 = build_freeze_v100_figure(),
      regimes = build_exemption_regimes_figure(fc_df, ck_df),
      coupling = build_coupling_figure(sh_df)
    )
    for (nm in names(figs)) {
      p <- figs[[nm]]
      testthat::expect_s3_class(p, "ggplot")
      testthat::expect_no_warning(built <- ggplot2::ggplot_build(p))
      testthat::expect_null(p$labels$title)
      testthat::expect_null(p$labels$subtitle)
      testthat::expect_null(p$labels$caption)
      testthat::expect_identical(p$theme$text$family, "serif")
      if (nm %in% c("phase", "coupling")) {
        testthat::expect_equal(length(unique(built$layout$layout$PANEL)), 2L)
      }
      if (nm == "regimes") {
        testthat::expect_equal(length(unique(built$layout$layout$PANEL)), 4L)
        ## Verify N_d = 15 'Tracks H wall' is NEVER mis-encoded as active circle 16.
        pt_reg_idx <- which(vapply(
          p$layers, function(l) class(l$geom)[1L] == "GeomPoint", logical(1)
        ))[1L]
        pt_reg <- built$data[[pt_reg_idx]]
        nd15_pts <- pt_reg[abs(pt_reg$x - 14.86) < 0.05 | abs(pt_reg$x - 15.0) < 0.05, ]
        testthat::expect_gt(nrow(nd15_pts), 0L)
        testthat::expect_false(any(nd15_pts$shape == 16))
      }
      if (nm == "freeze_v100") {
        testthat::expect_identical(p$theme$legend.position, "none")
      }
      for (i in seq_along(built$data)) {
        ldf <- built$data[[i]]
        geom_cls <- class(p$layers[[i]]$geom)[1L]
        is_text <- geom_cls %in% c("GeomText", "GeomLabel")
        if (is_text) {
          testthat::expect_true(all(ldf$family == "serif"))
        }
        if ("colour" %in% names(ldf)) {
          for (cc in unique(stats::na.omit(ldf$colour))) {
            testthat::expect_gte(
              wcag_contrast_ratio(cc, "#FFFFFF"),
              if (is_text) 4.5 else 3.0,
              label = sprintf("%s layer %d (%s) %s", nm, i, geom_cls, cc)
            )
          }
        }
        if ("fill" %in% names(ldf)) {
          for (cc in unique(stats::na.omit(ldf$fill))) {
            testthat::expect_gte(
              wcag_contrast_ratio(cc, "#FFFFFF"), 3.0,
              label = sprintf("%s layer %d (%s) fill %s", nm, i, geom_cls, cc)
            )
          }
        }
      }
    }
  }
)

testthat::test_that(
  "TikZ architecture diagram compiles across all detail tiers and embeds all fonts",
  {
    tmp_dir <- withr::local_tempdir()
    pdffonts_bin <- Sys.which("pdffonts")
    for (tier in c("minimal", "balanced", "detailed")) {
      out <- save_architecture_tikz(
        stem = paste0("arch_", tier),
        out_dir = tmp_dir,
        detail = tier,
        dpi = 150L
      )
      testthat::expect_length(out, 2L)
      testthat::expect_true(all(file.exists(out)))
      testthat::expect_true(all(file.info(out)$size > 1000))
      hdr <- readBin(out[1L], what = "raw", n = 4L)
      testthat::expect_identical(hdr, as.raw(c(0x89, 0x50, 0x4e, 0x47)))
      if (nzchar(pdffonts_bin)) {
        ft_out <- system2(pdffonts_bin, out[2L], stdout = TRUE)
        rows <- ft_out[-(1:2)]
        rows <- rows[nzchar(trimws(rows))]
        testthat::expect_gt(length(rows), 0L)
        emb_col <- vapply(
          strsplit(trimws(rows), "\\s+"),
          function(tok) {
            ## Column `emb` precedes `sub`, `uni`, `object ID` (or index 5/4)
            idx <- length(tok) - 4L
            tok[idx]
          },
          character(1)
        )
        testthat::expect_true(all(emb_col == "yes"), info = paste(rows, collapse = "\n"))
      }
    }
  }
)

testthat::test_that(
  "palette meets AAA/AA+ contrast tiers and enforces unified semantic colour grammar",
  {
    aaa_cols <- okabe_ito[c("ink", "slate", "purple")]
    aaa_ratios <- wcag_contrast_ratio(aaa_cols, "#FFFFFF")
    for (nm in names(aaa_ratios)) {
      testthat::expect_gte(
        unname(aaa_ratios[[nm]]), 7.0,
        label = sprintf("WCAG AAA contrast for okabe_ito[['%s']]", nm)
      )
    }

    aa_plus_cols <- okabe_ito[c("blue", "vermilion", "green", "amber")]
    aa_plus_ratios <- wcag_contrast_ratio(aa_plus_cols, "#FFFFFF")
    for (nm in names(aa_plus_ratios)) {
      testthat::expect_gte(
        unname(aa_plus_ratios[[nm]]), 5.0,
        label = sprintf("WCAG AA+ contrast for okabe_ito[['%s']]", nm)
      )
    }

    ## Figure 1 TikZ source must use pure white backgrounds with zero pastel tints.
    tikz_src <- paste(architecture_tikz_lines("detailed"), collapse = "\n")
    testthat::expect_false(
      grepl("bluetint|vermtint|greentint|purptint|slatetint", tikz_src)
    )

    ## Route colours (blue = H / herding, vermilion = C / staleness) must not
    ## appear in non-route figures.
    phase_obj <- run_prop1_phase_experiment()
    fc_df <- run_flagged_controls_experiment(desks = c(9L, 12L, 14L, 15L))
    desk_df <- data.frame(
      desk = c(10L, 10L, 12L, 12L),
      lag = c("mean", "gate", "mean", "gate"),
      change_days = c(12.5, 2.1, -4.3, 0.5),
      stringsAsFactors = FALSE
    )
    mk_borg <- function(fam, oc, vals) {
      data.frame(
        route = "B", lag = "mean", family = fam, regime = "standard",
        outcome = oc, sample_scope = "unique_subset", frac_unique = 0.92,
        parameter = c("bh", "q", "dummy"),
        delta = vals, delta_raw = vals + 0.02, bias = 0.02,
        delta_lo = pmax(0, vals - 0.02), delta_hi = pmin(1, vals + 0.02),
        n = 500L, partitions = 6L, y_bins = 4L,
        stringsAsFactors = FALSE
      )
    }
    gsa_p <- build_gsa_figure(
      data.frame(),
      dplyr::bind_rows(
        mk_borg("uniform", "wait", c(0.25, 0.02, 0)),
        mk_borg("concentrated", "wait", c(0.22, 0.01, 0)),
        mk_borg("uniform", "es_95", c(0.05, 0.24, 0)),
        mk_borg("concentrated", "es_95", c(0.04, 0.21, 0))
      )
    )
    non_route_figs <- list(
      phase = build_phase_diagram_figure(phase_obj),
      regimes = build_exemption_regimes_figure(fc_df),
      gsa = gsa_p,
      freeze_s2 = build_freeze_figure(),
      desk = build_desk_figure(desk_df)
    )
    forbidden <- tolower(unname(okabe_ito[c("blue", "vermilion")]))
    for (nm in names(non_route_figs)) {
      built <- ggplot2::ggplot_build(non_route_figs[[nm]])
      used_cols <- unique(tolower(unlist(lapply(built$data, function(ldf) {
        c(
          if ("colour" %in% names(ldf)) stats::na.omit(as.character(ldf$colour)),
          if ("fill" %in% names(ldf)) stats::na.omit(as.character(ldf$fill))
        )
      }))))
      testthat::expect_false(
        any(used_cols %in% forbidden),
        info = sprintf(
          "%s uses forbidden route colour(s): %s",
          nm, paste(intersect(used_cols, forbidden), collapse = ", ")
        )
      )
    }
  }
)
