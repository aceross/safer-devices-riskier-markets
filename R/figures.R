### Publication-quality ggplot2 and TikZ visualisations.
### Uses serif typography, a darkened Okabe-Ito
### colourblind-safe palette adhering to a two-tier WCAG 2.1 contrast standard
### on pure #FFFFFF white (AAA >= 7.0:1 for ink/slate/purple text and structure;
### AA+ >= 5.19:1 for green/amber/vermilion/blue accents), a unified
### one-meaning-per-colour semantic grammar across all figures,
### redundant linetype/shape encodings, direct curve labelling where legible,
### minimal non-data ink (Tuftian principles), and no embedded
### titles/subtitles/captions (omitted from plot canvas).
### Figure builders return pure ggplot objects so styling edits never
### invalidate upstream simulation targets.

#' Default serif font family for plots
#'
#' @format Scalar character string (`"serif"` maps to Times in `grDevices::pdf`
#'   and the platform default serif font via `ragg`/`systemfonts`).
risk_analysis_font <- "serif"

#' WCAG 2.1-compliant Okabe-Ito colourblind-safe palette on white
#'
#' Two-tier contrast guarantee on `#FFFFFF`:
#' - **AAA (`>= 7.0:1`)** text & structure: `ink` (`#1A252F`, `15.56:1`),
#'   `purple` (`#8C3B69`, `7.13:1`), `slate` (`#4A5A67`, `7.12:1`).
#' - **AA+ (`>= 5.19:1`)** semantic accents: `green` (`#006B4E`, `6.54:1`),
#'   `amber` (`#8A5A00`, `5.93:1`), `vermilion` (`#B34400`, `5.61:1`),
#'   `blue` (`#0072B2`, `5.19:1`).
#'
#' Unified semantic colour grammar (one meaning per colour):
#' - `ink` / `slate`: neutral structural frames, internal queue mechanics,
#'   baseline specifications (`Uniform`, `Mean delay`, `Reference Scenario B`),
#'   and aggregate totals (`Mean loss`, `Total shift vs. W = 0`, `99% tail`).
#' - `blue`: strictly Harmonised Standard Route H and adoption herding (s*).
#' - `vermilion`: strictly Bespoke Route C, freeze walls / C-pinning, shared
#'   H+C trigger exposure, and maintenance staleness (p_bar_j*).
#' - `green`: strictly queue bypass, policy/review-relief levers, independent
#'   triggers, and non-inversion safe regions.
#' - `purple` / `amber`: methodological/control contrasts (`All three equalised`,
#'   `Concentrated (Beta 2,2)`, `Gate delay`), Prop. 1 comparator gate /
#'   mean-tail inversion region (`purple`), and tail-confidence levels (`90%`
#'   `amber`, `95%` `purple`, `99%` `ink`).
#'
#' `grid` is reserved strictly for decorative hairline rules and must never be
#' used for text, data marks, or meaningful reference lines.
#'
#' @format Named character vector of hex colour strings.
okabe_ito <- c(
  ink = "#1A252F",
  slate = "#4A5A67",
  grid = "#E2E6EA",
  blue = "#0072B2",
  vermilion = "#B34400",
  green = "#006B4E",
  purple = "#8C3B69",
  amber = "#8A5A00"
)

#' WCAG 2.1 relative-luminance contrast ratio between colours
#'
#' Implements the sRGB IEC 61966-2-1 linearisation (`0.04045` threshold) and
#' ITU-R BT.709 luminance weights (`0.2126`, `0.7152`, `0.0722`). Semi-
#' transparent foreground colours (e.g. `"transparent"` or `#RRGGBBAA`) are
#' alpha-composited over the opaque background using standard source-over
#' blending before luminance calculation.
#'
#' @param fg Character vector of foreground colour specifications.
#' @param bg Scalar or vector of opaque background colour specifications
#'   (defaults to `"#FFFFFF"`).
#' @return Numeric vector of contrast ratios in `[1, 21]`.
wcag_contrast_ratio <- function(fg, bg = "#FFFFFF") {
  if (!is.character(fg) || length(fg) == 0L || anyNA(fg)) {
    stop("`fg` must be a non-empty character vector with no NA values.")
  }
  if (!is.character(bg) || length(bg) == 0L || anyNA(bg)) {
    stop("`bg` must be a non-empty character vector with no NA values.")
  }
  if (length(bg) != 1L && length(bg) != length(fg)) {
    stop("`bg` must have length 1 or match the length of `fg`.")
  }

  fg_rgba <- grDevices::col2rgb(fg, alpha = TRUE) / 255
  bg_rgba <- grDevices::col2rgb(bg, alpha = TRUE) / 255
  if (any(bg_rgba[4L, ] < 1)) {
    stop("`bg` must be opaque (alpha = 1).")
  }

  fg_a <- fg_rgba[4L, ]
  fg_rgb <- fg_rgba[1:3, , drop = FALSE]
  bg_rgb <- bg_rgba[1:3, , drop = FALSE]
  if (ncol(bg_rgb) == 1L && ncol(fg_rgb) > 1L) {
    bg_rgb <- bg_rgb[, rep(1L, ncol(fg_rgb)), drop = FALSE]
  }
  comp_rgb <- sweep(fg_rgb, 2L, fg_a, "*") +
    sweep(bg_rgb, 2L, 1 - fg_a, "*")

  rel_lum <- function(rgb) {
    lin <- ifelse(
      rgb <= 0.04045,
      rgb / 12.92,
      ((rgb + 0.055) / 1.055)^2.4
    )
    as.numeric(0.2126 * lin[1L, ] + 0.7152 * lin[2L, ] + 0.0722 * lin[3L, ])
  }

  l1 <- rel_lum(comp_rgb)
  l2 <- rel_lum(bg_rgb)
  (pmax(l1, l2) + 0.05) / (pmin(l1, l2) + 0.05)
}

#' Consistent serif ggplot2 theme for publication figures
#'
#' Applies Tuftian restraint: minimal non-data ink, hairline horizontal grid
#' rules, crisp low-profile axes and ticks, no box border, no background fill,
#' and WCAG 2.1 AA+ contrast for all text elements.
#'
#' @param base_size Base font size in points.
#' @param base_family Font family (defaults to `risk_analysis_font`,
#'   `"serif"`).
#' @return A `ggplot2` theme object.
theme_risk_analysis <- function(base_size = 11,
                                base_family = risk_analysis_font) {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(
        family = base_family,
        colour = okabe_ito[["ink"]]
      ),
      axis.title = ggplot2::element_text(
        colour = okabe_ito[["ink"]],
        size = base_size * 0.96
      ),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 7)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 7)),
      axis.text = ggplot2::element_text(
        colour = okabe_ito[["slate"]],
        size = base_size * 0.88
      ),
      axis.line.x = ggplot2::element_line(
        colour = okabe_ito[["slate"]],
        linewidth = 0.35
      ),
      axis.line.y = ggplot2::element_line(
        colour = okabe_ito[["slate"]],
        linewidth = 0.35
      ),
      axis.ticks = ggplot2::element_line(
        colour = okabe_ito[["slate"]],
        linewidth = 0.3
      ),
      axis.ticks.length = grid::unit(3, "pt"),
      panel.grid.major.y = ggplot2::element_line(
        colour = okabe_ito[["grid"]],
        linewidth = 0.25
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      legend.justification = "left",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(
        size = base_size * 0.90,
        colour = okabe_ito[["ink"]]
      ),
      legend.key.width = grid::unit(2.0, "lines"),
      legend.margin = ggplot2::margin(t = 0, r = 0, b = 2, l = 0),
      legend.box.spacing = grid::unit(4, "pt"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(8, 14, 8, 8)
    )
}

#' Export a ggplot object to PNG (300 dpi), vector PDF, and optional SVG
#'
#' Uses `ragg::agg_png` for high-resolution raster PNG and `grDevices::pdf`
#' (X11/cairo-free, explicit `family = "serif"` -> Times) for publication
#' vector PDF. Exports vector SVG via `svglite::svglite` when installed.
#'
#' @param plot A `ggplot` object.
#' @param stem Base filename without extension under `out_dir`.
#' @param out_dir Output directory (defaults to `"results/figures"`).
#' @param width,height Dimensions in inches (sized for journal reproduction).
#' @param dpi Resolution for raster PNG export.
#' @return Character vector of written file paths (tracked by `targets`).
save_figure <- function(plot, stem, out_dir = "results/figures",
                        width = 7.0, height = 4.0, dpi = 300) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))

  ggplot2::ggsave(
    filename = png_path, plot = plot,
    device = ragg::agg_png, width = width, height = height,
    dpi = dpi, bg = "white"
  )
  ggplot2::ggsave(
    filename = pdf_path, plot = plot,
    device = grDevices::pdf, family = risk_analysis_font,
    width = width, height = height, bg = "white", useDingbats = FALSE
  )
  gs_bin <- Sys.which("gs")
  if (nzchar(gs_bin)) {
    tmp_pdf <- tempfile(
      pattern = paste0(stem, "_gs_"), tmpdir = out_dir, fileext = ".pdf"
    )
    on.exit(if (file.exists(tmp_pdf)) unlink(tmp_pdf), add = TRUE)
    gs_status <- system2(
      gs_bin,
      c(
        "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER",
        "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.4",
        "-dPDFSETTINGS=/prepress",
        "-dColorConversionStrategy=/LeaveColorUnchanged",
        "-dEmbedAllFonts=true", "-dSubsetFonts=false",
        "-dAutoRotatePages=/None",
        paste0("-sOutputFile=", tmp_pdf),
        pdf_path
      )
    )
    if (!identical(gs_status, 0L) || !file.exists(tmp_pdf) ||
        file.info(tmp_pdf)$size <= 0) {
      stop("Ghostscript font embedding failed for '", pdf_path, "'.")
    }
    if (!file.rename(tmp_pdf, pdf_path)) {
      file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
    }
  }
  out_paths <- c(png_path, pdf_path)

  if (requireNamespace("svglite", quietly = TRUE)) {
    svg_path <- file.path(out_dir, paste0(stem, ".svg"))
    ggplot2::ggsave(
      filename = svg_path, plot = plot,
      device = svglite::svglite, width = width, height = height,
      bg = "white"
    )
    out_paths <- c(out_paths, svg_path)
  }
  out_paths
}

#' Figure 1: Mean-tail inversion depends on who shares the common trigger
#'
#' Plots exact finite-population expected shortfall (upper 10 percent) and mean
#' loss across adoption shares for the largest illustrated population. Uses
#' redundant colour, linetype, endpoint marker shape, and unboxed serif direct
#' labels without titles, subtitles, or captions.
#'
#' @param finite_df Finite-population loss data frame from
#'   `run_loss_experiment()$finite`.
#' @param a Illustration parameter list (defaults to `illustration`).
#' @return A `ggplot` object.
build_exposure_figure <- function(finite_df, a = illustration) {
  n_max <- max(finite_df$n)
  d <- dplyr::filter(finite_df, .data$n == n_max)

  lines_df <- dplyr::bind_rows(
    d |>
      dplyr::filter(.data$dependence == "both_paths") |>
      dplyr::transmute(
        share = .data$share,
        value = .data$es,
        series = "Both routes share trigger"
      ),
    d |>
      dplyr::filter(.data$dependence == "H_only") |>
      dplyr::transmute(
        share = .data$share,
        value = .data$es,
        series = "Standard users only"
      ),
    d |>
      dplyr::filter(.data$dependence == "independent") |>
      dplyr::transmute(
        share = .data$share,
        value = .data$es,
        series = "Independent triggers"
      ),
    d |>
      dplyr::filter(.data$dependence == "H_only") |>
      dplyr::transmute(
        share = .data$share,
        value = .data$mean_loss,
        series = "Mean loss"
      )
  )
  series_levels <- c(
    "Both routes share trigger",
    "Standard users only",
    "Independent triggers",
    "Mean loss"
  )
  lines_df$series <- factor(lines_df$series, levels = series_levels)

  endpoints <- lines_df |>
    dplyr::group_by(.data$series) |>
    dplyr::filter(.data$share %in% c(min(.data$share), max(.data$share))) |>
    dplyr::ungroup()

  y_upper <- max(0.165, max(lines_df$value, na.rm = TRUE) * 1.12)
  y_breaks <- seq(0, floor(y_upper / 0.04) * 0.04, by = 0.04)

  ## Offset unboxed direct labels cleanly away from unbroken curves; place x
  ## proportionally along each series' share span so subsets never drop to NA.
  x_frac <- c(0.48, 0.42, 0.68, 0.50)
  label_specs <- data.frame(
    series = factor(series_levels, levels = series_levels),
    y_offset = y_upper * c(0.055, 0.055, 0.050, -0.055),
    vjust = c(0, 0, 0, 1),
    label = c(
      'paste("Both routes share trigger (", CVaR["0.90"], ")")',
      'paste("Standard users only (", CVaR["0.90"], ")")',
      'paste("Independent triggers (", CVaR["0.90"], ")")',
      'paste("Mean loss")'
    ),
    stringsAsFactors = FALSE
  )
  label_specs$x <- vapply(seq_len(nrow(label_specs)), function(i) {
    sub <- lines_df[lines_df$series == label_specs$series[i], ]
    s_rng <- range(sub$share, na.rm = TRUE)
    s_rng[1L] + x_frac[i] * (s_rng[2L] - s_rng[1L])
  }, numeric(1))
  label_specs$y <- vapply(seq_len(nrow(label_specs)), function(i) {
    sub <- lines_df[lines_df$series == label_specs$series[i], ]
    stats::approx(sub$share, sub$value, xout = label_specs$x[i])$y +
      label_specs$y_offset[i]
  }, numeric(1))

  pal <- c(
    "Both routes share trigger" = okabe_ito[["vermilion"]],
    "Standard users only" = okabe_ito[["blue"]],
    "Independent triggers" = okabe_ito[["green"]],
    "Mean loss" = okabe_ito[["ink"]]
  )
  ltys <- c(
    "Both routes share trigger" = "longdash",
    "Standard users only" = "solid",
    "Independent triggers" = "dotdash",
    "Mean loss" = "dotted"
  )
  shps <- c(
    "Both routes share trigger" = 17,
    "Standard users only" = 16,
    "Independent triggers" = 15,
    "Mean loss" = 18
  )

  ggplot2::ggplot(
    lines_df,
    ggplot2::aes(
      x = .data$share, y = .data$value,
      colour = .data$series, linetype = .data$series
    )
  ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(
      data = endpoints,
      ggplot2::aes(shape = .data$series),
      size = 2.2
    ) +
    ggplot2::geom_text(
      data = label_specs,
      ggplot2::aes(
        x = .data$x, y = .data$y,
        label = .data$label, colour = .data$series,
        vjust = .data$vjust
      ),
      family = risk_analysis_font,
      size = 3.3,
      parse = TRUE,
      show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_linetype_manual(values = ltys) +
    ggplot2::scale_shape_manual(values = shps) +
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(accuracy = 1),
      breaks = seq(0, 1, by = 0.2),
      expand = ggplot2::expansion(mult = c(0.02, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      breaks = y_breaks,
      limits = c(0, y_upper),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::labs(
      x = "Share of systems using the harmonized standard",
      y = "Fraction of systems failing"
    ) +
    theme_risk_analysis() +
    ggplot2::theme(legend.position = "none")
}

#' Figure 2: Paired equilibrium wait changes when omega_H drops (0.80 to 0.70)
#'
#' Shows Scenario B desk-size sensitivity comparing both delay treatments using
#' dodged lollipops with redundant colour and marker-shape encodings. Omits
#' titles, subtitles, and captions.
#'
#' @param desk_df Desk-sensitivity data frame from
#'   `run_desk_sensitivity_experiment()`.
#' @return A `ggplot` object.
build_desk_figure <- function(desk_df) {
  d <- desk_df |>
    dplyr::mutate(
      lag_label = factor(
        ifelse(.data$lag == "mean", "Mean delay", "Gate delay"),
        levels = c("Mean delay", "Gate delay")
      ),
      x_pos = .data$desk + ifelse(.data$lag == "mean", -0.14, 0.14)
    )

  pal <- c(
    "Mean delay" = okabe_ito[["ink"]],
    "Gate delay" = okabe_ito[["purple"]]
  )
  shps <- c(
    "Mean delay" = 16,
    "Gate delay" = 17
  )

  y_lower <- min(-12, min(d$change_days, na.rm = TRUE) * 1.05)
  y_upper <- max(92, max(d$change_days, na.rm = TRUE) * 1.05)
  y_breaks <- if (y_lower == -12 && y_upper == 92) {
    seq(-10, 90, by = 10)
  } else {
    pretty(c(y_lower, y_upper), n = 8)
  }

  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = .data$x_pos, y = .data$change_days,
      colour = .data$lag_label, shape = .data$lag_label
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.45
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data$x_pos, y = 0, yend = .data$change_days),
      linewidth = 0.85, show.legend = FALSE
    ) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_shape_manual(values = shps) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(d$desk)),
      expand = ggplot2::expansion(mult = c(0.03, 0.03))
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_breaks,
      limits = c(y_lower, y_upper)
    ) +
    ggplot2::labs(
      x = "Systems served (3 review channels)",
      y = "Change in expected wait (days)"
    ) +
    theme_risk_analysis()
}

#' Figure 3: Update rate under zero commercial delay penalty (mean vs. gate)
#'
#' Demonstrates Qualification 2: the finite freeze threshold under mean delay
#' disappears completely under the alternative gate delay treatment. Uses direct
#' serif curve labels and omits titles, subtitles, captions, and legend.
#'
#' @return A `ggplot` object.
build_freeze_figure <- function() {
  p_mean <- scenario("B", "mean")
  p_mean$v <- 0
  p_mean$omega_h <- 0.40

  p_gate <- scenario("B", "gate")
  p_gate$v <- 0
  p_gate$omega_h <- 0.40

  w_freeze <- freeze_wait(p_mean, "H")
  near_freeze <- w_freeze - 10^seq(-1, -12, by = -0.25)
  W <- sort(unique(c(
    seq(0, 8, by = 0.01),
    near_freeze[near_freeze >= 0],
    w_freeze
  )))
  pol_mean <- update_policy(W, p_mean, "H")
  pol_gate <- update_policy(W, p_gate, "H")

  d <- dplyr::bind_rows(
    data.frame(
      W = W, rate = pol_mean$rate,
      lag_label = "Mean delay",
      stringsAsFactors = FALSE
    ),
    data.frame(
      W = W, rate = pol_gate$rate,
      lag_label = "Gate delay",
      stringsAsFactors = FALSE
    )
  )
  d$lag_label <- factor(d$lag_label, levels = c("Mean delay", "Gate delay"))

  pal <- c(
    "Mean delay" = okabe_ito[["ink"]],
    "Gate delay" = okabe_ito[["purple"]]
  )
  ltys <- c(
    "Mean delay" = "solid",
    "Gate delay" = "dashed"
  )

  gate_y <- stats::approx(W, pol_gate$rate, xout = 5.4)$y
  mean_y <- stats::approx(W, pol_mean$rate, xout = 3.8)$y
  curve_labels <- data.frame(
    x = c(5.4, 3.8),
    y = c(gate_y + 0.012, mean_y - 0.016),
    vjust = c(0, 1),
    label = c("Gate delay", "Mean delay"),
    lag_label = factor(
      c("Gate delay", "Mean delay"),
      levels = c("Mean delay", "Gate delay")
    ),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = .data$W, y = .data$rate,
      colour = .data$lag_label, linetype = .data$lag_label
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.35
    ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(
      data = data.frame(x = w_freeze, y = 0),
      ggplot2::aes(x = .data$x, y = .data$y),
      colour = okabe_ito[["ink"]], size = 2.5, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = curve_labels,
      ggplot2::aes(
        x = .data$x, y = .data$y,
        label = .data$label, colour = .data$lag_label,
        vjust = .data$vjust
      ),
      family = risk_analysis_font,
      size = 3.3,
      show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::annotate(
      "text", x = w_freeze + 0.16, y = 0.032,
      label = sprintf("Freeze: %.2f yr", w_freeze),
      family = risk_analysis_font,
      hjust = 0, vjust = 0.5, size = 3.3,
      colour = okabe_ito[["ink"]]
    ) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_linetype_manual(values = ltys) +
    ggplot2::scale_x_continuous(
      breaks = 0:8, expand = ggplot2::expansion(mult = c(0.01, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 0.25, by = 0.05),
      limits = c(-0.005, 0.255),
      labels = scales::label_number(accuracy = 0.01)
    ) +
    ggplot2::labs(
      x = "Queueing wait (years)",
      y = "Optimal updates per system per year"
    ) +
    theme_risk_analysis() +
    ggplot2::theme(legend.position = "none")
}

#' Human-readable parameter labels for Phase 2 GSA plots
#'
#' @param x Character vector of internal GSA parameter keys.
#' @return Character vector of concise display labels.
gsa_param_label <- function(x) {
  lut <- c(
    bh = "H review time",
    bc_ratio = "Service ratio (C/H)",
    cost_h_ratio = "H cost ratio",
    kc_ratio = "Update cost (C/H)",
    v_over_k = "Delay penalty (v/K)",
    renewal = "Renewal rate",
    delta = "Drift decay",
    sigma = "Private risk weight",
    xi_sd = "Cost dispersion",
    omega_h = "H review share",
    c_gap_ratio = "Shared C exposure",
    q = "Trigger probability",
    phi = "H susceptibility",
    dummy = "Null dummy control"
  )
  out <- unname(lut[x])
  ifelse(is.na(out), x, out)
}

#' Parsed mathematical expression labels for Figure 6 y-axis parameters
#'
#' Pairs concise plain-English parameter names with exact model symbols.
#'
#' @param keys Character vector of internal GSA parameter keys.
#' @return Expression vector aligned with `keys`.
gsa_param_expr <- function(keys) {
  expr_lut <- list(
    bh = expression("H review time (" * italic(b)[H] * ")"),
    cost_h_ratio = expression("H cost ratio (" * italic(a)[H * ",0"] * ")"),
    sigma = expression("Private risk weight (" * sigma * ")"),
    kc_ratio = expression("Update cost (" * italic(K)[C] / italic(K)[H] * ")"),
    delta = expression("Drift decay (" * delta * ")"),
    renewal = expression("Renewal rate (" * Lambda[0] / italic(N)[d] * ")"),
    v_over_k = expression("Delay penalty (" * italic(v) / italic(K)[H] * ")"),
    bc_ratio = expression("Service ratio (" * italic(b)[C] / italic(b)[H] * ")"),
    omega_h = expression("H review share (" * omega[H] * ")"),
    xi_sd = expression("Cost dispersion (" * xi[sigma] * ")"),
    q = expression("Trigger probability (" * italic(q) * ")"),
    phi = expression("H susceptibility (" * phi[0] * ")"),
    c_gap_ratio = expression("Shared C exposure (" * italic(d)[C] / italic(d)[H] * ")"),
    dummy = expression("Null dummy control")
  )
  out <- vector("expression", length(keys))
  for (i in seq_along(keys)) {
    k <- keys[i]
    out[i] <- if (k %in% names(expr_lut)) expr_lut[[k]] else as.expression(k)
  }
  out
}

#' Figure 6: Continuous global sensitivity and decision VOI across priors
#'
#' Horizontal dot-and-interval comparison of strictly continuous moment-
#' independent Borgonovo delta indices (\eqn{\delta_i^B}) on unique equilibria
#' for Route B (mean delay), optionally paired side-by-side with permutation-
#' debiased decision EVPPI (% of EVPI) across up to three prior families
#' (`uniform`, concentrated `Beta(2, 2)`, and `log_uniform`). Uses a
#' tritanopia-safe palette (`ink`, `purple`, `green`) with redundant glyph
#' shapes (`16`, `17`, stroke-only open square `0` with `fill = NA`) and CI
#' linetypes. Defaults to 13 non-dummy parameters (+ null dummy control = 14
#' rows) when `evppi_df` is omitted, and to the top 8 active parameters (+ null
#' dummy control = 9 rows) when `evppi_df` is supplied.
#'
#' @param sobol_df Retained for backward-compatible signatures.
#' @param borgonovo_df Data frame of Borgonovo delta results.
#' @param coupling_borg_df Optional data frame of Borgonovo delta results for
#'   `dcvar_95` from `run_coupling_gsa_experiment()`.
#' @param max_params Maximum non-dummy parameters shown (defaults to `8L` when
#'   `evppi_df` is supplied and `13L` otherwise).
#' @param evppi_df Optional data frame of decision EVPPI results from
#'   `run_decision_evppi()$evppi`.
#' @return A `ggplot` object.
build_gsa_figure <- function(sobol_df, borgonovo_df, coupling_borg_df = NULL,
                             max_params = NULL, evppi_df = NULL) {
  has_evppi <- !is.null(evppi_df) && nrow(evppi_df) > 0L
  if (is.null(max_params)) {
    max_params <- if (has_evppi) 8L else 13L
  }

  lbl_w <- if (has_evppi) {
    'paste("Wait ", italic(W)[q]^"*", " (", delta[i]^italic(B), ")")'
  } else {
    'paste("Equilibrium wait (", italic(W)[q]^"*", ")")'
  }
  lbl_c <- if (has_evppi) {
    'paste("Shift ", Delta * CVaR[0.95], " (", delta[i]^italic(B), ")")'
  } else {
    'paste("Tail shift (", Delta * CVaR[0.95], ")")'
  }
  lbl_e <- if (has_evppi) {
    'paste("Level ", CVaR[0.95], " (", delta[i]^italic(B), ")")'
  } else {
    'paste("Tail-risk level (", CVaR[0.95], ")")'
  }
  lbl_pccp <- 'paste("VOI: PCCP")'
  lbl_cap <- 'paste("VOI: Capacity")'

  b_main <- borgonovo_df |>
    dplyr::filter(
      .data$route == "B",
      .data$lag == "mean",
      .data$regime == "standard",
      .data$family %in% c("uniform", "concentrated", "log_uniform"),
      .data$sample_scope == "unique_subset",
      .data$outcome %in% c("wait", "es_95")
    ) |>
    dplyr::transmute(
      parameter = .data$parameter,
      family = .data$family,
      outcome_group = ifelse(.data$outcome == "wait", lbl_w, lbl_e),
      est = .data$delta,
      lo = .data$delta_lo,
      hi = .data$delta_hi,
      is_voi = FALSE
    )

  has_coupling <- !is.null(coupling_borg_df) && nrow(coupling_borg_df) > 0L
  if (has_coupling) {
    b_cpl <- coupling_borg_df |>
      dplyr::filter(
        .data$route == "B",
        .data$lag == "mean",
        .data$regime == "standard",
        .data$family %in% c("uniform", "concentrated", "log_uniform"),
        .data$sample_scope == "unique_subset",
        .data$outcome == "dcvar_95"
      ) |>
      dplyr::transmute(
        parameter = .data$parameter,
        family = .data$family,
        outcome_group = lbl_c,
        est = .data$delta,
        lo = .data$delta_lo,
        hi = .data$delta_hi,
        is_voi = FALSE
      )
    both <- dplyr::bind_rows(b_main, b_cpl)
    facet_levels <- c(lbl_w, lbl_c, lbl_e)
  } else {
    both <- b_main
    facet_levels <- c(lbl_w, lbl_e)
  }

  both <- dplyr::filter(both, is.finite(.data$est))
  both$lo <- ifelse(is.finite(both$lo), pmax(0, both$lo), both$est)
  both$hi <- ifelse(is.finite(both$hi), pmin(1.0, both$hi), both$est)

  if (has_evppi) {
    v_df <- evppi_df |>
      dplyr::filter(
        .data$decision %in% c("pccp_exemption", "capacity_relief"),
        .data$family %in% c("uniform", "concentrated", "log_uniform"),
        is.finite(.data$evppi_pct)
      ) |>
      dplyr::transmute(
        parameter = .data$parameter,
        family = .data$family,
        outcome_group = ifelse(
          .data$decision == "pccp_exemption", lbl_pccp, lbl_cap
        ),
        est = pmax(0, .data$evppi_pct),
        lo = 0,
        hi = pmax(0, .data$evppi_pct),
        is_voi = TRUE
      )
    if (nrow(v_df) > 0L) {
      both <- dplyr::bind_rows(both, v_df)
      facet_levels <- c(facet_levels, lbl_pccp, lbl_cap)
    } else {
      has_evppi <- FALSE
    }
  }

  scores <- both |>
    dplyr::filter(.data$parameter != "dummy") |>
    dplyr::group_by(.data$outcome_group) |>
    dplyr::mutate(
      norm_est = .data$est / max(1e-9, max(.data$est, na.rm = TRUE))
    ) |>
    dplyr::ungroup() |>
    dplyr::group_by(.data$parameter) |>
    dplyr::summarise(
      score = max(.data$norm_est, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data$score))
  keep_core <- utils::head(scores$parameter, max_params)

  ## Group y-axis by structural model layer (top -> bottom):
  ## Layers 2-3 (Queue, drift & choice) -> Layer 1 (Trigger) -> Dummy control.
  layer23_keys <- c(
    "bh", "bc_ratio", "cost_h_ratio", "kc_ratio", "v_over_k",
    "sigma", "xi_sd", "omega_h", "renewal", "delta"
  )
  layer1_keys <- c("q", "phi", "c_gap_ratio")
  score_lut <- stats::setNames(scores$score, scores$parameter)
  ord_desc <- function(ks) {
    if (length(ks) == 0L) return(character(0))
    ks[order(-unname(score_lut[ks]))]
  }
  l23_keep <- ord_desc(intersect(keep_core, layer23_keys))
  l1_keep <- ord_desc(intersect(keep_core, layer1_keys))
  other_keep <- ord_desc(setdiff(keep_core, c(layer23_keys, layer1_keys)))
  keep <- unique(c(l23_keep, other_keep, l1_keep, "dummy"))

  n_l1 <- length(l1_keep)
  div_y <- c(
    1.5,
    if (n_l1 > 0L && n_l1 < length(keep_core)) 1.5 + n_l1 else numeric(0)
  )

  fam_levels <- c("uniform", "concentrated", "log_uniform")
  fam_map <- c(
    uniform = "Uniform",
    concentrated = "Concentrated (Beta 2,2)",
    log_uniform = "Log-uniform"
  )
  present_fams <- intersect(fam_levels, unique(both$family))
  present_labels <- unname(fam_map[present_fams])

  rev_keep <- rev(keep)
  plot_df <- both |>
    dplyr::filter(.data$parameter %in% keep) |>
    dplyr::mutate(
      param_key = factor(.data$parameter, levels = rev_keep),
      prior_label = factor(
        unname(fam_map[.data$family]),
        levels = present_labels
      ),
      outcome_group = factor(.data$outcome_group, levels = facet_levels)
    )

  ## Tritanopia-safe palette: green replaces amber alongside ink and purple,
  ## paired with stroke-only open square (shape = 0, fill = NA) + dashed CI.
  pal_all <- c(
    "Uniform" = okabe_ito[["ink"]],
    "Concentrated (Beta 2,2)" = okabe_ito[["purple"]],
    "Log-uniform" = okabe_ito[["green"]]
  )
  shps_all <- c(
    "Uniform" = 16,
    "Concentrated (Beta 2,2)" = 17,
    "Log-uniform" = 0
  )
  ltys_all <- c(
    "Uniform" = "solid",
    "Concentrated (Beta 2,2)" = "solid",
    "Log-uniform" = "dashed"
  )
  disp_all <- c(
    "Uniform" = "Uniform",
    "Concentrated (Beta 2,2)" = expression("Concentrated Beta(2, 2)"),
    "Log-uniform" = "Log-uniform"
  )
  pal <- pal_all[present_labels]
  shps <- shps_all[present_labels]
  ltys <- ltys_all[present_labels]
  disp_labs <- disp_all[present_labels]

  y_off <- if (length(present_fams) >= 3L) {
    unname(c(uniform = 0.24, concentrated = 0.0, log_uniform = -0.24)[plot_df$family])
  } else {
    ifelse(plot_df$family == "uniform", 0.16, -0.16)
  }
  plot_df$y_num <- as.numeric(plot_df$param_key) + y_off

  borg_hi <- max(0.38, max(plot_df$hi[!plot_df$is_voi], na.rm = TRUE) * 1.12)
  x_step <- if (borg_hi <= 0.45) 0.1 else 0.2

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data$est, y = .data$y_num,
      colour = .data$prior_label, shape = .data$prior_label
    )
  ) +
    ggplot2::geom_vline(
      xintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.35
    ) +
    ggplot2::geom_hline(
      yintercept = div_y, colour = okabe_ito[["slate"]],
      linetype = "dotted", linewidth = 0.38
    ) +
    ggplot2::geom_errorbarh(
      ggplot2::aes(
        xmin = .data$lo, xmax = .data$hi, linetype = .data$prior_label
      ),
      height = 0, linewidth = 0.52, show.legend = FALSE
    ) +
    ggplot2::geom_point(size = if (has_evppi) 1.85 else 2.0, stroke = 0.72) +
    ggplot2::scale_colour_manual(values = pal, labels = disp_labs) +
    ggplot2::scale_shape_manual(values = shps, labels = disp_labs) +
    ggplot2::scale_linetype_manual(values = ltys, guide = "none") +
    ggplot2::scale_y_continuous(
      breaks = seq_along(rev_keep),
      labels = gsa_param_expr(rev_keep),
      expand = ggplot2::expansion(mult = c(0.055, 0.065))
    )

  if (has_evppi) {
    voi_hi <- max(48, max(plot_df$hi[plot_df$is_voi], na.rm = TRUE) * 1.12)
    blank_df <- dplyr::bind_rows(
      data.frame(
        outcome_group = factor(
          setdiff(facet_levels, c(lbl_pccp, lbl_cap)),
          levels = facet_levels
        ),
        x_lo = -0.020, x_hi = borg_hi, y_mid = 1.0
      ),
      data.frame(
        outcome_group = factor(c(lbl_pccp, lbl_cap), levels = facet_levels),
        x_lo = -2.4, x_hi = voi_hi, y_mid = 1.0
      )
    )
    blank_pts <- dplyr::bind_rows(
      dplyr::transmute(
        blank_df, outcome_group = .data$outcome_group,
        est = .data$x_lo, y_num = .data$y_mid
      ),
      dplyr::transmute(
        blank_df, outcome_group = .data$outcome_group,
        est = .data$x_hi, y_num = .data$y_mid
      )
    )
    p <- p +
      ggplot2::geom_blank(
        data = blank_pts,
        ggplot2::aes(x = .data$est, y = .data$y_num),
        inherit.aes = FALSE
      ) +
      ggplot2::facet_wrap(
        ~outcome_group, nrow = 1L, scales = "free_x",
        labeller = ggplot2::label_parsed
      ) +
      ggplot2::scale_x_continuous(
        breaks = function(lims) {
          if (max(lims, na.rm = TRUE) <= 1.2) {
            seq(0, 0.4, by = 0.15)
          } else {
            c(0, 20, 40)
          }
        },
        expand = ggplot2::expansion(mult = c(0.01, 0.03))
      ) +
      ggplot2::labs(
        x = expression(
          "Borgonovo sensitivity index, " * delta[i]^italic(B) *
            " (95% CI, left 3 panels)     |     Decision EVPPI, % of EVPI (right 2 panels)"
        ),
        y = NULL
      )
  } else {
    p <- p +
      ggplot2::facet_wrap(
        ~outcome_group, nrow = 1L, labeller = ggplot2::label_parsed
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq(0, 1, by = x_step),
        limits = c(-0.016, borg_hi),
        expand = ggplot2::expansion(mult = c(0, 0.02))
      ) +
      ggplot2::labs(
        x = expression(
          "Borgonovo sensitivity index, " * delta[i]^italic(B) *
            " (unique equilibria, 95% bootstrap CI)"
        ),
        y = NULL
      )
  }

  p <- p +
    theme_risk_analysis(base_size = if (has_evppi) 9.6 else 10.0) +
    ggplot2::theme(
      axis.line.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(
        colour = okabe_ito[["slate"]], size = if (has_evppi) 8.7 else 8.9
      ),
      axis.text.x = ggplot2::element_text(
        colour = okabe_ito[["slate"]], size = if (has_evppi) 8.1 else 8.5
      ),
      legend.text = ggplot2::element_text(
        colour = okabe_ito[["ink"]], size = 9.0
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = okabe_ito[["grid"]], linewidth = 0.25
      ),
      panel.grid.major.x = ggplot2::element_line(
        colour = okabe_ito[["grid"]], linewidth = 0.25
      ),
      strip.text = ggplot2::element_text(
        family = risk_analysis_font,
        colour = okabe_ito[["ink"]],
        size = if (has_evppi) 8.45 else 9.1
      ),
      panel.spacing = grid::unit(if (has_evppi) 8.5 else 12, "pt"),
      plot.margin = ggplot2::margin(6, 10, 6, 4)
    )

  ## Policy-observability callouts for the unified 5-panel exhibit.
  if (has_evppi && all(c("bh", "cost_h_ratio", "q") %in% rev_keep)) {
    y_bh <- match("bh", rev_keep)
    y_cost <- match("cost_h_ratio", rev_keep)
    y_mid_top <- 0.5 * (y_bh + y_cost)
    voi_ann <- data.frame(
      outcome_group = factor(
        c(lbl_w, lbl_w, lbl_pccp, lbl_pccp, lbl_cap, lbl_cap),
        levels = facet_levels
      ),
      x = c(
        borg_hi - 0.015, borg_hi - 0.015,
        voi_hi - 1.5, voi_hi - 1.5,
        voi_hi - 1.5, voi_hi - 1.5
      ),
      y = c(
        y_bh - 1.95, y_bh - 2.42,
        y_mid_top + 0.24, y_mid_top - 0.24,
        2.58, 2.10
      ),
      hjust = c(1, 1, 1, 1, 1, 1),
      colour = c(
        okabe_ito[["green"]], okabe_ito[["green"]],
        okabe_ito[["ink"]], okabe_ito[["slate"]],
        okabe_ito[["slate"]], okabe_ito[["slate"]]
      ),
      label = c(
        "Jan 2028",
        "(Reg. 2026/977)",
        "0% VOI",
        "(all 3 priors)",
        "Shock law",
        "0-15% VOI"
      ),
      stringsAsFactors = FALSE
    )
    voi_arr <- data.frame(
      outcome_group = factor(c(lbl_w, lbl_pccp), levels = facet_levels),
      x = c(borg_hi - 0.065, 22.0),
      y = c(y_bh - 1.62, y_mid_top),
      xend = c(0.285, 3.0),
      yend = c(y_bh - 0.34, y_mid_top),
      colour = c(okabe_ito[["green"]], okabe_ito[["ink"]]),
      stringsAsFactors = FALSE
    )
    p <- p +
      ggplot2::geom_segment(
        data = voi_arr,
        ggplot2::aes(
          x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
        ),
        colour = voi_arr$colour,
        linewidth = 0.44,
        arrow = grid::arrow(length = grid::unit(3.4, "pt"), type = "closed"),
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::geom_text(
        data = voi_ann,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
        ),
        colour = voi_ann$colour,
        family = risk_analysis_font, size = 2.40, vjust = 0.5,
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::guides(
        colour = ggplot2::guide_legend(override.aes = list(size = 2.15))
      )
  } else if (!has_evppi && has_coupling && length(keep) >= 12L &&
             all(c("bh", "cost_h_ratio", "q") %in% rev_keep) && n_l1 > 0L) {
    y_div_l1 <- 1.5 + n_l1

    cluster_box <- function(fac_lbl, param_nm) {
      sub <- plot_df[
        plot_df$outcome_group == fac_lbl & plot_df$parameter == param_nm,
      ]
      lo_k <- max(0.0, min(sub$lo, na.rm = TRUE))
      hi_k <- min(borg_hi - 0.005, max(sub$hi, na.rm = TRUE))
      ymin_k <- min(sub$y_num, na.rm = TRUE)
      list(
        lo = lo_k,
        hi = hi_k,
        mid = 0.5 * (lo_k + hi_k),
        y_br = ymin_k - 0.27
      )
    }

    cb1 <- cluster_box(facet_levels[1L], "bh")
    cb2 <- cluster_box(facet_levels[2L], "cost_h_ratio")
    cb3 <- cluster_box(facet_levels[3L], "q")

    x_lbl1 <- min(max(cb1$mid, 0.16), borg_hi - 0.125)
    x_lbl2 <- min(max(cb2$mid + 0.04, 0.18), borg_hi - 0.135)
    x_lbl3 <- min(max(cb3$mid - 0.03, 0.22), borg_hi - 0.115)

    mk_bracket_df <- function(fac_lbl, cb, col_hex) {
      data.frame(
        outcome_group = factor(rep(fac_lbl, 3L), levels = facet_levels),
        x = c(cb$lo, cb$lo, cb$hi),
        xend = c(cb$hi, cb$lo, cb$hi),
        y = c(cb$y_br, cb$y_br, cb$y_br),
        yend = c(cb$y_br, cb$y_br + 0.11, cb$y_br + 0.11),
        colour = rep(col_hex, 3L),
        stringsAsFactors = FALSE
      )
    }

    ann_brackets <- dplyr::bind_rows(
      mk_bracket_df(facet_levels[1L], cb1, okabe_ito[["green"]]),
      mk_bracket_df(facet_levels[2L], cb2, okabe_ito[["slate"]]),
      mk_bracket_df(facet_levels[3L], cb3, okabe_ito[["slate"]])
    )

    ann_plain <- data.frame(
      outcome_group = factor(
        c(
          facet_levels[1L], facet_levels[1L],
          facet_levels[1L], facet_levels[1L],
          facet_levels[1L], facet_levels[1L],
          facet_levels[3L], facet_levels[3L],
          facet_levels[3L], facet_levels[3L]
        ),
        levels = facet_levels
      ),
      x = c(
        x_lbl1, x_lbl1,
        0.395, 0.395,
        0.395, 0.395,
        0.110, 0.110,
        x_lbl3, x_lbl3
      ),
      y = c(
        11.40, 10.78,
        y_div_l1 + 1.02, y_div_l1 + 0.44,
        y_div_l1 - 0.44, y_div_l1 - 1.02,
        10.88, 10.24,
        2.38, 1.82
      ),
      hjust = c(0.5, 0.5, 1, 1, 1, 1, 0, 0, 0.5, 0.5),
      colour = c(
        okabe_ito[["green"]], okabe_ito[["green"]],
        okabe_ito[["slate"]], okabe_ito[["slate"]],
        okabe_ito[["slate"]], okabe_ito[["slate"]],
        okabe_ito[["slate"]], okabe_ito[["slate"]],
        okabe_ito[["slate"]], okabe_ito[["slate"]]
      ),
      label = c(
        "Observed Jan 2028",
        "(Reg. 2026/977)",
        "Layers 2-3",
        "(queue & choice)",
        "Layer 1",
        "(shock trigger)",
        "Queue & cost",
        "minor on levels",
        "Shock law leads",
        "(no denominators)"
      ),
      stringsAsFactors = FALSE
    )

    ann_parsed <- data.frame(
      outcome_group = factor(c(facet_levels[2L], facet_levels[2L]), levels = facet_levels),
      x = c(x_lbl2, x_lbl2),
      y = c(10.05, 9.43),
      hjust = c(0.5, 0.5),
      colour = c(okabe_ito[["slate"]], okabe_ito[["slate"]]),
      label = c(
        'paste("Co-leader ", italic(a)[H * ",0"], " unobserved")',
        'paste("(firm cost audit)")'
      ),
      stringsAsFactors = FALSE
    )

    ann_segs <- data.frame(
      outcome_group = factor(facet_levels, levels = facet_levels),
      x = c(x_lbl1, x_lbl2, x_lbl3),
      y = c(11.80, 10.45, 2.74),
      xend = c(cb1$mid, cb2$mid, cb3$mid),
      yend = c(cb1$y_br - 0.05, cb2$y_br - 0.05, cb3$y_br - 0.05),
      colour = c(okabe_ito[["green"]], okabe_ito[["slate"]], okabe_ito[["slate"]]),
      stringsAsFactors = FALSE
    )

    p <- p +
      ggplot2::geom_segment(
        data = ann_brackets,
        ggplot2::aes(
          x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
        ),
        colour = ann_brackets$colour,
        linewidth = 0.42,
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::geom_segment(
        data = ann_segs,
        ggplot2::aes(
          x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
        ),
        colour = ann_segs$colour,
        linewidth = 0.45,
        arrow = grid::arrow(length = grid::unit(3.6, "pt"), type = "closed"),
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::geom_text(
        data = ann_plain,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label,
          hjust = .data$hjust
        ),
        colour = ann_plain$colour,
        family = risk_analysis_font, size = 2.72, vjust = 0.5,
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::geom_text(
        data = ann_parsed,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label,
          hjust = .data$hjust
        ),
        colour = ann_parsed$colour,
        family = risk_analysis_font, size = 2.72, vjust = 0.5,
        parse = TRUE, inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.2)))
  }

  p
}

#' Figure 1: Three-layer conceptual architecture and routing feedback
#'
#' Pure ggplot2 schematic using `fill = NA` rectangles and WCAG-compliant dark
#' Okabe-Ito strokes/text with serif typography and no title/subtitle/caption.
#'
#' @return A `ggplot` object.
build_architecture_figure <- function() {
  boxes <- data.frame(
    xmin = c(0.15, 3.65, 7.15, 7.15),
    xmax = c(2.90, 6.40, 9.85, 9.85),
    ymin = c(0.95, 0.95, 2.38, 0.42),
    ymax = c(3.45, 3.45, 3.88, 1.92),
    colour = c(
      okabe_ito[["ink"]], okabe_ito[["slate"]],
      okabe_ito[["green"]], okabe_ito[["blue"]]
    ),
    stringsAsFactors = FALSE
  )

  labels <- data.frame(
    x = c(1.525, 1.525, 5.025, 5.025, 8.50, 8.50, 8.50, 8.50),
    y = c(3.06, 2.02, 3.06, 2.02, 3.52, 2.95, 1.56, 0.99),
    text = c(
      "Layer 1: Common-Cause\nFailure",
      "Shared protocol (H) vs. independent\nvalidation (C); trigger Z ~ Bern(q)\n\nMean falls; tail loss rises iff\nexcess exposure beats safety gain\n(Prop. 1)",
      "Layer 2: Review Queue\n& Software Drift",
      "Multi-class Notified Body queue\nWait W_q slows drift-fixing updates\n\nCreates freeze walls, bespoke\npinning & Jevons rebounds\n(Prop. 2)",
      "Route A: Queue-Bypass",
      "AI Act Art. 43(1) contrast\nBusy contested desks push\nadoption s* up (herding)\nMean down, tail loss up",
      "Route B: Shared Queue",
      "MDR Rule 11 / AI Act Annex I\nBoth routes wait in queue\ns* falls once C freezes\nStaleness raises tail loss"
    ),
    colour = c(
      okabe_ito[["ink"]], okabe_ito[["ink"]],
      okabe_ito[["ink"]], okabe_ito[["ink"]],
      okabe_ito[["green"]], okabe_ito[["ink"]],
      okabe_ito[["blue"]], okabe_ito[["ink"]]
    ),
    size = c(2.95, 2.6, 2.95, 2.6, 2.95, 2.5, 2.95, 2.5),
    fontface = c("bold", "plain", "bold", "plain", "bold", "plain", "bold", "plain"),
    stringsAsFactors = FALSE
  )

  arrows <- data.frame(
    x = c(6.40, 6.40, 3.65),
    y = c(2.70, 1.70, 2.20),
    xend = c(7.15, 7.15, 2.90),
    yend = c(3.12, 1.18, 2.20),
    colour = c(
      okabe_ito[["green"]], okabe_ito[["blue"]], okabe_ito[["vermilion"]]
    ),
    stringsAsFactors = FALSE
  )
  ## Clean bottom feedback arrow from Layer 3 (adoption s*) back to Layer 1
  fb_segs <- data.frame(
    x = c(8.50, 8.50, 1.525),
    y = c(0.42, 0.08, 0.08),
    xend = c(8.50, 1.525, 1.525),
    yend = c(0.08, 0.08, 0.93),
    stringsAsFactors = FALSE
  )
  edge_text <- data.frame(
    x = c(3.275, 5.025, 6.775),
    y = c(2.60, 0.25, 2.20),
    text = c(
      "staleness\np_H, p_C",
      "endogenous adoption s* & institutional routing (Prop. 3)",
      "W_q &\narrivals"
    ),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = boxes,
      ggplot2::aes(
        xmin = .data$xmin, xmax = .data$xmax,
        ymin = .data$ymin, ymax = .data$ymax,
        colour = .data$colour
      ),
      fill = NA, linewidth = 0.85, inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = arrows,
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
        colour = .data$colour
      ),
      linewidth = 0.7,
      arrow = grid::arrow(length = grid::unit(5, "pt"), type = "closed"),
      inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = fb_segs[1:2, ],
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
      ),
      colour = okabe_ito[["slate"]], linewidth = 0.65, inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = fb_segs[3, ],
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
      ),
      colour = okabe_ito[["slate"]], linewidth = 0.65,
      arrow = grid::arrow(length = grid::unit(5, "pt"), type = "closed"),
      inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = labels,
      ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$text,
        colour = .data$colour, size = .data$size, fontface = .data$fontface
      ),
      family = risk_analysis_font, lineheight = 1.12,
      show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = edge_text,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$text),
      colour = okabe_ito[["slate"]], family = risk_analysis_font,
      size = 2.55, lineheight = 1.05, inherit.aes = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::coord_cartesian(xlim = c(0.02, 9.98), ylim = c(-0.08, 4.02)) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_risk_analysis(base_size = 10) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "none",
      plot.margin = ggplot2::margin(4, 4, 4, 4)
    )
}

#' Figure 2: Proposition 1 subgroup phase diagram and multi-standard split
#'
#' Two-panel Layer 1 synthesis using pure non-route colours (`ink`, `slate`,
#' `purple`, `green`, `amber`). Panel A plots Proposition 1's exact zero-slope
#' rays `d_H - d_C = (m_C - m_H) / (b - q)` across `alpha in {0.90, 0.95,
#' 0.99}` alongside the 20%-exposed-subgroup displacement (`phi_sub = 0.85`
#' preserving population `phi_0 = 0.50`), which pushes the 75%-overlap market
#' across the 90% boundary (`66% -> 85%` overlap ceiling). Panel B contrasts
#' asymptotic fleet tail loss across `M in {1, 2, 4, 8}` standards under
#' correlated (`rho_Z = 0.50`) versus independent (`rho_Z = 0`) validation
#' domains.
#'
#' @param phase_obj List returned by `run_prop1_phase_experiment()`.
#' @param multi_std_df Optional data frame from `run_multi_standard_alpha_grid()`.
#' @return A `ggplot` object.
build_phase_diagram_figure <- function(phase_obj, multi_std_df = NULL) {
  if (is.null(multi_std_df)) {
    ms_csv <- "results/tables/multi_standard_alpha_grid.csv"
    if (file.exists(ms_csv)) {
      multi_std_df <- utils::read.csv(ms_csv, stringsAsFactors = FALSE)
    } else if (exists("run_multi_standard_alpha_grid", mode = "function")) {
      multi_std_df <- run_multi_standard_alpha_grid()
    }
  }

  pan_a <- 'paste("A. Co-failure & subgroup boundary (", italic(d)[H] - italic(d)[C], ", pp)")'
  pan_b <- 'paste("B. Multi-standard split: ", CVaR[alpha], " (% of fleet failing)")'
  pan_lvls <- c(pan_a, pan_b)

  rays <- phase_obj$rays |>
    dplyr::mutate(
      x_val = 100 * .data$delta_m,
      y_val = 100 * .data$excess_d_boundary,
      series_key = sprintf("ray_%.0f", 100 * .data$alpha),
      panel = factor(pan_a, levels = pan_lvls)
    ) |>
    dplyr::filter(.data$y_val <= 54)

  ## Shaded equity blind-spot wedge between 90% and 95% zero-slope rays on [0, 6]:
  ## where population CVaR_0.90 falls while 95% / minority subgroup inverts.
  sl_90 <- 1 / (min(1, 0.02 / 0.10) - 0.02)
  sl_95 <- 1 / (min(1, 0.02 / 0.05) - 0.02)
  wedge_df <- data.frame(
    panel = factor(pan_a, levels = pan_lvls),
    x_val = c(0, 6.0, 6.0),
    y_val = c(0, 6.0 * sl_90, 6.0 * sl_95)
  )

  ## Exact 75%-overlap displacement from population mean (phi_0 = 0.50) to
  ## 20% exposed clinical subgroup (phi_sub = 0.85, preserving pop phi_0 = 0.50).
  pts_a <- data.frame(
    panel = factor(rep(pan_a, 3L), levels = pan_lvls),
    x_val = c(3.01, 3.01, 2.317),
    y_val = c(49.5, 12.375, 21.0375),
    series_key = c("pt_std", "pt_pop", "pt_sub"),
    stringsAsFactors = FALSE
  )
  arr_sub <- data.frame(
    panel = factor(pan_a, levels = pan_lvls),
    x = 2.94, y = 13.25,
    xend = 2.39, yend = 20.10
  )

  txt_a_parsed <- data.frame(
    panel = factor(rep(pan_a, 9L), levels = pan_lvls),
    x = c(3.20, 3.20, 3.82, 3.82, 0.16, 0.16, 4.85, 5.20, 4.65),
    y = c(49.8, 46.8, 19.8, 17.2, 25.4, 22.4, 30.2, 10.6, 2.1),
    hjust = c(0, 0, 0, 0, 0, 0, 0.5, 0.5, 0.5),
    colour = c(
      okabe_ito[["ink"]], okabe_ito[["slate"]],
      okabe_ito[["green"]], okabe_ito[["green"]],
      okabe_ito[["purple"]], okabe_ito[["purple"]],
      okabe_ito[["amber"]], okabe_ito[["purple"]], okabe_ito[["ink"]]
    ),
    label = c(
      'paste("Standard-only (", italic(d)[italic(C)] == 0, ")")',
      'paste("inverts at all ", alpha)',
      'paste("Pop. mean (75% overlap):")',
      'paste("safe at 0.90 (needs ", "" >= "66%)")',
      'paste("Exposed 20% subgroup:")',
      'paste("inverts (needs ", "" >= "85%)")',
      'paste("90% ray")',
      'paste("95% ray")',
      'paste("99% ray")'
    ),
    stringsAsFactors = FALSE
  )
  ldr_pop <- data.frame(
    panel = factor(pan_a, levels = pan_lvls),
    x = 3.75, y = 17.4,
    xend = 3.09, yend = 12.75
  )

  ## Panel B: Multi-standard tail loss across M in {1, 2, 4, 8}
  has_ms <- !is.null(multi_std_df) && nrow(multi_std_df) > 0L
  if (has_ms) {
    ms_sub <- multi_std_df |>
      dplyr::filter(
        .data$alpha %in% c(0.95, 0.99),
        .data$rho_z %in% c(0, 0.5)
      ) |>
      dplyr::mutate(
        x_val = as.numeric(.data$m_standards),
        y_val = 100 * .data$es,
        series_key = sprintf("ms_%.0f_%.0f", 100 * .data$alpha, 100 * .data$rho_z),
        panel = factor(pan_b, levels = pan_lvls)
      )
    lines_df <- dplyr::bind_rows(
      dplyr::select(rays, "panel", "x_val", "y_val", "series_key"),
      dplyr::select(ms_sub, "panel", "x_val", "y_val", "series_key")
    )
    pts_all <- dplyr::bind_rows(
      pts_a,
      dplyr::select(ms_sub, "panel", "x_val", "y_val", "series_key")
    )
    txt_b_parsed <- data.frame(
      panel = factor(rep(pan_b, 5L), levels = pan_lvls),
      x = c(4.60, 4.35, 5.75, 4.35, 2.35),
      y = c(34.7, 21.0, 15.8, 6.0, 27.4),
      hjust = c(0.5, 0, 0.5, 0, 0),
      colour = c(
        okabe_ito[["ink"]], okabe_ito[["ink"]],
        okabe_ito[["purple"]], okabe_ito[["green"]],
        okabe_ito[["slate"]]
      ),
      label = c(
        'paste("99% tail, ", rho[italic(Z)] == "0.50 (0% relief)")',
        'paste("99% tail, ", rho[italic(Z)] == "0 (-68%)")',
        'paste("95% tail, ", rho[italic(Z)] == "0.50 (0% to ", italic(M) == 4, ")")',
        'paste("95% tail, ", rho[italic(Z)] == "0 (-51%)")',
        'paste("Document count ", italic(M) != " domain diversity")'
      ),
      stringsAsFactors = FALSE
    )
    blank_df <- data.frame(
      panel = factor(c(pan_a, pan_a, pan_b, pan_b), levels = pan_lvls),
      x_val = c(0, 6.0, 0.8, 8.35),
      y_val = c(0, 54.5, 0, 37.5)
    )
  } else {
    lines_df <- dplyr::select(rays, "panel", "x_val", "y_val", "series_key")
    pts_all <- pts_a
    txt_b_parsed <- NULL
    blank_df <- data.frame(
      panel = factor(c(pan_a, pan_a), levels = pan_lvls),
      x_val = c(0, 6.0),
      y_val = c(0, 54.5)
    )
  }

  all_keys <- c(
    "ray_90", "ray_95", "ray_99",
    "pt_std", "pt_pop", "pt_sub",
    "ms_99_50", "ms_99_0", "ms_95_50", "ms_95_0"
  )
  lines_df$series_key <- factor(lines_df$series_key, levels = all_keys)
  pts_all$series_key <- factor(pts_all$series_key, levels = all_keys)

  pal <- c(
    ray_90 = okabe_ito[["amber"]],
    ray_95 = okabe_ito[["purple"]],
    ray_99 = okabe_ito[["ink"]],
    pt_std = okabe_ito[["ink"]],
    pt_pop = okabe_ito[["green"]],
    pt_sub = okabe_ito[["purple"]],
    ms_99_50 = okabe_ito[["ink"]],
    ms_99_0 = okabe_ito[["ink"]],
    ms_95_50 = okabe_ito[["purple"]],
    ms_95_0 = okabe_ito[["green"]]
  )
  ltys <- c(
    ray_90 = "solid",
    ray_95 = "dashed",
    ray_99 = "dotdash",
    pt_std = "solid",
    pt_pop = "solid",
    pt_sub = "solid",
    ms_99_50 = "solid",
    ms_99_0 = "dashed",
    ms_95_50 = "solid",
    ms_95_0 = "dotdash"
  )
  shps <- c(
    ray_90 = 16,
    ray_95 = 16,
    ray_99 = 16,
    pt_std = 16,
    pt_pop = 16,
    pt_sub = 17,
    ms_99_50 = 15,
    ms_99_0 = 0,
    ms_95_50 = 17,
    ms_95_0 = 16
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_blank(
      data = blank_df,
      ggplot2::aes(x = .data$x_val, y = .data$y_val)
    ) +
    ggplot2::geom_polygon(
      data = wedge_df,
      ggplot2::aes(x = .data$x_val, y = .data$y_val),
      fill = okabe_ito[["purple"]], alpha = 0.09, colour = NA
    ) +
    ggplot2::geom_line(
      data = lines_df,
      ggplot2::aes(
        x = .data$x_val, y = .data$y_val,
        colour = .data$series_key, linetype = .data$series_key
      ),
      linewidth = 0.82
    ) +
    ggplot2::geom_segment(
      data = arr_sub,
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
      ),
      colour = okabe_ito[["purple"]], linewidth = 0.65,
      arrow = grid::arrow(length = grid::unit(4.2, "pt"), type = "closed")
    ) +
    ggplot2::geom_segment(
      data = ldr_pop,
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
      ),
      colour = okabe_ito[["green"]], linewidth = 0.42
    ) +
    ggplot2::geom_point(
      data = pts_all,
      ggplot2::aes(
        x = .data$x_val, y = .data$y_val,
        colour = .data$series_key, shape = .data$series_key
      ),
      size = 2.35, stroke = 0.78
    ) +
    ggplot2::geom_text(
      data = txt_a_parsed,
      ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
      ),
      colour = txt_a_parsed$colour,
      family = risk_analysis_font, size = 2.46, vjust = 0.5, parse = TRUE
    )

  if (!is.null(txt_b_parsed)) {
    p <- p +
      ggplot2::geom_text(
        data = txt_b_parsed,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
        ),
        colour = txt_b_parsed$colour,
        family = risk_analysis_font, size = 2.58, vjust = 0.5, parse = TRUE
      )
  }

  p +
    ggplot2::facet_wrap(
      ~panel, nrow = 1L, scales = "free",
      labeller = ggplot2::label_parsed
    ) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
    ggplot2::scale_linetype_manual(values = ltys, drop = FALSE) +
    ggplot2::scale_shape_manual(values = shps, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = function(lims) {
        if (max(lims, na.rm = TRUE) > 6.8) c(1, 2, 4, 8) else 0:6
      },
      expand = ggplot2::expansion(mult = c(0.02, 0.03))
    ) +
    ggplot2::scale_y_continuous(
      breaks = function(lims) {
        if (max(lims, na.rm = TRUE) > 42) seq(0, 50, by = 10) else seq(0, 35, by = 10)
      },
      expand = ggplot2::expansion(mult = c(0.01, 0.02))
    ) +
    ggplot2::labs(
      x = expression(
        "Routine safety gain, " * italic(m)[C] - italic(m)[H] *
          " (pp, Panel A)       |       Number of harmonized standards, " *
          italic(M) * " (Panel B)"
      ),
      y = "Percentage points / % of fleet failing"
    ) +
    theme_risk_analysis(base_size = 9.8) +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_text(
        family = risk_analysis_font,
        colour = okabe_ito[["ink"]],
        size = 9.0
      ),
      panel.spacing = grid::unit(15, "pt"),
      plot.margin = ggplot2::margin(6, 10, 6, 6)
    )
}

#' Figure 3: Optimal update rates and freeze walls at v = 100
#'
#' Replaces the extreme v = 0 (6.0 yr) plot in the main text with realistic
#' commercial waiting penalty `v = 100` (`mean` delay), highlighting route C's
#' freeze wall (`0.65 yr`), shading the `(0.65, 1.08)` yr intermediate-freeze
#' window where `C` is frozen while `H` remains active, and using direct serif
#' curve labels without a redundant top legend.
#'
#' @return A `ggplot` object.
build_freeze_v100_figure <- function() {
  p80 <- scenario("B", "mean")
  p40 <- scenario("B", "mean")
  p40$omega_h <- 0.40

  fw_c <- freeze_wait(p80, "C")
  fw_h80 <- freeze_wait(p80, "H")
  fw_h40 <- freeze_wait(p40, "H")

  w_grid <- sort(unique(c(
    seq(0, 2.8, by = 0.01),
    fw_c - 10^seq(-2, -9, by = -0.5), fw_c,
    fw_h80 - 10^seq(-2, -9, by = -0.5), fw_h80,
    fw_h40 - 10^seq(-2, -9, by = -0.5), fw_h40
  )))
  w_grid <- w_grid[w_grid >= 0 & w_grid <= 2.8]

  d <- dplyr::bind_rows(
    data.frame(
      W = w_grid, rate = update_policy(w_grid, p80, "C")$rate,
      series = "Bespoke C (omega = 0.80)", stringsAsFactors = FALSE
    ),
    data.frame(
      W = w_grid, rate = update_policy(w_grid, p80, "H")$rate,
      series = "Standard H (omega = 0.80)", stringsAsFactors = FALSE
    ),
    data.frame(
      W = w_grid, rate = update_policy(w_grid, p40, "H")$rate,
      series = "Standard H (omega = 0.40)", stringsAsFactors = FALSE
    )
  )
  lvls <- c(
    "Bespoke C (omega = 0.80)",
    "Standard H (omega = 0.80)",
    "Standard H (omega = 0.40)"
  )
  d$series <- factor(d$series, levels = lvls)

  pal <- c(
    "Bespoke C (omega = 0.80)" = okabe_ito[["vermilion"]],
    "Standard H (omega = 0.80)" = okabe_ito[["blue"]],
    "Standard H (omega = 0.40)" = okabe_ito[["green"]]
  )
  ltys <- c(
    "Bespoke C (omega = 0.80)" = "solid",
    "Standard H (omega = 0.80)" = "dashed",
    "Standard H (omega = 0.40)" = "dotdash"
  )

  win_poly <- data.frame(
    x = c(fw_c, fw_h80, fw_h80, fw_c),
    y = c(0, 0, 0.242, 0.242)
  )
  win_br <- data.frame(
    x = c(fw_c, fw_c, fw_h80),
    xend = c(fw_h80, fw_c, fw_h80),
    y = c(0.236, 0.236, 0.236),
    yend = c(0.236, 0.228, 0.228)
  )

  pts <- data.frame(
    x = c(fw_c, fw_h80, fw_h40),
    y = c(0, 0, 0),
    series = factor(lvls, levels = lvls),
    tx = c(fw_c + 0.035, fw_h80 + 0.04, fw_h40 - 0.04),
    ty = c(0.025, 0.025, 0.025),
    hjust = c(0, 0, 1),
    label = c(
      sprintf("C wall:\n%.2f yr", fw_c),
      sprintf("H wall:\n%.2f yr", fw_h80),
      sprintf("H (0.40):\n%.2f yr", fw_h40)
    ),
    stringsAsFactors = FALSE
  )

  direct_lbls <- data.frame(
    x = c(0.02, 0.96, 1.56),
    y = c(0.046, 0.098, 0.146),
    hjust = c(0, 0, 0),
    series = factor(lvls, levels = lvls),
    label = c(
      'paste("Bespoke ", italic(C), " (", omega[italic(C)] == "0.80)")',
      'paste("Standard ", italic(H), " (", omega[italic(H)] == "0.80)")',
      'paste("Standard ", italic(H), " (", omega[italic(H)] == "0.40)")'
    ),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = .data$W, y = .data$rate,
      colour = .data$series, linetype = .data$series
    )
  ) +
    ggplot2::geom_polygon(
      data = win_poly,
      ggplot2::aes(x = .data$x, y = .data$y),
      fill = okabe_ito[["vermilion"]], alpha = 0.075, colour = NA,
      inherit.aes = FALSE
    ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.35
    ) +
    ggplot2::geom_vline(
      xintercept = fw_c, colour = okabe_ito[["vermilion"]],
      linetype = "dotted", linewidth = 0.45
    ) +
    ggplot2::geom_vline(
      xintercept = fw_h80, colour = okabe_ito[["blue"]],
      linetype = "dotted", linewidth = 0.45
    ) +
    ggplot2::geom_segment(
      data = win_br,
      ggplot2::aes(
        x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend
      ),
      colour = okabe_ito[["ink"]], linewidth = 0.42, inherit.aes = FALSE
    ) +
    ggplot2::annotate(
      "text", x = 1.12, y = 0.233, hjust = 0,
      label = "Intermediate freeze (0.65-1.08 yr): C frozen, H active",
      colour = okabe_ito[["ink"]], family = risk_analysis_font, size = 2.72
    ) +
    ggplot2::geom_line(linewidth = 0.88) +
    ggplot2::geom_point(
      data = pts,
      ggplot2::aes(x = .data$x, y = .data$y, colour = .data$series),
      size = 2.5, show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = pts,
      ggplot2::aes(
        x = .data$tx, y = .data$ty, label = .data$label,
        colour = .data$series, hjust = .data$hjust
      ),
      family = risk_analysis_font, size = 2.70,
      lineheight = 1.06, show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = direct_lbls,
      ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$label,
        colour = .data$series, hjust = .data$hjust
      ),
      family = risk_analysis_font, size = 3.00, parse = TRUE,
      show.legend = FALSE, inherit.aes = FALSE
    ) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_linetype_manual(values = ltys) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 2.8, by = 0.4), limits = c(0, 2.86),
      expand = ggplot2::expansion(mult = c(0.01, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 0.25, by = 0.05), limits = c(-0.006, 0.255),
      labels = scales::label_number(accuracy = 0.01)
    ) +
    ggplot2::labs(
      x = expression("Queueing wait, " * italic(W)[q] * " (years, excluding service)"),
      y = "Optimal updates per system per year"
    ) +
    theme_risk_analysis(base_size = 10.0) +
    ggplot2::theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(6, 10, 6, 6)
    )
}

#' Figure 4: The Observability Trap — freeze-wall pinning and Reg. 2026/977 clock-stops
#'
#' Four-panel (`2 x 2`) synthesis pairing observed review-wait metrics (top row)
#' against hidden bespoke software patching erosion (`lambda_C^*`, bottom row)
#' using strictly non-route colours (`ink`, `slate`, `purple`, `green`, `amber`).
#' Left column (`A1`/`A2`) varies shared-queue clientele `N_d` under exemption
#' `omega_H: 0.80 -> 0.70`, fixing `N_d = 15, 16` regime glyph encoding (`Tracks
#' H wall` and `Unfreezes H` encoded as `C frozen / H-wall rebound`, never as
#' `Both active`). Right column (`B1`/`B2`) contrasts EU Implementing Regulation
#' (EU) 2026/977's 140-day active cap against off-clock manufacturer stops and
#' `2x` on-clock reviewer rework at `N_d = 12`.
#'
#' @param flagged_ctrl_df Data frame from `run_flagged_controls_experiment()`.
#' @param clockstop_df Optional data frame from
#'   `run_clockstop_and_subgroup_checks()$clockstop`.
#' @return A `ggplot` object.
build_exemption_regimes_figure <- function(flagged_ctrl_df,
                                           clockstop_df = NULL) {
  if (is.null(clockstop_df)) {
    ck_csv <- "results/tables/clockstop_semantics.csv"
    if (file.exists(ck_csv)) {
      clockstop_df <- utils::read.csv(ck_csv, stringsAsFactors = FALSE)
    } else if (exists("run_clockstop_and_subgroup_checks", mode = "function")) {
      clockstop_df <- run_clockstop_and_subgroup_checks()$clockstop
    }
  }

  p_a1 <- 'paste("A1. Exemption wait shift, ", Delta * italic(W)[q]^"*", " (days)")'
  p_b1 <- 'paste("B1. Reg. 2026/977 active wait, ", italic(W)[q]^"*", " (months)")'
  p_a2 <- 'paste("A2. Bespoke patching, ", lambda[italic(C)]^"*", " (yr"^-1, ", ", omega[italic(H)] == "0.70)")'
  p_b2 <- 'paste("B2. Bespoke patching, ", lambda[italic(C)]^"*", " (yr"^-1, ", ", italic(N)[italic(d)] == "12)")'
  pan_lvls <- c(p_a1, p_b1, p_a2, p_b2)
  reg_lvls <- c(
    "Both active",
    "Pinned / relief at C wall",
    "C frozen / H-wall rebound",
    "Both frozen"
  )

  d <- flagged_ctrl_df |>
    dplyr::filter(
      .data$lag == "mean",
      .data$control %in% c("reference", "all_three")
    ) |>
    dplyr::mutate(
      ctrl_label = factor(
        ifelse(
          .data$control == "reference",
          "Reference Scenario B",
          "All three equalized"
        ),
        levels = c(
          "Reference Scenario B",
          "All three equalized",
          "Reg. 2026/977 active / stop"
        )
      ),
      reg_shape = factor(
        dplyr::case_when(
          .data$pair_regime %in% c("Pinned at C wall", "Relief to C wall") ~
            "Pinned / relief at C wall",
          .data$pair_regime %in% c(
            "C frozen (rebound)", "Tracks H wall",
            "Unpins H wall (rebound)", "Unfreezes H"
          ) ~ "C frozen / H-wall rebound",
          .data$pair_regime == "Both frozen" ~ "Both frozen",
          TRUE ~ "Both active"
        ),
        levels = reg_lvls
      ),
      x_pos = .data$desk + ifelse(.data$control == "reference", -0.14, 0.14)
    )

  a1_df <- dplyr::transmute(
    d,
    panel = factor(p_a1, levels = pan_lvls),
    x_pos = .data$x_pos,
    y_val = .data$change_days,
    ctrl_label = .data$ctrl_label,
    reg_shape = .data$reg_shape
  )
  a2_df <- dplyr::transmute(
    d,
    panel = factor(p_a2, levels = pan_lvls),
    x_pos = as.numeric(.data$desk),
    y_val = .data$c_rate_70,
    ctrl_label = .data$ctrl_label,
    reg_shape = .data$reg_shape
  )

  has_ck <- !is.null(clockstop_df) && nrow(clockstop_df) > 0L
  if (has_ck) {
    spec_ord <- c(
      "active_cap_only",
      "offserver_stop_no_hold",
      "offserver_stop_with_hold",
      "onserver_rework_2x"
    )
    ck <- clockstop_df |>
      dplyr::filter(.data$spec %in% spec_ord) |>
      dplyr::mutate(
        x_pos = as.numeric(match(.data$spec, spec_ord)),
        ctrl_label = factor(
          ifelse(
            .data$spec == "onserver_rework_2x",
            "Reference Scenario B",
            "Reg. 2026/977 active / stop"
          ),
          levels = c(
            "Reference Scenario B",
            "All three equalized",
            "Reg. 2026/977 active / stop"
          )
        ),
        reg_shape = factor(
          ifelse(
            .data$frozen_c_80 & .data$frozen_h_80,
            "Both frozen",
            "Both active"
          ),
          levels = reg_lvls
        ),
        wait_mo = 12 * .data$wait_80
      )
    b1_df <- dplyr::transmute(
      ck,
      panel = factor(p_b1, levels = pan_lvls),
      x_pos = .data$x_pos,
      y_val = .data$wait_mo,
      ctrl_label = .data$ctrl_label,
      reg_shape = .data$reg_shape
    )
    b2_df <- dplyr::transmute(
      ck,
      panel = factor(p_b2, levels = pan_lvls),
      x_pos = .data$x_pos,
      y_val = .data$rate_c_80,
      ctrl_label = .data$ctrl_label,
      reg_shape = .data$reg_shape
    )
    stems_df <- dplyr::bind_rows(a1_df, b1_df, b2_df)
    pts_df <- dplyr::bind_rows(a1_df, b1_df, a2_df, b2_df)
  } else {
    stems_df <- a1_df
    pts_df <- dplyr::bind_rows(a1_df, a2_df)
  }

  pal <- c(
    "Reference Scenario B" = okabe_ito[["ink"]],
    "All three equalized" = okabe_ito[["purple"]],
    "Reg. 2026/977 active / stop" = okabe_ito[["green"]]
  )
  shps <- c(
    "Both active" = 16,
    "Pinned / relief at C wall" = 15,
    "C frozen / H-wall rebound" = 17,
    "Both frozen" = 4
  )

  x_min_a <- min(d$desk) - 0.5
  x_max_a <- max(max(d$desk) + 1.25, 17.25)
  y_lo_a1 <- min(-26, min(d$change_days, na.rm = TRUE) * 1.15)
  y_hi_a1 <- max(86, max(d$change_days, na.rm = TRUE) * 1.15)

  blank_rows <- list(
    data.frame(
      panel = factor(c(p_a1, p_a1, p_a2, p_a2), levels = pan_lvls),
      x_pos = c(x_min_a, x_max_a, x_min_a, x_max_a),
      y_val = c(y_lo_a1, y_hi_a1, -0.008, 0.205)
    )
  )
  if (has_ck) {
    blank_rows[[2L]] <- data.frame(
      panel = factor(c(p_b1, p_b1, p_b2, p_b2), levels = pan_lvls),
      x_pos = c(0.55, 4.55, 0.55, 4.55),
      y_val = c(0, 20.4, -0.008, 0.215)
    )
  }
  blank_df <- dplyr::bind_rows(blank_rows)

  ## Dynamic annotations guarded by available desks so subsets stay finite.
  ann_list <- list()
  ann_parsed_list <- list()
  seg_list <- list()
  if (14L %in% d$desk) {
    r14 <- d[d$desk == 14L & d$control == "reference", ]
    e14 <- d[d$desk == 14L & d$control == "all_three", ]
    if (nrow(r14) == 1L) {
      ann_list[[length(ann_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 12.85, y = r14$change_days + 13.0, hjust = 1,
        colour = okabe_ito[["ink"]],
        label = sprintf("Ref. rebound (%+.1f d)", r14$change_days),
        stringsAsFactors = FALSE
      )
      seg_list[[length(seg_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 12.92, y = r14$change_days + 11.0,
        xend = r14$x_pos - 0.10, yend = r14$change_days + 1.8,
        colour = okabe_ito[["ink"]], stringsAsFactors = FALSE
      )
    }
    if (nrow(e14) == 1L) {
      ann_list[[length(ann_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 13.60, y = -17.5, hjust = 0.5,
        colour = okabe_ito[["purple"]],
        label = "Pinned at C wall (0.0 d)",
        stringsAsFactors = FALSE
      )
      ann_parsed_list[[length(ann_parsed_list) + 1L]] <- data.frame(
        panel = factor(p_a2, levels = pan_lvls),
        x = 12.0, y = 0.160, hjust = 0.5,
        colour = okabe_ito[["purple"]],
        label = 'paste("0.0 d wait masks ", lambda[italic(C)]^"*" %->% 0)',
        stringsAsFactors = FALSE
      )
      seg_list[[length(seg_list) + 1L]] <- data.frame(
        panel = factor(p_a2, levels = pan_lvls),
        x = 12.45, y = 0.145,
        xend = 13.88, yend = 0.012,
        colour = okabe_ito[["purple"]], stringsAsFactors = FALSE
      )
    }
  }
  if (15L %in% d$desk) {
    r15 <- d[d$desk == 15L & d$control == "reference", ]
    e15 <- d[d$desk == 15L & d$control == "all_three", ]
    if (nrow(r15) == 1L) {
      ann_list[[length(ann_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 14.35, y = r15$change_days + 5.0, hjust = 1,
        colour = okabe_ito[["ink"]],
        label = sprintf("Tracks H wall (%+.1f d)", r15$change_days),
        stringsAsFactors = FALSE
      )
    }
    if (nrow(e15) == 1L) {
      ann_list[[length(ann_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 15.22, y = 60.5, hjust = 0,
        colour = okabe_ito[["purple"]],
        label = sprintf("Eq. rebound\n(%+.1f d)", e15$change_days),
        stringsAsFactors = FALSE
      )
      seg_list[[length(seg_list) + 1L]] <- data.frame(
        panel = factor(p_a1, levels = pan_lvls),
        x = 15.48, y = 50.5,
        xend = e15$x_pos + 0.04, yend = e15$change_days + 4.5,
        colour = okabe_ito[["purple"]], stringsAsFactors = FALSE
      )
    }
  }
  if (has_ck) {
    ann_list[[length(ann_list) + 1L]] <- data.frame(
      panel = factor(rep(p_b1, nrow(ck)), levels = pan_lvls),
      x = ck$x_pos,
      y = ck$wait_mo + 1.90,
      hjust = rep(0.5, nrow(ck)),
      colour = ifelse(
        ck$spec == "onserver_rework_2x",
        okabe_ito[["ink"]], okabe_ito[["green"]]
      ),
      label = sprintf("%.1f mo", ck$wait_mo),
      stringsAsFactors = FALSE
    )
    ann_list[[length(ann_list) + 1L]] <- data.frame(
      panel = factor(p_b1, levels = pan_lvls),
      x = 2.05, y = 12.6, hjust = 0.5,
      colour = okabe_ito[["amber"]],
      label = "Off-clock stops halve\nreported active wait",
      stringsAsFactors = FALSE
    )
    ann_list[[length(ann_list) + 1L]] <- data.frame(
      panel = factor(rep(p_b2, nrow(ck)), levels = pan_lvls),
      x = ck$x_pos,
      y = ck$rate_c_80 + 0.024,
      hjust = rep(0.5, nrow(ck)),
      colour = ifelse(
        ck$spec == "onserver_rework_2x",
        okabe_ito[["ink"]], okabe_ito[["green"]]
      ),
      label = sprintf("%.2f", ck$rate_c_80),
      stringsAsFactors = FALSE
    )
    ann_list[[length(ann_list) + 1L]] <- data.frame(
      panel = factor(p_b2, levels = pan_lvls),
      x = 3.15, y = 0.178, hjust = 0.5,
      colour = okabe_ito[["amber"]],
      label = "...while bespoke patching\nalso drops 51% (0.14 to 0.07)",
      stringsAsFactors = FALSE
    )
  }

  ann_df <- if (length(ann_list) > 0L) dplyr::bind_rows(ann_list) else NULL
  ann_parsed_df <- if (length(ann_parsed_list) > 0L) {
    dplyr::bind_rows(ann_parsed_list)
  } else {
    NULL
  }
  seg_df <- if (length(seg_list) > 0L) dplyr::bind_rows(seg_list) else NULL

  p <- ggplot2::ggplot() +
    ggplot2::geom_blank(
      data = blank_df,
      ggplot2::aes(x = .data$x_pos, y = .data$y_val)
    ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.40
    ) +
    ggplot2::geom_segment(
      data = stems_df,
      ggplot2::aes(
        x = .data$x_pos, xend = .data$x_pos,
        y = 0, yend = .data$y_val, colour = .data$ctrl_label
      ),
      linewidth = 0.78, show.legend = FALSE
    ) +
    ggplot2::geom_line(
      data = a2_df,
      ggplot2::aes(
        x = .data$x_pos, y = .data$y_val,
        colour = .data$ctrl_label, linetype = .data$ctrl_label
      ),
      linewidth = 0.80, show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = pts_df,
      ggplot2::aes(
        x = .data$x_pos, y = .data$y_val,
        colour = .data$ctrl_label, shape = .data$reg_shape
      ),
      size = 2.40, stroke = 0.78
    )

  if (!is.null(seg_df) && nrow(seg_df) > 0L) {
    p <- p +
      ggplot2::geom_segment(
        data = seg_df,
        ggplot2::aes(
          x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
        ),
        colour = seg_df$colour, linewidth = 0.40,
        arrow = grid::arrow(length = grid::unit(3.2, "pt"), type = "closed"),
        show.legend = FALSE
      )
  }
  if (!is.null(ann_df) && nrow(ann_df) > 0L) {
    p <- p +
      ggplot2::geom_text(
        data = ann_df,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
        ),
        colour = ann_df$colour,
        family = risk_analysis_font, size = 2.45, lineheight = 1.02,
        show.legend = FALSE
      )
  }
  if (!is.null(ann_parsed_df) && nrow(ann_parsed_df) > 0L) {
    p <- p +
      ggplot2::geom_text(
        data = ann_parsed_df,
        ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
        ),
        colour = ann_parsed_df$colour,
        family = risk_analysis_font, size = 2.45, parse = TRUE,
        show.legend = FALSE
      )
  }

  p +
    ggplot2::facet_wrap(
      ~panel, nrow = 2L, scales = "free",
      labeller = ggplot2::label_parsed
    ) +
    ggplot2::scale_colour_manual(values = pal, drop = TRUE) +
    ggplot2::scale_linetype_manual(
      values = c(
        "Reference Scenario B" = "solid",
        "All three equalized" = "dashed",
        "Reg. 2026/977 active / stop" = "solid"
      ),
      guide = "none"
    ) +
    ggplot2::scale_shape_manual(values = shps, drop = TRUE) +
    ggplot2::scale_x_continuous(
      breaks = function(lims) {
        if (max(lims, na.rm = TRUE) <= 5.2) {
          1:4
        } else {
          sort(unique(d$desk))
        }
      },
      labels = function(brks) {
        if (length(brks) == 4L && all(brks %in% 1:4)) {
          c("Active\n140d cap", "+ Off-clock\nstop", "+ Stop &\nhold cost", "2x on-clock\nrework")
        } else {
          as.character(brks)
        }
      },
      expand = ggplot2::expansion(mult = c(0.02, 0.03))
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.04))
    ) +
    ggplot2::labs(
      x = expression(
        "Clientele at shared desk, " * italic(N)[italic(d)] *
          " (Col. A)       |       EU Reg. 2026/977 clock specification, " *
          italic(N)[italic(d)] == 12 * " (Col. B)"
      ),
      y = "Observed wait metric (top) / Bespoke patching rate (bottom)"
    ) +
    theme_risk_analysis(base_size = 9.5) +
    ggplot2::theme(
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = grid::unit(1, "pt"),
      legend.key.width = grid::unit(1.15, "lines"),
      legend.text = ggplot2::element_text(
        colour = okabe_ito[["ink"]], size = 8.45
      ),
      strip.text = ggplot2::element_text(
        family = risk_analysis_font,
        colour = okabe_ito[["ink"]],
        size = 8.75
      ),
      axis.text.x = ggplot2::element_text(
        colour = okabe_ito[["slate"]], size = 8.0, lineheight = 0.96
      ),
      panel.spacing.x = grid::unit(14, "pt"),
      panel.spacing.y = grid::unit(10, "pt"),
      plot.margin = ggplot2::margin(6, 10, 6, 6)
    )
}

#' Figure 5: Capacity-shock CVaR_0.95 decomposition by routing regime
#'
#' Two-panel side-by-side comparison decomposing congestion-induced `CVaR_0.95`
#' shift (vs. frictionless `W_q = 0`) into adoption-herding and
#' maintenance-staleness components across arrival rates in queue-bypass
#' Scenario A (contested desk with collapsed pre-saturated reference line) and
#' shared-queue MDR Scenario B, annotated with freeze-wall transitions and
#' headline surge brackets.
#'
#' @param shocks_df Data frame from `run_coupling_shock_experiment()`.
#' @return A `ggplot` object.
build_coupling_figure <- function(shocks_df) {
  panel_levels <- c(
    "Queue-bypass (Scenario A)",
    "Shared queue (Scenario B, MDR)"
  )
  base_d <- shocks_df |>
    dplyr::filter(
      .data$shock_type == "arrival_sweep",
      .data$status == "unique"
    )

  d <- base_d |>
    dplyr::filter(.data$setting %in% c("A_contested", "B_shared_mdr")) |>
    dplyr::mutate(
      setting_label = factor(
        c(
          A_contested = panel_levels[1L],
          B_shared_mdr = panel_levels[2L]
        )[.data$setting],
        levels = panel_levels
      )
    )

  presat_d <- base_d |>
    dplyr::filter(.data$setting == "A_presaturated") |>
    dplyr::transmute(
      renewal = .data$renewal,
      delta_pp = .data$dcvar95_total_pp,
      setting_label = factor(panel_levels[1L], levels = panel_levels)
    )

  long_d <- tidyr::pivot_longer(
    d,
    cols = c("dcvar95_total_pp", "dcvar95_herding_pp", "dcvar95_staleness_pp"),
    names_to = "component",
    values_to = "delta_pp"
  ) |>
    dplyr::mutate(
      component = factor(
        c(
          dcvar95_total_pp = "Total shift vs. W = 0",
          dcvar95_herding_pp = "Adoption herding (s*)",
          dcvar95_staleness_pp = "Maintenance staleness"
        )[.data$component],
        levels = c(
          "Total shift vs. W = 0",
          "Adoption herding (s*)",
          "Maintenance staleness"
        )
      )
    )

  pal <- c(
    "Total shift vs. W = 0" = okabe_ito[["ink"]],
    "Adoption herding (s*)" = okabe_ito[["blue"]],
    "Maintenance staleness" = okabe_ito[["vermilion"]]
  )
  ltys <- c(
    "Total shift vs. W = 0" = "solid",
    "Adoption herding (s*)" = "dashed",
    "Maintenance staleness" = "dotdash"
  )
  shps <- c(
    "Total shift vs. W = 0" = 16,
    "Adoption herding (s*)" = 17,
    "Maintenance staleness" = 15
  )
  comp_labs <- c(
    "Total shift vs. W = 0" = expression("Total shift vs. " * italic(W)[q] == 0),
    "Adoption herding (s*)" = expression("Adoption herding (" * italic(s)^"*" * ")"),
    "Maintenance staleness" = "Maintenance staleness"
  )

  ## Freeze-wall regime guides (vermilion = C freezes; blue = H freezes).
  ## Split Panel B's C-freeze guide around the surge label so no line crosses text.
  v_c <- data.frame(
    setting_label = factor(
      c(panel_levels[1L], panel_levels[2L], panel_levels[2L]),
      levels = panel_levels
    ),
    x = c(0.15, 0.20, 0.20),
    xend = c(0.15, 0.20, 0.20),
    y = c(-1.80, -1.80, 5.45),
    yend = c(6.30, 4.05, 7.80)
  )
  v_h <- data.frame(
    setting_label = factor(c(panel_levels[2L], panel_levels[2L]), levels = panel_levels),
    x = c(0.25, 0.25),
    xend = c(0.25, 0.25),
    y = c(-1.80, 5.45),
    yend = c(4.05, 7.80)
  )

  ## Self-contained Proposition 3 surge summaries (CVaR_0.95, s*, and Mean shifts).
  surge_summary <- function(st, r0, r1, def_txt) {
    s0 <- d[d$setting == st & abs(d$renewal - r0) < 1e-9, ]
    s1 <- d[d$setting == st & abs(d$renewal - r1) < 1e-9, ]
    if (nrow(s0) == 1L && nrow(s1) == 1L) {
      sprintf(
        "Surge (%.2f to %.2f): %+.1f pp\ns* %+.1f pp | Mean %+.1f pp",
        r0, r1,
        100 * (s1$cvar95 - s0$cvar95),
        100 * (s1$share - s0$share),
        100 * (s1$mean_loss - s0$mean_loss)
      )
    } else {
      def_txt
    }
  }

  br_h <- data.frame(
    setting_label = factor(panel_levels, levels = panel_levels),
    x = c(0.15, 0.15),
    xend = c(0.30, 0.25),
    y = c(6.48, 4.05),
    yend = c(6.48, 4.05)
  )
  br_t <- data.frame(
    setting_label = factor(
      c(panel_levels[1L], panel_levels[1L], panel_levels[2L], panel_levels[2L]),
      levels = panel_levels
    ),
    x = c(0.15, 0.30, 0.15, 0.25),
    xend = c(0.15, 0.30, 0.15, 0.25),
    y = c(6.48, 6.48, 4.05, 4.05),
    yend = c(6.30, 6.30, 3.87, 3.87)
  )
  br_lbl <- data.frame(
    setting_label = factor(panel_levels, levels = panel_levels),
    x = c(0.225, 0.200),
    y = c(7.14, 4.74),
    label = c(
      surge_summary(
        "A_contested", 0.15, 0.30,
        "Surge (0.15 to 0.30): +2.7 pp\ns* +24.0 pp | Mean -1.5 pp"
      ),
      surge_summary(
        "B_shared_mdr", 0.15, 0.25,
        "Surge (0.15 to 0.25): +1.2 pp\ns* -5.6 pp | Mean +2.4 pp"
      )
    ),
    stringsAsFactors = FALSE
  )

  presat_lbl <- data.frame(
    setting_label = factor(panel_levels[1L], levels = panel_levels),
    x = 0.232, y = -0.55,
    label = "Pre-saturated desk (< +0.4 pp)",
    stringsAsFactors = FALSE
  )
  lbl_c <- data.frame(
    setting_label = factor(panel_levels, levels = panel_levels),
    x = c(0.155, 0.194),
    y = c(-1.28, 6.35),
    hjust = c(0, 1),
    label = c("C freezes", "C freezes"),
    stringsAsFactors = FALSE
  )
  lbl_h <- data.frame(
    setting_label = factor(panel_levels[2L], levels = panel_levels),
    x = 0.255, y = 6.35, hjust = 0,
    label = "H freezes\n(both frozen)",
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(
    long_d,
    ggplot2::aes(
      x = .data$renewal, y = .data$delta_pp,
      colour = .data$component, linetype = .data$component,
      shape = .data$component
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = okabe_ito[["slate"]], linewidth = 0.35
    ) +
    ggplot2::geom_segment(
      data = v_c,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = okabe_ito[["vermilion"]], linetype = "dotted",
      linewidth = 0.45, inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = v_h,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = okabe_ito[["blue"]], linetype = "dotted",
      linewidth = 0.45, inherit.aes = FALSE
    ) +
    ggplot2::geom_line(
      data = presat_d,
      ggplot2::aes(x = .data$renewal, y = .data$delta_pp),
      colour = okabe_ito[["slate"]], linetype = "longdash",
      linewidth = 0.65, inherit.aes = FALSE
    ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(size = 2.05) +
    ggplot2::geom_segment(
      data = br_h,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = okabe_ito[["ink"]], linewidth = 0.45, inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = br_t,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = okabe_ito[["ink"]], linewidth = 0.45, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = br_lbl,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      colour = okabe_ito[["ink"]], family = risk_analysis_font,
      size = 2.62, lineheight = 1.04, vjust = 0.5, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = presat_lbl,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      colour = okabe_ito[["slate"]], family = risk_analysis_font,
      size = 2.70, vjust = 0.5, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = lbl_c,
      ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
      ),
      colour = okabe_ito[["vermilion"]], family = risk_analysis_font,
      size = 2.72, vjust = 0.5, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = lbl_h,
      ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust
      ),
      colour = okabe_ito[["blue"]], family = risk_analysis_font,
      size = 2.72, vjust = 0.5, lineheight = 1.06, inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~setting_label, nrow = 1L) +
    ggplot2::scale_colour_manual(values = pal, labels = comp_labs) +
    ggplot2::scale_linetype_manual(values = ltys, labels = comp_labs) +
    ggplot2::scale_shape_manual(values = shps, labels = comp_labs) +
    ggplot2::scale_x_continuous(
      breaks = seq(0.10, 0.30, by = 0.05),
      limits = c(0.095, 0.313),
      expand = ggplot2::expansion(mult = c(0.01, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 6, by = 2),
      limits = c(-1.80, 7.85),
      expand = ggplot2::expansion(mult = c(0.01, 0.01))
    ) +
    ggplot2::labs(
      x = expression("Initial/renewal arrival rate per system (yr"^-1 * ")"),
      y = expression("Change in " * CVaR[0.95] * " vs. " * italic(W)[q] == 0 * " (pp)")
    ) +
    theme_risk_analysis(base_size = 10.0) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        family = risk_analysis_font,
        colour = okabe_ito[["ink"]],
        size = 9.4
      ),
      legend.key.width = grid::unit(1.65, "lines"),
      legend.text = ggplot2::element_text(
        colour = okabe_ito[["ink"]], size = 9.0
      ),
      axis.text = ggplot2::element_text(
        colour = okabe_ito[["slate"]], size = 8.6
      ),
      panel.spacing = grid::unit(16, "pt"),
      plot.margin = ggplot2::margin(6, 10, 6, 6)
    )
}

#' Generate standalone LaTeX TikZ source for Figure 1 (Main) and Figure S0 (SI)
#'
#' In `"minimal"` and `"balanced"` (active main-text Figure 1), implements a
#' left-to-right signed causal-loop and routing-bifurcation diagram using self-
#' contained plain English. In `"detailed"` (detailed operator map), implements a
#' structurally distinct three-column mathematical operator and Section S1
#' proof-dependency map (`mathptmx` serif typography, WCAG 2.1 AA+ darkened
#' Okabe-Ito colours on pure `#FFFFFF` white).
#'
#' @param detail Character scalar in `c("balanced", "minimal", "detailed")`.
#' @return Character vector of LaTeX lines.
architecture_tikz_lines <- function(detail = c("balanced", "minimal",
                                               "detailed")) {
  detail <- match.arg(detail)
  is_detailed <- identical(detail, "detailed")
  show_policy <- identical(detail, "balanced")
  show_footer <- identical(detail, "balanced")

  header <- c(
    "\\documentclass[11pt,border=2pt]{standalone}",
    "\\usepackage[T1]{fontenc}",
    "\\usepackage{mathptmx,amsmath,amssymb}",
    "\\usepackage{xcolor}",
    "\\usepackage{tikz}",
    "\\usetikzlibrary{arrows.meta,positioning,calc,fit,backgrounds,decorations.pathreplacing}",
    "\\definecolor{oiink}{HTML}{1A252F}",
    "\\definecolor{oislate}{HTML}{4A5A67}",
    "\\definecolor{oigrid}{HTML}{E2E6EA}",
    "\\definecolor{oiblue}{HTML}{0072B2}",
    "\\definecolor{oiverm}{HTML}{B34400}",
    "\\definecolor{oigreen}{HTML}{006B4E}",
    "\\definecolor{oipurple}{HTML}{8C3B69}",
    "\\begin{document}",
    "\\begin{tikzpicture}[",
    "  >=Stealth,",
    "  every node/.style={font=\\footnotesize, text=oiink, inner sep=4pt},",
    "  box/.style={",
    "    rectangle, rounded corners=2.5pt, draw=#1, line width=0.95pt,",
    "    fill=white, align=center, inner xsep=5pt, inner ysep=6pt",
    "  },",
    "  pill/.style={",
    "    rectangle, rounded corners=8pt, draw=oigreen, line width=0.8pt,",
    "    fill=white, align=center, font=\\footnotesize, text=oiink,",
    "    inner xsep=6pt, inner ysep=3.5pt",
    "  },",
    "  anchorcard/.style={",
    "    rectangle, rounded corners=2.5pt, draw=oislate, line width=0.65pt,",
    "    fill=white, align=center, font=\\footnotesize, text=oiink,",
    "    inner xsep=4pt, inner ysep=4.5pt",
    "  },",
    "  lbl/.style={font=\\footnotesize, inner sep=2pt, align=center}",
    "]"
  )

  core <- if (is_detailed) {
    c(
      "  % Three-column mathematical operator & proof-dependency map (detailed operator map)",
      "  \\tikzset{",
      "    mcard/.style={",
      "      rectangle, rounded corners=1.2pt, draw=#1, line width=0.95pt,",
      "      fill=white, inner xsep=5.5pt, inner ysep=5.5pt, text=oiink",
      "    },",
      "    colhdr/.style={font=\\small\\bfseries, align=center, inner sep=2pt},",
      "    arlbl/.style={font=\\footnotesize, text=oiink, inner sep=1.5pt, align=center}",
      "  }",
      "",
      "  % Column banner headers & rules",
      "  \\node[colhdr, text=oislate] at (2.57, 11.92) {I.\\ Exogenous Primitives (R1--R4)};",
      "  \\draw[line width=1.15pt, draw=oislate] (0.00, 11.52) -- (5.14, 11.52);",
      "  \\node[colhdr, text=oiink] at (9.32, 11.92) {II.\\ Analytical Operators \\& Fixed Point};",
      "  \\draw[line width=1.15pt, draw=oiink] (6.20, 11.52) -- (12.44, 11.52);",
      "  \\node[colhdr, text=oipurple] at (17.03, 11.92) {III.\\ Section S1 Lemmas \\& Propositions};",
      "  \\draw[line width=1.15pt, draw=oipurple] (13.81, 11.52) -- (20.25, 11.52);",
      "",
      "  % Column II: Analytical Operators & Coupled Fixed-Point System (relative vertical spacing)",
      "  \\node[mcard=oiverm, text width=5.85cm, minimum height=2.36cm, anchor=north] (Op1) at (9.32, 11.12) {",
      "    {\\color{oiverm}\\bfseries 1.\\ Renewal \\& Freeze Envelope}\\hfill{\\color{oislate}\\bfseries [Eq.\\ 4]}\\\\[1.5pt]",
      "    {\\color{oiverm}\\rule{5.85cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    $J_j^*(W_q) = \\min_{T_j > 0} J_j(T_j; W_q)$,\\; $\\lambda_j^* = \\delta / x_j^*$\\\\[2pt]",
      "    $\\mathrm{Gamma}(2,1)$ FOC:\\; $g(x_j^*) = r_j(W_q)$\\\\[2pt]",
      "    Lambert-$W_0$ freeze wall:\\; $W_q^{\\mathrm{freeze},j}$",
      "  };",
      "",
      "  \\node[mcard=oislate, text width=5.85cm, minimum height=2.36cm, below=0.86cm of Op1] (Op2) {",
      "    {\\color{oiink}\\bfseries 2.\\ Multi-Class Queue Kernel}\\hfill{\\color{oislate}\\bfseries [Eqs.\\ 2--3]}\\\\[1.5pt]",
      "    {\\color{oislate}\\rule{5.85cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Traffic $\\Lambda_j(s, W_q) = \\eta_j\\Lambda_0 + N_d\\omega_j\\lambda_j^*(W_q)$\\\\[2pt]",
      "    Wait map $\\Lambda_j(s, W_q) \\mapsto W_q = M_2\\,\\Psi_c(\\rho_{\\mathrm{NB}})$\\\\[2pt]",
      "    Erlang-C factor $Q(c,a) = a(c-a)/C(c,a)$",
      "  };",
      "",
      "  \\node[mcard=oiblue, text width=5.85cm, minimum height=2.36cm, below=0.86cm of Op2] (Op3) {",
      "    {\\color{oiblue}\\bfseries 3.\\ Equilibrium Fixed Point (R4)}\\hfill{\\color{oislate}\\bfseries [Eq.\\ 5]}\\\\[1.5pt]",
      "    {\\color{oiblue}\\rule{5.85cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Share $s(W_q) = F_\\xi\\!\\big(V_C(W_q) - V_H(W_q)\\big)$\\\\[2pt]",
      "    Scalar root {\\boldmath$\\Phi(W_q^*) = W_q^*$} ($\\rho_\\infty < 1$)\\\\[2pt]",
      "    Steady-state vector $(W_q^*, s^*, \\bar{p}_H^*, \\bar{p}_C^*)$",
      "  };",
      "",
      "  \\node[mcard=oiink, text width=5.85cm, minimum height=2.36cm, below=0.82cm of Op3] (Op4) {",
      "    {\\color{oiink}\\bfseries 4.\\ Asymptotic Tail-Loss Map}\\hfill{\\color{oislate}\\bfseries [Eq.\\ 1]}\\\\[1.5pt]",
      "    {\\color{oiink}\\rule{5.85cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Binomial mixture $L_N / N \\xrightarrow{d} \\tilde{L}(s^*)$ ($N \\to \\infty$)\\\\[2pt]",
      "    $\\mathrm{CVaR}_\\alpha(\\tilde{L}(s^*)) = (1 - b)\\mu_0(s^*) + b\\,\\mu_1(s^*)$\\\\[2pt]",
      "    Evaluated at equilibrium $(s^*, \\bar{p}_H^*, \\bar{p}_C^*)$",
      "  };",
      "",
      "  % Column I: Exogenous Primitives & Standing Assumptions R1--R4",
      "  \\node[mcard=oislate, text width=4.75cm, minimum height=2.85cm] (P_L2)",
      "    at ($(2.57, 0 |- Op1.center)!0.5!(2.57, 0 |- Op2.center)$) {",
      "    {\\color{oiink}\\bfseries Queue \\& Drift}\\hfill{\\color{oislate}\\bfseries [R1--R2]}\\\\[1.5pt]",
      "    {\\color{oislate}\\rule{4.75cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    {\\color{oislate}\\textit{Layer 2:}} $M/H_2/c$ desk ($N_d, \\Lambda_0,$\\\\[1.5pt]",
      "    $b_H \\le b_C,\\, C_S^2 \\ge 1$); routing $(\\eta_j, \\omega_j)$\\\\[2pt]",
      "    Drift $\\delta > 0$; costs $(K_j, v, \\sigma, a_{j,0})$\\\\[2pt]",
      "    $D_C = D$,\\; $D_H = \\sigma D(1 - q\\phi_0)$",
      "  };",
      "",
      "  \\node[mcard=oislate, text width=4.75cm, minimum height=2.36cm] (P_L3)",
      "    at (2.57, 0 |- Op3.center) {",
      "    {\\color{oiink}\\bfseries Heterogeneity}\\hfill{\\color{oislate}\\bfseries [R3--R4]}\\\\[1.5pt]",
      "    {\\color{oislate}\\rule{4.75cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    {\\color{oislate}\\textit{Layer 3:}} draw $\\xi_i \\sim F_\\xi \\in C^1(\\mathbb{R})$\\\\[2pt]",
      "    Bounded $f_\\xi = F_\\xi'$; entry $(\\kappa_0, \\psi)$\\\\[2pt]",
      "    Asymptotic desk load $\\rho_\\infty < 1$",
      "  };",
      "",
      "  \\node[mcard=oislate, text width=4.75cm, minimum height=2.36cm] (P_L1)",
      "    at (2.57, 0 |- Op4.center) {",
      "    {\\color{oiink}\\bfseries Shock \\& Fleet}\\hfill{\\color{oislate}\\bfseries [R1]}\\\\[1.5pt]",
      "    {\\color{oislate}\\rule{4.75cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    {\\color{oislate}\\textit{Layer 1:}} $N$ systems, $Z \\sim \\mathrm{Bern}(q)$\\\\[2pt]",
      "    Jumps $(d_H, d_C)$; means $(m_H, m_C)$\\\\[2pt]",
      "    Tail $\\alpha$;\\; $b = \\min\\!\\big(1,\\, q/(1-\\alpha)\\big)$",
      "  };",
      "",
      "  % Column III: Section S1 Lemmas & Propositions Proven (row-aligned with Column II)",
      "  \\node[mcard=oiverm, text width=6.05cm, minimum height=2.36cm] (Th1)",
      "    at (17.03, 0 |- Op1.center) {",
      "    {\\color{oiverm}\\bfseries Lemma 1 \\& Proposition 2}\\hfill{\\color{oislate}\\bfseries [Freezes]}\\\\[1.5pt]",
      "    {\\color{oiverm}\\rule{6.05cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    $C^1$ Faustmann envelope \\& finite freeze walls\\\\[2pt]",
      "    $C$-wall pinning $W_C^\\dagger - W_q^* = \\Theta(x_C^* e^{-x_C^*})$\\\\[2pt]",
      "    Local filing rebound elasticity $\\varepsilon_{x_H,\\omega_H}(W_q)$",
      "  };",
      "",
      "  \\node[mcard=oiblue, text width=6.05cm, minimum height=2.36cm] (Th2)",
      "    at (17.03, 0 |- Op2.center) {",
      "    {\\color{oiblue}\\bfseries Lemmas 2--3 \\& Proposition 3}\\hfill{\\color{oislate}\\bfseries [Coupling]}\\\\[1.5pt]",
      "    {\\color{oiblue}\\rule{6.05cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Monotonicity $Q(c+1,a) > Q(c,a)$ \\& root $W_q^*$\\\\[2pt]",
      "    Scen.\\ A bypass herding:\\; $\\partial s^*/\\partial\\Lambda_0 > 0$\\\\[2pt]",
      "    Scen.\\ B shared staleness:\\; $\\partial\\bar{p}_j^*/\\partial\\Lambda_0 \\ge 0$",
      "  };",
      "",
      "  \\node[mcard=oipurple, text width=6.05cm, minimum height=2.36cm] (Th3)",
      "    at (17.03, 0 |- Op3.center) {",
      "    {\\color{oipurple}\\bfseries Proposition 1}\\hfill{\\color{oislate}\\bfseries [Mean--Tail Inversion]}\\\\[1.5pt]",
      "    {\\color{oipurple}\\rule{6.05cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Finite-$N$ SLLN \\& quantile convergence\\\\[2pt]",
      "    $\\mathbb{E}[L]\\!\\downarrow$ yet $\\mathrm{CVaR}_\\alpha\\!\\uparrow$ iff excess co-failure:\\\\[2pt]",
      "    $d_H - d_C > (m_C - m_H)/(b - q)$",
      "  };",
      "",
      "  \\node[mcard=oigreen, text width=6.05cm, minimum height=2.36cm] (Th4)",
      "    at (17.03, 0 |- Op4.center) {",
      "    {\\color{oigreen}\\bfseries Propositions S1 \\& S2}\\hfill{\\color{oislate}\\bfseries [Normative]}\\\\[1.5pt]",
      "    {\\color{oigreen}\\rule{6.05cm}{0.4pt}}\\\\[3pt]",
      "    \\raggedright",
      "    Planner objective $\\mathcal{R}_\\theta(s) + \\Delta c \\cdot s$ ($\\theta \\in [0,1]$)\\\\[2pt]",
      "    Interior optimum $s^{\\mathrm{opt}} \\in (0,1)$ via $W_q^*(s)$\\\\[2pt]",
      "    Hazard screening feedback $q'(s^*\\omega_H) < 0$",
      "  };",
      "",
      "  % Column I -> Column II exogenous parameter arrows",
      "  \\draw[->, line width=0.9pt, draw=oislate, rounded corners=2pt]",
      "    (P_L2.east) -- ++(0.50, 0) |- (Op1.west);",
      "  \\draw[->, line width=0.9pt, draw=oislate, rounded corners=2pt]",
      "    (P_L2.east) -- ++(0.50, 0) |- (Op2.west);",
      "  \\draw[->, line width=0.9pt, draw=oislate] (P_L3.east) -- (Op3.west);",
      "  \\draw[->, line width=0.9pt, draw=oislate] (P_L1.east) -- (Op4.west);",
      "",
      "  % Column II internal operator coupling & fixed-point chain",
      "  \\draw[->, line width=0.9pt, draw=oiverm]",
      "    ([xshift=-1.05cm]Op1.south) -- ([xshift=-1.05cm]Op2.north)",
      "    node[midway, left=4pt, arlbl, text=oiverm] {$\\lambda_j^*(W_q)$};",
      "  \\draw[->, line width=0.9pt, draw=oislate]",
      "    ([xshift=1.05cm]Op2.north) -- ([xshift=1.05cm]Op1.south)",
      "    node[midway, right=4pt, arlbl, text=oislate] {$W_q$};",
      "  \\draw[->, line width=0.9pt, draw=oislate]",
      "    ([xshift=-1.05cm]Op2.south) -- ([xshift=-1.05cm]Op3.north)",
      "    node[midway, left=4pt, arlbl, text=oislate] {$\\Phi(W_q)$};",
      "  \\draw[->, line width=0.9pt, draw=oiblue]",
      "    ([xshift=1.05cm]Op3.north) -- ([xshift=1.05cm]Op2.south)",
      "    node[midway, right=4pt, arlbl, text=oiblue] {$s(W_q)$};",
      "  \\draw[->, line width=1.05pt, draw=oiink]",
      "    (Op3.south) -- (Op4.north)",
      "    node[midway, right=4.5pt, arlbl, text=oiink] {$(s^*, \\bar{p}_H^*, \\bar{p}_C^*)$};",
      "",
      "  % Column II -> Column III deductive proof-dependency arrows",
      "  \\draw[->, line width=1.0pt, draw=oiverm]",
      "    (Op1.east) -- (Th1.west);",
      "  \\draw[->, line width=1.0pt, draw=oislate]",
      "    ([yshift=0.24cm]Op2.east) -- ([yshift=0.24cm]Th2.west);",
      "  \\draw[->, line width=1.0pt, draw=oiblue, rounded corners=2pt]",
      "    ([yshift=0.35cm]Op3.east) -- ++(0.46, 0) |- ([yshift=-0.28cm]Th2.west);",
      "  \\draw[->, densely dashed, line width=0.95pt, draw=oigreen, rounded corners=2pt]",
      "    ([yshift=-0.35cm]Op3.east) -- ++(0.46, 0) |- ([yshift=0.10cm]Th4.west);",
      "  \\draw[white, line width=3.8pt]",
      "    ([xshift=0.32cm, yshift=0.46cm]Op4.east) -- ([xshift=0.60cm, yshift=0.46cm]Op4.east);",
      "  \\draw[->, line width=1.0pt, draw=oipurple, rounded corners=2pt]",
      "    ([yshift=0.46cm]Op4.east) -- ++(0.92, 0) |- (Th3.west);",
      "  \\draw[->, line width=1.0pt, draw=oigreen]",
      "    ([yshift=-0.36cm]Op4.east) -- ([yshift=-0.36cm]Th4.west);"
    )
  } else {
    c(
      "  % Plain-English signed causal-loop & routing bifurcation (Main-text Figure 1)",
      "  \\draw[rounded corners=4pt, draw=oislate, densely dashed, line width=0.65pt, fill=none]",
      "    (-0.45, 0.05) rectangle (11.12, 8.48);",
      "  \\node[font=\\footnotesize\\bfseries, text=oislate, anchor=west]",
      "    at (-0.26, 8.12) {Equilibrium Congestion \\& Drift Loop (Layers 2--3)};",
      "",
      "  \\node[box=oislate, fill=white, text width=3.36cm, minimum height=2.85cm] (L3) at (1.58, 4.75) {",
      "    {\\color{oiink}\\small\\bfseries Entry \\& Route Choice}\\\\[1pt]",
      "    {\\scriptsize\\color{oislate}(Layer 3)}\\\\[3pt]",
      "    Firms weigh adaptation\\\\vs.\\ review delay costs\\\\[4pt]",
      "    \\rule{2.85cm}{0.4pt}\\\\[3pt]",
      "    Standard adoption share",
      "  };",
      "",
      "  \\node[box=oislate, fill=white, text width=4.32cm, minimum height=2.25cm, inner xsep=3.5pt] (L2a) at (8.05, 5.25) {",
      "    {\\color{oiink}\\small\\bfseries Review Queue (Layer 2a)}\\\\[4pt]",
      "    Shared Notified Body desk\\\\[2pt]",
      "    Arrivals raise review wait ($+$)",
      "  };",
      "",
      "  \\node[box=oislate, fill=white, text width=4.32cm, minimum height=2.20cm, inner xsep=3.5pt] (L2b) at (8.05, 1.45) {",
      "    {\\color{oiink}\\small\\bfseries Drift \\& Patching (Layer 2b)}\\\\[4pt]",
      "    Clinical drift requires updates\\\\[4pt]",
      "    \\rule{3.65cm}{0.4pt}\\\\[3pt]",
      "    {\\color{oiverm}Freeze walls \\& bespoke pinning}",
      "  };",
      "",
      "  \\node[box=oiink, fill=white, text width=3.95cm, minimum height=6.05cm, inner xsep=5pt] (L1) at (16.92, 3.38) {};",
      "  \\node[font=\\small\\bfseries, text=oiink, align=center, anchor=north]",
      "    at ($(L1.north) + (0, -0.18)$) {Market \\& Subgroup Risk\\\\[1pt]{\\footnotesize\\normalfont (Layer 1: deployed fleet)}};",
      "  \\node[font=\\footnotesize, text=oiink, align=center, text width=3.55cm]",
      "    at (16.92, 4.30) {",
      "      Rare shared clinical or\\\\environmental shock\\\\[3pt]",
      "      Routine mean loss falls ($-$)",
      "    };",
      "  \\node[rectangle, rounded corners=2pt, draw=oipurple, line width=0.85pt, fill=white,",
      "        text width=3.52cm, align=center, inner ysep=5.5pt, inner xsep=3pt]",
      "    (Gate) at (16.92, 1.80) {",
      "      {\\color{oipurple}\\bfseries Inversion Gate (Prop.\\ 1)}\\\\[3pt]",
      "      Tail risk rises ($+$) iff\\\\excess shared co-failure\\\\exceeds routine safety gain",
      "    };",
      "",
      "  \\draw[->, line width=0.9pt, draw=oiblue]",
      "    (L3.east |- 0, 5.75) -- (L2a.west |- 0, 5.75)",
      "    node[midway, above=2.5pt, lbl, text=oiblue] {Standard $H$ ($+$)};",
      "  \\draw[->, line width=0.9pt, draw=oiverm]",
      "    (L3.east |- 0, 4.55) -- (L2a.west |- 0, 4.55)",
      "    node[midway, below=2.5pt, lbl, text=oiverm] {Bespoke $C$ ($+$)};",
      "",
      "  \\draw[->, densely dashed, line width=1.0pt, draw=oigreen, rounded corners=3pt]",
      "    ([xshift=0.38cm]L3.north) -- ([xshift=0.38cm]L3.north |- 0, 7.45) -- (15.92, 7.45) -- (15.92, 6.42);",
      "  \\node[lbl, fill=white, rounded corners=1.5pt, text=oigreen, inner xsep=3.5pt, inner ysep=1.2pt]",
      "    at (12.15, 7.45) {Scen.\\ A bypass: standard skips queue ($+$ herding)};",
      "",
      "  \\draw[->, line width=0.85pt, draw=oislate]",
      "    (7.32, 2.57) -- (7.32, 4.11)",
      "    node[midway, left=3.5pt, lbl, text=oislate] {Patch\\\\[-1pt]filings ($+$)};",
      "  \\draw[->, line width=0.85pt, draw=oislate]",
      "    (8.88, 4.11) -- (8.88, 2.57)",
      "    node[midway, right=3.5pt, lbl, text=oislate] {Wait slows\\\\[-1pt]patching ($-$)};",
      "",
      "  \\draw[->, line width=0.85pt, draw=oislate, rounded corners=3pt]",
      "    (L2b.west |- 0, 1.45) -- (1.58, 1.45) -- (L3.south);",
      "  \\node[lbl, text=oislate, fill=white, inner xsep=2pt, inner ysep=1pt]",
      "    at (3.65, 0.84) {Delay penalty shifts\\\\[-1pt]route choice ($+/-$)};",
      "",
      "  \\draw[->, line width=1.25pt, draw=oiblue]",
      "    (11.12, 4.95) -- (L1.west |- 0, 4.95);",
      "  \\node[lbl, text=oiblue] at (13.02, 5.26) {\\textbf{1.\\ Adoption Herding ($+$)}};",
      "  \\node[lbl, text=oislate] at (13.02, 4.64) {Dominates in Scen.\\ A};",
      "  \\draw[line width=1.25pt, draw=oiverm]",
      "    (L2b.east |- 0, 1.45) -- (11.12, 1.45);",
      "  \\draw[->, line width=1.25pt, draw=oiverm]",
      "    (11.12, 1.45) -- (L1.west |- 0, 1.45);",
      "  \\node[lbl, text=oiverm] at (13.02, 1.76) {\\textbf{2.\\ Patch Staleness ($+$)}};",
      "  \\node[lbl, text=oislate] at (13.02, 1.14) {Dominates in Scen.\\ B};",
      "  \\draw[decorate, decoration={brace, amplitude=4pt}, line width=0.75pt, draw=oislate]",
      "    (11.31, 4.50) -- (11.31, 1.90)",
      "    node[midway, right=5pt, lbl, font=\\footnotesize\\bfseries, text=oislate] {Prop.\\ 3};"
    )
  }

  policy_lines <- if (show_policy) {
    if (is_detailed) {
      c(
        "",
        "  \\node[pill] (P1) at (2.85, 9.05) {",
        "    {\\color{oigreen}\\bfseries Quantitative PCCPs} ($\\omega_H\\!\\downarrow$)",
        "  };",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P1.south) -- (2.85, 7.22);",
        "",
        "  \\node[pill] (P2) at (8.05, 9.05) {",
        "    {\\color{oigreen}\\bfseries Slot replacement \\& caps} ($b_H, c$)",
        "  };",
        "  \\fill[white] (7.93, 7.06) rectangle (8.17, 7.24);",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P2.south) -- (8.05, 6.40);",
        "",
        "  \\node[pill] (P3) at (16.15, 9.05) {",
        "    {\\color{oigreen}\\bfseries Validation diversity} ($d_H - d_C\\!\\downarrow$)",
        "  };",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P3.south) -- (L1.north);"
      )
    } else {
      c(
        "",
        "  \\node[pill] (P1) at (2.75, 9.38) {",
        "    {\\color{oigreen}\\bfseries Quantitative PCCPs} ($-$ load)",
        "  };",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P1.south) -- (2.75, 7.53);",
        "",
        "  \\node[pill] (P2) at (8.05, 9.38) {",
        "    {\\color{oigreen}\\bfseries Slot replacement \\& capacity} ($-$ wait)",
        "  };",
        "  \\fill[white] (7.93, 7.36) rectangle (8.17, 7.54);",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P2.south) -- (8.05, 6.40);",
        "",
        "  \\node[pill] (P3) at (16.92, 9.38) {",
        "    {\\color{oigreen}\\bfseries Validation diversity} ($-$ co-failure)",
        "  };",
        "  \\draw[->, line width=0.7pt, draw=oigreen] (P3.south) -- (L1.north);"
      )
    }
  } else {
    character(0)
  }

  footer_lines <- if (show_footer) {
    x_f1 <- if (is_detailed) "1.92" else "1.78"
    x_f3 <- if (is_detailed) "16.15" else "16.92"
    c(
      "",
      sprintf("  \\node[anchorcard, text width=3.95cm, minimum height=1.15cm] (F1) at (%s, -1.10) {", x_f1),
      "    {\\bfseries EU \\& US Routing}\\\\[1.5pt]",
      "    AI Act Art.\\ 43(1) bypass vs.\\\\MDR Rule 11 shared queue",
      "  };",
      sprintf("  \\draw[densely dotted, line width=0.65pt, draw=oislate] (F1.north) -- (%s, 0.05);", x_f1),
      "",
      "  \\node[anchorcard, text width=4.50cm, minimum height=1.15cm] (F2) at (8.05, -1.10) {",
      "    {\\bfseries 2028 Clocks \\& Drift}\\\\[1.5pt]",
      "    Reg.\\ 2026/977 (140 d cap);\\\\clinical AI dataset shift",
      "  };",
      "  \\draw[densely dotted, line width=0.65pt, draw=oislate] (F2.north) -- (8.05, 0.05);",
      "",
      sprintf("  \\node[anchorcard, text width=3.95cm, minimum height=1.15cm] (F3) at (%s, -1.10) {", x_f3),
      "    {\\bfseries Clinical Shock Anchor}\\\\[1.5pt]",
      "    Pulse oximetry bias \\&\\\\COVID-19 triage surge",
      "  };",
      "  \\draw[densely dotted, line width=0.65pt, draw=oislate] (F3.north) -- (L1.south);"
    )
  } else {
    character(0)
  }

  c(header, core, policy_lines, footer_lines, "\\end{tikzpicture}", "\\end{document}")
}

#' Locate a CLI binary, checking standard macOS TeX and Homebrew locations
#'
#' @param name Executable name (e.g. `"pdflatex"`, `"gs"`, `"pdftoppm"`).
#' @return Resolved absolute path; errors if not found.
find_tex_bin <- function(name) {
  hit <- unname(Sys.which(name))
  if (nzchar(hit)) return(hit)
  for (cand in c(file.path("/Library/TeX/texbin", name),
                 file.path("/opt/homebrew/bin", name),
                 file.path("/usr/local/bin", name))) {
    if (file.exists(cand)) return(cand)
  }
  stop("Required binary not found on PATH: '", name, "'.")
}

#' Compile Figure 1 TikZ diagram to embedded vector PDF and 300-dpi PNG
#'
#' Writes LaTeX source to a temporary build directory, compiles with `pdflatex`,
#' embeds all fonts via Ghostscript, and rasterises to PNG via `pdftoppm`.
#'
#' @param stem Base filename without extension under `out_dir`.
#' @param out_dir Output directory (defaults to `"results/figures"`).
#' @param detail Detail tier in `c("balanced", "minimal", "detailed")`.
#' @param dpi PNG rasterisation resolution (defaults to `300`).
#' @return Character vector `c(png_path, pdf_path)` (tracked by `targets`).
save_architecture_tikz <- function(stem = "model_architecture",
                                   out_dir = "results/figures",
                                   detail = c("balanced", "minimal", "detailed"),
                                   dpi = 300L) {
  detail <- match.arg(detail)
  pdflatex_bin <- find_tex_bin("pdflatex")
  gs_bin <- find_tex_bin("gs")
  pdftoppm_bin <- find_tex_bin("pdftoppm")

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir_abs <- normalizePath(out_dir, mustWork = TRUE)
  png_path <- file.path(out_dir_abs, paste0(stem, ".png"))
  pdf_path <- file.path(out_dir_abs, paste0(stem, ".pdf"))

  build_dir <- tempfile(pattern = paste0("tikz_", stem, "_"))
  dir.create(build_dir, recursive = TRUE)
  on.exit(unlink(build_dir, recursive = TRUE, force = TRUE), add = TRUE)

  tex_file <- file.path(build_dir, paste0(stem, ".tex"))
  raw_pdf <- file.path(build_dir, paste0(stem, ".pdf"))
  writeLines(architecture_tikz_lines(detail = detail), tex_file, useBytes = TRUE)

  old_wd <- setwd(build_dir)
  on.exit(setwd(old_wd), add = TRUE)
  tex_status <- system2(
    pdflatex_bin,
    c("-interaction=nonstopmode", "-halt-on-error", basename(tex_file)),
    stdout = TRUE, stderr = TRUE
  )
  if (!identical(attr(tex_status, "status"), NULL) &&
      !identical(attr(tex_status, "status"), 0L) ||
      !file.exists(raw_pdf)) {
    stop(
      "TikZ pdflatex compilation failed for detail='", detail, "':\n",
      paste(utils::tail(tex_status, 25L), collapse = "\n")
    )
  }

  gs_tmp <- file.path(build_dir, paste0(stem, "_emb.pdf"))
  gs_status <- system2(
    gs_bin,
    c(
      "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER",
      "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.4",
      "-dPDFSETTINGS=/prepress",
      "-dColorConversionStrategy=/LeaveColorUnchanged",
      "-dEmbedAllFonts=true", "-dSubsetFonts=false",
      "-dAutoRotatePages=/None",
      paste0("-sOutputFile=", gs_tmp),
      raw_pdf
    )
  )
  if (!identical(gs_status, 0L) || !file.exists(gs_tmp) ||
      file.info(gs_tmp)$size <= 0) {
    stop("Ghostscript font embedding failed for TikZ PDF '", stem, "'.")
  }
  file.copy(gs_tmp, pdf_path, overwrite = TRUE)

  png_prefix <- file.path(build_dir, paste0(stem, "_out"))
  ppm_status <- system2(
    pdftoppm_bin,
    c("-png", "-r", as.character(as.integer(dpi)), "-singlefile",
      pdf_path, png_prefix)
  )
  gen_png <- paste0(png_prefix, ".png")
  if (!identical(ppm_status, 0L) || !file.exists(gen_png) ||
      file.info(gen_png)$size <= 0) {
    stop("pdftoppm rasterisation failed for TikZ PDF '", stem, "'.")
  }
  file.copy(gen_png, png_path, overwrite = TRUE)

  c(file.path(out_dir, paste0(stem, ".png")),
    file.path(out_dir, paste0(stem, ".pdf")))
}
