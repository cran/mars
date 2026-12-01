#' Evidence Gap Map Plot
#'
#' Creates a base-R evidence gap map with outcomes and interventions on the
#' axes, bubble sizes representing number of studies, and labels inside bubbles
#' representing number of effect sizes.
#'
#' The function supports both long-format input (one row per effect size) and
#' pre-aggregated input.
#'
#' @param data A data frame.
#' @param intervention Character string naming the intervention column.
#' @param outcome Character string naming the outcome column.
#' @param study_id Optional character string naming the study ID column (for
#'   long-format input). If omitted, `n_studies` must be supplied.
#' @param effect_id Optional character string naming the effect size ID column
#'   (for long-format input). If omitted and `n_effects` is not supplied, each
#'   row is treated as one effect size.
#' @param n_studies Optional character string naming a numeric column with
#'   pre-aggregated study counts per cell.
#' @param n_effects Optional character string naming a numeric column with
#'   pre-aggregated effect-size counts per cell.
#' @param switch_axes Logical. If `TRUE`, outcomes are on the x-axis and
#'   interventions are on the y-axis.
#' @param intervention_order Optional character vector for intervention ordering.
#' @param outcome_order Optional character vector for outcome ordering.
#' @param bubble_range Numeric vector of length 2 with minimum and maximum point
#'   sizes (`cex`) for bubbles.
#' @param bubble_col Fill color for bubbles.
#' @param bubble_border Border color for bubbles.
#' @param text_col Text color for the number of effect sizes inside bubbles.
#' @param display_effect_labels Logical. If `TRUE`, prints effect-size counts
#'   inside bubbles.
#' @param effect_label_cex Numeric scaling for effect-size labels.
#' @param bubble_size_by Which metric controls bubble size:
#'   `"studies"` (default) or `"effects"`.
#' @param label_value Which metric is shown as text labels:
#'   `"effects"` (default) or `"studies"`.
#' @param draw_mode What to draw: `"both"` (bubbles + labels),
#'   `"bubbles_only"`, or `"labels_only"` (numbers without bubbles).
#' @param show_grid Logical. If `TRUE`, draws grid lines between cells.
#' @param grid_col Color for grid lines.
#' @param show_size_legend Logical. If `TRUE`, draws a legend for bubble size.
#' @param size_legend_title Title for the bubble-size legend. If `NULL`,
#'   it is chosen automatically from `bubble_size_by`.
#' @param size_legend_values Optional numeric vector of study-count values used
#'   in the size legend. If `NULL`, values are selected automatically.
#' @param main Main title.
#' @param xlab Optional x-axis label. If `NULL`, generated automatically.
#' @param ylab Optional y-axis label. If `NULL`, generated automatically.
#' @param cex_axis Axis label scaling.
#' @param cex_main Main title scaling.
#' @param size_legend_position Legend position keyword or numeric coordinates.
#'   Use `"none"` to suppress the bubble-size legend. The default
#'   `"outside_right"` places it outside the plotting panel.
#' @param size_legend_inset Numeric inset passed to \code{\link[graphics]{legend}}.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#'
#' @return Invisibly returns a list with:
#' \describe{
#'   \item{data}{Aggregated data used for plotting (`intervention`, `outcome`,
#'   `n_studies`, `n_effects`).}
#'   \item{x_levels}{Ordered x-axis levels.}
#'   \item{y_levels}{Ordered y-axis levels.}
#' }
#'
#' @examples
#' gap_dat <- data.frame(
#'   study = c("S1", "S1", "S2", "S3", "S3", "S4", "S5"),
#'   effect = c("E1", "E2", "E3", "E4", "E5", "E6", "E7"),
#'   intervention = c("Tutoring", "Tutoring", "Tutoring", "Coaching", "Coaching", "App", "App"),
#'   outcome = c("Math", "Math", "Reading", "Math", "Reading", "Reading", "Math"),
#'   stringsAsFactors = FALSE
#' )
#'
#' gap_map_plot(
#'   data = gap_dat,
#'   intervention = "intervention",
#'   outcome = "outcome",
#'   study_id = "study",
#'   effect_id = "effect"
#' )
#'
#' gap_map_plot(
#'   data = gap_dat,
#'   intervention = "intervention",
#'   outcome = "outcome",
#'   study_id = "study",
#'   effect_id = "effect",
#'   switch_axes = TRUE
#' )
#'
#' @export
gap_map_plot <- function(data,
                         intervention,
                         outcome,
                         study_id = NULL,
                         effect_id = NULL,
                         n_studies = NULL,
                         n_effects = NULL,
                         switch_axes = FALSE,
                         intervention_order = NULL,
                         outcome_order = NULL,
                         bubble_range = c(1.5, 7),
                         bubble_col = "#2E6F95",
                         bubble_border = "gray20",
                         text_col = "white",
                         display_effect_labels = TRUE,
                         effect_label_cex = 0.9,
                         bubble_size_by = c("studies", "effects"),
                         label_value = c("effects", "studies"),
                         draw_mode = c("both", "bubbles_only", "labels_only"),
                         show_grid = TRUE,
                         grid_col = "gray90",
                         show_size_legend = TRUE,
                         size_legend_title = NULL,
                         size_legend_values = NULL,
                         main = "Evidence Gap Map",
                         xlab = NULL,
                         ylab = NULL,
                         cex_axis = 0.85,
                         cex_main = 1,
                         size_legend_position = "outside_right",
                         size_legend_inset = 0,
                         main_adj = 0.5,
                         main_line = NULL) {
  bubble_size_by <- match.arg(bubble_size_by)
  label_value <- match.arg(label_value)
  draw_mode <- match.arg(draw_mode)
  if(!is.data.frame(data)) {
    stop("data must be a data frame")
  }

  if(!is.logical(switch_axes) || length(switch_axes) != 1 || is.na(switch_axes)) {
    stop("switch_axes must be TRUE or FALSE")
  }
  if(!is.logical(display_effect_labels) || length(display_effect_labels) != 1 ||
     is.na(display_effect_labels)) {
    stop("display_effect_labels must be TRUE or FALSE")
  }
  if(!is.logical(show_grid) || length(show_grid) != 1 || is.na(show_grid)) {
    stop("show_grid must be TRUE or FALSE")
  }
  if(!is.logical(show_size_legend) || length(show_size_legend) != 1 ||
     is.na(show_size_legend)) {
    stop("show_size_legend must be TRUE or FALSE")
  }

  if(!is.numeric(bubble_range) || length(bubble_range) != 2 ||
     any(!is.finite(bubble_range)) || any(bubble_range <= 0)) {
    stop("bubble_range must be a numeric vector of length 2 with positive values")
  }
  bubble_range <- sort(bubble_range)

  required_cols <- c(intervention, outcome)
  missing_cols <- setdiff(required_cols, names(data))
  if(length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  if(is.null(study_id) && is.null(n_studies)) {
    stop("Provide either study_id (long data) or n_studies (aggregated data)")
  }

  if(!is.null(study_id) && !(study_id %in% names(data))) {
    stop("study_id column not found in data: ", study_id)
  }
  if(!is.null(effect_id) && !(effect_id %in% names(data))) {
    stop("effect_id column not found in data: ", effect_id)
  }
  if(!is.null(n_studies) && !(n_studies %in% names(data))) {
    stop("n_studies column not found in data: ", n_studies)
  }
  if(!is.null(n_effects) && !(n_effects %in% names(data))) {
    stop("n_effects column not found in data: ", n_effects)
  }

  dat <- data.frame(
    intervention = as.character(data[[intervention]]),
    outcome = as.character(data[[outcome]]),
    stringsAsFactors = FALSE
  )

  if(anyNA(dat$intervention) || anyNA(dat$outcome)) {
    stop("intervention and outcome values cannot be missing")
  }

  dat$intervention <- trimws(dat$intervention)
  dat$outcome <- trimws(dat$outcome)
  if(any(dat$intervention == "") || any(dat$outcome == "")) {
    stop("intervention and outcome values cannot be empty")
  }

  agg_studies <- gap_compute_study_counts(data, dat, study_id, n_studies)
  agg_effects <- gap_compute_effect_counts(data, dat, effect_id, n_effects)

  plot_dat <- merge(agg_studies, agg_effects,
                    by = c("intervention", "outcome"),
                    all = TRUE,
                    sort = FALSE)

  plot_dat$n_studies[is.na(plot_dat$n_studies)] <- 0
  plot_dat$n_effects[is.na(plot_dat$n_effects)] <- 0

  interventions <- if(is.null(intervention_order)) {
    unique(dat$intervention)
  } else {
    as.character(intervention_order)
  }
  outcomes <- if(is.null(outcome_order)) unique(dat$outcome) else as.character(outcome_order)

  missing_interventions <- setdiff(unique(dat$intervention), interventions)
  if(length(missing_interventions) > 0) {
    stop("intervention_order is missing levels: ",
         paste(missing_interventions, collapse = ", "))
  }
  missing_outcomes <- setdiff(unique(dat$outcome), outcomes)
  if(length(missing_outcomes) > 0) {
    stop("outcome_order is missing levels: ", paste(missing_outcomes, collapse = ", "))
  }

  if(switch_axes) {
    x_levels <- outcomes
    y_levels <- interventions
    x_vals <- plot_dat$outcome
    y_vals <- plot_dat$intervention
    xlab_plot <- if(is.null(xlab)) "Outcomes" else xlab
    ylab_plot <- if(is.null(ylab)) "Interventions" else ylab
  } else {
    x_levels <- interventions
    y_levels <- outcomes
    x_vals <- plot_dat$intervention
    y_vals <- plot_dat$outcome
    xlab_plot <- if(is.null(xlab)) "Interventions" else xlab
    ylab_plot <- if(is.null(ylab)) "Outcomes" else ylab
  }

  x_pos <- as.numeric(factor(x_vals, levels = x_levels))
  y_pos <- as.numeric(factor(y_vals, levels = y_levels))

  bubble_source <- if(bubble_size_by == "studies") plot_dat$n_studies else plot_dat$n_effects
  label_source <- if(label_value == "effects") plot_dat$n_effects else plot_dat$n_studies
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)

  axis_layout <- gap_axis_layout(
    x_levels = x_levels,
    y_levels = y_levels,
    xlab = xlab_plot,
    ylab = ylab_plot,
    main = main,
    cex_axis = cex_axis,
    cex_main = cex_main,
    size_legend_position = size_legend_position,
    show_size_legend = show_size_legend && draw_mode != "labels_only",
    size_legend_title = size_legend_title,
    size_legend_values = size_legend_values,
    bubble_source = bubble_source[bubble_source > 0],
    bubble_size_by = bubble_size_by
  )
  cex_axis_plot <- axis_layout$cex_axis
  cex_main_plot <- axis_layout$cex_main

  gap_set_safe_mar(axis_layout$mar)
  gap_plot_new_with_fallback()
  bubble_cex <- gap_scale_sizes(
    bubble_source,
    bubble_range = gap_fit_bubble_range(bubble_range),
    source_values = bubble_source
  )
  graphics::plot.window(
    xlim = c(0.5, length(x_levels) + 0.5),
    ylim = c(0.5, length(y_levels) + 0.5),
    xaxs = "i",
    yaxs = "i"
  )

  if(show_grid) {
    graphics::abline(v = seq(0.5, length(x_levels) + 0.5, by = 1), col = grid_col)
    graphics::abline(h = seq(0.5, length(y_levels) + 0.5, by = 1), col = grid_col)
  }

  draw_idx <- which(bubble_source > 0)
  if(draw_mode != "labels_only" && length(draw_idx) > 0) {
    graphics::points(
      x_pos[draw_idx], y_pos[draw_idx],
      pch = 21,
      bg = bubble_col,
      col = bubble_border,
      cex = bubble_cex[draw_idx]
    )
  }

  draw_label_idx <- which(label_source > 0)
  show_labels <- if(draw_mode == "both") {
    isTRUE(display_effect_labels)
  } else {
    draw_mode == "labels_only"
  }
  if(show_labels && length(draw_label_idx) > 0) {
    graphics::text(
      x_pos[draw_label_idx], y_pos[draw_label_idx],
      labels = label_source[draw_label_idx],
      col = text_col,
      cex = min(effect_label_cex, max(0.55, mean(bubble_cex[draw_label_idx]) * 0.28))
    )
  }

  graphics::axis(1, at = seq_along(x_levels), labels = FALSE, tick = FALSE)
  graphics::axis(2, at = seq_along(y_levels), labels = FALSE, tick = FALSE)
  graphics::mtext(x_levels, side = 1, at = seq_along(x_levels),
                  line = axis_layout$x_tick_line, las = 2, cex = cex_axis_plot)
  graphics::mtext(y_levels, side = 2, at = seq_along(y_levels),
                  line = axis_layout$y_tick_line, las = 1, cex = cex_axis_plot)
  graphics::box()
  graphics::mtext(xlab_plot, side = 1, line = axis_layout$xlab_line,
                  cex = cex_axis_plot + 0.05)
  graphics::mtext(ylab_plot, side = 2, line = axis_layout$ylab_line,
                  cex = cex_axis_plot + 0.05)
  title_args <- list(main = main, cex.main = cex_main_plot, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)

  if(show_size_legend &&
     draw_mode != "labels_only" &&
     length(draw_idx) > 0 &&
     !identical(size_legend_position, "none")) {
    legend_values <- gap_legend_values(bubble_source[draw_idx], size_legend_values)
    legend_cex <- gap_scale_sizes(legend_values, bubble_range = bubble_range,
                                  source_values = bubble_source[draw_idx])
    legend_title_use <- if(is.null(size_legend_title)) {
      if(bubble_size_by == "studies") "Studies" else "Effects"
    } else {
      size_legend_title
    }
    legend_call <- list(
      legend = as.character(legend_values),
      pt.cex = legend_cex,
      pch = 21,
      pt.bg = bubble_col,
      col = bubble_border,
      title = legend_title_use,
      bty = "n",
      xpd = NA,
      x.intersp = 1.5,
      y.intersp = gap_legend_y_intersp(legend_cex),
      inset = size_legend_inset
    )
    if(is.character(size_legend_position) && length(size_legend_position) == 1L &&
       identical(size_legend_position, "outside_right")) {
      usr <- graphics::par("usr")
      legend_call$x <- usr[2] + 0.02 * (usr[2] - usr[1])
      legend_call$y <- usr[4]
      legend_call$xjust <- 0
      legend_call$yjust <- 1
    } else if(is.numeric(size_legend_position) && length(size_legend_position) == 2L &&
       all(is.finite(size_legend_position))) {
      legend_call$x <- size_legend_position[[1]]
      legend_call$y <- size_legend_position[[2]]
    } else {
      legend_call$x <- size_legend_position
    }
    do.call(graphics::legend, legend_call)
  }

  invisible(list(
    data = plot_dat[order(plot_dat$intervention, plot_dat$outcome), , drop = FALSE],
    x_levels = x_levels,
    y_levels = y_levels
  ))
}

gap_compute_study_counts <- function(data, dat, study_id, n_studies) {
  if(!is.null(n_studies)) {
    vals <- as.numeric(data[[n_studies]])
    if(anyNA(vals) || any(!is.finite(vals)) || any(vals < 0)) {
      stop("n_studies must contain finite, non-negative numeric values")
    }
    tmp <- data.frame(
      intervention = dat$intervention,
      outcome = dat$outcome,
      n_studies = vals,
      stringsAsFactors = FALSE
    )
    out <- stats::aggregate(n_studies ~ intervention + outcome, data = tmp, FUN = sum)
    return(out)
  }

  ids <- as.character(data[[study_id]])
  if(anyNA(ids)) {
    stop("study_id values cannot be missing")
  }
  ids <- trimws(ids)
  if(any(ids == "")) {
    stop("study_id values cannot be empty")
  }

  tmp <- unique(data.frame(
    intervention = dat$intervention,
    outcome = dat$outcome,
    study_id = ids,
    stringsAsFactors = FALSE
  ))

  out <- stats::aggregate(study_id ~ intervention + outcome, data = tmp, FUN = length)
  names(out)[3] <- "n_studies"
  out
}

gap_compute_effect_counts <- function(data, dat, effect_id, n_effects) {
  if(!is.null(n_effects)) {
    vals <- as.numeric(data[[n_effects]])
    if(anyNA(vals) || any(!is.finite(vals)) || any(vals < 0)) {
      stop("n_effects must contain finite, non-negative numeric values")
    }
    tmp <- data.frame(
      intervention = dat$intervention,
      outcome = dat$outcome,
      n_effects = vals,
      stringsAsFactors = FALSE
    )
    out <- stats::aggregate(n_effects ~ intervention + outcome, data = tmp, FUN = sum)
    return(out)
  }

  if(!is.null(effect_id)) {
    ids <- as.character(data[[effect_id]])
    if(anyNA(ids)) {
      stop("effect_id values cannot be missing")
    }
    ids <- trimws(ids)
    if(any(ids == "")) {
      stop("effect_id values cannot be empty")
    }

    tmp <- unique(data.frame(
      intervention = dat$intervention,
      outcome = dat$outcome,
      effect_id = ids,
      stringsAsFactors = FALSE
    ))
    out <- stats::aggregate(effect_id ~ intervention + outcome, data = tmp, FUN = length)
    names(out)[3] <- "n_effects"
    return(out)
  }

  tmp <- data.frame(
    intervention = dat$intervention,
    outcome = dat$outcome,
    n_effects = 1,
    stringsAsFactors = FALSE
  )
  stats::aggregate(n_effects ~ intervention + outcome, data = tmp, FUN = sum)
}

gap_scale_sizes <- function(values, bubble_range, source_values = NULL) {
  x <- as.numeric(values)
  if(length(x) == 0) {
    return(numeric(0))
  }

  ref <- if(is.null(source_values)) x else as.numeric(source_values)
  ref <- ref[is.finite(ref) & ref > 0]
  out <- rep(0, length(x))

  idx <- which(is.finite(x) & x > 0)
  if(length(idx) == 0) {
    return(out)
  }

  if(length(unique(ref)) <= 1) {
    out[idx] <- mean(bubble_range)
    return(out)
  }

  min_ref <- min(ref)
  max_ref <- max(ref)
  out[idx] <- bubble_range[1] +
    (x[idx] - min_ref) / (max_ref - min_ref) * diff(bubble_range)
  out
}

gap_legend_values <- function(study_values, size_legend_values) {
  if(!is.null(size_legend_values)) {
    vals <- as.numeric(size_legend_values)
    vals <- vals[is.finite(vals) & vals > 0]
    if(length(vals) == 0) {
      stop("size_legend_values must include at least one positive numeric value")
    }
    return(sort(unique(vals)))
  }

  uniq <- sort(unique(as.numeric(study_values)))
  if(length(uniq) <= 3) {
    return(uniq)
  }

  q <- stats::quantile(uniq, probs = c(0.25, 0.5, 0.75), type = 1, names = FALSE)
  sort(unique(as.numeric(q)))
}

gap_legend_y_intersp <- function(legend_cex) {
  legend_cex <- as.numeric(legend_cex)
  legend_cex <- legend_cex[is.finite(legend_cex) & legend_cex > 0]
  if(length(legend_cex) == 0) {
    return(1)
  }

  # Base graphics does not increase legend row height to match pt.cex. Give
  # large bubble keys enough vertical room to avoid covering adjacent keys and
  # their labels, while keeping ordinary legends compact.
  max(1, min(3.2, max(legend_cex) * 0.45))
}

gap_axis_layout <- function(x_levels,
                            y_levels,
                            xlab,
                            ylab,
                            main,
                            cex_axis,
                            cex_main,
                            size_legend_position,
                            show_size_legend,
                            size_legend_title,
                            size_legend_values,
                            bubble_source,
                            bubble_size_by) {
  cex_axis_plot <- gap_shrink_cex_for_device(cex_axis, x_levels, y_levels)
  cex_main_plot <- gap_shrink_main_for_device(cex_main, main)

  x_tick_line <- 0.7
  y_tick_line <- 0.7
  x_label_lines <- gap_max_text_lines(x_levels)
  y_label_lines <- gap_max_text_lines(y_levels)
  x_label_height <- gap_text_extent_lines(x_levels, cex = cex_axis_plot, rotated = TRUE)
  y_label_width <- gap_text_extent_lines(y_levels, cex = cex_axis_plot, rotated = FALSE)
  xlab_line <- x_tick_line + x_label_height + 1.4
  ylab_line <- y_tick_line + y_label_width + 1.4
  xlab_extra <- if(is.null(xlab) || !nzchar(xlab)) 0 else 2
  ylab_extra <- if(is.null(ylab) || !nzchar(ylab)) 0 else 2
  main_extra <- if(is.null(main) || !nzchar(main)) 1.2 else 2.6

  right_mar <- 1.6
  if(isTRUE(show_size_legend) && identical(size_legend_position, "outside_right")) {
    legend_title_use <- if(is.null(size_legend_title)) {
      if(bubble_size_by == "studies") "Studies" else "Effects"
    } else {
      size_legend_title
    }
    legend_values <- gap_legend_values(bubble_source, size_legend_values)
    legend_labels <- c(legend_title_use, as.character(legend_values))
    right_mar <- max(
      right_mar,
      2.8 + gap_text_extent_lines(legend_labels, cex = cex_axis_plot, rotated = FALSE)
    )
  }

  mar <- c(
    max(5.2, xlab_line + xlab_extra + x_label_lines * 0.15),
    max(5.2, ylab_line + ylab_extra + y_label_lines * 0.15),
    max(3.1, main_extra),
    right_mar
  ) + 0.1

  list(
    mar = mar,
    cex_axis = cex_axis_plot,
    cex_main = cex_main_plot,
    x_tick_line = x_tick_line,
    y_tick_line = y_tick_line,
    xlab_line = xlab_line,
    ylab_line = ylab_line
  )
}

gap_shrink_cex_for_device <- function(cex_axis, x_levels, y_levels) {
  fin <- graphics::par("fin")
  csi <- graphics::par("csi")
  if(!is.numeric(fin) || length(fin) != 2 || any(!is.finite(fin)) ||
     !is.numeric(csi) || length(csi) != 1 || !is.finite(csi) || csi <= 0) {
    return(cex_axis)
  }

  x_extent <- gap_text_extent_lines(x_levels, cex = cex_axis, rotated = TRUE)
  y_extent <- gap_text_extent_lines(y_levels, cex = cex_axis, rotated = FALSE)
  scale_x <- if(x_extent > 0) (0.32 * fin[2] / csi) / x_extent else 1
  scale_y <- if(y_extent > 0) (0.32 * fin[1] / csi) / y_extent else 1
  max(0.55, min(cex_axis, cex_axis * min(1, scale_x, scale_y)))
}

gap_shrink_main_for_device <- function(cex_main, main) {
  if(is.null(main) || !nzchar(main)) {
    return(cex_main)
  }

  fin <- graphics::par("fin")
  if(!is.numeric(fin) || length(fin) != 2 || any(!is.finite(fin))) {
    return(cex_main)
  }

  width <- gap_text_extent_inches(main, cex = cex_main)
  if(width <= 0) {
    return(cex_main)
  }

  max(0.7, min(cex_main, cex_main * 0.92 * fin[1] / width))
}

gap_text_extent_lines <- function(labels, cex, rotated) {
  extent <- if(isTRUE(rotated)) {
    gap_text_extent_inches(labels, cex = cex)
  } else {
    gap_text_width_inches(labels, cex = cex)
  }
  csi <- graphics::par("csi")
  if(!is.numeric(csi) || length(csi) != 1 || !is.finite(csi) || csi <= 0) {
    return(0)
  }
  extent / csi
}

gap_text_extent_inches <- function(labels, cex) {
  labels <- as.character(labels)
  labels <- labels[!is.na(labels)]
  if(length(labels) == 0) {
    return(0)
  }
  max(graphics::strwidth(labels, units = "inches", cex = cex), na.rm = TRUE)
}

gap_text_width_inches <- function(labels, cex) {
  labels <- as.character(labels)
  labels <- labels[!is.na(labels)]
  if(length(labels) == 0) {
    return(0)
  }
  split_labels <- strsplit(labels, "\n", fixed = TRUE)
  max(vapply(split_labels, function(x) {
    max(graphics::strwidth(x, units = "inches", cex = cex), na.rm = TRUE)
  }, numeric(1)), na.rm = TRUE)
}

gap_max_text_lines <- function(labels) {
  labels <- as.character(labels)
  labels <- labels[!is.na(labels)]
  if(length(labels) == 0) {
    return(1)
  }
  max(lengths(strsplit(labels, "\n", fixed = TRUE)))
}

gap_fit_bubble_range <- function(bubble_range) {
  pin <- graphics::par("pin")
  if(!is.numeric(pin) || length(pin) != 2 || any(!is.finite(pin)) || any(pin <= 0)) {
    return(bubble_range)
  }

  max_cex <- max(1.5, min(7, min(pin) * 1.9))
  c(bubble_range[1], min(bubble_range[2], max_cex))
}

gap_set_safe_mar <- function(target_mar) {
  fin <- graphics::par("fin")
  csi <- graphics::par("csi")

  if(!is.numeric(fin) || length(fin) != 2 || any(!is.finite(fin)) ||
     !is.numeric(csi) || length(csi) != 1 || !is.finite(csi) || csi <= 0) {
    graphics::par(mar = target_mar)
    return(invisible(target_mar))
  }

  out <- target_mar
  vertical_limit <- max(2, floor(fin[2] / csi) - 1)
  horizontal_limit <- max(2, floor(fin[1] / csi) - 1)

  bt <- out[c(1, 3)]
  lr <- out[c(2, 4)]

  if(sum(bt) > vertical_limit) {
    scale_bt <- vertical_limit / sum(bt)
    bt <- pmax(1.1, bt * scale_bt)
  }
  if(sum(lr) > horizontal_limit) {
    scale_lr <- horizontal_limit / sum(lr)
    lr <- pmax(1.1, lr * scale_lr)
  }

  out <- c(bt[1], lr[1], bt[2], lr[2])
  graphics::par(mar = out)
  invisible(out)
}

gap_plot_new_with_fallback <- function() {
  tryCatch(
    graphics::plot.new(),
    error = function(e) {
      if(grepl("figure margins too large", conditionMessage(e), fixed = TRUE)) {
        gap_set_safe_mar(c(5, 4, 3, 1) + 0.1)
        return(graphics::plot.new())
      }
      stop(e)
    }
  )
}
