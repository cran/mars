#' Risk-of-Bias Traffic Light and Aggregate Bar Plot
#'
#' Draws a study-level traffic-light plot of risk-of-bias judgments and a
#' component-level stacked bar plot of percentages (Low, Unclear, High).
#'
#' Input data must be in long format with one row per study-component judgment.
#'
#' @param data A data frame in long format.
#' @param study Character string naming the study ID column.
#' @param component Character string naming the risk-of-bias component/domain
#'   column.
#' @param decision Character string naming the judgment column. Values are
#'   matched to `"Low"`, `"Unclear"`, and `"High"` (case-insensitive). Common
#'   misspellings such as `"uncler"` are
#'   accepted.
#' @param study_order Optional character vector with custom study order.
#' @param component_order Optional character vector with custom component order.
#' @param main_traffic Title for the traffic-light panel.
#' @param main_aggregate Title for the aggregate stacked-bar panel.
#' @param low_col Color used for low risk.
#' @param unclear_col Color used for unclear risk.
#' @param high_col Color used for high risk.
#' @param cex_axis Axis text scaling.
#' @param cex_main Main title scaling.
#' @param study_legend_position Legend position for the study panel. Use
#'   `"none"` to suppress.
#' @param aggregate_legend_position Legend position for the aggregate panel.
#'   Use `"none"` to suppress.
#' @param study_legend_title Optional legend title for the study panel.
#' @param aggregate_legend_title Optional legend title for the aggregate panel.
#' @param legend_inset Numeric legend inset passed to [graphics::legend()].
#' @param main_traffic_adj Horizontal title alignment in `[0, 1]` for the
#'   study panel title.
#' @param main_aggregate_adj Horizontal title alignment in `[0, 1]` for
#'   the aggregate panel title.
#' @param plot Which panel(s) to draw: `"both"`, `"study"`, or `"aggregate"`.
#' @param separate_plots Logical. If `TRUE` and `plot = "both"`,
#'   the study-level and aggregate plots are drawn on separate plot pages.
#' @param aggregate_horizontal Logical. If `TRUE`, the aggregate
#'   percentages are drawn as horizontal stacked bars.
#'
#' @return Invisibly returns a list containing:
#' \describe{
#'   \item{decision_matrix}{Study x component matrix with values `"Low"`,
#'   `"Unclear"`, or `"High"`.}
#'   \item{counts}{Component x decision count matrix.}
#'   \item{percentages}{Component x decision percentage matrix (rows sum to 100).}
#' }
#'
#' @examples
#' rob_dat <- data.frame(
#'   study = rep(paste0("Study_", 1:5), each = 4),
#'   component = rep(c("Randomization", "Allocation", "Blinding", "Attrition"), 5),
#'   decision = c(
#'     "Low", "Low", "Unclear", "High",
#'     "Low", "Unclear", "Unclear", "High",
#'     "High", "High", "Unclear", "Low",
#'     "Low", "Low", "Low", "Low",
#'     "Uncler", "Low", "High", "Unclear"
#'   ),
#'   stringsAsFactors = FALSE
#' )
#'
#' risk_of_bias_plot(
#'   data = rob_dat,
#'   study = "study",
#'   component = "component",
#'   decision = "decision",
#'   plot = "aggregate",
#'   aggregate_horizontal = TRUE
#' )
#'
#' @export
risk_of_bias_plot <- function(data,
                              study,
                              component,
                              decision,
                              study_order = NULL,
                              component_order = NULL,
                              main_traffic = "Risk of Bias (Study Level)",
                              main_aggregate = "Risk of Bias by Component (%)",
                              low_col = "#2E8B57",
                              unclear_col = "#F0C419",
                              high_col = "#C0392B",
                              cex_axis = 0.85,
                              cex_main = 1,
                              study_legend_position = "top",
                              aggregate_legend_position = "top",
                              study_legend_title = NULL,
                              aggregate_legend_title = NULL,
                              legend_inset = c(0, -0.13),
                              main_traffic_adj = 0.5,
                              main_aggregate_adj = 0.5,
                              plot = c("both", "study", "aggregate"),
                              separate_plots = FALSE,
                              aggregate_horizontal = FALSE) {
  plot <- match.arg(plot)

  if(!is.logical(separate_plots) || length(separate_plots) != 1 || is.na(separate_plots)) {
    stop("separate_plots must be TRUE or FALSE")
  }
  if(!is.logical(aggregate_horizontal) || length(aggregate_horizontal) != 1 ||
     is.na(aggregate_horizontal)) {
    stop("aggregate_horizontal must be TRUE or FALSE")
  }

  if(!is.data.frame(data)) {
    stop("data must be a data frame")
  }

  required <- c(study, component, decision)
  missing_cols <- setdiff(required, names(data))
  if(length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  dat <- data.frame(
    study = as.character(data[[study]]),
    component = as.character(data[[component]]),
    decision = as.character(data[[decision]]),
    stringsAsFactors = FALSE
  )

  if(anyNA(dat$study) || anyNA(dat$component) || anyNA(dat$decision)) {
    stop("study, component, and decision columns cannot contain missing values")
  }

  dat$study <- trimws(dat$study)
  dat$component <- trimws(dat$component)
  dat$decision <- trimws(dat$decision)

  if(any(dat$study == "") || any(dat$component == "") || any(dat$decision == "")) {
    stop("study, component, and decision values cannot be empty strings")
  }

  decision_levels <- c("Low", "Unclear", "High")
  decision_colors <- c(Low = low_col, Unclear = unclear_col, High = high_col)

  dat$decision <- rob_normalize_decision(dat$decision)

  if(anyDuplicated(dat[, c("study", "component")]) > 0) {
    stop("Each study-component pair must appear only once")
  }

  studies <- if(is.null(study_order)) unique(dat$study) else as.character(study_order)
  components <- if(is.null(component_order)) unique(dat$component) else as.character(component_order)

  missing_studies <- setdiff(unique(dat$study), studies)
  if(length(missing_studies) > 0) {
    stop("study_order is missing studies: ", paste(missing_studies, collapse = ", "))
  }

  missing_components <- setdiff(unique(dat$component), components)
  if(length(missing_components) > 0) {
    stop("component_order is missing components: ", paste(missing_components, collapse = ", "))
  }

  full_grid <- expand.grid(
    study = studies,
    component = components,
    stringsAsFactors = FALSE
  )

  merged <- merge(
    full_grid,
    dat,
    by = c("study", "component"),
    all.x = TRUE,
    sort = FALSE
  )

  if(anyNA(merged$decision)) {
    missing_pairs <- merged[is.na(merged$decision), c("study", "component"), drop = FALSE]
    missing_text <- paste(
      paste0("(", missing_pairs$study, ", ", missing_pairs$component, ")"),
      collapse = ", "
    )
    stop(
      "Input must include one decision for every study-component pair. Missing: ",
      missing_text
    )
  }

  merged$study <- factor(merged$study, levels = studies)
  merged$component <- factor(merged$component, levels = components)
  merged <- merged[order(merged$study, merged$component), , drop = FALSE]

  decision_matrix <- matrix(
    merged$decision,
    nrow = length(studies),
    ncol = length(components),
    byrow = TRUE,
    dimnames = list(studies, components)
  )

  counts <- matrix(0L,
                   nrow = length(components),
                   ncol = length(decision_levels),
                   dimnames = list(components, decision_levels))

  for(ii in seq_along(components)) {
    comp_vals <- decision_matrix[, ii]
    comp_tab <- table(factor(comp_vals, levels = decision_levels))
    counts[ii, ] <- as.integer(comp_tab)
  }

  percentages <- counts / rowSums(counts) * 100

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)

  draw_study <- function() {
    rob_draw_study_panel(
      decision_matrix = decision_matrix,
      studies = studies,
      components = components,
      decision_levels = decision_levels,
      decision_colors = decision_colors,
      main_traffic = main_traffic,
      cex_axis = cex_axis,
      cex_main = cex_main,
      legend_position = study_legend_position,
      legend_title = study_legend_title,
      legend_inset = legend_inset,
      main_adj = main_traffic_adj
    )
  }

  draw_aggregate <- function() {
    rob_draw_aggregate_panel(
      percentages = percentages,
      components = components,
      decision_levels = decision_levels,
      decision_colors = decision_colors,
      main_aggregate = main_aggregate,
      cex_axis = cex_axis,
      cex_main = cex_main,
      aggregate_horizontal = aggregate_horizontal,
      legend_position = aggregate_legend_position,
      legend_title = aggregate_legend_title,
      legend_inset = legend_inset,
      main_adj = main_aggregate_adj
    )
  }

  if(plot == "both") {
    if(separate_plots) {
      graphics::layout(matrix(1, nrow = 1, ncol = 1))
      draw_study()
      graphics::layout(matrix(1, nrow = 1, ncol = 1))
      draw_aggregate()
    } else {
      panel_widths <- if(aggregate_horizontal) c(1.05, 1.35) else c(1.2, 1.1)
      graphics::layout(matrix(c(1, 2), nrow = 1), widths = panel_widths)
      draw_study()
      draw_aggregate()
    }
  } else if(plot == "study") {
    graphics::layout(matrix(1, nrow = 1, ncol = 1))
    draw_study()
  } else {
    graphics::layout(matrix(1, nrow = 1, ncol = 1))
    draw_aggregate()
  }

  invisible(list(
    decision_matrix = decision_matrix,
    counts = counts,
    percentages = percentages
  ))
}

rob_draw_study_panel <- function(decision_matrix,
                                 studies,
                                 components,
                                 decision_levels,
                                 decision_colors,
                                 main_traffic,
                                 cex_axis,
                                 cex_main,
                                 legend_position,
                                 legend_title,
                                 legend_inset,
                                 main_adj) {
  top_legend <- is.character(legend_position) &&
    length(legend_position) == 1L &&
    !is.na(legend_position) &&
    grepl("^top", legend_position)
  top_margin <- if(top_legend) 6 else 4
  rob_set_safe_mar(c(9, 7, top_margin, 1) + 0.1)
  n_study <- length(studies)
  n_comp <- length(components)
  y_at <- rev(seq_len(n_study))

  rob_plot_new_with_fallback()
  graphics::plot.window(
    xlim = c(0.5, n_comp + 0.5),
    ylim = c(0.5, n_study + 0.5),
    xaxs = "i",
    yaxs = "i"
  )

  for(jj in seq_len(n_comp)) {
    for(ii in seq_len(n_study)) {
      yy <- y_at[ii]
      graphics::rect(jj - 0.5, yy - 0.5, jj + 0.5, yy + 0.5,
                     col = "white", border = "gray85")
      dec <- decision_matrix[ii, jj]
      graphics::points(jj, yy,
                       pch = 21,
                       bg = decision_colors[dec],
                       col = "gray20",
                       cex = 2)
    }
  }

  graphics::axis(1,
                 at = seq_len(n_comp),
                 labels = components,
                 las = 2,
                 tick = FALSE,
                 cex.axis = cex_axis)
  graphics::axis(2,
                 at = y_at,
                 labels = studies,
                 las = 2,
                 tick = FALSE,
                 cex.axis = cex_axis)
  graphics::box()
  graphics::title(
    main = main_traffic,
    cex.main = cex_main,
    adj = main_adj,
    line = if(top_legend) 4.2 else 1
  )

  if(!identical(legend_position, "none")) {
    legend_call <- list(
      legend = decision_levels,
      pch = 21,
      pt.bg = decision_colors[decision_levels],
      horiz = TRUE,
      bty = "n",
      xpd = TRUE,
      cex = cex_axis,
      title = legend_title
    )
    if(top_legend) {
      legend_call <- c(
        legend_call,
        rob_top_legend_coordinates(legend_call, title_cex = cex_main)
      )
    } else if(is.numeric(legend_position) && length(legend_position) == 2L &&
       all(is.finite(legend_position))) {
      legend_call$x <- legend_position[[1]]
      legend_call$y <- legend_position[[2]]
    } else {
      legend_call$x <- legend_position
      legend_call$inset <- legend_inset
    }
    do.call(graphics::legend, legend_call)
  }
}

rob_draw_aggregate_panel <- function(percentages,
                                     components,
                                     decision_levels,
                                     decision_colors,
                                     main_aggregate,
                                     cex_axis,
                                     cex_main,
                                     aggregate_horizontal,
                                     legend_position,
                                     legend_title,
                                     legend_inset,
                                     main_adj) {
  top_legend <- is.character(legend_position) &&
    length(legend_position) == 1L &&
    !is.na(legend_position) &&
    grepl("^top", legend_position)
  top_margin <- if(top_legend) 6 else 4
  target_mar <- if(aggregate_horizontal) c(5, 9, top_margin, 1) + 0.1 else c(9, 4, top_margin, 1) + 0.1
  fallback_mar <- c(5, 4, max(3, top_margin - 1), 1) + 0.1

  rob_set_safe_mar(target_mar)

  bar_fun <- function() {
    if(aggregate_horizontal) {
      graphics::barplot(
        t(percentages),
        beside = FALSE,
        horiz = TRUE,
        col = decision_colors[decision_levels],
        border = "white",
        xlim = c(0, 100),
        xlab = "Percent",
        names.arg = components,
        las = 1,
        cex.names = cex_axis,
        cex.axis = cex_axis,
        main = ""
      )
    } else {
      graphics::barplot(
        t(percentages),
        beside = FALSE,
        col = decision_colors[decision_levels],
        border = "white",
        ylim = c(0, 100),
        ylab = "Percent",
        names.arg = components,
        las = 2,
        cex.names = cex_axis,
        cex.axis = cex_axis,
        main = ""
      )
    }
  }

  bp <- tryCatch(
    bar_fun(),
    error = function(e) {
      if(grepl("figure margins too large", conditionMessage(e), fixed = TRUE)) {
        rob_set_safe_mar(fallback_mar)
        return(bar_fun())
      }
      stop(e)
    }
  )

  if(aggregate_horizontal) {
    graphics::abline(v = seq(0, 100, by = 20), col = "gray90", lty = 1)
  } else {
    graphics::abline(h = seq(0, 100, by = 20), col = "gray90", lty = 1)
  }
  graphics::title(
    main = main_aggregate,
    cex.main = cex_main,
    adj = main_adj,
    line = if(top_legend) 4.2 else 1
  )

  for(ii in seq_len(nrow(percentages))) {
    cum <- 0
    for(jj in seq_len(ncol(percentages))) {
      seg <- percentages[ii, jj]
      if(seg >= 6) {
        if(aggregate_horizontal) {
          graphics::text(cum + seg / 2, bp[ii],
                         labels = paste0(round(seg), "%"),
                         cex = cex_axis * 0.9,
                         col = "black")
        } else {
          graphics::text(bp[ii], cum + seg / 2,
                         labels = paste0(round(seg), "%"),
                         cex = cex_axis * 0.9,
                         col = "black")
        }
      }
      cum <- cum + seg
    }
  }

  if(!identical(legend_position, "none")) {
    legend_call <- list(
      legend = decision_levels,
      fill = decision_colors[decision_levels],
      horiz = TRUE,
      bty = "n",
      xpd = TRUE,
      cex = cex_axis,
      title = legend_title
    )
    if(top_legend) {
      legend_call <- c(
        legend_call,
        rob_top_legend_coordinates(legend_call, title_cex = cex_main)
      )
    } else if(is.numeric(legend_position) && length(legend_position) == 2L &&
       all(is.finite(legend_position))) {
      legend_call$x <- legend_position[[1]]
      legend_call$y <- legend_position[[2]]
    } else {
      legend_call$x <- legend_position
      legend_call$inset <- legend_inset
    }
    do.call(graphics::legend, legend_call)
  }
}

rob_top_legend_coordinates <- function(legend_call, title_cex) {
  usr <- graphics::par("usr")
  y_span <- usr[4] - usr[3]
  legend_size <- do.call(graphics::legend, c(legend_call, list(x = 0, y = 0, plot = FALSE)))
  legend_height <- if(!is.null(legend_size$rect$h) && is.finite(legend_size$rect$h)) {
    legend_size$rect$h
  } else {
    graphics::strheight("M", units = "user", cex = title_cex) * 1.6
  }

  list(
    x = mean(usr[1:2]),
    y = usr[4] + legend_height + 0.06 * y_span,
    xjust = 0.5,
    yjust = 1
  )
}

rob_normalize_decision <- function(x) {
  x_clean <- gsub("[^a-z]", "", tolower(trimws(x)))

  out <- character(length(x_clean))

  low_idx <- x_clean %in% c("low", "lowrisk", "l")
  unclear_idx <- x_clean %in% c("unclear", "uncler", "uncertain", "someconcerns")
  high_idx <- x_clean %in% c("high", "highrisk", "h")

  out[low_idx] <- "Low"
  out[unclear_idx] <- "Unclear"
  out[high_idx] <- "High"

  bad_idx <- !(low_idx | unclear_idx | high_idx)
  if(any(bad_idx)) {
    bad_vals <- unique(x[bad_idx])
    stop(
      "Unknown decision value(s): ",
      paste(bad_vals, collapse = ", "),
      ". Allowed values are Low, Unclear, and High."
    )
  }

  out
}

rob_set_safe_mar <- function(target_mar) {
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

rob_plot_new_with_fallback <- function() {
  tryCatch(
    graphics::plot.new(),
    error = function(e) {
      if(grepl("figure margins too large", conditionMessage(e), fixed = TRUE)) {
        rob_set_safe_mar(c(5, 4, 3, 1) + 0.1)
        return(graphics::plot.new())
      }
      stop(e)
    }
  )
}
