#' Forest Plot for Meta-Analysis Results
#'
#' Generates a forest plot from a meta-analysis result object, optionally grouped by a specified subgrouping variable.
#'
#' @param mars_object A fitted mars object.
#' @param subgroups Optional. Name of the column in \code{mars_object$data} to use as subgroup variable.
#' @param z_dist Logical. Whether to use the normal distribution for confidence intervals. If \code{FALSE}, uses the t-distribution.
#' @param xlab Label for the x-axis. Defaults to "Effect Size".
#' @param main Title of the forest plot. Defaults to "Forest Plot".
#' @param study_header Label for the column showing study names. Defaults to "Study".
#' @param subgroup_header Label for the subgroup column (if used). Defaults to "Group".
#' @param es_header Label for the effect size column. Defaults to "ES (SE)".
#' @param note Optional. Text or named list providing a summary note (for
#'   example, effect, SE, \eqn{\tau^2}, \eqn{I^2}).
#' @param ci_level Confidence level for the interval bounds. Defaults to 0.95.
#' @param marker_scale Numeric multiplier for marker size. Defaults to 2.
#' @param font_cex Numeric scaling for text labels. Defaults to 0.8.
#' @param legend_position Legend position for subgroup labels. Use `"none"` to hide.
#' @param legend_title Optional subgroup legend title.
#' @param legend_inset Numeric inset passed to \code{\link[graphics]{legend}}.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#'
#' @return A base R forest plot is rendered to the current graphics device.
#'
#' @details
#' The function sorts studies by effect size and draws each study as a point with a confidence interval.
#' If \code{subgroups} is provided, distinct plot symbols are used for each group and a legend is added.
#' Optionally, a summary note can be added below the plot using the \code{note} argument.
#'
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' forest_plot(fit, subgroups = "setting")
#' }
#' @importFrom graphics legend box text segments abline mtext
#' @importFrom stats qt
#' @export
forest_plot <- function(mars_object,
                        subgroups = NULL,
                        z_dist = TRUE,
                        xlab = "Effect Size",
                        main = "Forest Plot",
                        study_header = "Study",
                        subgroup_header = "Group",
                        es_header = "ES (SE)",
                        note = NULL,
                        ci_level = 0.95,
                        marker_scale = 2,
                        font_cex = 0.8,
                        legend_position = "top",
                        legend_title = NULL,
                        legend_inset = c(0, -0.2),
                        main_adj = 0.5,
                        main_line = NULL) {

  # Create data frame
  data <- data.frame(
    study_ids = mars_object[['data']][[mars_object[['study_id']]]],
    effect_sizes = mars_object[['data']][[mars_object[['outcome_name']]]],
    weights = diag(mars_object[['weight_matrix']]),
    stringsAsFactors = FALSE
  )

  if(!is.null(subgroups)) {
    data[[subgroups]] <- mars_object[['data']][[subgroups]]
  }

  # Sort by effect size
  data <- data[order(data[['effect_sizes']]), ]

  # Calculate SE from CI level
  alpha <- 1 - ci_level
  if(z_dist) {
    quantile <- qnorm(1 - alpha / 2)
  } else {
    quantile <- qt(1 - alpha / 2, df = nrow(data) - 2)
  }

  data[['SE']] <- sqrt(1/data[['weights']])

  data[['lower_ci']] <- data[['effect_sizes']] - data[['SE']] * quantile
  data[['upper_ci']] <- data[['effect_sizes']] + data[['SE']] * quantile

  # Normalize point sizes
  point_sizes <- data[['weights']] / max(data[['weights']]) * marker_scale

  # Marker types
  pch_values <- if (is.null(subgroups)) {
    rep(19, nrow(data))
  } else {
    factor_map <- as.numeric(factor(data[[subgroups]]))
    pch_list <- c(19, 17, 15, 18, 0, 1, 2, 3, 4, 5, 6)  # Extend this list if needed
    if (length(pch_list) < length(unique(factor_map))) {
      stop("Not enough pch symbols defined for the number of groups.")
    }
    pch_list[factor_map]
  }


  # Layout variables
  n <- nrow(data)
  y_pos <- 1:n
  x_es_label <- max(data[['upper_ci']]) + 0.4
  xlim_max <- x_es_label + 0.4
  note_margin <- if (!is.null(note)) 1.8 else 1.5

  # Plot
  plot(data[['effect_sizes']], y_pos,
       xlim = c(min(data[['lower_ci']]) - 1.2, xlim_max),
       ylim = c(0.5, n + note_margin),
       xlab = xlab, ylab = "", axes = FALSE,
       pch = pch_values, cex = point_sizes,
       main = "", cex.main = font_cex + 0.2, cex.lab = font_cex, cex.axis = font_cex)
  title_args <- list(main = main, cex.main = font_cex + 0.2, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)

  if (!is.null(subgroups) && !identical(legend_position, "none")) {

    # # Get the unique subgroup labels and corresponding pch values
    subgroup_labels <- levels(factor(data[[subgroups]]))
    factor_map <- as.numeric(factor(data[[subgroups]]))
    unique_pch_values <- unique(pch_values[match(1:length(subgroup_labels), factor_map)])

    graphics::legend(legend_position,
           legend = subgroup_labels,
           pch = unique_pch_values,
           horiz = TRUE,
           cex = font_cex,
           pt.cex = 1.2,
           x.intersp = 0.3,
           y.intersp = 0.3,
            bty = "n",
           title = legend_title,
           inset = legend_inset)
    # legend_x <- max(data[['lower_ci']]) -2.5
    # legend_y <- n + 8  # topmost y position
    #
    # legend(x = legend_x, y = legend_y,
    #        legend = subgroup_labels,
    #        pch = unique_pch_values,
    #        #title = subgroups,
    #        cex = font_cex,
    #        x.intersp = 0.8,      # horizontal space between symbol and label
    #        y.intersp = 0.2,      # vertical space between rows
    #        pt.cex = 1.2,
    #        bty = "n",
    #        title = NULL)
    # text(x = legend_out[['rect']][['left']],
    #      y = legend_out[['rect']][['top']] + 0.5,  # adjust this offset as needed
    #      labels = subgroups,
    #      font = 2,                        # bold
    #      cex = font_cex, adj = 0)
  }

  # X-axis
  #axis(1, cex.axis = font_cex)
  box()

  # Labels on left: study ID (outer), then subgroup
  text(x = min(data[['lower_ci']]) - 1.1, y = y_pos, labels = data[['study_ids']], pos = 4, xpd = TRUE, cex = font_cex)

  if (!is.null(subgroups)) {
    text(x = min(data[['lower_ci']]) - 0.7, y = y_pos, labels = data[[subgroups]], pos = 4, xpd = TRUE, font = 3, cex = font_cex)
    # Headers
    text(x = min(data[['lower_ci']]) - 1.1, y = n + 1.2, labels = study_header, font = 2, pos = 4, xpd = TRUE, cex = font_cex)
    text(x = min(data[['lower_ci']]) - 0.7, y = n + 1.2, labels = subgroup_header, font = 2, pos = 4, xpd = TRUE, cex = font_cex)
  } else {
    text(x = min(data[['lower_ci']]) - 1.1, y = n + 1.2, labels = study_header, font = 2, pos = 4, xpd = TRUE, cex = font_cex)
  }

  # Confidence intervals
  segments(data[['lower_ci']], y_pos, data[['upper_ci']], y_pos)

  # Line at 0
  abline(v = 0, lty = 2)

  # ES (SE) labels
  es_labels <- sprintf("%.2f (%.2f)", data[['effect_sizes']], data[['SE']])
  text(x = x_es_label, y = y_pos, labels = es_labels, pos = 4, cex = font_cex)

  # Header for ES (SE)
  text(x = x_es_label, y = n + 1.2, labels = es_header, font = 2, pos = 4, cex = font_cex)

  # Add note if provided
  if (!is.null(note)) {
    note_text <- if (is.character(note)) {
      note
    } else if (is.list(note) || is.vector(note)) {
      # Try to format named stats
      parts <- c()
      if (!is.null(note[['effect']])) parts <- c(parts, bquote("Overall ES" == .(sprintf("%.2f", note[['effect']]))))
      if (!is.null(note[['se']]))     parts <- c(parts, bquote("SE" == .(sprintf("%.2f", note[['se']]))))
      if (!is.null(note[['tau2']]))   parts <- c(parts, bquote(tau^2 == .(sprintf("%.2f", note[['tau2']]))))
      if (!is.null(note[['I2']]))     parts <- c(parts, bquote(I^2 == .(sprintf("%.1f%%", note[['I2']] * 100))))
      paste(parts, collapse = ", ")
    } else {
      warning("Unrecognized format for note. Expected character or named list.")
      ""
    }
    mtext(note_text, side = 1, line = 4, cex = font_cex, adj = 0)
  }
} # end  forest plot function

#' Forest Plot for Network Meta-analysis Effects
#'
#' Draws a forest plot for one effect type from a fitted
#' \code{\link{network_meta}} object.
#'
#' @param nma_object A fitted object returned by \code{\link{network_meta}}.
#' @param effect_type One of \code{"total"}, \code{"direct"}, or \code{"indirect"}.
#' @param ci_level Confidence level for interval bounds. Defaults to \code{0.95}.
#' @param order_by Ordering rule for rows. One of \code{"effect"},
#'   \code{"abs_effect"}, or \code{"comparison"}.
#' @param decreasing Logical; whether to reverse the selected order.
#' @param xlab Label for x-axis.
#' @param main Optional title. If \code{NULL}, an automatic title is used.
#' @param ref_line Vertical reference line location. Defaults to \code{0}.
#' @param point_col Point color.
#' @param ci_col Confidence interval line color.
#' @param ci_lty Confidence interval line type.
#' @param ci_lwd Confidence interval line width.
#' @param point_pch Point symbol.
#' @param point_cex Point size scaling.
#' @param label_cex Label size scaling.
#' @param right_digits Number of digits shown in right-side labels.
#' @param right_header Optional header shown above the right-side CI label column.
#'   If \code{NULL}, a header is built from \code{ci_level}.
#' @param ref_col Color of the vertical reference line.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#'
#' @return Invisibly returns the plotted data frame.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_forest_plot(nma_fit, effect_type = "total")
#' }
#'
#' @param strata Named list selecting fitted outcome/time values.
#' @param facet Draw separate panels for outcome/time strata; otherwise include strata in labels.
#' @param prediction Add dashed prediction intervals for total effects.
#' @param benefit_direction Optional `higher` or `lower` interpretation for axis labels.
#' @param label_width Approximate character width for wrapping comparison labels.
#' @param comparisons `all` (default) displays all stored pairs; `reference`
#'   displays each treatment minus the fitted reference. Estimates and interval
#'   endpoints are reoriented together; fitted data and test families are unchanged.
#' @details Intervals are recalculated at the requested confidence level using
#'   the fitted contrast degrees of freedom. Missing evidence is labelled explicitly.
#'   Facets share a horizontal scale. Increase export height for multiple panels.
#' @export
network_forest_plot <- function(nma_object,
                                effect_type = c("total", "direct", "indirect"),
                                ci_level = 0.95,
                                order_by = c("effect", "abs_effect", "comparison"),
                                decreasing = FALSE,
                                xlab = NULL,
                                main = NULL,
                                ref_line = 0,
                                point_col = "#0B1F3A",
                                ci_col = "#2E5A88",
                                ci_lty = 1,
                                ci_lwd = 2,
                                point_pch = 19,
                                point_cex = 1,
                                label_cex = 0.8,
                                right_digits = 3,
                                right_header = NULL,
                                ref_col = "gray55",
                                main_adj = 0.5,
                                main_line = NULL,
                                strata = NULL, facet = TRUE, prediction = FALSE,
                                benefit_direction = NULL, label_width = 32,
                                comparisons = c("all", "reference")) {
  effect_type <- match.arg(effect_type); order_by <- match.arg(order_by)
  comparisons <- match.arg(comparisons)
  nma_object <- nma_plot_select(nma_object,strata)
  intervals <- nma_plot_intervals(nma_object,effect_type,ci_level)
  e <- nma_object$effects
  dat <- data.frame(comparison=e$.comparison,panel=e$.panel,intervals,
                    .source_row=seq_len(nrow(e)))
  reverse <- rep(FALSE,nrow(e))
  if(comparisons=="reference") {
    keep <- e$treatment_1==nma_object$reference | e$treatment_2==nma_object$reference
    reverse <- e$treatment_2==nma_object$reference
    dat$estimate[reverse] <- -dat$estimate[reverse]
    lower <- dat$lower
    dat$lower[reverse] <- -dat$upper[reverse]
    dat$upper[reverse] <- -lower[reverse]
    other <- ifelse(reverse,e$treatment_1,e$treatment_2)
    dat$comparison <- paste(other,"-",nma_object$reference)
    dat <- dat[keep,,drop=FALSE]
    if(!nrow(dat)) stop("No fitted contrasts involve the reference treatment.")
  }
  dat <- nma_plot_order_data(dat,order_by,decreasing)
  row_order <- dat$.source_row
  dat$.source_row <- NULL
  dat[[effect_type]] <- dat$estimate
  dat[[paste0(effect_type,"_lower")]] <- dat$lower
  dat[[paste0(effect_type,"_upper")]] <- dat$upper
  if(prediction) {
    if(effect_type != "total") stop("Prediction intervals are available only for total effects.")
    pred <- network_prediction_intervals(nma_object,level=ci_level)
    dat$prediction_lower <- pred$prediction_lower[row_order]
    dat$prediction_upper <- pred$prediction_upper[row_order]
    flipped <- reverse[row_order]
    lower <- dat$prediction_lower
    dat$prediction_lower[flipped] <- -dat$prediction_upper[flipped]
    dat$prediction_upper[flipped] <- -lower[flipped]
  }
  xlab <- nma_plot_axis_label(nma_object,xlab,benefit_direction)
  title <- if(is.null(main)) paste(tools::toTitleCase(effect_type),"effects") else main
  nma_forest_panels(nma_object,dat,facet,function(part,panel)
    nma_draw_network_forest(part,effect_type,ci_level,
      paste(c(title,panel),collapse=" - "),xlab,
      stats::setNames(list(ci_col),effect_type),stats::setNames(list(point_pch),effect_type),
      stats::setNames(list(ci_lty),effect_type),lwd=ci_lwd,point_cex=point_cex,label_cex=label_cex,
      digits=right_digits,ref_line=ref_line,ref_col=ref_col,prediction=prediction,
      label_width=label_width,main_adj=main_adj,main_line=main_line,right_header=right_header,point_colors=stats::setNames(list(point_col),effect_type),
      note=nma_plot_inference_note(nma_object,effect_type,prediction)))
  invisible(dat)
}

#' Overlay Forest Plot for Direct, Indirect, and Total Network Effects
#'
#' Draws a comparison-level forest plot with nearly overlapping lines for direct,
#' indirect, and total effects from a fitted \code{\link{network_meta}} object.
#'
#' @param nma_object A fitted object returned by \code{\link{network_meta}}.
#' @param ci_level Confidence level for interval bounds. Defaults to \code{0.95}.
#' @param order_by Ordering rule for rows. One of \code{"total"},
#'   \code{"abs_total"}, or \code{"comparison"}.
#' @param decreasing Logical; whether to reverse the selected order.
#' @param xlab Label for x-axis.
#' @param main Plot title.
#' @param ref_line Vertical reference line location. Defaults to \code{0}.
#' @param line_offsets Named numeric vector for vertical offsets of
#'   \code{direct}, \code{total}, and \code{indirect} rows.
#' @param colors Named color vector for \code{direct}, \code{total}, and
#'   \code{indirect}.
#' @param pch Named point-symbol vector for \code{direct}, \code{total}, and
#'   \code{indirect}.
#' @param line_types Named line-type vector for \code{direct}, \code{total},
#'   and \code{indirect}.
#' @param line_lwd Confidence interval line width.
#' @param point_cex Point size scaling.
#' @param label_cex Label size scaling.
#' @param right_label One of \code{"all"}, \code{"total"}, or \code{"none"}
#'   for right-side annotation columns.
#' @param right_digits Number of digits shown in right-side labels.
#' @param ref_col Color of the vertical reference line.
#' @param legend_position Legend position. Use `"bottom"` for default outside
#'   placement, a standard base-R legend keyword, numeric coordinates, or `"none"`.
#' @param legend_title Optional legend title.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#'
#' @return Invisibly returns the plotted data frame.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_forest_overlay_plot(nma_fit)
#' }
#'
#' @param strata Named list selecting fitted outcome/time values.
#' @param facet Draw separate panels for outcome/time strata.
#' @param prediction Add dashed prediction intervals for total effects.
#' @param benefit_direction Optional `higher` or `lower` interpretation for axis labels.
#' @param label_width Approximate character width for wrapping comparison labels.
#' @details Intervals are recalculated at the requested confidence level using
#'   the fitted contrast degrees of freedom. Missing evidence is labelled explicitly.
#'   Facets share a horizontal scale. Increase export height for multiple panels.
#' @export
network_forest_overlay_plot <- function(nma_object,
                                        ci_level = 0.95,
                                        order_by = c("total", "abs_total", "comparison"),
                                        decreasing = FALSE,
                                        xlab = NULL,
                                        main = "Direct, Indirect, and Total Effects",
                                        ref_line = 0,
                                        line_offsets = c(direct = -0.14, total = 0, indirect = 0.14),
                                        colors = c(direct = "#2C7FB8", total = "#111111", indirect = "#D95F0E"),
                                        pch = c(direct = 15, total = 19, indirect = 17),
                                        line_types = c(direct = 2, total = 1, indirect = 3),
                                        line_lwd = 2,
                                        point_cex = 0.8,
                                        label_cex = 0.8,
                                        right_label = c("all", "total", "none"),
                                        right_digits = 3,
                                        ref_col = "gray55",
                                        legend_position = "bottom",
                                        legend_title = NULL,
                                        main_adj = 0.5,
                                        main_line = NULL,
                                strata = NULL, facet = TRUE, prediction = FALSE,
                                benefit_direction = NULL, label_width = 32) {
  order_by <- match.arg(order_by); right_label <- match.arg(right_label)
  nma_object <- nma_plot_select(nma_object,strata)
  dat <- data.frame(comparison=nma_object$effects$.comparison,panel=nma_object$effects$.panel)
  types <- c("direct","total","indirect")
  for(tp in types) {
    ints <- nma_plot_intervals(nma_object,tp,ci_level)
    dat[[tp]] <- ints$estimate; dat[[paste0(tp,"_se")]] <- ints$se
    dat[[paste0(tp,"_lower")]] <- ints$lower; dat[[paste0(tp,"_upper")]] <- ints$upper
    dat[[paste0(tp,"_df")]] <- ints$df
  }
  ord <- switch(order_by,total=order(dat$total,decreasing=decreasing,na.last=TRUE),
    abs_total=order(abs(dat$total),decreasing=decreasing,na.last=TRUE),comparison=order(dat$comparison,decreasing=decreasing))
  if(prediction) {
    pred <- network_prediction_intervals(nma_object,level=ci_level)
    dat$prediction_lower <- pred$prediction_lower;dat$prediction_upper <- pred$prediction_upper
  }
  dat <- dat[ord,,drop=FALSE]
  xlab <- nma_plot_axis_label(nma_object,xlab,benefit_direction)
  nma_forest_panels(nma_object,dat,facet,function(part,panel)
    nma_draw_network_forest(part,types,ci_level,paste(c(main,panel),collapse=" - "),xlab,
       as.list(colors),as.list(pch),as.list(line_types),lwd=line_lwd,point_cex=point_cex,label_cex=label_cex,
       right_types=switch(right_label,all=types,total="total",none=character()),digits=right_digits,
       offsets=line_offsets,ref_line=ref_line,ref_col=ref_col,prediction=prediction,label_width=label_width,
       legend=TRUE,legend_title=legend_title,legend_position=legend_position,main_adj=main_adj,main_line=main_line,
       note=nma_plot_inference_note(nma_object,types,prediction)))
  invisible(dat)
}

nma_plot_check_input <- function(nma_object) {
  if(!inherits(nma_object, "nma_mars")) {
    stop("nma_object must be a fitted object returned by network_meta().")
  }
  if(is.null(nma_object[["effects"]]) || !is.data.frame(nma_object[["effects"]])) {
    stop("nma_object$effects must be present and be a data frame.")
  }
}

nma_plot_order_data <- function(dat, order_by, decreasing) {
  ord <- switch(
    order_by,
    effect = order(dat$estimate, decreasing = decreasing),
    abs_effect = order(abs(dat$estimate), decreasing = decreasing),
    comparison = order(dat$comparison, decreasing = decreasing)
  )
  dat[ord, , drop = FALSE]
}

#' Heatmap for Network Contribution Matrix
#'
#' Draws a base R heatmap from the \code{contribution_matrix} stored in a fitted
#' \code{\link{network_meta}} object.
#'
#' @param nma_object A fitted object returned by \code{\link{network_meta}}.
#' @param main Plot title.
#' @param xlab Label for the x-axis.
#' @param ylab Label for the y-axis.
#' @param low Color for low contributions.
#' @param mid Color for mid contributions.
#' @param high Color for high contributions.
#' @param n_colors Number of colors in the gradient.
#' @param show_values Logical; if \code{TRUE}, cell percentages are printed.
#' @param value_digits Digits for printed percentages.
#' @param value_cex Text size for printed percentages.
#' @param text_col Color for printed values.
#' @param show_legend Logical; if \code{TRUE}, draws the heatmap color legend.
#' @param legend_side Side for the color legend: \code{"right"} or \code{"left"}.
#' @param legend_title Title for the heatmap color legend.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#'
#' @return Invisibly returns the contribution matrix used in the plot.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_contribution_heatmap(nma_fit)
#' }
#'
#' @param strata Named list selecting fitted outcome/time values.
#' @param limits Fixed color scale, default 0 to 100 percent.
#' @param comparisons `all` (default) shows all network pairs; `reference`
#'   restricts the heatmap to contrasts with the fitted reference, labeling them
#'   treatment minus reference. Variance shares are invariant to contrast sign.
#'   The fitted object and stored contribution matrix remain unchanged.
#' @export
network_contribution_heatmap <- function(nma_object,
                                         main = NULL,
                                         xlab = NULL,
                                         ylab = "Network Comparison",
                                         low = "#F7FBFF",
                                         mid = "#6BAED6",
                                         high = "#08306B",
                                         n_colors = 100,
                                         show_values = FALSE,
                                         value_digits = 1,
                                         value_cex = 0.6,
                                         text_col = "#111111",
                                         show_legend = TRUE,
                                         legend_side = c("right", "left"),
                                         legend_title = NULL,
                                         main_adj = 0.5,
                                         main_line = NULL,
                                         strata = NULL, limits = c(0,100),
                                         comparisons = c("all","reference")) {
  comparisons <- match.arg(comparisons)
  nma_object <- nma_plot_select(nma_object,strata)
  if(comparisons=="reference") {
    e <- nma_object$effects
    keep <- e$treatment_1==nma_object$reference | e$treatment_2==nma_object$reference
    nma_object$effects <- e[keep,,drop=FALSE]
    other <- ifelse(e$treatment_1==nma_object$reference,e$treatment_2,e$treatment_1)
    nma_object$effects$.comparison <- paste(other[keep],"-",nma_object$reference)
    if(!nrow(nma_object$effects)) stop("No fitted contrasts involve the reference treatment.")
  }
  is_study <- inherits(nma_object,"nma_coherent")
  if(is.null(xlab)) xlab <- if(is_study) "Study" else "Direct comparison estimate"
  if(is.null(main)) main <- if(is_study) "Study shares of model-based contrast variance (%)" else "Network contribution matrix (%)"
  if(is.null(legend_title)) legend_title <- "Percent"
  legend_side <- match.arg(legend_side)
  if(!inherits(nma_object, "nma_mars")) {
    stop("nma_object must be a fitted object returned by network_meta().")
  }
  mat <- nma_object[["contribution_matrix"]]
  if(is.null(mat) || !is.matrix(mat)) {
    stop("nma_object$contribution_matrix must be present and be a matrix.")
  }
  if(nrow(mat) == 0 || ncol(mat) == 0) {
    stop("nma_object$contribution_matrix is empty.")
  }

  mat <- mat[nma_object$effects$.plot_row,,drop=FALSE]
  display_rows <- paste(nma_object$effects$.comparison,nma_object$effects$.panel,sep=" | ")
  if(length(limits)!=2 || any(!is.finite(limits)) || limits[1]>=limits[2]) stop("limits must be two increasing finite values.")
  if(any(!is.finite(mat)) || any(mat<limits[1] | mat>limits[2])) stop("Contributions fall outside the requested color limits.")
  pal <- grDevices::colorRampPalette(c(low, mid, high))(n_colors)
  zlim <- limits

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  mar <- old_par$mar
  x_labels <- colnames(mat)
  y_labels <- rev(display_rows)
  x_axis_cex <- max(0.55, min(1, 8 / max(nchar(x_labels), 1L)))
  y_axis_cex <- max(0.55, min(1, 26 / max(nchar(y_labels), 1L)))
  mar[1] <- max(mar[1], 8 + 2 * x_axis_cex)
  label_lines <- max(graphics::strwidth(y_labels,units="inches",cex=y_axis_cex)) /
    (graphics::par("csi") * graphics::par("mex"))
  mar[2] <- max(mar[2], 3 + label_lines)
  mar[4] <- max(mar[4], if(show_legend) 9 else 4)
  graphics::par(mar = mar, xpd = NA)

  nr <- nrow(mat)
  nc <- ncol(mat)
  x <- seq_len(nc)
  y <- seq_len(nr)
  z <- mat[nr:1, , drop = FALSE]

  graphics::image(
    x = x,
    y = y,
    z = t(z),
    col = pal,
    zlim = zlim,
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = ""
  )
  title_args <- list(main = main, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)

  graphics::axis(1, at = x, labels = x_labels, las = 2, cex.axis = x_axis_cex)
  graphics::axis(2, at = y, labels = y_labels, las = 1, cex.axis = y_axis_cex)
  graphics::title(xlab = xlab, line = 6)
  graphics::title(ylab = ylab, line = mar[2]-1)
  graphics::box()

  if(isTRUE(show_legend)) {
    usr <- graphics::par("usr")
    if(legend_side == "right") {
      lx1 <- usr[2] + 0.03 * (usr[2] - usr[1])
      lx2 <- usr[2] + 0.08 * (usr[2] - usr[1])
      axis_side <- 4
    } else {
      lx1 <- usr[1] - 0.08 * (usr[2] - usr[1])
      lx2 <- usr[1] - 0.03 * (usr[2] - usr[1])
      axis_side <- 2
    }
    graphics::rasterImage(
      as.raster(matrix(rev(pal), ncol = 1)),
      xleft = lx1, ybottom = usr[3],
      xright = lx2, ytop = usr[4]
    )
    graphics::axis(axis_side, pos=if(legend_side=="right") lx2 else lx1, at = seq(usr[3], usr[4], length.out = 5),
                   labels = sprintf(paste0("%.", value_digits, "f"), seq(zlim[1], zlim[2], length.out = 5)),
                   las = 2)
    if(!is.null(legend_title) && nzchar(legend_title)) {
      title_x <- (lx1 + lx2) / 2
      title_y <- usr[4] + 0.04 * (usr[4] - usr[3])
      graphics::text(title_x, title_y, labels = legend_title, cex = 0.9, xpd = NA)
    }
  }

  if(show_values) {
    for(ii in seq_len(nr)) {
      for(jj in seq_len(nc)) {
        val <- mat[ii, jj]
        if(is.finite(val)) {
          yy <- nr - ii + 1
          graphics::text(jj, yy, labels = formatC(val, digits = value_digits, format = "f"),
                         cex = value_cex, col = text_col)
        }
      }
    }
  }

  invisible(mat)
}

#' Base R Network Graph for Network Meta-analysis
#'
#' Draws a treatment network graph from the direct comparisons in a fitted
#' \code{\link{network_meta}} object. Node size and edge width can be scaled by
#' available direct evidence, similar to common network meta-analysis graph
#' displays, without requiring graph plotting dependencies.
#'
#' @param nma_object A fitted object returned by \code{\link{network_meta}}.
#' @param main Plot title.
#' @param node_size Counts unique studies containing a treatment for `studies`;
#'   `effects` counts supplied contrast rows involving that treatment. Scale nodes by \code{"studies"}, \code{"effects"}, or draw
#'   unweighted nodes with \code{"equal"}.
#' @param edge_width For `studies`, count unique studies containing both arms in
#'   a common outcome/time measurement. Implied multi-arm pairs are included.
#'   `effects` counts supplied pairwise rows (which can be zero). Scale edges by \code{"studies"}, \code{"effects"}, or draw
#'   unweighted edges with \code{"equal"}.
#' @param layout Currently \code{"circle"}.
#' @param node_cex_range Numeric length-2 range for scaled node sizes.
#' @param edge_lwd_range Numeric length-2 range for scaled edge widths.
#' @param node_col Node fill color.
#' @param node_border Node border color.
#' @param edge_col Edge color.
#' @param label_col Treatment label color.
#' @param label_cex Treatment label size.
#' @param label_position Treatment label placement: `outside` (default) moves
#'   labels radially outside the circular network; `above`, `below`, `left`,
#'   `right`, or `center` place labels relative to each node.
#' @param label_offset Additional gap beyond the node, in plot-coordinate units
#'   (the circular layout has radius one). Ignored for `center`.
#' @param edge_label Logical; if \code{TRUE}, print edge weights near edge
#'   midpoints, moving slightly along edges when needed to avoid crossings.
#' @param edge_label_cex Edge label size.
#' @param edge_label_col Edge label color.
#' @param edge_label_offset Signed perpendicular gap between study counts and
#'   their edges, in plot-coordinate units. Use zero to keep counts on edges.
#' @param edge_label_bg Background color behind study counts, drawn after all
#'   edges to keep lines from crossing text. Use `NA` for no background.
#' @param xlim,ylim Optional plot limits.
#' @param ... Additional arguments passed to \code{\link[graphics]{plot}}.
#'
#' @return Invisibly returns a list with \code{nodes} and \code{edges} data
#'   frames used for plotting.
#'   `node_labels` and `edge_labels` give the displayed label coordinates.
#'   Label placement changes only the display, not evidence counts or estimates.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_graph_plot(nma_fit)
#' }
#'
#' @param strata Named list selecting fitted outcome/time values.
#' @param show_multiarm Shade distinct multi-arm study designs.
#' @export
network_graph_plot <- function(nma_object,
                               main = "Treatment Network",
                               node_size = c("studies", "effects", "equal"),
                               edge_width = c("studies", "effects", "equal"),
                               layout = c("circle"),
                               node_cex_range = c(2, 7),
                               edge_lwd_range = c(1, 8),
                               node_col = "#9ECAE1",
                               node_border = "#08519C",
                               edge_col = "#4D4D4D",
                               label_col = "#111111",
                               label_cex = 0.9,
                               edge_label = FALSE,
                               edge_label_cex = 0.75,
                               edge_label_col = "#333333",
                               xlim = NULL,
                               ylim = NULL,
                               ...,
                               strata = NULL, show_multiarm = FALSE,
                               label_position = c("outside","above","below","left","right","center"),
                               label_offset = 0.06, edge_label_offset = 0.04,
                               edge_label_bg = "white") {
  nma_object <- nma_plot_select(nma_object,strata)
  node_size <- match.arg(node_size)
  edge_width <- match.arg(edge_width)
  layout <- match.arg(layout)
  label_position <- match.arg(label_position)
  if(!is.numeric(label_offset) || length(label_offset)!=1L || !is.finite(label_offset) || label_offset<0)
    stop("label_offset must be one finite nonnegative number.")
  if(!is.numeric(edge_label_offset) || length(edge_label_offset)!=1L || !is.finite(edge_label_offset))
    stop("edge_label_offset must be one finite number.")
  nma_plot_check_input(nma_object)

  graph_dat <- nma_network_graph_data(
    nma_object = nma_object,
    node_size = node_size,
    edge_width = edge_width,
    layout = layout
  )
  nodes <- graph_dat$nodes
  edges <- graph_dat$edges
  if(nrow(nodes) == 0L) {
    stop("No treatments are available to plot.")
  }
  if(nrow(edges) == 0L) {
    stop("No direct comparisons are available to plot.")
  }

  node_cex <- sqrt(nma_rescale_range(nodes$weight, node_cex_range^2))
  edge_lwd <- nma_rescale_range(edges$weight, edge_lwd_range)
  if(is.null(xlim)) {
    xlim <- range(nodes$x, finite = TRUE) + c(-0.55, 0.55)
  }
  if(is.null(ylim)) {
    ylim <- range(nodes$y, finite = TRUE) + c(-0.55, 0.55)
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  mar <- old_par$mar
  mar[1] <- max(mar[1], 2)
  mar[2] <- max(mar[2], 2)
  mar[3] <- max(mar[3], 3)
  mar[4] <- max(mar[4], 2)
  graphics::par(mar = mar, xpd = NA)

  graphics::plot(
    nodes$x, nodes$y,
    type = "n",
    axes = FALSE,
    xlab = "",
    ylab = "",
    xlim = xlim,
    ylim = ylim,
    asp = 1,
    main = main,
    ...
  )

  multiarm_keys <- vapply(graph_dat$multiarm,function(m) paste(m$treatments,collapse=" | "),character(1))
  if(isTRUE(show_multiarm)) for(m in graph_dat$multiarm[!duplicated(multiarm_keys)]) {
    ii <- match(m$treatments,nodes$treatment)
    graphics::polygon(nodes$x[ii],nodes$y[ii],col=grDevices::adjustcolor("#56B4E9",alpha.f=.12),
                      border=grDevices::adjustcolor("#0072B2",alpha.f=.4),lty=2)
  }
  node_index <- match(edges$treatment_1, nodes$treatment)
  node_index_2 <- match(edges$treatment_2, nodes$treatment)
  for(ii in seq_len(nrow(edges))) {
    graphics::segments(
      nodes$x[node_index[ii]], nodes$y[node_index[ii]],
      nodes$x[node_index_2[ii]], nodes$y[node_index_2[ii]],
      lwd = edge_lwd[ii],
      col = grDevices::adjustcolor(edge_col, alpha.f = 0.65)
    )
  }

  graphics::points(
    nodes$x, nodes$y,
    pch = 21,
    bg = node_col,
    col = node_border,
    cex = node_cex,
    lwd = 1.2
  )
  direction <- switch(label_position,
    outside = cbind(nodes$x,nodes$y)/sqrt(nodes$x^2+nodes$y^2),
    above = cbind(rep(0,nrow(nodes)),1), below = cbind(rep(0,nrow(nodes)),-1),
    left = cbind(rep(-1,nrow(nodes)),0), right = cbind(rep(1,nrow(nodes)),0),
    center = matrix(0,nrow(nodes),2))
  # Account for drawn node size on this device, as well as the requested gap.
  symbol_inches <- .1875*graphics::par("cin")[2]*graphics::par("cex")*node_cex
  radius_x <- abs(graphics::grconvertX(symbol_inches,"inches","user")-
                    graphics::grconvertX(0,"inches","user"))
  radius_y <- abs(graphics::grconvertY(symbol_inches,"inches","user")-
                    graphics::grconvertY(0,"inches","user"))
  node_labels <- data.frame(treatment=nodes$treatment,
    x=nodes$x+direction[,1]*(radius_x+label_offset),
    y=nodes$y+direction[,2]*(radius_y+label_offset),
    adj_x=ifelse(abs(direction[,1])<.1,.5,ifelse(direction[,1]>0,0,1)),
    adj_y=ifelse(abs(direction[,2])<.1,.5,ifelse(direction[,2]>0,0,1)))
  labels <- vapply(nodes$treatment,function(s) paste(strwrap(s,24),collapse="\n"),character(1))
  for(i in seq_len(nrow(nodes))) graphics::text(node_labels$x[i],node_labels$y[i],
    labels=labels[i],adj=c(node_labels$adj_x[i],node_labels$adj_y[i]),cex=label_cex,col=label_col)
  dx <- nodes$x[node_index_2]-nodes$x[node_index]
  dy <- nodes$y[node_index_2]-nodes$y[node_index]
  distance <- sqrt(dx^2+dy^2)
  edge_labels <- data.frame(treatment_1=edges$treatment_1,treatment_2=edges$treatment_2,
    weight=edges$weight,
    x=(nodes$x[node_index]+nodes$x[node_index_2])/2-edge_label_offset*dy/distance,
    y=(nodes$y[node_index]+nodes$y[node_index_2])/2+edge_label_offset*dx/distance)
  if(isTRUE(edge_label)) for(i in seq_len(nrow(edge_labels))) {
    # Keep the requested perpendicular gap, but avoid placing a count at a
    # crossing with a different edge or directly beside an earlier count.
    fractions <- c(.5,.45,.55,.4,.6,.35,.65)
    cx <- nodes$x[node_index[i]]+fractions*dx[i]-edge_label_offset*dy[i]/distance[i]
    cy <- nodes$y[node_index[i]]+fractions*dy[i]+edge_label_offset*dx[i]/distance[i]
    clearance <- vapply(seq_along(fractions),function(j) {
      other <- setdiff(seq_len(nrow(edges)),i)
      along <- ((cx[j]-nodes$x[node_index[other]])*dx[other]+
                  (cy[j]-nodes$y[node_index[other]])*dy[other])/distance[other]^2
      along <- pmax(0,pmin(1,along))
      gaps <- sqrt((cx[j]-nodes$x[node_index[other]]-along*dx[other])^2+
                     (cy[j]-nodes$y[node_index[other]]-along*dy[other])^2)
      if(i>1) gaps <- c(gaps,sqrt((cx[j]-edge_labels$x[seq_len(i-1)])^2+
                                   (cy[j]-edge_labels$y[seq_len(i-1)])^2)/2)
      min(gaps,Inf)
    },numeric(1))
    needed <- max(graphics::strwidth(as.character(edge_labels$weight[i]),cex=edge_label_cex),
                  graphics::strheight("M",cex=edge_label_cex))*.8
    safe <- which(clearance>needed)
    chosen <- if(length(safe)) safe[1] else which.max(clearance)
    edge_labels$x[i] <- x <- cx[chosen]
    edge_labels$y[i] <- y <- cy[chosen]
    if(!is.null(edge_label_bg) && !is.na(edge_label_bg)) {
      half_width <- graphics::strwidth(as.character(edge_labels$weight[i]),cex=edge_label_cex)/2+
        graphics::strwidth(" ",cex=edge_label_cex)*.4
      half_height <- graphics::strheight("M",cex=edge_label_cex)*.7
      graphics::rect(x-half_width,y-half_height,x+half_width,y+half_height,
                     col=edge_label_bg,border=NA)
    }
    graphics::text(x,y,labels=edge_labels$weight[i],cex=edge_label_cex,col=edge_label_col)
  }
  graphics::box()

  caption <- paste0("Nodes: ",if(node_size=="studies") "unique studies" else if(node_size=="effects") "contrast rows" else "equal",
    "; edges: ",if(edge_width=="studies") "unique studies containing both treatments" else if(edge_width=="effects") "supplied contrast rows" else "equal",
    if(show_multiarm) "; shading: multi-arm designs" else "")
  graphics::mtext(paste(strwrap(caption,100),collapse="\n"),side=1,line=1,cex=.65)
  graph_dat$node_labels <- node_labels
  graph_dat$edge_labels <- edge_labels
  invisible(graph_dat)
}

nma_network_graph_data <- function(nma_object,
                                   node_size = c("studies", "effects", "equal"),
                                   edge_width = c("studies", "effects", "equal"),
                                   layout = c("circle")) {
  node_size <- match.arg(node_size)
  edge_width <- match.arg(edge_width)
  layout <- match.arg(layout)
  membership <- nma_graph_membership(nma_object)
  dat <- membership$data
  treatments <- sort(unique(c(dat$treatment_1,dat$treatment_2)))
  edges <- membership$edges
  edges$weight <- switch(edge_width,studies=edges$direct_n_studies,
                        effects=edges$direct_n_effects,equal=rep(1,nrow(edges)))
  node_weights <- vapply(treatments,function(t) {
    ii <- dat$treatment_1==t | dat$treatment_2==t
    switch(node_size,studies=length(unique(dat$study_id[ii])),effects=sum(ii),equal=1)
  },numeric(1))
  theta <- utils::head(seq(0, 2 * pi, length.out = length(treatments) + 1L), -1L)
  nodes <- data.frame(
    treatment = treatments,
    x = cos(theta),
    y = sin(theta),
    weight = as.numeric(node_weights[treatments]),
    stringsAsFactors = FALSE
  )

  list(nodes = nodes, edges = edges, multiarm = membership$multiarm)
}

nma_rescale_range <- function(x, target_range) {
  if(!is.numeric(target_range) || length(target_range) != 2L || any(!is.finite(target_range))) {
    stop("range arguments must be numeric vectors of length 2.")
  }
  if(target_range[1] > target_range[2]) {
    target_range <- rev(target_range)
  }
  x <- as.numeric(x)
  if(length(x) == 0L) {
    return(numeric(0))
  }
  if(!any(is.finite(x))) {
    return(rep(mean(target_range), length(x)))
  }
  x[!is.finite(x)] <- min(x[is.finite(x)])
  x_range <- base::range(x, finite = TRUE)
  if(!all(is.finite(x_range)) || diff(x_range) == 0) {
    return(rep(mean(target_range), length(x)))
  }
  target_range[1] + (x - x_range[1]) / diff(x_range) * diff(target_range)
}
