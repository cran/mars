#' PRISMA Flow Diagram (Base R)
#'
#' Draws a PRISMA-style flow diagram using base graphics, with support for
#' both new reviews and updated reviews.
#'
#' The function is intentionally flexible: `counts` can be a named numeric
#' vector, named list, or one-row data frame.
#'
#' @param counts Named counts used in the flow diagram.
#'   Accepted formats are:
#'   \itemize{
#'   \item named numeric vector
#'   \item named list
#'   \item one-row data frame with named columns
#'   }
#' @param review_type Type of review flow to draw: `"new"` or `"updated"`.
#' @param labels Optional named character vector/list to override default box
#'   labels. Names must correspond to known flow elements.
#' @param show_exclusion_boxes Logical. If `TRUE`, displays side exclusion boxes
#'   (for example, records excluded at screening).
#' @param main Main plot title.
#' @param box_fill Fill color for boxes.
#' @param box_border Border color for boxes.
#' @param arrow_col Arrow color.
#' @param text_col Text color used inside boxes.
#' @param cex Text size for box labels.
#' @param cex_main Title size.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#' @param line_lwd Line width for box borders and arrows.
#' @param box_width Width of central flow boxes.
#' @param side_box_width Width of side boxes.
#' @param box_height Box height.
#' @param box_gap Vertical gap between central flow boxes.
#' @param side_gap Horizontal gap between central and side boxes.
#' @param wrap_labels Logical. If `TRUE`, wraps labels to fit box widths.
#' @param font_family Font family used for the diagram text.
#' @param font_face Font face used for box text (`1` = plain, `2` = bold).
#' @param title_font_face Font face for the main title.
#' @param arrow_length Arrowhead length.
#' @param arrow_angle Arrowhead angle in degrees.
#'
#' @return Invisibly returns a list containing:
#' \describe{
#'   \item{counts}{Named numeric counts used for plotting (including computed
#'   totals for updated reviews).}
#'   \item{labels}{Named character vector of labels used in the boxes.}
#'   \item{review_type}{Review type used (`"new"` or `"updated"`).}
#' }
#'
#' @examples
#' new_counts <- c(
#'   records_identified = 1240,
#'   records_removed = 210,
#'   records_screened = 1030,
#'   records_excluded = 860,
#'   reports_sought = 170,
#'   reports_not_retrieved = 14,
#'   reports_assessed = 156,
#'   reports_excluded = 120,
#'   studies_included = 36
#' )
#'
#' prisma_diagram(new_counts)
#'
#' updated_counts <- c(
#'   records_identified = 420,
#'   records_removed = 60,
#'   records_screened = 360,
#'   records_excluded = 290,
#'   reports_sought = 70,
#'   reports_not_retrieved = 6,
#'   reports_assessed = 64,
#'   reports_excluded = 50,
#'   studies_included = 14,
#'   previous_reports = 80,
#'   previous_studies = 22
#' )
#'
#' prisma_diagram(updated_counts, review_type = "updated")
#'
#' @export
prisma_diagram <- function(counts,
                           review_type = c("new", "updated"),
                           labels = NULL,
                           show_exclusion_boxes = TRUE,
                           main = "PRISMA Flow Diagram",
                           box_fill = "white",
                           box_border = "black",
                           arrow_col = "black",
                           text_col = "black",
                           cex = 0.78,
                           cex_main = 1.05,
                           main_adj = 0.5,
                           main_line = NULL,
                           line_lwd = 1.3,
                           box_width = 0.36,
                           side_box_width = 0.23,
                           box_height = 0.085,
                           box_gap = 0.045,
                           side_gap = 0.05,
                           wrap_labels = TRUE,
                           font_family = "sans",
                           font_face = 1,
                           title_font_face = 2,
                           arrow_length = 0.055,
                           arrow_angle = 22) {
  review_type <- match.arg(review_type)

  if(!is.logical(show_exclusion_boxes) || length(show_exclusion_boxes) != 1 ||
     is.na(show_exclusion_boxes)) {
    stop("show_exclusion_boxes must be TRUE or FALSE")
  }

  if(!is.numeric(box_width) || length(box_width) != 1 || !is.finite(box_width) ||
     box_width <= 0 || box_width >= 1) {
    stop("box_width must be a finite number in (0, 1)")
  }
  if(!is.numeric(side_box_width) || length(side_box_width) != 1 ||
     !is.finite(side_box_width) || side_box_width <= 0 || side_box_width >= 1) {
    stop("side_box_width must be a finite number in (0, 1)")
  }
  if(!is.numeric(box_height) || length(box_height) != 1 || !is.finite(box_height) ||
     box_height <= 0 || box_height >= 1) {
    stop("box_height must be a finite number in (0, 1)")
  }
  if(!is.numeric(box_gap) || length(box_gap) != 1 || !is.finite(box_gap) ||
     box_gap < 0 || box_gap >= 1) {
    stop("box_gap must be a finite number in [0, 1)")
  }
  if(!is.numeric(side_gap) || length(side_gap) != 1 || !is.finite(side_gap) ||
     side_gap < 0 || side_gap >= 1) {
    stop("side_gap must be a finite number in [0, 1)")
  }
  if(!is.logical(wrap_labels) || length(wrap_labels) != 1 || is.na(wrap_labels)) {
    stop("wrap_labels must be TRUE or FALSE")
  }
  if(!is.character(font_family) || length(font_family) != 1 || is.na(font_family)) {
    stop("font_family must be a single character string")
  }
  if(!is.numeric(font_face) || length(font_face) != 1 || !is.finite(font_face) ||
     !(font_face %in% c(1, 2, 3, 4, 5))) {
    stop("font_face must be one of 1, 2, 3, 4, or 5")
  }
  if(!is.numeric(title_font_face) || length(title_font_face) != 1 ||
     !is.finite(title_font_face) || !(title_font_face %in% c(1, 2, 3, 4, 5))) {
    stop("title_font_face must be one of 1, 2, 3, 4, or 5")
  }
  if(!is.numeric(arrow_length) || length(arrow_length) != 1 ||
     !is.finite(arrow_length) || arrow_length <= 0 || arrow_length >= 0.3) {
    stop("arrow_length must be a finite number in (0, 0.3)")
  }
  if(!is.numeric(arrow_angle) || length(arrow_angle) != 1 ||
     !is.finite(arrow_angle) || arrow_angle <= 5 || arrow_angle >= 85) {
    stop("arrow_angle must be a finite number in (5, 85)")
  }

  prisma_validate_layout(
    box_width = box_width,
    side_box_width = side_box_width,
    side_gap = side_gap,
    panel_margin = 0.03
  )

  counts_vec <- prisma_normalize_counts(counts)

  required <- c(
    "records_identified",
    "records_removed",
    "records_screened",
    "reports_sought",
    "reports_assessed",
    "studies_included"
  )
  if(show_exclusion_boxes) {
    required <- c(
      required,
      "records_excluded",
      "reports_not_retrieved",
      "reports_excluded"
    )
  }
  if(review_type == "updated") {
    required <- c(required, "previous_reports", "previous_studies")
  }

  missing_required <- setdiff(required, names(counts_vec))
  if(length(missing_required) > 0) {
    stop(
      "counts is missing required entries: ",
      paste(missing_required, collapse = ", ")
    )
  }

  check_keys <- intersect(
    names(counts_vec),
    c(
      "records_identified",
      "records_removed",
      "records_screened",
      "records_excluded",
      "reports_sought",
      "reports_not_retrieved",
      "reports_assessed",
      "reports_excluded",
      "studies_included",
      "previous_reports",
      "previous_studies",
      "total_studies"
    )
  )

  check_values <- counts_vec[check_keys]
  if(any(!is.finite(check_values)) || any(check_values < 0)) {
    stop("All supplied count values must be finite and non-negative")
  }

  if(review_type == "updated" && !("total_studies" %in% names(counts_vec))) {
    counts_vec[["total_studies"]] <- counts_vec[["previous_studies"]] + counts_vec[["studies_included"]]
  }

  label_map <- prisma_default_labels(review_type = review_type)
  label_map <- prisma_override_labels(label_map = label_map, labels = labels)

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(family = font_family, lend = "round", ljoin = "round")

  prisma_set_safe_mar(c(2.5, 2.5, 4, 2) + 0.1)
  prisma_plot_new_with_fallback()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  title_args <- list(main = main, cex.main = cex_main, font.main = title_font_face, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)

  if(review_type == "new") {
    prisma_draw_new_flow(
      counts = counts_vec,
      labels = label_map,
      show_exclusion_boxes = show_exclusion_boxes,
      box_fill = box_fill,
      box_border = box_border,
      arrow_col = arrow_col,
      text_col = text_col,
      cex = cex,
      line_lwd = line_lwd,
      box_width = box_width,
      side_box_width = side_box_width,
      box_height = box_height,
      box_gap = box_gap,
      side_gap = side_gap,
      wrap_labels = wrap_labels,
      font_family = font_family,
      font_face = font_face,
      arrow_length = arrow_length,
      arrow_angle = arrow_angle
    )
  } else {
    prisma_draw_updated_flow(
      counts = counts_vec,
      labels = label_map,
      show_exclusion_boxes = show_exclusion_boxes,
      box_fill = box_fill,
      box_border = box_border,
      arrow_col = arrow_col,
      text_col = text_col,
      cex = cex,
      line_lwd = line_lwd,
      box_width = box_width,
      side_box_width = side_box_width,
      box_height = box_height,
      box_gap = box_gap,
      side_gap = side_gap,
      wrap_labels = wrap_labels,
      font_family = font_family,
      font_face = font_face,
      arrow_length = arrow_length,
      arrow_angle = arrow_angle
    )
  }

  invisible(list(
    counts = counts_vec,
    labels = label_map,
    review_type = review_type
  ))
}

prisma_draw_new_flow <- function(counts,
                                 labels,
                                 show_exclusion_boxes,
                                 box_fill,
                                 box_border,
                                 arrow_col,
                                 text_col,
                                 cex,
                                 line_lwd,
                                 box_width,
                                 side_box_width,
                                 box_height,
                                 box_gap,
                                 side_gap,
                                 wrap_labels,
                                 font_family,
                                 font_face,
                                 arrow_length,
                                 arrow_angle) {
  x_main <- 0.50
  x_side <- x_main + (box_width + side_box_width) / 2 + side_gap

  y_vals <- prisma_compute_y_values(
    node_names = c(
      "records_identified",
      "records_removed",
      "records_screened",
      "reports_sought",
      "reports_assessed",
      "studies_included"
    ),
    box_height = box_height,
    box_gap = box_gap,
    top_center = 0.90,
    bottom_margin = 0.08
  )

  for(name in names(y_vals)) {
    prisma_draw_box(
      x = x_main,
      y = y_vals[[name]],
      label = labels[[name]],
      value = counts[[name]],
      width = box_width,
      height = box_height,
      box_fill = box_fill,
      box_border = box_border,
      text_col = text_col,
      cex = cex,
      line_lwd = line_lwd,
      wrap_labels = wrap_labels,
      font_family = font_family,
      font_face = font_face
    )
  }

  prisma_draw_vertical_links(
    x = x_main,
    y_values = unname(y_vals),
    box_height = box_height,
    arrow_col = arrow_col,
    line_lwd = line_lwd,
    arrow_length = arrow_length,
    arrow_angle = arrow_angle
  )

  if(show_exclusion_boxes) {
    side_y <- c(
      records_excluded = y_vals[["records_screened"]],
      reports_not_retrieved = y_vals[["reports_sought"]],
      reports_excluded = y_vals[["reports_assessed"]]
    )

    for(name in names(side_y)) {
      prisma_draw_box(
        x = x_side,
        y = side_y[[name]],
        label = labels[[name]],
        value = counts[[name]],
        width = side_box_width,
        height = box_height,
        box_fill = box_fill,
        box_border = box_border,
        text_col = text_col,
        cex = cex,
        line_lwd = line_lwd,
        wrap_labels = wrap_labels,
        font_family = font_family,
        font_face = font_face
      )

      prisma_draw_arrow(
        x0 = x_main + box_width / 2,
        y0 = side_y[[name]],
        x1 = x_side - side_box_width / 2,
        y1 = side_y[[name]],
        col = arrow_col,
        line_lwd = line_lwd,
        arrow_length = arrow_length,
        arrow_angle = arrow_angle
      )
    }
  }
}

prisma_draw_updated_flow <- function(counts,
                                     labels,
                                     show_exclusion_boxes,
                                     box_fill,
                                     box_border,
                                     arrow_col,
                                     text_col,
                                     cex,
                                     line_lwd,
                                     box_width,
                                     side_box_width,
                                     box_height,
                                     box_gap,
                                     side_gap,
                                     wrap_labels,
                                     font_family,
                                     font_face,
                                     arrow_length,
                                     arrow_angle) {
  x_main <- 0.50
  x_side_right <- x_main + (box_width + side_box_width) / 2 + side_gap
  x_side_left <- x_main - (box_width + side_box_width) / 2 - side_gap

  y_vals <- prisma_compute_y_values(
    node_names = c(
      "records_identified",
      "records_removed",
      "records_screened",
      "reports_sought",
      "reports_assessed",
      "studies_included",
      "total_studies"
    ),
    box_height = box_height,
    box_gap = box_gap,
    top_center = 0.92,
    bottom_margin = 0.07
  )

  central_names <- c(
    "records_identified",
    "records_removed",
    "records_screened",
    "reports_sought",
    "reports_assessed",
    "studies_included",
    "total_studies"
  )

  for(name in central_names) {
    prisma_draw_box(
      x = x_main,
      y = y_vals[[name]],
      label = labels[[name]],
      value = counts[[name]],
      width = box_width,
      height = box_height,
      box_fill = box_fill,
      box_border = box_border,
      text_col = text_col,
      cex = cex,
      line_lwd = line_lwd,
      wrap_labels = wrap_labels,
      font_family = font_family,
      font_face = font_face
    )
  }

  prisma_draw_vertical_links(
    x = x_main,
    y_values = unname(y_vals[central_names[1:6]]),
    box_height = box_height,
    arrow_col = arrow_col,
    line_lwd = line_lwd,
    arrow_length = arrow_length,
    arrow_angle = arrow_angle
  )

  prisma_draw_arrow(
    x0 = x_main,
    y0 = y_vals[["studies_included"]] - box_height / 2,
    x1 = x_main,
    y1 = y_vals[["total_studies"]] + box_height / 2,
    col = arrow_col,
    line_lwd = line_lwd,
    arrow_length = arrow_length,
    arrow_angle = arrow_angle
  )

  prisma_draw_box(
    x = x_side_left,
    y = y_vals[["reports_assessed"]],
    label = prisma_compact_left_label(labels[["previous_reports"]]),
    value = counts[["previous_reports"]],
    width = side_box_width,
    height = box_height,
    box_fill = box_fill,
    box_border = box_border,
    text_col = text_col,
    cex = cex,
    line_lwd = line_lwd,
    wrap_labels = wrap_labels,
    font_family = font_family,
    font_face = font_face,
    max_label_lines = 2
  )
  prisma_draw_arrow(
    x0 = x_side_left + side_box_width / 2,
    y0 = y_vals[["reports_assessed"]],
    x1 = x_main - box_width / 2,
    y1 = y_vals[["reports_assessed"]],
    col = arrow_col,
    line_lwd = line_lwd,
    arrow_length = arrow_length,
    arrow_angle = arrow_angle
  )

  prisma_draw_box(
    x = x_side_left,
    y = y_vals[["studies_included"]],
    label = prisma_compact_left_label(labels[["previous_studies"]]),
    value = counts[["previous_studies"]],
    width = side_box_width,
    height = box_height,
    box_fill = box_fill,
    box_border = box_border,
    text_col = text_col,
    cex = cex,
    line_lwd = line_lwd,
    wrap_labels = wrap_labels,
    font_family = font_family,
    font_face = font_face,
    max_label_lines = 2
  )
  prisma_draw_arrow(
    x0 = x_side_left + side_box_width / 2,
    y0 = y_vals[["studies_included"]],
    x1 = x_main - box_width / 2,
    y1 = y_vals[["total_studies"]],
    col = arrow_col,
    line_lwd = line_lwd,
    arrow_length = arrow_length,
    arrow_angle = arrow_angle
  )

  if(show_exclusion_boxes) {
    side_y <- c(
      records_excluded = y_vals[["records_screened"]],
      reports_not_retrieved = y_vals[["reports_sought"]],
      reports_excluded = y_vals[["reports_assessed"]]
    )

    for(name in names(side_y)) {
      prisma_draw_box(
        x = x_side_right,
        y = side_y[[name]],
        label = labels[[name]],
        value = counts[[name]],
        width = side_box_width,
        height = box_height,
        box_fill = box_fill,
        box_border = box_border,
        text_col = text_col,
        cex = cex,
        line_lwd = line_lwd,
        wrap_labels = wrap_labels,
        font_family = font_family,
        font_face = font_face
      )

      prisma_draw_arrow(
        x0 = x_main + box_width / 2,
        y0 = side_y[[name]],
        x1 = x_side_right - side_box_width / 2,
        y1 = side_y[[name]],
        col = arrow_col,
        line_lwd = line_lwd,
        arrow_length = arrow_length,
        arrow_angle = arrow_angle
      )
    }
  }
}

prisma_draw_vertical_links <- function(x,
                                       y_values,
                                       box_height,
                                       arrow_col,
                                       line_lwd,
                                       arrow_length,
                                       arrow_angle) {
  n_vals <- length(y_values)
  if(n_vals < 2) {
    return(invisible(NULL))
  }

  for(ii in seq_len(n_vals - 1)) {
    prisma_draw_arrow(
      x0 = x,
      y0 = y_values[ii] - box_height / 2,
      x1 = x,
      y1 = y_values[ii + 1] + box_height / 2,
      col = arrow_col,
      line_lwd = line_lwd,
      arrow_length = arrow_length,
      arrow_angle = arrow_angle
    )
  }

  invisible(NULL)
}

prisma_draw_box <- function(x,
                            y,
                            label,
                            value,
                            width,
                            height,
                            box_fill,
                            box_border,
                            text_col,
                            cex,
                            line_lwd,
                            wrap_labels,
                            font_family,
                            font_face,
                            max_label_lines = NULL) {
  text_spec <- prisma_prepare_box_text(
    label = label,
    value = value,
    width = width,
    height = height,
    cex = cex,
    wrap_labels = wrap_labels,
    font_family = font_family,
    font_face = font_face,
    max_label_lines = max_label_lines
  )

  graphics::rect(
    xleft = x - width / 2,
    ybottom = y - height / 2,
    xright = x + width / 2,
    ytop = y + height / 2,
    col = box_fill,
    border = box_border,
    lwd = line_lwd,
    xpd = NA
  )
  graphics::text(
    x = x,
    y = y,
    labels = text_spec$label,
    col = text_col,
    cex = text_spec$cex,
    family = font_family,
    font = font_face,
    xpd = NA
  )
}

prisma_prepare_box_text <- function(label,
                                    value,
                                    width,
                                    height,
                                    cex,
                                    wrap_labels,
                                    font_family,
                                    font_face,
                                    max_label_lines = NULL) {
  label <- as.character(label)[1]
  if(is.na(label) || label == "") {
    label <- " "
  }
  count_line <- paste0("(n = ", prisma_format_count(value), ")")

  label_lines <- label
  if(isTRUE(wrap_labels)) {
    wrap_chars <- min(90, max(10, floor(width * 70)))
    label_lines <- strwrap(label, width = wrap_chars)
    if(length(label_lines) == 0) {
      label_lines <- " "
    }

    for(ii in seq_len(15)) {
      candidate <- c(label_lines, count_line)
      max_width <- max(graphics::strwidth(candidate,
                                          units = "user",
                                          cex = 1,
                                          font = font_face,
                                          family = font_family))
      if(max_width <= width * 0.90 || wrap_chars <= 8) {
        break
      }
      wrap_chars <- max(8, wrap_chars - 2)
      label_lines <- strwrap(label, width = wrap_chars)
      if(length(label_lines) == 0) {
        label_lines <- " "
      }
    }
  }

  lines <- c(label_lines, count_line)

  width_one <- max(graphics::strwidth(lines,
                                      units = "user",
                                      cex = 1,
                                      font = font_face,
                                      family = font_family))
  line_height_one <- graphics::strheight("Mg",
                                         units = "user",
                                         cex = 1,
                                         font = font_face,
                                         family = font_family)

  allowed_w <- width * 0.90
  allowed_h <- height * 0.84
  cex_w <- if(width_one > 0) allowed_w / width_one else cex
  cex_h <- if(line_height_one > 0) {
    allowed_h / (line_height_one * length(lines) * 1.08)
  } else {
    cex
  }

  cex_min <- 0.30
  cex_use <- min(cex, cex_w, cex_h)
  if(!is.finite(cex_use) || cex_use <= 0) {
    cex_use <- cex_min
  }
  cex_use <- max(cex_min, cex_use)

  max_label_lines_auto <- max(1, floor(allowed_h / (line_height_one * cex_use * 1.08)) - 1)
  max_label_lines_use <- max_label_lines_auto
  if(!is.null(max_label_lines)) {
    if(!is.numeric(max_label_lines) || length(max_label_lines) != 1 ||
       !is.finite(max_label_lines) || max_label_lines < 1) {
      stop("max_label_lines must be NULL or a positive numeric value")
    }
    max_label_lines_use <- min(max_label_lines_auto, floor(max_label_lines))
    max_label_lines_use <- max(1, max_label_lines_use)
  }
  if(length(label_lines) > max_label_lines_use) {
    trimmed <- label_lines[seq_len(max_label_lines_use)]
    trimmed[length(trimmed)] <- paste0(prisma_trim_for_ellipsis(trimmed[length(trimmed)]), "...")
    lines <- c(trimmed, count_line)
  }

  too_wide <- graphics::strwidth(lines,
                                 units = "user",
                                 cex = cex_use,
                                 font = font_face,
                                 family = font_family) > allowed_w
  if(any(too_wide)) {
    lines[too_wide] <- vapply(
      lines[too_wide],
      prisma_truncate_to_width,
      character(1),
      max_width = allowed_w,
      cex = cex_use,
      font_face = font_face,
      font_family = font_family
    )
  }

  list(label = paste(lines, collapse = "\n"), cex = cex_use)
}

prisma_trim_for_ellipsis <- function(text) {
  text <- trimws(text)
  if(nchar(text) <= 3) {
    return("")
  }
  substr(text, 1, nchar(text) - 3)
}

prisma_truncate_to_width <- function(text,
                                     max_width,
                                     cex,
                                     font_face,
                                     font_family) {
  if(graphics::strwidth(text, units = "user", cex = cex,
                        font = font_face, family = font_family) <= max_width) {
    return(text)
  }

  core <- text
  if(grepl("\\.\\.\\.$", core)) {
    core <- sub("\\.\\.\\.$", "", core)
  }
  out <- paste0(core, "...")

  while(nchar(core) > 0 &&
        graphics::strwidth(out, units = "user", cex = cex,
                           font = font_face, family = font_family) > max_width) {
    core <- substr(core, 1, nchar(core) - 1)
    out <- if(nchar(core) > 0) paste0(core, "...") else "..."
  }
  out
}

prisma_compact_left_label <- function(label) {
  out <- as.character(label)[1]
  if(is.na(out) || out == "") {
    return(" ")
  }

  out <- gsub("from previous version", "(previous version)", out, ignore.case = TRUE)
  out <- gsub("in previous version", "(previous version)", out, ignore.case = TRUE)
  out <- gsub("\\s+", " ", out)
  trimws(out)
}

prisma_draw_arrow <- function(x0,
                              y0,
                              x1,
                              y1,
                              col,
                              line_lwd,
                              arrow_length,
                              arrow_angle) {
  graphics::arrows(
    x0 = x0,
    y0 = y0,
    x1 = x1,
    y1 = y1,
    length = arrow_length,
    angle = arrow_angle,
    code = 2,
    lwd = line_lwd,
    col = col,
    xpd = NA
  )
}

prisma_default_labels <- function(review_type) {
  common <- c(
    records_identified = "Records identified",
    records_removed = "Records removed before screening",
    records_screened = "Records screened",
    records_excluded = "Records excluded",
    reports_sought = "Reports sought for retrieval",
    reports_not_retrieved = "Reports not retrieved",
    reports_assessed = "Reports assessed for eligibility",
    reports_excluded = "Reports excluded"
  )

  if(review_type == "new") {
    return(c(
      common,
      studies_included = "Studies included in review"
    ))
  }

  c(
    common,
    studies_included = "New studies included in update",
    previous_reports = "Reports from previous version",
    previous_studies = "Studies in previous version",
    total_studies = "Total studies included in review"
  )
}

prisma_override_labels <- function(label_map, labels) {
  if(is.null(labels)) {
    return(label_map)
  }

  if(is.list(labels)) {
    labels <- unlist(labels, use.names = TRUE)
  }
  label_names <- names(labels)
  labels <- as.character(labels)
  names(labels) <- label_names

  if(is.null(names(labels)) || any(names(labels) == "")) {
    stop("labels must be a named character vector or named list")
  }

  unknown <- setdiff(names(labels), names(label_map))
  if(length(unknown) > 0) {
    stop("Unknown label names: ", paste(unknown, collapse = ", "))
  }

  label_map[names(labels)] <- labels
  label_map
}

prisma_normalize_counts <- function(counts) {
  if(is.data.frame(counts)) {
    if(nrow(counts) != 1) {
      stop("When counts is a data frame, it must have exactly one row")
    }
    counts <- as.list(counts[1, , drop = TRUE])
  }

  if(is.list(counts) && !is.data.frame(counts)) {
    if(length(counts) == 0) {
      stop("counts cannot be empty")
    }
    if(is.null(names(counts)) || any(names(counts) == "")) {
      stop("counts must be named")
    }
    vals <- vapply(counts, function(x) as.numeric(x)[1], numeric(1))
    names(vals) <- names(counts)
    if(anyNA(vals)) {
      stop("All values in counts must be numeric or coercible to numeric")
    }
    if(anyDuplicated(names(vals)) > 0) {
      stop("counts names must be unique")
    }
    return(vals)
  }

  if(is.atomic(counts)) {
    vals <- as.numeric(counts)
    if(anyNA(vals)) {
      stop("counts must contain numeric values")
    }
    if(is.null(names(counts)) || any(names(counts) == "")) {
      stop("counts must be named")
    }
    if(anyDuplicated(names(counts)) > 0) {
      stop("counts names must be unique")
    }
    names(vals) <- names(counts)
    return(vals)
  }

  stop("counts must be a named numeric vector, named list, or one-row data frame")
}

prisma_format_count <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

prisma_compute_y_values <- function(node_names,
                                    box_height,
                                    box_gap,
                                    top_center,
                                    bottom_margin) {
  n_nodes <- length(node_names)
  if(n_nodes < 1) {
    stop("node_names must contain at least one entry")
  }

  if(n_nodes == 1) {
    y <- top_center
  } else {
    desired_step <- box_height + box_gap
    max_step <- (top_center - bottom_margin - box_height / 2) / (n_nodes - 1)
    if(max_step <= box_height) {
      stop("box_height is too large for the plotting layout")
    }

    step <- min(desired_step, max_step)
    y <- top_center - (seq_len(n_nodes) - 1) * step
  }

  names(y) <- node_names
  y
}

prisma_validate_layout <- function(box_width,
                                   side_box_width,
                                   side_gap,
                                   panel_margin) {
  half_available <- 0.5 - panel_margin
  half_required <- box_width / 2 + side_gap + side_box_width

  if(half_required > half_available) {
    stop(
      "The combination of box_width, side_box_width, and side_gap is too wide for the plot.",
      " Reduce one or more of these values."
    )
  }

  invisible(TRUE)
}

prisma_set_safe_mar <- function(target_mar) {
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

prisma_plot_new_with_fallback <- function() {
  tryCatch(
    graphics::plot.new(),
    error = function(e) {
      if(grepl("figure margins too large", conditionMessage(e), fixed = TRUE)) {
        prisma_set_safe_mar(c(4, 3, 3, 1) + 0.1)
        return(graphics::plot.new())
      }
      stop(e)
    }
  )
}
