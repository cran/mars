#' Profile Likelihood for `mars` Models
#'
#' Compute one-dimensional profile-likelihood curves and confidence intervals
#' for selected parameters by fixing one parameter at a time and re-optimizing
#' the remaining parameters.
#'
#' The profiled objective is reported on a deviance-like scale. For standard
#' `mars` models this is the fitted objective, equivalent to `-2 log L` up to
#' constants that do not depend on the profiled parameters. For publication-bias
#' models the same `-2 log L` scaling is used. Lower values therefore indicate
#' better-supported parameter values.
#'
#' For a one-dimensional profile, the x-axis is the fixed value of the selected
#' parameter and the y-axis is the deviance-scale objective after all remaining
#' parameters have been re-optimized. The profile-likelihood interval contains
#' values whose objective is no more than `qchisq(level, df = 1)` above the
#' fitted minimum.
#'
#' For a two-dimensional profile surface, the x- and y-axes are the two fixed
#' parameter values and the contours show the deviance-scale objective after all
#' other parameters have been re-optimized. The cutoff contour uses
#' `qchisq(level, df = 2)` above the fitted minimum and can be interpreted as an
#' approximate joint confidence region for the parameter pair.
#'
#' The profiling likelihood is checked against the original fitted objective.
#' Stored outcome indices preserve missing outcomes and reordered study rows.
#' Failed conditional fits are flagged and excluded from interval interpolation;
#' a profile with no converged finite evaluations raises an error. Expand the
#' grid when an interval endpoint is not bracketed. Wald chi-square cutoffs are
#' approximate; variance boundaries require special interpretation. Coefficient
#' profiles require ML; REML is supported only for heterogeneity profiles.
#'
#' @param object A fitted `mars` or `pub_bias` object. `mars` profiling
#'   currently excludes LASSO, location-scale and fixed-heterogeneity fits.
#' @param parameters Optional parameter specification. May be `NULL` (default:
#'   all random-effects parameters), numeric indices into the optimizer
#'   parameter vector, or parameter names. Fixed-effect parameters use the
#'   column names of `object$design_matrix`; random-effects parameters use
#'   names `tau1`, `tau2`, .... These name optimizer parameters: for `UN`,
#'   they are Cholesky-factor entries, not entries of the exported `Tau` matrix.
#' @param level Confidence level for profile-likelihood intervals. Default `0.95`.
#' @param n_points Number of grid points used per profiled parameter. Default `21`.
#' @param span Automatic grid width. For coefficients, the grid extends this
#'   many selected coefficient SEs on each side; positive nuisance parameters
#'   use a multiplicative span. Default `3`.
#' @param grid Optional custom grid specification:
#'   - numeric vector: reused for each parameter
#'   - named list of numeric vectors keyed by parameter name
#'   - unnamed list of numeric vectors with one entry per profiled parameter.
#' @param optim_method Optimization method passed to `optim()`. Default `"L-BFGS-B"`.
#' @param control Control list passed to `optim()` for each conditional fit.
#' @param parameter_pairs Optional 2D parameter-pair specification. May be a
#'   character vector of length 2, a numeric vector of length 2, or a list of
#'   such pairs.
#'
#' @return A list containing per-parameter profile grids and profile-likelihood
#'   confidence intervals. The `profiles` component contains one data frame per
#'   one-dimensional profile. The `surfaces` component contains optional
#'   two-dimensional grids with `x`, `y`, `objective`, `converged`, and `cutoff`
#'   entries.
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
#' prof <- profile_likelihood(fit, parameters = "tau1", n_points = 7)
#' plot(prof)
#' }
#'
#' @export
profile_likelihood <- function(object,
                               parameters = NULL,
                               level = 0.95,
                               n_points = 21,
                               span = 3,
                               grid = NULL,
                               optim_method = "L-BFGS-B",
                               control = list(factr = 1e7, maxit = 400),
                               parameter_pairs = NULL) {

  if(!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between zero and one.")
  if(!is.numeric(n_points) || length(n_points) != 1L || !is.finite(n_points) || n_points < 3 || n_points != as.integer(n_points))
    stop("n_points must be an integer of at least three.")
  if(!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0)
    stop("span must be positive and finite.")
  ctx <- profile_context(object)
  if(inherits(object, "mars") && identical(object$estimator, "REML") && !is.null(parameters)) {
    selected <- resolve_profile_parameters(parameters, ctx$param_names, ctx$q_f, ctx$q_r)
    if(any(selected$indices <= ctx$q_f))
      stop("Fixed-effect likelihood intervals require an ML fit; REML profiles are supported for heterogeneity only.")
  }
  checked_value <- tryCatch(ctx$eval_obj(ctx$full_par), error = function(e)
    stop("Cannot evaluate the fitted likelihood for profiling: ", conditionMessage(e), call. = FALSE))
  if(length(checked_value) != 1L || !is.finite(checked_value) ||
     !isTRUE(all.equal(as.numeric(checked_value), as.numeric(ctx$base_value), tolerance = 1e-7)))
    stop("Profiling likelihood does not reproduce the fitted objective; refit the model before profiling.")
  resolved <- resolve_profile_parameters(
    parameters = parameters,
    param_names = ctx$param_names,
    q_f = ctx$q_f,
    q_r = ctx$q_r
  )

  build_grid <- function(center, lo, hi, profile_name, profile_index) {
    if (!is.null(grid)) {
      g <- if (is.list(grid)) {
        if (!is.null(names(grid)) && profile_name %in% names(grid)) {
          as.numeric(grid[[profile_name]])
        } else {
          as.numeric(grid[[profile_index]])
        }
      } else {
        as.numeric(grid)
      }
      g <- sort(unique(g[is.finite(g)]))
      if (length(g) < 2) {
        stop("custom grid must contain at least two finite values per profiled parameter.")
      }
      if(any(g < lo | g > hi))
        stop("custom grid values must respect the profiled parameter bounds.")
      return(g)
    }
    coefficient_index <- match(profile_name, ctx$param_names)
    if(lo == -Inf && hi == Inf && coefficient_index <= ctx$q_f &&
       !is.null(ctx$fixed_se) && is.finite(ctx$fixed_se[coefficient_index]) && ctx$fixed_se[coefficient_index] > 0) {
      return(sort(unique(c(center, seq(center - span * ctx$fixed_se[coefficient_index],
        center + span * ctx$fixed_se[coefficient_index], length.out = n_points)))))
    }
    if(is.finite(lo) && lo < 0) {
      return(sort(unique(c(center, seq(lo + 1e-8, hi - 1e-8, length.out = n_points)))))
    }
    if(lo == -Inf && center <= 0) {
      return(sort(unique(c(center, seq(center - span * max(1, abs(center)),
        center + span * max(1, abs(center)), length.out = n_points)))))
    }
    lo_eff <- if (is.finite(lo)) max(lo, 1e-8) else 1e-8
    hi_eff <- if (is.finite(hi)) hi else max(center * span, lo_eff * span)
    if (!is.finite(center) || center <= lo_eff) center <- max(lo_eff * 1.1, lo_eff + 1e-8)
    g_lo <- if (lo > -Inf) max(lo_eff, center / span) else center - span * max(1, abs(center))
    g_hi <- if (hi < Inf) min(hi_eff, center * span) else center + span * max(1, abs(center))
    if (!is.finite(g_lo)) g_lo <- center - span * max(1, abs(center))
    if (!is.finite(g_hi)) g_hi <- center + span * max(1, abs(center))
    if (g_hi <= g_lo) g_hi <- g_lo + max(1e-6, 0.5 * max(1, abs(g_lo)))

    if (lo > -Inf) {
      sort(unique(c(center, exp(seq(log(max(g_lo, 1e-8)), log(max(g_hi, g_lo * 1.5)), length.out = n_points)))))
    } else {
      sort(unique(c(center, seq(g_lo, g_hi, length.out = n_points))))
    }
  }

  find_crossing <- function(x, y, cutoff, side = c("left", "right"), idx_min) {
    side <- match.arg(side)
    if (side == "left") {
      if (idx_min <= 1) return(NA_real_)
      idx <- seq(idx_min, 2, by = -1)
      for (i in idx) {
        y1 <- y[i - 1]
        y2 <- y[i]
        if (is.finite(y1) && is.finite(y2) && (y1 - cutoff) * (y2 - cutoff) <= 0) {
          x1 <- x[i - 1]
          x2 <- x[i]
          if (x2 == x1) return(x1)
          return(x1 + (cutoff - y1) * (x2 - x1) / (y2 - y1))
        }
      }
      return(NA_real_)
    }

    if (idx_min >= length(x)) return(NA_real_)
    idx <- seq(idx_min, length(x) - 1, by = 1)
    for (i in idx) {
      y1 <- y[i]
      y2 <- y[i + 1]
      if (is.finite(y1) && is.finite(y2) && (y1 - cutoff) * (y2 - cutoff) <= 0) {
        x1 <- x[i]
        x2 <- x[i + 1]
        if (x2 == x1) return(x1)
        return(x1 + (cutoff - y1) * (x2 - x1) / (y2 - y1))
      }
    }
    NA_real_
  }

  out_profiles <- list()
  summary_rows <- vector("list", length(resolved$indices))
  out_surfaces <- list()

  base_value <- as.numeric(ctx$base_value)
  if (!is.finite(base_value)) base_value <- ctx$eval_obj(ctx$full_par)
  cutoff <- base_value + stats::qchisq(level, df = 1)

  for (ii in seq_along(resolved$indices)) {
    p_idx <- resolved$indices[[ii]]
    p_name <- resolved$names[[ii]]
    center <- ctx$display_values(ctx$full_par)[[p_idx]]
    if(inherits(object, "mars") && identical(object$estimator, "REML") && p_idx <= ctx$q_f)
      stop("Fixed-effect likelihood intervals require an ML fit; REML profiles are supported for heterogeneity only.")
    grid_j <- build_grid(
      center = center,
      lo = ctx$display_lower[[p_idx]],
      hi = ctx$display_upper[[p_idx]],
      profile_name = p_name,
      profile_index = ii
    )

    prof_val <- rep(NA_real_, length(grid_j))
    converged <- rep(FALSE, length(grid_j))

    free_idx <- setdiff(seq_along(ctx$full_par), p_idx)
    par_free_start <- ctx$full_par[free_idx]

    for (g in seq_along(grid_j)) {
      fixed_val <- grid_j[[g]]

      if (length(free_idx) == 0) {
        p_full <- ctx$full_par
        p_full <- ctx$set_display_value(p_full, p_idx, fixed_val)
        prof_val[[g]] <- ctx$eval_obj(p_full)
        converged[[g]] <- is.finite(prof_val[[g]])
      } else {
        objective_free <- function(par_free) {
          p_full <- ctx$full_par
          p_full[free_idx] <- par_free
          p_full <- ctx$set_display_value(p_full, p_idx, fixed_val)
          ctx$eval_obj(p_full)
        }

        if (is.null(ctx$gr)) {
          fit <- tryCatch(
            optim(
              par = par_free_start,
              fn = objective_free,
              method = optim_method,
              lower = ctx$opt_lower[free_idx],
              upper = ctx$opt_upper[free_idx],
              control = control
            ),
            error = function(e) NULL
          )
        } else {
          grad_free <- function(par_free) {
            p_full <- ctx$full_par
            p_full[free_idx] <- par_free
            p_full <- ctx$set_display_value(p_full, p_idx, fixed_val)
            g_full <- ctx$gr_obj(p_full)
            g_full[free_idx]
          }

          fit <- tryCatch(
            optim(
              par = par_free_start,
              fn = objective_free,
              gr = grad_free,
              method = optim_method,
              lower = ctx$opt_lower[free_idx],
              upper = ctx$opt_upper[free_idx],
              control = control
            ),
            error = function(e) NULL
          )
        }

        if (!is.null(fit)) {
          prof_val[[g]] <- as.numeric(fit[["value"]])
          converged[[g]] <- isTRUE(fit[["convergence"]] == 0)
          par_free_start <- fit[["par"]]
        }
      }
    }

    ord <- order(grid_j)
    grid_j <- grid_j[ord]
    prof_val <- prof_val[ord]
    converged <- converged[ord]

    if(!any(converged & is.finite(prof_val)))
      stop("No converged finite profile evaluations for ", p_name, "; check the model, grid and optimizer controls.")
    if(any(!converged | !is.finite(prof_val)))
      warning("Some profile evaluations failed for ", p_name, "; failed points are excluded from interval interpolation.", call. = FALSE)
    interval_values <- prof_val
    interval_values[!converged] <- NA_real_
    idx_min <- which.min(abs(grid_j - center))
    ci_low <- find_crossing(grid_j, interval_values, cutoff, side = "left", idx_min = idx_min)
    ci_high <- find_crossing(grid_j, interval_values, cutoff, side = "right", idx_min = idx_min)

    if(!is.finite(ci_low) || !is.finite(ci_high))
      warning("Profile interval for ", p_name, " is not bracketed on both sides; expand the grid or inspect a parameter boundary.", call. = FALSE)
    out_profiles[[p_name]] <- data.frame(
      parameter = p_name,
      parameter_index = p_idx,
      parameter_value = grid_j,
      objective = prof_val,
      converged = converged
    )

    summary_rows[[ii]] <- data.frame(
      parameter = p_name,
      parameter_index = p_idx,
      mle = center,
      cutoff = cutoff,
      ci_lower = ci_low,
      ci_upper = ci_high
    )
  }

  resolved_pairs <- resolve_profile_pairs(
    parameter_pairs = parameter_pairs,
    param_names = ctx$param_names
  )

  if (length(resolved_pairs) > 0L) {
    cutoff2 <- base_value + stats::qchisq(level, df = 2)
    for (ii in seq_along(resolved_pairs)) {
      pair_idx <- resolved_pairs[[ii]]$indices
      pair_names <- resolved_pairs[[ii]]$names
      display_vals <- ctx$display_values(ctx$full_par)
      grid_x <- build_grid(
        center = display_vals[[pair_idx[[1]]]],
        lo = ctx$display_lower[[pair_idx[[1]]]],
        hi = ctx$display_upper[[pair_idx[[1]]]],
        profile_name = pair_names[[1]],
        profile_index = pair_idx[[1]]
      )
      grid_y <- build_grid(
        center = display_vals[[pair_idx[[2]]]],
        lo = ctx$display_lower[[pair_idx[[2]]]],
        hi = ctx$display_upper[[pair_idx[[2]]]],
        profile_name = pair_names[[2]],
        profile_index = pair_idx[[2]]
      )

      objective <- matrix(NA_real_, nrow = length(grid_x), ncol = length(grid_y))
      converged <- matrix(FALSE, nrow = length(grid_x), ncol = length(grid_y))
      free_idx <- setdiff(seq_along(ctx$full_par), pair_idx)
      par_free_start <- ctx$full_par[free_idx]

      for (ix in seq_along(grid_x)) {
        for (iy in seq_along(grid_y)) {
          fixed_x <- grid_x[[ix]]
          fixed_y <- grid_y[[iy]]
          if (length(free_idx) == 0) {
            p_full <- ctx$full_par
            p_full <- ctx$set_display_value(p_full, pair_idx[[1]], fixed_x)
            p_full <- ctx$set_display_value(p_full, pair_idx[[2]], fixed_y)
            objective[ix, iy] <- ctx$eval_obj(p_full)
            converged[ix, iy] <- TRUE
          } else {
            objective_free <- function(par_free) {
              p_full <- ctx$full_par
              p_full[free_idx] <- par_free
              p_full <- ctx$set_display_value(p_full, pair_idx[[1]], fixed_x)
              p_full <- ctx$set_display_value(p_full, pair_idx[[2]], fixed_y)
              ctx$eval_obj(p_full)
            }

            fit <- if (is.null(ctx$gr)) {
              tryCatch(
                optim(
                  par = par_free_start,
                  fn = objective_free,
                  method = optim_method,
                  lower = ctx$opt_lower[free_idx],
                  upper = ctx$opt_upper[free_idx],
                  control = control
                ),
                error = function(e) NULL
              )
            } else {
              grad_free <- function(par_free) {
                p_full <- ctx$full_par
                p_full[free_idx] <- par_free
                p_full <- ctx$set_display_value(p_full, pair_idx[[1]], fixed_x)
                p_full <- ctx$set_display_value(p_full, pair_idx[[2]], fixed_y)
                ctx$gr_obj(p_full)[free_idx]
              }
              tryCatch(
                optim(
                  par = par_free_start,
                  fn = objective_free,
                  gr = grad_free,
                  method = optim_method,
                  lower = ctx$opt_lower[free_idx],
                  upper = ctx$opt_upper[free_idx],
                  control = control
                ),
                error = function(e) NULL
              )
            }

            if (!is.null(fit)) {
              objective[ix, iy] <- as.numeric(fit[["value"]])
              converged[ix, iy] <- isTRUE(fit[["convergence"]] == 0)
              par_free_start <- fit[["par"]]
            }
          }
        }
      }

      if(!any(converged & is.finite(objective)))
        stop("No converged finite profile surface evaluations for ", paste(pair_names, collapse = ", "))
      if(any(!converged | !is.finite(objective)))
        warning("Some profile surface evaluations failed; inspect the convergence matrix.", call. = FALSE)
      nm <- paste(pair_names, collapse = "__")
      out_surfaces[[nm]] <- list(
        parameters = pair_names,
        parameter_indices = pair_idx,
        x = grid_x,
        y = grid_y,
        objective = objective,
        converged = converged,
        cutoff = cutoff2
      )
    }
  }

  out <- list(
    level = level,
    cutoff = cutoff,
    summary = do.call(rbind, summary_rows),
    profiles = out_profiles,
    surfaces = out_surfaces
  )
  class(out) <- c("profile_likelihood", "list")
  out
}

#' Plot Profile-Likelihood Curves
#'
#' Draw a one-dimensional profile-likelihood curve or a two-dimensional
#' profile-likelihood surface.
#'
#' For `type = "profile"`, the x-axis is the fixed parameter value and the
#' y-axis is the deviance-scale objective after re-optimizing all remaining
#' parameters. The vertical reference line marks the fitted value and the
#' horizontal reference line marks the profile-likelihood cutoff.
#'
#' For `type = "contour"` or `type = "image"`, the x- and y-axes are the two
#' fixed parameter values and the contours show the same deviance-scale
#' objective after re-optimizing all remaining parameters. The emphasized
#' contour marks the approximate joint confidence-region cutoff for the pair.
#'
#' @param x An object returned by \code{\link{profile_likelihood}}.
#' @param parameter Optional parameter name to plot. Defaults to the first
#'   available profile.
#' @param type Plot type. Use \code{"profile"} for a one-dimensional curve,
#'   \code{"contour"} for a two-dimensional contour plot, or \code{"image"} for
#'   a two-dimensional image plot.
#' @param line_col Line color for the profile curve.
#' @param line_lwd Line width for the profile curve.
#' @param cutoff_col Color used for the profile-likelihood cutoff line.
#' @param mle_col Color used for the MLE reference line.
#' @param point_col Color used for profiled grid points.
#' @param surface_cols Colors used for two-dimensional image plots.
#' @param xlab Optional x-axis label.
#' @param ylab Optional y-axis label.
#' @param main Plot title. When \code{NULL}, a default title is used.
#' @param ... Additional graphical arguments passed to \code{\link[graphics]{plot}}.
#'
#' @return Invisibly returns the plotted profile data frame.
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
#' prof <- profile_random_effects(fit, n_points = 5)
#' plot(prof)
#' }
#'
#' @export
plot.profile_likelihood <- function(x,
                                    parameter = NULL,
                                    type = c("profile", "contour", "image"),
                                    line_col = "#C0392B",
                                    line_lwd = 2,
                                    cutoff_col = "#7F8C8D",
                                    mle_col = "#1F618D",
                                    point_col = "#C0392B",
                                    surface_cols = grDevices::hcl.colors(12, "YlOrRd", rev = TRUE),
                                    xlab = NULL,
                                    ylab = "Objective",
                                    main = NULL,
                                    ...) {
  type <- match.arg(type)
  if (!inherits(x, "profile_likelihood")) {
    stop("x must be a profile_likelihood object.")
  }
  if (type == "profile") {
    if (!is.list(x[["profiles"]]) || length(x[["profiles"]]) == 0L) {
      stop("x must contain at least one 1D profile.")
    }
    prof_names <- names(x[["profiles"]])
    if (is.null(parameter)) {
      parameter <- prof_names[[1L]]
    }
    if (!is.character(parameter) || length(parameter) != 1L || !parameter %in% prof_names) {
      stop("parameter must be one of: ", paste(prof_names, collapse = ", "))
    }

    prof <- x[["profiles"]][[parameter]]
    value_col <- if (is.data.frame(prof) && "parameter_value" %in% names(prof)) {
      "parameter_value"
    } else if (is.data.frame(prof) && "tau_value" %in% names(prof)) {
      "tau_value"
    } else {
      NULL
    }
    if (!is.data.frame(prof) || is.null(value_col) ||
        !all(c("objective", "converged") %in% names(prof))) {
      stop("selected profile does not contain the required plotting columns.")
    }

    parameter_values <- prof[[value_col]]
    ord <- order(parameter_values)
    prof <- prof[ord, , drop = FALSE]
    parameter_values <- parameter_values[ord]

    summary_row <- x[["summary"]]
    if (is.data.frame(summary_row) && "parameter" %in% names(summary_row)) {
      summary_row <- summary_row[summary_row$parameter == parameter, , drop = FALSE]
    } else if (is.data.frame(summary_row) && "tau_index" %in% names(summary_row) &&
               grepl("^tau[0-9]+$", parameter)) {
      tau_index <- as.integer(sub("^tau", "", parameter))
      summary_row <- summary_row[summary_row$tau_index == tau_index, , drop = FALSE]
    } else {
      summary_row <- data.frame()
    }
    mle <- if (nrow(summary_row) > 0L) summary_row$mle[[1L]] else NA_real_
    cutoff <- if (nrow(summary_row) > 0L) summary_row$cutoff[[1L]] else NA_real_

    if (is.null(xlab)) {
      xlab <- parameter
    }
    if (is.null(main)) {
      main <- paste("Profile Likelihood:", parameter)
    }

    graphics::plot(
      parameter_values,
      prof$objective,
      type = "o",
      pch = 16,
      col = line_col,
      lwd = line_lwd,
      xlab = xlab,
      ylab = ylab,
      main = main,
      ...
    )

    graphics::points(
      parameter_values,
      prof$objective,
      pch = 16,
      col = point_col
    )

    if (is.finite(cutoff)) {
      graphics::abline(h = cutoff, lty = 2, col = cutoff_col)
    }
    if (is.finite(mle)) {
      graphics::abline(v = mle, lty = 3, col = mle_col)
    }

    return(invisible(prof))
  }

  if (!is.list(x[["surfaces"]]) || length(x[["surfaces"]]) == 0L) {
    stop("x does not contain any 2D profile surfaces.")
  }
  surface_names <- names(x[["surfaces"]])
  if (is.null(xlab)) {
    xlab <- if (is.character(parameter) && length(parameter) == 2L) parameter[[1L]] else x[["surfaces"]][[1L]]$parameters[[1L]]
  }
  if (is.null(parameter)) {
    surface <- x[["surfaces"]][[1L]]
  } else {
    key <- if (is.character(parameter) && length(parameter) == 2L) paste(parameter, collapse = "__") else parameter
    if (!key %in% surface_names) {
      stop("parameter pair must be one of: ", paste(surface_names, collapse = ", "))
    }
    surface <- x[["surfaces"]][[key]]
  }
  if (is.null(main)) {
    main <- paste("Profile Surface:", paste(surface$parameters, collapse = " vs "))
  }
  if (is.null(ylab) || identical(ylab, "Objective")) {
    ylab <- surface$parameters[[2L]]
  }
  zlab <- "Objective"

  if (type == "image") {
    graphics::image(
      x = surface$x,
      y = surface$y,
      z = surface$objective,
      col = surface_cols,
      xlab = xlab,
      ylab = ylab,
      main = main,
      ...
    )
    graphics::contour(surface$x, surface$y, surface$objective, add = TRUE, drawlabels = FALSE, col = cutoff_col)
  } else {
    graphics::contour(
      x = surface$x,
      y = surface$y,
      z = surface$objective,
      xlab = xlab,
      ylab = ylab,
      main = main,
      ...
    )
    if (is.finite(surface$cutoff)) {
      graphics::contour(
        x = surface$x,
        y = surface$y,
        z = surface$objective,
        levels = surface$cutoff,
        add = TRUE,
        drawlabels = FALSE,
        col = cutoff_col,
        lwd = 2
      )
    }
  }

  invisible(surface)
}

#' Profile Likelihood for Random-Effects Variance Parameters
#'
#' Compute profile-likelihood curves and confidence intervals for random-effects
#' heterogeneity optimizer parameters by fixing one parameter at a time and
#' re-optimizing all remaining parameters.
#'
#' @param model A fitted `mars` model object (non-LASSO).
#' @param tau_indices Optional indices (1-based) of random-effects parameters to profile.
#' Defaults to all random-effects parameters.
#' @param level Confidence level for profile-likelihood intervals. Default `0.95`.
#' @param n_points Number of grid points used per profiled parameter. Default `21`.
#' @param span Multiplicative span around the MLE for automatic grids. Default `3`.
#' @param grid Optional custom grid specification:
#'   - numeric vector: reused for each parameter
#'   - list of numeric vectors with one entry per profiled parameter.
#' @param optim_method Optimization method passed to `optim()`. Default `"L-BFGS-B"`.
#' @param control Control list passed to `optim()` for each conditional fit.
#'
#' @return A list containing per-parameter profile grids and profile-likelihood CIs.
#' @importFrom utils head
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
#' profile_random_effects(fit, n_points = 7)
#' }
#'
#' @export
profile_random_effects <- function(model,
                                   tau_indices = NULL,
                                   level = 0.95,
                                   n_points = 21,
                                   span = 3,
                                   grid = NULL,
                                   optim_method = "L-BFGS-B",
                                   control = list(factr = 1e7, maxit = 400)) {
  if (!is.null(model[["estimator"]]) && identical(model[["estimator"]], "LASSO")) {
    stop("profile_random_effects() does not currently support LASSO fits.")
  }
  q_r <- length(model$optim_values$par) - model$q_f
  if (is.null(model$q_r)) {
    stop("model is missing q_r.")
  }
  if (is.null(tau_indices)) {
    tau_indices <- seq_len(q_r)
  }
  if (any(tau_indices < 1 | tau_indices > q_r)) {
    stop("tau_indices must be between 1 and q_r.")
  }
  parameters <- paste0("tau", tau_indices)

  pr <- profile_likelihood(
    object = model,
    parameters = parameters,
    level = level,
    n_points = n_points,
    span = span,
    grid = grid,
    optim_method = optim_method,
    control = control
  )

  pr$summary$tau_index <- as.integer(sub("^tau", "", pr$summary$parameter))
  pr$summary <- pr$summary[, c("tau_index", "mle", "cutoff", "ci_lower", "ci_upper")]

  pr$profiles <- setNames(lapply(names(pr$profiles), function(nm) {
    prof <- pr$profiles[[nm]]
    data.frame(
      tau_index = as.integer(sub("^tau", "", nm)),
      tau_value = prof$parameter_value,
      objective = prof$objective,
      converged = prof$converged
    )
  }), names(pr$profiles))

  pr$surfaces <- NULL

  pr
}

profile_context <- function(model) {
  if (inherits(model, "pub_bias")) {
    return(profile_context_pub_bias(model))
  }
  if (inherits(model, "mars")) {
    return(profile_context_mars(model))
  }
  stop("object must inherit from class 'mars' or 'pub_bias'.")
}

profile_context_mars <- function(model) {
  if (!is.list(model) || is.null(model[["est_values"]]) || is.null(model[["optim_values"]])) {
    stop("object must be a fitted mars object containing est_values and optim_values.")
  }
  if (!is.null(model[["estimator"]]) && identical(model[["estimator"]], "LASSO")) {
    stop("profile_likelihood() does not currently support LASSO fits.")
  }

  mars_check_convergence(model, action = "stop")
  if(isTRUE(model$fixed_tau2)) stop("Profiling fixed-tau2 fits is currently unsupported; refit with estimated heterogeneity.")
  if(!is.null(model$scale_formula)) stop("Profiling location-scale fits is currently unsupported.")
  q_f <- model[["q_f"]]
  q_r <- model[["q_r"]]
  structure <- model[["structure"]]

  if (is.null(q_f) || is.null(q_r) || is.null(structure)) {
    stop("object is missing q_f, q_r, or structure.")
  }

  full_par <- as.numeric(model[["optim_values"]][["par"]])
  if (length(full_par) < (q_f + q_r)) {
    stop("optim_values$par does not match q_f + q_r.")
  }

  params <- params_helper(q_f = q_f, q_r = q_r, structure = structure)
  lower <- params[["lower"]]
  upper <- params[["upper"]]

  data <- model[["data"]]
  study_id <- model[["study_id"]]
  effect_name <- model[["effect_size_name"]]
  Ss <- model[["Ss"]]
  estimation_method <- model[["estimator"]]

  if (is.null(data) || is.null(study_id) || is.null(effect_name) || is.null(Ss)) {
    stop("object is missing data, study_id, effect_size_name, or Ss needed for profiling.")
  }
  if (is.null(estimation_method) || estimation_method %in% c("FE", "LASSO")) {
    stop("profile_likelihood() requires a non-FE, non-LASSO model.")
  }

  counts <- as.numeric(table(data[[study_id]]))
  cum_counts <- cumsum(counts)
  starts <- c(1, head(cum_counts, -1) + 1)
  X_mat <- as.matrix(model[["design_matrix"]])
  X_design <- lapply(seq_along(counts), function(i) {
    X_mat[starts[i]:cum_counts[i], , drop = FALSE]
  })

  nStudy <- length(unique(data[[study_id]]))
  yID <- model[["yID"]]
  if(is.null(yID)) {
    # Compatibility with saved fits: outcome identities come from the data,
    # never from dimensions or missing cells of observation-local covariance blocks.
    if(!is.null(model$effect_id)) {
      yID <- split(as.integer(data[[model$effect_id]]), data[[study_id]])
    } else if(structure == "multilevel") {
      yID <- lapply(Ss, seq_length_ncol)
    } else {
      yID <- lapply(Ss, function(xx) rep(1L, if(is.matrix(xx)) nrow(xx) else length(xx)))
    }
  }

  if (structure == "multilevel") {
    if (is.null(model[["formula"]])) {
      stop("profile_likelihood() needs object$formula for multilevel models.")
    }
    model_formula_chunks <- parse_formula(model[["formula"]])
    random_components <- parse_randomeffect(model_formula_chunks[["randomeffect"]])
    Z_list <- Z_matrix_structured_general(random_components, data = data)
    D_blocks <- precompute_D_blocks(Z_list)
    X <- if (estimation_method == "REML") X_design else NULL
    effect_size <- split(data[[effect_name]], data[[study_id]])
    fn <- loglikef_mixed
    gr <- grad_loglikef_mixed
  } else {
    Z_list <- NULL
    D_blocks <- NULL
    X <- if (estimation_method == "REML") X_design else NULL
    effect_size <- data[[effect_name]]
    fn <- loglikef
    gr <- grad_loglikef
  }

  eval_obj <- function(par_full) {
    if (structure == "multilevel") {
      fn(
        params = par_full, X = X, Z = Z_list, D_blocks = D_blocks,
        effect_size = effect_size, Ss = Ss, nStudy = nStudy,
        StudyID = data[[study_id]], X_design = X_design,
        q_f = q_f, q_r = q_r, yID = yID,
        estimation_method = estimation_method, structure = structure
      )
    } else {
      fn(
        params = par_full, X = X, effect_name = effect_size,
        q_f = q_f, q_r = q_r, yID = yID, Ss = Ss, nStudy = nStudy,
        StudyID = data[[study_id]], X_design = X_design,
        estimation_method = estimation_method, structure = structure
      )
    }
  }

  gr_obj <- if (is.null(gr)) NULL else {
    function(par_full) {
      if(structure != "multilevel") return(gr(
        params = par_full, X = X, effect_name = effect_size,
        q_f = q_f, q_r = q_r, yID = yID, Ss = Ss, nStudy = nStudy,
        StudyID = data[[study_id]], X_design = X_design,
        estimation_method = estimation_method, structure = structure))
      gr(
        params = par_full, X = X, Z = Z_list, D_blocks = D_blocks,
        effect_size = effect_size, Ss = Ss, nStudy = nStudy,
        StudyID = data[[study_id]], X_design = X_design,
        q_f = q_f, q_r = q_r, yID = yID,
        estimation_method = estimation_method, structure = structure
      )
    }
  }

  fixed_names <- colnames(as.matrix(model[["design_matrix"]]))
  if (is.null(fixed_names) || length(fixed_names) != q_f) {
    fixed_names <- paste0("beta", seq_len(q_f))
  }
  tau_names <- paste0("tau", seq_len(q_r))

  list(
    model = model,
    q_f = q_f,
    q_r = length(full_par) - q_f,
    base_value = model[["optim_values"]][["value"]],
    full_par = full_par,
    opt_lower = lower,
    opt_upper = upper,
    display_lower = lower,
    display_upper = upper,
    eval_obj = eval_obj,
    gr = gr,
    gr_obj = gr_obj,
    fixed_se = sqrt(diag(model$varcov_beta)),
    param_names = c(fixed_names, paste0("tau", seq_len(length(full_par) - q_f))),
    display_values = function(par_full) as.numeric(par_full),
    set_display_value = function(par_full, index, value) {
      par_full[[index]] <- value
      par_full
    }
  )
}

profile_context_pub_bias <- function(object) {
  mars_object <- object[["mars_object"]]
  if (!inherits(mars_object, "mars")) {
    stop("pub_bias object does not contain a valid mars_object.")
  }

  ns <- asNamespace("mars")
  extracted <- get("pb_extract_model_inputs", envir = ns)(mars_object)
  X <- extracted$X
  p <- ncol(X)
  estimate_tau <- isTRUE("tau2" %in% names(object[["selection"]]))
  method <- object[["method"]]

  if (identical(method, "logistic_selection")) {
    alpha_name <- "logit_intercept"
    beta_name <- "logit_slope"
  } else {
    alpha_name <- "alpha"
    beta_name <- "beta"
  }

  beta_hat <- as.numeric(object[["coefficients"]][["estimate"]])
  alpha_hat <- as.numeric(object[["selection"]][[alpha_name]])
  beta_shape_hat <- as.numeric(object[["selection"]][[beta_name]])
  tau_hat <- if (estimate_tau) as.numeric(object[["selection"]][["tau2"]]) else NULL

  full_par <- get("pb_pack_parameters", envir = ns)(
    beta = beta_hat,
    tau = tau_hat,
    alpha = alpha_hat,
    beta_shape = beta_shape_hat,
    method = method,
    estimate_tau = estimate_tau
  )

  eval_obj <- function(par_full) {
    ll_i <- get("pb_loglik_components", envir = ns)(
      par = par_full,
      blocks = extracted$blocks,
      p = p,
      p_value_tail = object[["p_value_tail"]],
      p_value_min = object[["p_value_min"]],
      method = method,
      n_bins = if (identical(method, "beta_binomial")) as.integer(object[["selection"]][["n_bins"]]) else 10L,
      integration_points = 121,
      integration_limit = 8,
      estimate_tau = estimate_tau,
      integration_control = if(is.null(object[["integration_control"]])) list() else object[["integration_control"]]
    )
    if (any(!is.finite(ll_i))) {
      return(1e14)
    }
    -2 * sum(ll_i)
  }

  fixed_names <- object[["coefficients"]][["term"]]
  extra_names <- c(if (estimate_tau) "tau2", alpha_name, beta_name)
  param_names <- c(fixed_names, extra_names)

  display_values <- function(par_full) {
    unpacked <- get("pb_unpack_parameters", envir = ns)(
      par = par_full,
      p = p,
      method = method,
      estimate_tau = estimate_tau
    )
    c(
      unpacked$beta,
      if (estimate_tau) unpacked$tau,
      unpacked$alpha,
      unpacked$beta_shape
    )
  }

  set_display_value <- function(par_full, index, value) {
    if (index <= p) {
      par_full[[index]] <- value
      return(par_full)
    }

    next_idx <- p + 1L
    if (estimate_tau) {
      if (index == next_idx) {
        par_full[[index]] <- log(pmax(value, 1e-8))
        return(par_full)
      }
      next_idx <- next_idx + 1L
    }

    if (identical(method, "logistic_selection")) {
      if (index == next_idx) {
        par_full[[index]] <- value
      } else {
        par_full[[index]] <- log(pmax(value, 1e-8))
      }
    } else {
      par_full[[index]] <- log(pmax(value, 1e-8))
    }
    par_full
  }

  n_par <- length(full_par)
  opt_lower <- rep(-Inf, n_par)
  opt_upper <- rep(Inf, n_par)
  display_lower <- c(rep(-Inf, p), if (estimate_tau) 1e-8, if (identical(method, "logistic_selection")) -Inf else 1e-8, 1e-8)
  display_upper <- rep(Inf, length(param_names))

  list(
    model = object,
    q_f = p,
    q_r = length(extra_names),
    base_value = 2 * object[["objective"]],
    full_par = full_par,
    opt_lower = opt_lower,
    opt_upper = opt_upper,
    display_lower = display_lower,
    display_upper = display_upper,
    eval_obj = eval_obj,
    gr = NULL,
    gr_obj = NULL,
    param_names = param_names,
    display_values = display_values,
    set_display_value = set_display_value
  )
}

resolve_profile_parameters <- function(parameters, param_names, q_f, q_r) {
  if (is.null(parameters)) {
    idx <- q_f + seq_len(q_r)
    return(list(indices = idx, names = param_names[idx]))
  }

  if (is.numeric(parameters)) {
    idx <- as.integer(parameters)
    if (any(!is.finite(idx)) || any(idx < 1L) || any(idx > length(param_names))) {
      stop("numeric parameters must index valid optimizer parameters.")
    }
    idx <- unique(idx)
    return(list(indices = idx, names = param_names[idx]))
  }

  if (is.character(parameters)) {
    miss <- setdiff(parameters, param_names)
    if (length(miss) > 0L) {
      stop("unknown parameters: ", paste(miss, collapse = ", "))
    }
    idx <- match(unique(parameters), param_names)
    return(list(indices = idx, names = param_names[idx]))
  }

  stop("parameters must be NULL, numeric indices, or character parameter names.")
}

resolve_profile_pairs <- function(parameter_pairs, param_names) {
  if (is.null(parameter_pairs)) {
    return(list())
  }
  if (!is.list(parameter_pairs)) {
    parameter_pairs <- list(parameter_pairs)
  }
  lapply(parameter_pairs, function(pair) {
    if (length(pair) != 2L) {
      stop("each parameter pair must have length 2.")
    }
    if (is.numeric(pair)) {
      idx <- as.integer(pair)
      if (any(!is.finite(idx)) || any(idx < 1L) || any(idx > length(param_names))) {
        stop("numeric parameter pairs must index valid optimizer parameters.")
      }
      list(indices = idx, names = param_names[idx])
    } else if (is.character(pair)) {
      miss <- setdiff(pair, param_names)
      if (length(miss) > 0L) {
        stop("unknown parameters in pair: ", paste(miss, collapse = ", "))
      }
      idx <- match(pair, param_names)
      list(indices = idx, names = param_names[idx])
    } else {
      stop("parameter pairs must use numeric indices or character names.")
    }
  })
}
