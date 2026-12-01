#' Residuals for MARS Models
#'
#' Compute model residuals from a \code{mars} object with optional scaling.
#'
#' @param object A fitted \code{mars} object.
#' @param type Residual type. One of \code{"raw"}, \code{"pearson"},
#'   \code{"studentized"}, \code{"whitened"}, or \code{"standardized"}.
#' @param ... Not used.
#'
#' @returns A numeric vector of residuals.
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
#' residuals(fit, type = "pearson")
#' }
#'
#' @export
residuals.mars <- function(object,
                           type = c("raw", "pearson", "studentized", "whitened", "standardized"),
                           ...) {
  type <- match.arg(type)

  raw <- object[["residuals"]]
  if(is.null(raw)) {
    fitted_vals <- object[["fitted_values"]]
    effect_vals <- object[["effect_size"]]
    if(is.null(fitted_vals) || is.null(effect_vals)) {
      stop("Residuals are unavailable: object must contain `residuals` or both `fitted_values` and `effect_size`.")
    }
    raw <- as.numeric(effect_vals - fitted_vals)
  } else {
    raw <- as.numeric(raw)
  }

  if(type == "raw") {
    return(raw)
  }

  wmat <- get_weight_matrix(object, length(raw))
  wdiag <- if(!is.null(wmat)) diag(wmat) else NULL
  if(!is.null(wdiag)) {
    wdiag <- ifelse(is.finite(wdiag) & wdiag > 0, wdiag, NA_real_)
  }

  pearson <- if(!is.null(wdiag)) {
    raw * sqrt(wdiag)
  } else {
    sdr <- stats::sd(raw, na.rm = TRUE)
    if(!is.finite(sdr) || sdr <= 0) {
      rep(NA_real_, length(raw))
    } else {
      raw / sdr
    }
  }

  if(type %in% c("pearson", "standardized")) {
    return(as.numeric(pearson))
  }

  if(type == "whitened") {
    inv_cov <- object[["weight_matrix"]]
    if(is.null(inv_cov)) {
      inv_cov <- object[["invPsi"]]
    }
    if(is.null(inv_cov)) {
      return(as.numeric(pearson))
    }

    wres <- tryCatch({
      L <- chol(as.matrix(inv_cov))
      as.numeric(L %*% raw)
    }, error = function(e) {
      as.numeric(pearson)
    })
    return(wres)
  }

  # studentized
  h <- rep(NA_real_, length(raw))
  X <- object[["design_matrix"]]
  if(!is.null(X)) {
    X <- as.matrix(X)
    if(nrow(X) == length(raw) && ncol(X) > 0) {
      h <- compute_hat_diagonal(X = X, wmat = wmat)
    }
  }

  denom <- sqrt(pmax(1 - h, .Machine$double.eps))
  as.numeric(pearson / denom)
}

get_weight_matrix <- function(object, n) {
  mat <- object[["weight_matrix"]]
  if(is.null(mat)) {
    mat <- object[["invPsi"]]
  }
  if(is.null(mat)) {
    return(NULL)
  }
  mat <- tryCatch(as.matrix(mat), error = function(e) NULL)
  if(is.null(mat) || !identical(dim(mat), c(n, n))) {
    return(NULL)
  }
  mat
}

compute_hat_diagonal <- function(X, wmat = NULL) {
  n <- nrow(X)
  if(is.null(wmat)) {
    return(tryCatch({
      xtx_inv <- solve(crossprod(X))
      rowSums((X %*% xtx_inv) * X)
    }, error = function(e) rep(NA_real_, n)))
  }

  tryCatch({
    xtwx_inv <- solve(crossprod(X, wmat %*% X))
    H <- X %*% xtwx_inv %*% crossprod(X, wmat)
    diag(H)
  }, error = function(e) {
    wdiag <- diag(wmat)
    if(length(wdiag) != n) {
      return(rep(NA_real_, n))
    }
    wdiag <- ifelse(is.finite(wdiag) & wdiag > 0, wdiag, NA_real_)
    keep <- is.finite(wdiag)
    xw <- X
    xw[keep, ] <- X[keep, , drop = FALSE] * sqrt(wdiag[keep])
    tryCatch({
      xtwx_inv <- solve(crossprod(xw))
      rowSums((xw %*% xtwx_inv) * xw)
    }, error = function(e2) rep(NA_real_, n))
  })
}

safe_mean_abs <- function(x) {
  keep <- is.finite(x)
  if(!any(keep)) {
    return(NA_real_)
  }
  mean(abs(x[keep]))
}

safe_max_abs <- function(x) {
  keep <- is.finite(x)
  if(!any(keep)) {
    return(NA_real_)
  }
  max(abs(x[keep]))
}

safe_prop_abs_gt <- function(x, threshold) {
  keep <- is.finite(x)
  if(!any(keep)) {
    return(NA_real_)
  }
  mean(abs(x[keep]) > threshold)
}

safe_max <- function(x) {
  keep <- is.finite(x)
  if(!any(keep)) {
    return(NA_real_)
  }
  max(x[keep])
}

#' Residual Diagnostics for MARS Models
#'
#' Compute a compact residual-diagnostics summary that works across univariate,
#' multivariate, and multilevel \code{mars} fits.
#'
#' @param object A fitted \code{mars} object.
#' @param cluster Optional column name in \code{object$data} for cluster-level summaries.
#' @param outcome Optional column name in \code{object$data} for outcome-level summaries.
#'
#' @returns A list containing residual vectors, global summaries, and optional
#'   grouped summaries. Normality and heteroscedasticity tables include status and
#'   reason fields explaining unavailable calculations; their numeric entries remain
#'   NA when the diagnostic cannot be computed. The printed model summary omits
#'   unavailable normality and heteroscedasticity screens; these tables retain the
#'   explanation for direct inspection with residual_diagnostics().
#' @details The raw residual is the observed effect minus the fitted mean.
#'   The summary reports its mean, standard deviation, root mean squared error and
#'   mean absolute error, plus the sum of squared Pearson residuals and internally
#'   studentized residual magnitudes. These are descriptive diagnostics, not a
#'   second heterogeneity test. Studentization conditions on fitted covariance and
#'   fixed-effect leverage; it is not an externally studentized deletion diagnostic.
#'
#'   Shapiro-Wilk is applied to finite whitened residuals (at most the first 5,000)
#'   when at least three nonconstant values exist. Its p-value is an exploratory
#'   screen: whitening and estimation of the mean/covariance do not make fitted
#'   residuals an independent sample with known parameters.
#'
#'   The heteroscedasticity screen correlates absolute raw residuals with fitted
#'   means and fits an ordinary linear trend. It requires at least three finite
#'   observations and variation in both quantities. An intercept-only mean model
#'   has constant fitted values, so this diagnostic is unavailable; the NA entries
#'   do not indicate a fitting failure. The ordinary-regression p-value does not
#'   adjust for within-study dependence, fitted-model selection or multiple screens.
#'   A nonsignificant result does not establish homoscedasticity or normality.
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
#' residual_diagnostics(fit)
#' }
#'
#' @export
residual_diagnostics <- function(object, cluster = NULL, outcome = NULL) {
  raw <- residuals(object, type = "raw")
  pearson <- residuals(object, type = "pearson")
  studentized <- residuals(object, type = "studentized")
  whitened <- residuals(object, type = "whitened")
  fitted_vals <- as.numeric(object[["fitted_values"]])
  n <- length(raw)
  if(length(fitted_vals) != n) fitted_vals <- rep(NA_real_, n)

  dat <- object[["data"]]
  if(is.null(dat) || !is.data.frame(dat)) {
    dat <- data.frame(.index = seq_len(n))
  }
  if(nrow(dat) != n) {
    dat <- data.frame(.index = seq_len(n))
  }

  detect_cluster <- function(x, user_cluster) {
    if(!is.null(user_cluster) && user_cluster %in% names(dat)) {
      return(user_cluster)
    }
    sid <- x[["study_id"]]
    if(is.character(sid) && length(sid) == 1 && sid %in% names(dat)) {
      return(sid)
    }
    rnames <- x[["random_names"]]
    if(!is.null(rnames) && length(rnames) > 0) {
      hit <- rnames[rnames %in% names(dat)]
      if(length(hit) > 0) {
        return(hit[[1]])
      }
    }
    NULL
  }

  detect_outcome <- function(user_outcome) {
    if(!is.null(user_outcome) && user_outcome %in% names(dat)) {
      return(user_outcome)
    }
    candidates <- c("numID", "effectID", "outcome", "outcome_id", "yID")
    hit <- candidates[candidates %in% names(dat)]
    if(length(hit) > 0) hit[[1]] else NULL
  }

  cluster_col <- detect_cluster(object, cluster)
  outcome_col <- detect_outcome(outcome)

  resid_tbl <- data.frame(
    index = seq_len(n),
    fitted = fitted_vals,
    raw = raw,
    pearson = pearson,
    studentized = studentized,
    whitened = whitened,
    stringsAsFactors = FALSE
  )
  if(!is.null(cluster_col)) {
    resid_tbl$cluster <- dat[[cluster_col]]
  }
  if(!is.null(outcome_col)) {
    resid_tbl$outcome <- dat[[outcome_col]]
  }

  finite_raw <- is.finite(raw)
  finite_stud <- is.finite(studentized)
  finite_white <- is.finite(whitened)
  finite_fit <- is.finite(fitted_vals)

  summary_tbl <- data.frame(
    n = n,
    n_finite_raw = sum(finite_raw),
    mean_raw = mean(raw, na.rm = TRUE),
    sd_raw = stats::sd(raw, na.rm = TRUE),
    rmse = sqrt(mean(raw^2, na.rm = TRUE)),
    mae = mean(abs(raw), na.rm = TRUE),
    q_pearson = sum(pearson[is.finite(pearson)]^2),
    mean_abs_studentized = safe_mean_abs(studentized),
    max_abs_studentized = safe_max_abs(studentized),
    prop_abs_studentized_gt2 = safe_prop_abs_gt(studentized, 2),
    prop_abs_studentized_gt3 = safe_prop_abs_gt(studentized, 3),
    stringsAsFactors = FALSE
  )

  normality <- data.frame(
    test = "shapiro_wilk_whitened", n_tested = sum(finite_white),
    statistic = NA_real_, p_value = NA_real_,
    status = "unavailable", reason = "Fewer than three finite whitened residuals.",
    stringsAsFactors = FALSE
  )
  white_vals <- whitened[finite_white]
  if(length(white_vals) > 5000) white_vals <- white_vals[seq_len(5000)]
  normality$n_tested <- length(white_vals)
  if(length(white_vals) >= 3) {
    if(diff(range(white_vals)) == 0) {
      normality$reason <- "Whitened residuals are constant."
    } else {
      sh <- tryCatch(stats::shapiro.test(white_vals), error = function(e) e)
      if(inherits(sh, "error")) normality$reason <- conditionMessage(sh) else {
        normality$statistic <- unname(sh$statistic)
        normality$p_value <- sh$p.value
        normality$status <- "available"; normality$reason <- ""
      }
    }
  }

  keep <- finite_raw & finite_fit
  heteroscedasticity <- data.frame(
    n = sum(keep), corr_abs_raw_fitted = NA_real_, slope = NA_real_, p_value = NA_real_,
    status = "unavailable", reason = "Fewer than three finite residual/fitted pairs.",
    stringsAsFactors = FALSE
  )
  if(sum(keep) >= 3) {
    abs_res <- abs(raw[keep]); fit_sub <- fitted_vals[keep]
    constant <- function(z) diff(range(z)) <= 100 * .Machine$double.eps * max(1, max(abs(z)))
    if(constant(fit_sub)) {
      heteroscedasticity$reason <- "Fitted values are constant; a residual-versus-fitted trend cannot be estimated."
    } else if(constant(abs_res)) {
      heteroscedasticity$reason <- "Absolute residuals are constant; correlation and trend inference are unavailable."
    } else {
      fit_model <- stats::lm(abs_res ~ fit_sub)
      slope <- summary(fit_model)$coefficients
      if("fit_sub" %in% rownames(slope) && is.finite(slope["fit_sub", "Pr(>|t|)"])) {
        heteroscedasticity$corr_abs_raw_fitted <- stats::cor(abs_res, fit_sub)
        heteroscedasticity$slope <- slope["fit_sub", "Estimate"]
        heteroscedasticity$p_value <- slope["fit_sub", "Pr(>|t|)"]
        heteroscedasticity$status <- "available"; heteroscedasticity$reason <- ""
      } else heteroscedasticity$reason <- "The residual trend has no estimable slope or finite inference."
    }
  }

  group_summary <- function(group) {
    spl <- split(seq_len(n), group)
    rows <- lapply(names(spl), function(g) {
      idx <- spl[[g]]
      data.frame(
        group = g,
        n = length(idx),
        mean_raw = mean(raw[idx], na.rm = TRUE),
        rmse = sqrt(mean(raw[idx]^2, na.rm = TRUE)),
        mean_abs_studentized = safe_mean_abs(studentized[idx]),
        q_pearson = sum(pearson[idx][is.finite(pearson[idx])]^2),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
  }

  by_cluster <- if(!is.null(cluster_col)) {
    out <- group_summary(dat[[cluster_col]])
    names(out)[1] <- cluster_col
    out
  } else {
    NULL
  }

  by_outcome <- if(!is.null(outcome_col)) {
    out <- group_summary(dat[[outcome_col]])
    names(out)[1] <- outcome_col
    out
  } else {
    NULL
  }

  structure(
    list(
      structure = object[["structure"]],
      residuals = resid_tbl,
      summary = summary_tbl,
      normality = normality,
      heteroscedasticity = heteroscedasticity,
      by_cluster = by_cluster,
      by_outcome = by_outcome
    ),
    class = "mars_residual_diagnostics"
  )
}

#' Plot residual diagnostics panels for MARS models
#'
#' Draw a compact three-panel residual diagnostic figure showing raw residuals
#' versus fitted values, a studentized residual QQ plot, and a studentized
#' residual histogram.
#'
#' @param fit A fitted \code{mars} object.
#' @param main_prefix Prefix used for the panel titles.
#' @param fitted_jitter Non-negative numeric scalar giving the horizontal jitter
#'   amount applied to fitted values in the raw-residual-versus-fitted panel.
#'   Use \code{0} to disable jitter.
#' @param hist_breaks Histogram breaks for the studentized residual panel. Use
#'   \code{"auto"} to select \code{"Sturges"} when fewer than 30 finite
#'   studentized residuals are available and \code{"FD"} otherwise. Passed to
#'   \code{hist()} after resolution.
#' @param hist_rug Logical; if \code{TRUE}, draw a rug plot beneath the
#'   histogram using the finite studentized residuals.
#' @param ... Additional arguments passed to the first \code{plot()} call.
#'
#' @return Invisibly returns a data frame containing the fitted values,
#'   jittered fitted values used for plotting, raw residuals, studentized
#'   residuals, and the histogram break rule used.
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
#' plot_residual_panel(fit)
#' }
#'
#' @export
plot_residual_panel <- function(fit, main_prefix = "Model", fitted_jitter = 0,
                                hist_breaks = "auto", hist_rug = TRUE, ...) {
  if(!inherits(fit, "mars")) {
    stop("`fit` must be a 'mars' object.")
  }
  if(!is.numeric(fitted_jitter) || length(fitted_jitter) != 1L ||
     is.na(fitted_jitter) || !is.finite(fitted_jitter) || fitted_jitter < 0) {
    stop("`fitted_jitter` must be a single non-negative finite number.")
  }
  if(!(is.character(hist_breaks) && length(hist_breaks) == 1L) &&
     !(is.numeric(hist_breaks) && length(hist_breaks) == 1L && is.finite(hist_breaks))) {
    stop("`hist_breaks` must be 'auto', a hist() break rule string, or a single finite number.")
  }
  if(!is.logical(hist_rug) || length(hist_rug) != 1L || is.na(hist_rug)) {
    stop("`hist_rug` must be TRUE or FALSE.")
  }

  raw <- residuals(fit, type = "raw")
  stud <- residuals(fit, type = "studentized")
  fitvals <- as.numeric(fit[["fitted_values"]])
  finite_stud <- stud[is.finite(stud)]
  resolved_breaks <- hist_breaks
  if(is.character(hist_breaks) && identical(hist_breaks, "auto")) {
    resolved_breaks <- if(length(finite_stud) < 30L) "Sturges" else "FD"
  }
  fitvals_plot <- if(fitted_jitter > 0) {
    jitter(fitvals, amount = fitted_jitter)
  } else {
    fitvals
  }

  op <- graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op), add = TRUE)

  graphics::plot(
    fitvals_plot, raw,
    xlab = "Fitted",
    ylab = "Raw Residual",
    main = paste(main_prefix, "Raw vs Fitted"),
    ...
  )
  graphics::abline(h = 0, lty = 2, col = "gray50")

  stats::qqnorm(stud, main = paste(main_prefix, "Studentized QQ"))
  stats::qqline(stud, col = "gray50")

  graphics::hist(
    stud,
    breaks = resolved_breaks,
    xlab = "Studentized Residual",
    main = paste(main_prefix, "Studentized Histogram"),
    col = "gray85",
    border = "white"
  )
  if(hist_rug && length(finite_stud) > 0) {
    graphics::rug(finite_stud, col = "gray40")
  }

  invisible(data.frame(
    fitted = fitvals,
    fitted_plot = fitvals_plot,
    raw = raw,
    studentized = stud,
    hist_breaks_used = rep(as.character(resolved_breaks), length(stud)),
    stringsAsFactors = FALSE
  ))
}

#' Influence Diagnostics for MARS Models
#'
#' Compute case-level and grouped influence summaries using studentized
#' residuals, leverage, and Cook's distance.
#'
#' @param object A fitted \code{mars} object.
#' @param cluster Optional cluster column in \code{object$data}.
#' @param outcome Optional outcome column in \code{object$data}.
#' @param top_n Number of top influential rows to retain.
#'
#' @returns A list with row-level influence diagnostics, grouped summaries,
#'   thresholds, and top influential rows.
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
#' influence_diagnostics(fit, top_n = 5)
#' }
#'
#' @export
influence_diagnostics <- function(object, cluster = NULL, outcome = NULL, top_n = 10L) {
  raw <- residuals(object, type = "raw")
  studentized <- residuals(object, type = "studentized")
  fitted_vals <- as.numeric(object[["fitted_values"]])
  n <- length(raw)

  dat <- object[["data"]]
  if(is.null(dat) || !is.data.frame(dat) || nrow(dat) != n) {
    dat <- data.frame(.index = seq_len(n))
  }

  detect_cluster <- function(x, user_cluster) {
    if(!is.null(user_cluster) && user_cluster %in% names(dat)) {
      return(user_cluster)
    }
    sid <- x[["study_id"]]
    if(is.character(sid) && length(sid) == 1 && sid %in% names(dat)) {
      return(sid)
    }
    rnames <- x[["random_names"]]
    if(!is.null(rnames) && length(rnames) > 0) {
      hit <- rnames[rnames %in% names(dat)]
      if(length(hit) > 0) {
        return(hit[[1]])
      }
    }
    NULL
  }

  detect_outcome <- function(user_outcome) {
    if(!is.null(user_outcome) && user_outcome %in% names(dat)) {
      return(user_outcome)
    }
    candidates <- c("numID", "effectID", "outcome", "outcome_id", "yID")
    hit <- candidates[candidates %in% names(dat)]
    if(length(hit) > 0) hit[[1]] else NULL
  }

  cluster_col <- detect_cluster(object, cluster)
  outcome_col <- detect_outcome(outcome)

  leverage <- rep(NA_real_, n)
  X <- object[["design_matrix"]]
  if(!is.null(X)) {
    X <- as.matrix(X)
    if(nrow(X) == n && ncol(X) > 0) {
      leverage <- compute_hat_diagonal(X = X, wmat = get_weight_matrix(object, n))
    }
  }

  p <- if(!is.null(X) && ncol(X) > 0) ncol(X) else 1
  denom <- pmax(1 - leverage, .Machine$double.eps)
  cooks <- (studentized^2 * leverage) / (p * denom)
  influence_score <- abs(studentized) * sqrt(pmax(leverage, 0) / denom)

  cook_cut <- 4 / max(n, 1)
  lev_cut <- 2 * p / max(n, 1)
  stud_cut <- 2
  flagged <- (is.finite(cooks) & cooks > cook_cut) |
    (is.finite(leverage) & leverage > lev_cut) |
    (is.finite(studentized) & abs(studentized) > stud_cut)

  out_tbl <- data.frame(
    index = seq_len(n),
    fitted = fitted_vals,
    raw = raw,
    studentized = studentized,
    leverage = leverage,
    cooks_distance = cooks,
    influence_score = influence_score,
    flagged = flagged,
    stringsAsFactors = FALSE
  )
  if(!is.null(cluster_col)) {
    out_tbl$cluster <- dat[[cluster_col]]
  }
  if(!is.null(outcome_col)) {
    out_tbl$outcome <- dat[[outcome_col]]
  }

  group_summary <- function(group) {
    spl <- split(seq_len(n), group)
    rows <- lapply(names(spl), function(g) {
      idx <- spl[[g]]
      data.frame(
        group = g,
        n = length(idx),
        max_abs_studentized = safe_max_abs(studentized[idx]),
        max_leverage = safe_max(leverage[idx]),
        cook_sum = sum(cooks[idx], na.rm = TRUE),
        cook_max = safe_max(cooks[idx]),
        n_flagged = sum(flagged[idx], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
  }

  by_cluster <- if(!is.null(cluster_col)) {
    out <- group_summary(dat[[cluster_col]])
    names(out)[1] <- cluster_col
    out
  } else {
    NULL
  }

  by_outcome <- if(!is.null(outcome_col)) {
    out <- group_summary(dat[[outcome_col]])
    names(out)[1] <- outcome_col
    out
  } else {
    NULL
  }

  ord <- order(out_tbl$cooks_distance, decreasing = TRUE, na.last = NA)
  top_n <- max(1L, as.integer(top_n))
  top_rows <- if(length(ord) > 0) out_tbl[head(ord, top_n), , drop = FALSE] else out_tbl[0, , drop = FALSE]

  thresholds <- data.frame(
    n = n,
    p = p,
    cooks_distance = cook_cut,
    leverage = lev_cut,
    abs_studentized = stud_cut,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      structure = object[["structure"]],
      influence = out_tbl,
      by_cluster = by_cluster,
      by_outcome = by_outcome,
      thresholds = thresholds,
      top = top_rows
    ),
    class = "mars_influence_diagnostics"
  )
}


print_mars_residual_diagnostics <- function(diagnostics, digits = 4L) {
  cat("\n\nResidual Diagnostics:\n")
  if(is.null(diagnostics) || is.null(diagnostics$summary)) {
    cat("Not available.\n"); return(invisible(NULL))
  }
  labels <- c(n = "Observations", n_finite_raw = "Finite raw residuals",
    mean_raw = "Mean raw residual", sd_raw = "SD of raw residuals", rmse = "Root mean squared residual",
    mae = "Mean absolute residual", q_pearson = "Sum of squared Pearson residuals",
    mean_abs_studentized = "Mean |studentized residual|",
    max_abs_studentized = "Maximum |studentized residual|",
    prop_abs_studentized_gt2 = "Proportion |studentized residual| > 2",
    prop_abs_studentized_gt3 = "Proportion |studentized residual| > 3")
  values <- unlist(diagnostics$summary[1,,drop=FALSE], use.names=TRUE)
  names_out <- labels[names(values)]; names_out[is.na(names_out)] <- names(values)[is.na(names_out)]
  print(data.frame(Diagnostic = unname(names_out), Value = vapply(values, function(v)
    if(is.finite(v)) format(signif(v, digits), trim=TRUE, scientific=FALSE) else "Not available",
    character(1))), row.names=FALSE, right=FALSE)
  screen <- function(table, columns, heading) {
    if(is.null(table) || !nrow(table)) return(invisible(NULL))
    if("status" %in% names(table) && table$status[1] != "available") return(invisible(NULL))
    measures <- unlist(table[intersect(c("statistic", "corr_abs_raw_fitted", "slope", "p_value"), names(table))])
    if(!any(is.finite(measures))) return(invisible(NULL))
    cat("\n", heading, ":\n", sep="")
    selected <- table[intersect(names(columns), names(table))]
    names(selected) <- unname(columns[names(selected)])
    print(selected, row.names=FALSE, digits=digits)
  }

  screen(diagnostics$normality, c(n_tested="N",statistic="W",p_value="p-value"),
    "Normality screen (Shapiro-Wilk, whitened residuals)")
  screen(diagnostics$heteroscedasticity, c(n="N",corr_abs_raw_fitted="Correlation",slope="Slope",p_value="p-value"),
    "Heteroscedasticity screen (|raw residual| vs fitted)")
  invisible(diagnostics)
}
