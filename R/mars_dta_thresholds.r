#' Pool diagnostic accuracy at reported thresholds
#'
#' Fit a Gaussian or multinomial random-effects model for the sensitivity
#' and specificity of one test evaluated at multiple cutoffs.
#'
#' @inheritParams dta_threshold_effects
#' @param estimation_method Restricted maximum likelihood (`"REML"`, default)
#'   or maximum likelihood (`"MLE"`). Multinomial fits use ML.
#' @param structure Between-study covariance. The default `"DIAG1"` fits
#'   separate variances for each endpoint and cutoff. `"UN"` also estimates
#'   their covariances. Both use the full within-study sampling blocks
#'   for Gaussian fits. For multinomial fits, `"UN"` (the default) allows
#'   correlated study-level score locations across the two strata and
#'   `"DIAG1"` estimates independent location effects.
#' @param control Named optimizer controls passed to [mars()] for Gaussian
#'   fits or to [stats::optim()] for multinomial fits.
#' @param family Sampling model, either `"gaussian"` (default) or
#'   `"multinomial"`.
#' @param quadrature Number of adaptive Gauss–Hermite nodes per dimension
#'   for multinomial fits, an integer from 3 to 35.
#'
#' @details
#' Supply at least two distinct cutoffs overall. Studies may report
#' different subsets. Gaussian fits require at least two studies per
#' cutoff. For Gaussian `"UN"`,
#' each pair of cutoffs must be reported together in at least one study.
#' Each study's sampling block must be invertible. The fitting function
#' identifies affected studies when a block is singular or nearly singular.
#'
#' Gaussian fits estimate separate means at each observed cutoff. Their
#' ordering is unconstrained, so the estimates can be nonmonotone.
#'
#' Multinomial fits use the raw score bins, with one logistic distribution
#' per reference-standard stratum. Each stratum has its own mean location
#' and scale, with normally distributed study-level location effects.
#' The within-study likelihood integrates the product of the two
#' multinomial probabilities over these effects. Empty bins are valid and
#' `zero_cell` must be `"none"`. The scales are shared across studies
#' within each stratum. For numerical optimization, log scales in
#' standardized cutoff units are bounded between -12 and 12.
#'
#' @return A `mars_dta_thresholds` object containing the underlying `mars`
#'   fit (`fit`), labeled between-study covariance (`tau`), and all
#'   components returned by [dta_threshold_effects()] for Gaussian fits.
#'   Multinomial fits contain the optimizer result in `fit`, the raw
#'   `score_bins`, `cutoffs`, and a `parameters` table with fitted locations
#'   and scales. The multinomial `tau` measures between-study location
#'   covariance in squared score units.
#' @references
#' Hamza, T. H., et al. (2009). Multivariate random effects meta-analysis
#' of diagnostic tests with multiple thresholds. *BMC Medical Research
#' Methodology*, 9, 73. \doi{10.1186/1471-2288-9-73}
#'
#' Jones, H. E., Gatsonis, C. A., Trikalinos, T. A., Welton, N. J., and
#' Ades, A. E. (2019). Quantifying how diagnostic test accuracy depends on
#' threshold in a meta-analysis. *Statistics in Medicine*, 38(24), 4789--4803.
#' \doi{10.1002/sim.8301}.
#' @seealso [summary.mars_dta_thresholds()], [dta_sroc()]
#' @md
#' @examples
#' i <- seq_len(24)
#' threshold_studies <- do.call(rbind, lapply(0:2, function(cutoff) {
#'   TP <- round(200 * plogis(1.6 - .9 * cutoff + .65 * sin(i) + .15 * cutoff * cos(2 * i)))
#'   FP <- round(200 * plogis(.2 - 1.05 * cutoff + .55 * cos(i) + .15 * cutoff * sin(2 * i)))
#'   data.frame(study_id = sprintf("s%02d", i), threshold = cutoff,
#'              TP = TP, FN = 200 - TP, FP = FP, TN = 200 - FP)
#' }))
#' fit <- mars_dta_thresholds(threshold_studies)
#' summary(fit)$pooled
#' @export
mars_dta_thresholds <- function(data, studyID = "study_id", threshold = "threshold",
                                 tp = "TP", fn = "FN", fp = "FP", tn = "TN",
                                 positive = c("higher", "lower"),
                                 zero_cell = c("none", "add_half"),
                                 estimation_method = c("REML", "MLE"),
                                 structure = c("DIAG1", "UN"), control = list(),
                                 family = c("gaussian", "multinomial"), quadrature = 11L) {
  family <- match.arg(family)
  positive <- match.arg(positive)
  zero_cell <- match.arg(zero_cell)
  if(family == "multinomial") {
    if(!missing(estimation_method) && match.arg(estimation_method) != "MLE")
      stop("Multinomial diagnostic models require estimation_method = 'MLE'.")
    if(zero_cell != "none") stop("Multinomial diagnostic models require zero_cell = 'none'.")
    if(!is.numeric(quadrature) || is.complex(quadrature) || length(quadrature) != 1L ||
       !is.finite(quadrature) || quadrature < 3L || quadrature > 35L || quadrature != floor(quadrature))
      stop("quadrature must be an integer from 3 to 35.")
    structure <- if(missing(structure)) "UN" else match.arg(structure)
    prepared <- dta_threshold_prepare(data, studyID, threshold, tp, fn, fp, tn,
                                       positive, zero_cell, gaussian = FALSE)
    model <- dta_threshold_multinomial_fit(prepared, structure, quadrature, control)
    return(base::structure(c(list(call = match.call(), family = family), model, prepared),
                           class = "mars_dta_thresholds"))
  }
  if(!missing(quadrature)) stop("quadrature applies only to multinomial diagnostic models.")
  estimation_method <- match.arg(estimation_method)
  structure <- match.arg(structure)
  prepared <- dta_threshold_effects(data, studyID, threshold, tp, fn, fp, tn,
                                     positive = positive, zero_cell = zero_cell)
  effect_ids <- prepared$cutoffs$effect_id
  if(length(effect_ids) < 4L) stop("At least two distinct thresholds are required.")
  effects <- prepared$effects
  reports <- table(effects$study_id, factor(effects$effect_id, levels = effect_ids)) > 0
  if(any(colSums(reports) < 2L)) stop("Each threshold must be reported by at least two studies.")
  if(structure == "UN" && any(crossprod(reports) == 0))
    stop("UN requires every pair of thresholds to be reported together in at least one study.")

  model <- dta_gaussian_fit(prepared, effect_ids, estimation_method, structure, control)
  base::structure(c(list(call = match.call(), family = family), model, prepared),
                  class = "mars_dta_thresholds")
}

#' Summarize and plot threshold-specific diagnostic accuracy
#'
#' @param object,x A fitted [mars_dta_thresholds()] object.
#' @param level Confidence level between zero and one.
#' @param thresholds Numeric vector of cutoffs for prediction or plotting.
#'   Defaults to the observed cutoffs for predictions and Gaussian plots.
#'   Multinomial plots default to a grid spanning the observed cutoffs.
#'   Gaussian predictions require reported cutoffs.
#' @param ... Graphical arguments passed to [graphics::plot()] when plotting.
#' @param xlim,ylim,xlab,ylab Axis limits and labels for the ROC plot.
#' @param labels Logical. Label each operating point with its reported cutoff.
#' @param type Plot type passed to [graphics::plot()]. Defaults to points
#'   for Gaussian fits and a line for multinomial fits.
#'
#' @details
#' The summary gives inverse logits of the fitted means and pointwise
#' Wald confidence intervals. The ROC plot places these fitted operating
#' points at one minus specificity and sensitivity. Multinomial predictions
#' evaluate the logistic distributions at the mean study locations. They
#' flag extrapolation beyond the observed cutoff range. Their pointwise
#' Wald intervals use the observed information when available and have
#' missing limits otherwise. For a latent-threshold summary curve from a
#' single-test bivariate fit, see [dta_sroc()].
#'
#' @return `summary()` returns a list with a `pooled` data frame, the
#'   number of studies, estimation method and between-study covariance.
#'   The table includes the number of studies reporting each cutoff.
#'   `predict()` returns a data frame with accuracy and interval limits.
#'   `plot()` invisibly returns the coordinates of the plotted points.
#' @md
#' @export
summary.mars_dta_thresholds <- function(object, level = .95, ...) {
  if(identical(object$family, "multinomial")) {
    pooled <- stats::predict(object, level = level)
    observed <- unique(pooled$threshold)
    reported <- tabulate(match(object$score_bins$upper, observed), length(observed))
    pooled$studies <- reported[match(pooled$threshold, observed)]
    return(list(pooled = pooled, studies = length(unique(object$score_bins$study_id)),
                method = "MLE", level = level, tau = object$tau, parameters = object$parameters))
  }
  mars_validate_inference_level(level)
  mars_check_convergence(object$fit, "stop")
  beta <- unname(stats::coef(object$fit))
  margin <- stats::qnorm((1 + level) / 2) * sqrt(diag(stats::vcov(object$fit)))
  pooled <- object$cutoffs
  pooled$studies <- tabulate(match(object$effects$effect_id, pooled$effect_id), nrow(pooled))
  pooled$estimate <- stats::plogis(beta)
  pooled$lower <- stats::plogis(beta - margin)
  pooled$upper <- stats::plogis(beta + margin)
  list(pooled = pooled, studies = length(object$sampling_covariance),
       method = object$fit$estimation_method, level = level, tau = object$tau)
}

#' @rdname summary.mars_dta_thresholds
#' @export
predict.mars_dta_thresholds <- function(object, thresholds = NULL, level = .95, ...) {
  observed <- unique(object$cutoffs$threshold)
  if(is.null(thresholds)) thresholds <- observed
  if(!is.numeric(thresholds) || is.complex(thresholds) || !is.null(dim(thresholds)) ||
     !length(thresholds) || any(!is.finite(thresholds)))
    stop("thresholds must be a nonempty numeric vector of finite cutoffs.")
  if(!identical(object$family, "multinomial")) {
    i <- match(thresholds, observed)
    if(anyNA(i)) stop("Gaussian predictions require reported cutoffs.")
    return(summary(object, level = level)$pooled[as.vector(rbind(2L * i - 1L, 2L * i)), ])
  }
  mars_validate_inference_level(level)
  fit <- object$fit
  mars_check_convergence(fit, "stop")
  endpoint <- rep(1:2, length(thresholds))
  cutoff <- rep(thresholds, each = 2L)
  scale <- fit$scale[endpoint]
  eta <- ((cutoff - fit$center) / fit$unit - fit$location[endpoint]) / scale
  direction <- if(object$positive == "higher") c(-1, 1) else c(1, -1)
  G <- matrix(0, length(eta), 4L)
  G[cbind(seq_along(eta), endpoint)] <- -1 / scale
  G[cbind(seq_along(eta), 2L + endpoint)] <- -eta
  margin <- rep(NA_real_, length(eta))
  if(all(is.finite(fit$vcov)) && any(is.finite(eta))) {
    finite <- is.finite(eta)
    gradient <- G[finite, , drop = FALSE]
    variance <- rowSums((gradient %*% fit$vcov) * gradient)
    margin[finite] <- stats::qnorm((1 + level) / 2) * sqrt(variance)
  }
  eta <- eta * direction[endpoint]
  data.frame(threshold = cutoff, endpoint = c("sensitivity", "specificity")[endpoint],
             estimate = stats::plogis(eta), lower = stats::plogis(eta - margin),
             upper = stats::plogis(eta + margin),
             extrapolated = cutoff < min(observed) | cutoff > max(observed))
}

#' @rdname summary.mars_dta_thresholds
#' @export
plot.mars_dta_thresholds <- function(x, ..., xlim = c(0, 1), ylim = c(0, 1),
                                    xlab = "False-positive rate", ylab = "Sensitivity",
                                    labels = TRUE, thresholds = NULL,
                                    type = if(identical(x$family, "multinomial")) "l" else "p") {
  if(!is.logical(labels) || length(labels) != 1L || is.na(labels))
    stop("labels must be TRUE or FALSE.")
  multinomial <- identical(x$family, "multinomial")
  observed <- unique(x$cutoffs$threshold)
  if(multinomial && is.null(thresholds))
    thresholds <- sort(unique(c(observed, seq(min(observed), max(observed), length.out = 101L))))
  pooled <- stats::predict(x, thresholds = thresholds)
  sensitivity <- pooled[pooled$endpoint == "sensitivity", ]
  specificity <- pooled[pooled$endpoint == "specificity", ]
  points <- data.frame(threshold = sensitivity$threshold,
                       fpr = 1 - specificity$estimate, sensitivity = sensitivity$estimate)
  if(multinomial) {
    points$extrapolated <- sensitivity$extrapolated
    points <- points[order(points$threshold), , drop = FALSE]
    rownames(points) <- NULL
  }
  graphics::plot(points$fpr, points$sensitivity, xlim = xlim, ylim = ylim,
                 xlab = xlab, ylab = ylab, type = type, ...)
  if(labels) {
    at <- if(multinomial) which(points$threshold %in% observed) else seq_len(nrow(points))
    graphics::text(points$fpr[at], points$sensitivity[at], points$threshold[at], pos = 4)
  }
  invisible(points)
}
