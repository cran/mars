#' Bivariate meta-analysis of diagnostic test accuracy
#'
#' Fit a Gaussian or binomial bivariate random-effects model for logit
#' sensitivity and logit specificity from one 2-by-2 table per independent study.
#'
#' @param data Data frame with one row per study for a single index test.
#' @param studyID Name of the study identifier column.
#' @param tp,fn,fp,tn Names of the true-positive, false-negative, false-positive,
#'   and true-negative count columns, respectively.
#' @param moderators Optional one-sided formula of study-level predictors.
#'   Each endpoint has its own intercept and moderator coefficients.
#' @param estimation_method Restricted maximum likelihood (`"REML"`, the
#'   Gaussian default) or maximum likelihood (`"MLE"`, required for binomial).
#' @param structure Between-study covariance structure. Use `"UN"` for two
#'   variances and a covariance, or `"DIAG1"` for two independent random effects.
#' @param zero_cell For Gaussian fits, use `"add_half"` to add 0.5 to both
#'   cells of any stratum containing a zero, or `"none"` to require finite
#'   uncorrected logits. Binomial fits use the original counts and require
#'   `"none"` if this argument is supplied.
#' @param missing Use `"fail"` to reject missing counts or moderator values,
#'   or `"omit"` to drop entire studies with missing inputs. Study IDs must
#'   always be present and unique.
#' @param control Named list of optimizer controls passed to [mars()] or to
#'   [stats::optim()] with L-BFGS-B for binomial fits.
#' @param family Sampling model. `"gaussian"` (default) fits transformed study
#'   estimates. `"binomial"` models the counts directly.
#' @param quadrature Number of adaptive Gauss–Hermite nodes per dimension for
#'   binomial fits, an integer from 3 to 35. Increase from the default of 11 to
#'   check numerical stability if counts or heterogeneity are extreme.
#'
#' @details
#' Sensitivity uses TP and FN, and specificity uses TN and FP. Both strata
#' must have positive totals. For Gaussian fits, [compute_es()] calculates the
#' two logit proportions and their approximate variances. Conditional on the
#' stratum totals, their within-study sampling covariance is zero. For
#' binomial fits, TP and TN have conditionally independent binomial likelihoods
#' given the study's random effects. A zero cell is valid as long as both
#' successes and failures are observed for each endpoint across the included
#' studies. Both models allow true logit values to covary across studies.
#'
#' A threshold may be a study-level moderator when each study contributes
#' one table. Multiple tests or thresholds measured within a study require
#' additional modeling of their dependence.
#'
#' @return A `mars_dta` object containing the underlying `mars` fit or binomial
#'   optimizer result (`fit`),
#'   original tables (`counts`), endpoint-level analysis data (`effects`),
#'   labeled logit-scale heterogeneity covariance (`tau`), and omitted study
#'   IDs (`omitted_studies`). The effects include raw counts and a continuity
#'   correction flag for each endpoint. Gaussian effects also include `yi`
#'   and `vi`. For binomial fits, `fit$log_likelihood` includes the binomial
#'   normalizing constants.
#'
#' @references
#' Reitsma, J. B., et al. (2005). Bivariate analysis of sensitivity and
#' specificity produces informative summary measures in diagnostic reviews.
#' *Journal of Clinical Epidemiology*, 58(10), 982–990.
#' \doi{10.1016/j.jclinepi.2005.02.022}
#'
#' Chu, H., and Cole, S. R. (2006). Bivariate meta-analysis of sensitivity and
#' specificity with sparse data: a generalized linear mixed model approach.
#' *Journal of Clinical Epidemiology*, 59(12), 1331–1332.
#' \doi{10.1016/j.jclinepi.2006.06.011}
#'
#' Rutter, C. M., and Gatsonis, C. A. (2001). A hierarchical regression
#' approach to meta-analysis of diagnostic test accuracy evaluations.
#' *Statistics in Medicine*, 20(19), 2865--2884. \doi{10.1002/sim.942}.
#'
#' Harbord, R. M., Deeks, J. J., Egger, M., Whiting, P., and Sterne, J. A. C. (2007).
#' A unification of models for meta-analysis of diagnostic accuracy studies.
#' *Biostatistics*, 8(2), 239--251. \doi{10.1093/biostatistics/kxl004}.
#'
#' @seealso [dta_sroc()], [predict.mars_dta()], [compute_es()], [mars()]
#' @md
#' @examples
#' counts <- data.frame(study = 1:8, TP = c(44, 50, 56, 59, 64, 68, 69, 71),
#'                      TN = c(52, 42, 62, 74, 53, 65, 59, 72))
#' counts <- transform(counts, FN = 80 - TP, FP = 90 - TN)
#' fit <- mars_dta(counts, studyID = "study")
#' predict(fit)
#' @export
mars_dta <- function(data, studyID, tp = "TP", fn = "FN", fp = "FP", tn = "TN",
                     moderators = NULL, estimation_method = c("REML", "MLE"),
                     structure = c("UN", "DIAG1"),
                     zero_cell = c("add_half", "none"),
                     missing = c("fail", "omit"), control = list(),
                     family = c("gaussian", "binomial"), quadrature = 11L) {
  fit_call <- match.call()
  family <- match.arg(family)
  if(family == "binomial") {
    if(!missing(estimation_method) && match.arg(estimation_method) != "MLE")
      stop("Binomial diagnostic models require estimation_method = 'MLE'.")
    if(!missing(zero_cell) && match.arg(zero_cell) != "none")
      stop("Binomial diagnostic models require zero_cell = 'none'.")
    if(!is.numeric(quadrature) || is.complex(quadrature) || length(quadrature) != 1L || !is.finite(quadrature) ||
       quadrature < 3L || quadrature > 35L || quadrature != floor(quadrature))
      stop("quadrature must be an integer from 3 to 35.")
    estimation_method <- "MLE"
    zero_cell <- "none"
  } else {
    if(!missing(quadrature)) stop("quadrature applies only to binomial diagnostic models.")
    estimation_method <- match.arg(estimation_method)
    zero_cell <- match.arg(zero_cell)
  }
  structure <- match.arg(structure)
  missing <- match.arg(missing)
  if(!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
    stop("data must be a nonempty data frame with unique column names.")
  data <- as.data.frame(data)
  columns <- list(studyID, tp, fn, fp, tn)
  if(!all(vapply(columns, function(x) is.character(x) && length(x) == 1L &&
                x %in% names(data), logical(1))) || anyDuplicated(unlist(columns)))
    stop("Supply five distinct column names for studyID, tp, fn, fp, and tn.")
  ids <- data[[studyID]]
  if(!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
     any(!nzchar(trimws(as.character(ids)))) || anyDuplicated(ids))
    stop("Study identifiers must be nonmissing and unique, with one table per study.")
  ids <- as.character(ids)
  counts <- data.frame(study_id = ids, TP = data[[tp]], FN = data[[fn]],
                       FP = data[[fp]], TN = data[[tn]], row.names = NULL)
  if(!all(vapply(columns[-1L], function(x) is.numeric(data[[x]]) && !is.complex(data[[x]]) &&
                is.null(dim(data[[x]])), logical(1))))
    stop("Diagnostic counts must be numeric vectors of nonnegative integers.")

  endpoints <- c("sensitivity", "specificity")
  fit_formula <- ~ 0 + .dta_endpoint
  predictors <- character()
  if(!is.null(moderators)) {
    if(!inherits(moderators, "formula") || length(moderators) != 2L ||
       "." %in% all.vars(moderators) || "|" %in% all.names(moderators) ||
       "||" %in% all.names(moderators))
      stop("moderators must be a one-sided formula naming study-level predictors.")
    moderator_terms <- stats::terms(moderators)
    if(length(attr(moderator_terms, "offset")) || attr(moderator_terms, "intercept") != 1L)
      stop("moderators must retain the intercept and cannot include offsets.")
    predictors <- all.vars(moderators)
    if(!all(predictors %in% names(data)))
      stop("All moderator variables must be columns in data.")
    reserved <- c(".dta_endpoint", ".dta_study", ".dta_yi", ".dta_vi", ".dta_total")
    if(any(predictors %in% reserved))
      stop("Rename moderator columns that use reserved .dta_ names.")
    if(length(attr(moderator_terms, "term.labels"))) {
      fit_formula <- stats::as.formula(
        call("~", call("+", fit_formula[[2L]], call(":", quote(.dta_endpoint), moderators[[2L]]))),
        env = environment(moderators)
      )
    }
  }
  incomplete <- !stats::complete.cases(data[, unique(c(unlist(columns), predictors)), drop = FALSE])
  if(any(incomplete) && missing == "fail")
    stop("Missing counts or moderators in studies: ", paste(ids[incomplete], collapse = ", "))
  counts <- counts[!incomplete, , drop = FALSE]
  rownames(counts) <- NULL
  if(nrow(counts) < 2L) stop("At least two complete studies are required.")
  cells <- as.matrix(counts[-1L])
  if(any(!is.finite(cells) | cells < 0 | cells != floor(cells)))
    stop("Diagnostic counts must be finite nonnegative integers.")

  study_rows <- rep(seq_len(nrow(counts)), each = 2L)
  endpoint <- factor(rep(endpoints, nrow(counts)), levels = endpoints)
  events <- as.numeric(rbind(counts$TP, counts$TN))
  failures <- as.numeric(rbind(counts$FN, counts$FP))
  totals <- events + failures
  if(any(!is.finite(totals) | totals <= 0))
    stop("Each study must have positive finite totals in both reference-standard strata.")
  boundary <- events == 0 | failures == 0
  if(family == "gaussian" && zero_cell == "none" && any(boundary))
    stop("Zero cells give infinite logits with zero_cell = 'none'. Affected studies: ",
         paste(unique(counts$study_id[study_rows[boundary]]), collapse = ", "))

  effects <- data.frame(study_id = counts$study_id[study_rows], endpoint = endpoint,
                        events = events, failures = failures, total = totals,
                        corrected = boundary & zero_cell == "add_half")
  profiles <- droplevels(data[!incomplete, predictors, drop = FALSE])
  long <- profiles[study_rows, , drop = FALSE]
  long$.dta_endpoint <- endpoint
  design <- rs_design_spec(fit_formula, long)
  X <- rs_design_matrix(design, long)
  if(any(!is.finite(X)) || qr(X)$rank < ncol(X) || ncol(X) >= nrow(X))
    stop("The moderator design must be finite, full rank, and have residual degrees of freedom.")
  if(family == "binomial") {
    fit_rows <- order(effects$study_id, endpoint)
    fit <- dta_binomial_fit(X[fit_rows, , drop = FALSE], events[fit_rows],
                            failures[fit_rows], structure, quadrature, control)
    tau <- fit$tau
  } else {
    es <- compute_es(effects, measure = "PLO", design = "single_group",
                     input = "proportion_counts", events = "events", n_total = "total",
                     study_id = "study_id", zero_cell = zero_cell, errors = "stop")
    effects$yi <- es$data$yi
    effects$vi <- es$data$vi
    long$.dta_study <- effects$study_id
    long$.dta_yi <- effects$yi
    long$.dta_vi <- effects$vi
    long$.dta_total <- totals
    attr(fit_formula, "mars_fixed_design") <- design
    # This sampling route uses the validated variances directly on the diagonal.
    fit <- mars(data = long, studyID = ".dta_study", effectID = ".dta_endpoint",
                sample_size = ".dta_total", effectsize_type = "precomputed",
                effectsize_name = ".dta_yi", variance = ".dta_vi",
                varcov_type = "multilevel", structure = structure,
                estimation_method = estimation_method, multivariate_covs = fit_formula,
                control = control)
    tau <- as.matrix(fit$est_values$Tau)
  }
  dimnames(tau) <- list(endpoints, endpoints)
  eigenvalues <- eigen(tau, symmetric = TRUE, only.values = TRUE)$values
  boundary_fit <- min(eigenvalues) <= 1e-8 * max(1, eigenvalues)
  correlation <- if(all(diag(tau) > 0)) stats::cov2cor(tau)[1L, 2L] else NA_real_

  base::structure(list(call = fit_call, fit = fit, counts = counts, effects = effects,
                       omitted_studies = ids[incomplete], tau = tau,
                       correlation = correlation, boundary = boundary_fit,
                       endpoints = endpoints, predictors = predictors, design = design,
                       zero_cell = zero_cell, family = family), class = "mars_dta")
}

#' Summarize, predict, and plot diagnostic accuracy
#'
#' @param object,x A fitted [mars_dta()] object or, for printing a summary,
#'   the result of `summary()`.
#' @param newdata Data frame with one row per moderator profile. Required for
#'   prediction and plotting when the fit has moderators. A summary without
#'   profiles reports the fitted coefficients.
#' @param level Confidence or prediction level between zero and one.
#' @param interval Use `"confidence"` for the fitted mean logits or
#'   `"prediction"` for the true logits in a new study.
#' @param xlim,ylim,xlab,ylab Axis limits and labels for the ROC plot.
#' @param sroc Logical. Overlay the [dta_sroc()] curve for the plotted
#'   moderator profile.
#' @param ... For `plot()`, graphical arguments passed to [graphics::plot()].
#'   Unused by the other methods.
#'
#' @details
#' The reported operating point is the inverse logit of the fitted mean for
#' each endpoint. Intervals are Wald intervals computed on the logit scale
#' and back-transformed. Prediction intervals add the estimated between-study
#' variance and describe true study accuracy. The plot takes one moderator
#' profile and shows raw study estimates with joint confidence and prediction
#' regions formed on the logit scale and transformed onto ROC axes.
#' For binomial fits, the coefficient covariance comes from the observed
#' information of the integrated likelihood. If that information cannot be
#' inverted, interval limits are missing and the ROC plot omits the regions.
#'
#' @return `predict()` returns a data frame with two rows per profile.
#'   `summary()` returns study counts, coefficients, pooled accuracy when
#'   profiles are available, and heterogeneity and convergence diagnostics.
#'   `plot()` invisibly returns the summary point and region coordinates,
#'   plus the curve coordinates when `sroc = TRUE`.
#'   `coef()` and `vcov()` return the logit-scale coefficients and their
#'   estimated covariance matrix.
#' @md
#' @export
predict.mars_dta <- function(object, newdata = NULL, level = .95,
                             interval = c("confidence", "prediction"), ...) {
  interval <- match.arg(interval)
  mars_validate_inference_level(level)
  design <- dta_prediction_design(object, newdata)
  eta <- as.numeric(design %*% stats::coef(object))
  variance <- rowSums((design %*% stats::vcov(object)) * design)
  if(interval == "prediction") variance <- variance + rep_len(diag(object$tau), length(eta))
  margin <- stats::qnorm((1 + level) / 2) * sqrt(variance)
  data.frame(profile = rep(seq_len(length(eta) / 2), each = 2L),
             endpoint = rep_len(object$endpoints, length(eta)),
             logit = eta, estimate = stats::plogis(eta),
             lower = stats::plogis(eta - margin), upper = stats::plogis(eta + margin),
             row.names = NULL)
}

#' @rdname predict.mars_dta
#' @export
coef.mars_dta <- function(object, ...) {
  if(inherits(object$fit, "mars")) stats::coef(object$fit, ...) else object$fit$coefficients
}

#' @rdname predict.mars_dta
#' @export
vcov.mars_dta <- function(object, ...) {
  if(inherits(object$fit, "mars")) stats::vcov(object$fit, ...) else object$fit$vcov
}

dta_prediction_design <- function(object, newdata) {
  mars_check_convergence(object$fit, "stop")
  if(is.null(newdata)) {
    if(length(object$predictors)) stop("Supply newdata with values for the fitted moderators.")
    newdata <- data.frame(row.names = 1L)
  }
  if(!is.data.frame(newdata) || !nrow(newdata) ||
     !all(object$predictors %in% names(newdata)))
    stop("newdata must have at least one row and contain all fitted moderator columns.")
  newdata <- as.data.frame(newdata)
  long <- newdata[rep(seq_len(nrow(newdata)), each = 2L), object$predictors, drop = FALSE]
  long$.dta_endpoint <- factor(rep(object$endpoints, nrow(newdata)), levels = object$endpoints)
  X <- rs_design_matrix(object$design, long)
  if(any(!is.finite(X))) stop("newdata produced missing or nonfinite design values.")
  X
}

#' @rdname predict.mars_dta
#' @export
summary.mars_dta <- function(object, newdata = NULL, level = .95, ...) {
  mars_validate_inference_level(level)
  convergence <- object$fit$optim_values$convergence
  pooled <- if(convergence == 0 && (!length(object$predictors) || !is.null(newdata)))
    stats::predict(object, newdata = newdata, level = level)
  structure(list(studies = nrow(object$counts), corrected = sum(object$effects$corrected),
                 omitted_studies = object$omitted_studies, pooled = pooled, level = level,
                 coefficients = stats::coef(object), tau = object$tau,
                 correlation = object$correlation, boundary = object$boundary,
                 convergence = convergence, method = object$fit$estimation_method,
                 family = if(is.null(object$family)) "gaussian" else object$family,
                 intervals_available = all(is.finite(stats::vcov(object)))),
            class = "summary.mars_dta")
}

#' @rdname predict.mars_dta
#' @export
print.mars_dta <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @rdname predict.mars_dta
#' @export
print.summary.mars_dta <- function(x, ...) {
  cat("Bivariate diagnostic accuracy meta-analysis (", x$family, " ", x$method, ")\n", sep = "")
  cat(x$studies, "studies,", x$corrected, "corrected strata,",
      length(x$omitted_studies), "omitted studies\n")
  if(x$convergence != 0) cat("Optimization did not converge (code", x$convergence, ")\n")
  if(x$boundary) cat("Estimated heterogeneity covariance is at or near a boundary.\n")
  if(isFALSE(x$intervals_available)) cat("Wald intervals are unavailable.\n")
  if(is.null(x$pooled)) {
    cat("\nLogit-scale coefficients\n")
    print(x$coefficients, ...)
  } else {
    cat("\nPooled accuracy (", format(100 * x$level), "% confidence intervals)\n", sep = "")
    print(x$pooled[c("profile", "endpoint", "estimate", "lower", "upper")], row.names = FALSE, ...)
  }
  cat("\nBetween-study covariance on the logit scale\n")
  print(x$tau, ...)
  cat("Between-study correlation:", format(x$correlation), "\n")
  invisible(x)
}

#' @rdname predict.mars_dta
#' @export
plot.mars_dta <- function(x, newdata = NULL, level = .95, ...,
                          xlim = c(0, 1), ylim = c(0, 1),
                          xlab = "False-positive rate", ylab = "Sensitivity",
                          sroc = FALSE) {
  mars_validate_inference_level(level)
  if(!is.logical(sroc) || length(sroc) != 1L || is.na(sroc))
    stop("sroc must be TRUE or FALSE.")
  design <- dta_prediction_design(x, newdata)
  if(nrow(design) != 2L) stop("Supply exactly one moderator profile for the ROC plot.")
  curve <- if(sroc) dta_sroc(x, newdata)
  eta <- as.numeric(design %*% stats::coef(x))
  V <- design %*% stats::vcov(x) %*% t(design)
  angle <- seq(0, 2 * pi, length.out = 101L)
  circle <- rbind(cos(angle), sin(angle)) * sqrt(stats::qchisq(level, 2L))
  region <- function(covariance) {
    eig <- eigen(covariance, symmetric = TRUE)
    logits <- eta + eig$vectors %*% (sqrt(pmax(0, eig$values)) * circle)
    data.frame(fpr = stats::plogis(-logits[2L, ]), sensitivity = stats::plogis(logits[1L, ]))
  }
  confidence <- prediction <- NULL
  point <- data.frame(fpr = stats::plogis(-eta[2L]), sensitivity = stats::plogis(eta[1L]))
  sensitivity <- x$effects[x$effects$endpoint == "sensitivity", ]
  specificity <- x$effects[x$effects$endpoint == "specificity", ]
  graphics::plot(specificity$failures / specificity$total, sensitivity$events / sensitivity$total,
                 xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, ...)
  if(all(is.finite(V))) {
    confidence <- region(V)
    prediction <- region(V + x$tau)
    graphics::lines(prediction$fpr, prediction$sensitivity, lty = 2)
    graphics::lines(confidence$fpr, confidence$sensitivity)
  }
  if(sroc) graphics::lines(curve$fpr, curve$sensitivity, lty = 3, lwd = 2)
  graphics::points(point$fpr, point$sensitivity, pch = 19)
  if(!is.null(confidence) || sroc) {
    labels <- c("Pooled operating point",
                if(!is.null(confidence)) c("Confidence region", "Prediction region"),
                if(sroc) "Summary ROC curve")
    graphics::legend("bottomright", labels, pch = c(19, rep(NA, length(labels) - 1L)),
                     lty = c(NA, if(!is.null(confidence)) c(1, 2), if(sroc) 3),
                     lwd = c(1, if(!is.null(confidence)) c(1, 1), if(sroc) 2),
                     cex = if(sroc) .9 else 1, bty = "n")
  }
  coordinates <- list(point = point, confidence = confidence, prediction = prediction)
  if(sroc) coordinates$sroc <- curve
  invisible(coordinates)
}
