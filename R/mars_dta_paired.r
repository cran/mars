#' Pool diagnostic accuracy for two paired tests
#'
#' Fit a Gaussian or multinomial random-effects model for the sensitivity
#' and specificity of two tests applied to the same participants in each study.
#'
#' @inheritParams dta_paired_effects
#' @param estimation_method Restricted maximum likelihood (`"REML"`, the
#'   Gaussian default) or maximum likelihood (`"MLE"`, required for multinomial).
#' @param structure Between-study covariance structure. Use `"UN"` (default)
#'   for an unstructured matrix or `"DIAG1"` for separate variances with zero
#'   covariances. The matrix is 4-by-4 for Gaussian fits and 2-by-2 for
#'   multinomial fits.
#' @param control Named optimizer controls passed to [mars()] or to
#'   [stats::optim()] for multinomial fits.
#' @param family Sampling model, either `"gaussian"` (default) or
#'   `"multinomial"`.
#' @param quadrature Number of adaptive Gauss–Hermite nodes per dimension
#'   for multinomial fits, an integer from 3 to 35.
#'
#' @details
#' The Gaussian model uses [dta_paired_effects()] to construct four study-level
#' logits and their sampling covariance. Both tests must be represented in
#' every study. At least two studies are required. Both heterogeneity
#' structures use the full paired sampling covariance. The Gaussian
#' engine needs invertible sampling blocks. Singular or numerically
#' singular blocks, such as those from perfectly concordant tests within a
#' stratum, raise an error identifying the affected studies.
#'
#' The multinomial model uses the raw four-cell tables and requires
#' `zero_cell = "none"`. Within each stratum, the log-linear model has
#' one main effect per test and a fixed interaction. A common normal
#' study effect shifts both test main effects in that stratum. The study
#' effects can covary across strata. The interaction is the log odds
#' ratio of association between the two test results, shared across
#' studies within that stratum. Empty cells are valid within individual
#' studies, with each joint outcome observed somewhere in each stratum.
#'
#' @return A `mars_dta_paired` object containing the underlying Gaussian
#'   `mars` fit (`fit`), the prepared `effects`, `joint_counts` and
#'   `sampling_covariance`, the correction policy (`zero_cell`), test labels
#'   (`tests`), and the labeled between-study covariance (`tau`).
#'   Multinomial fits contain the optimizer result in `fit`, raw
#'   `joint_counts`, stratum-specific association odds ratios
#'   (`association`), and the between-study covariance of the two common
#'   shifts (`tau`).
#' @references
#' Nikoloulopoulos, A. K. (2024). Joint meta-analysis of two diagnostic tests
#' accounting for within and between studies dependence.
#' *Statistical Methods in Medical Research*, 33(10), 1800--1817.
#' \doi{10.1177/09622802241269645}.
#' @seealso [summary.mars_dta_paired()], [dta_paired_effects()]
#' @md
#' @examples
#' i <- seq_len(24)
#' make_stratum <- function(stratum, p_a, p_b) {
#'   # Mix independent and concordant positive results in these fictional data.
#'   both <- .7 * p_a * p_b + .3 * pmin(p_a, p_b)
#'   pp <- round(200 * both)
#'   pn <- round(200 * (p_a - both))
#'   np <- round(200 * (p_b - both))
#'   data.frame(study_id = sprintf("s%02d", i), stratum, pp, pn, np,
#'              nn = 200 - pp - pn - np)
#' }
#' paired_studies <- rbind(
#'   make_stratum("diseased", plogis(1 + .8 * sin(i)),
#'                plogis(1.4 + .5 * sin(i) + .7 * cos(2 * i))),
#'   make_stratum("non_diseased", plogis(-1.1 + .65 * cos(i)),
#'                plogis(-.8 + .45 * cos(i) + .65 * sin(2 * i)))
#' )
#'
#' paired_fit <- mars_dta_paired(paired_studies, tests = c("A", "B"))
#' summary(paired_fit)$contrasts
#' @export
mars_dta_paired <- function(data, studyID = "study_id", stratum = "stratum",
                            pp = "pp", pn = "pn", np = "np", nn = "nn",
                            tests = c("test1", "test2"), zero_cell = c("none", "add_half"),
                            estimation_method = c("REML", "MLE"),
                            structure = c("UN", "DIAG1"), control = list(),
                            family = c("gaussian", "multinomial"), quadrature = 11L) {
  family <- match.arg(family)
  zero_cell <- match.arg(zero_cell)
  structure <- match.arg(structure)
  if(family == "multinomial") {
    if(!missing(estimation_method) && match.arg(estimation_method) != "MLE")
      stop("Multinomial diagnostic models require estimation_method = 'MLE'.")
    if(zero_cell != "none") stop("Multinomial diagnostic models require zero_cell = 'none'.")
    if(!is.numeric(quadrature) || is.complex(quadrature) || length(quadrature) != 1L ||
       !is.finite(quadrature) || quadrature < 3L || quadrature > 35L || quadrature != floor(quadrature))
      stop("quadrature must be an integer from 3 to 35.")
    dta_validate_paired_tests(tests)
    joint <- dta_paired_counts(data, studyID, stratum, pp, pn, np, nn)
    model <- dta_paired_multinomial_fit(joint, structure, quadrature, control)
    return(base::structure(c(list(call = match.call(), tests = tests, family = family,
                                  joint_counts = joint, zero_cell = zero_cell), model),
                           class = "mars_dta_paired"))
  }
  if(!missing(quadrature)) stop("quadrature applies only to multinomial diagnostic models.")
  estimation_method <- match.arg(estimation_method)
  prepared <- dta_paired_effects(data, studyID, stratum, pp, pn, np, nn,
                                 tests = tests, zero_cell = zero_cell)
  blocks <- prepared$sampling_covariance
  if(length(blocks) < 2L) stop("At least two paired studies are required.")

  model <- dta_gaussian_fit(prepared, rownames(blocks[[1L]]), estimation_method,
                            structure, control)
  base::structure(c(list(call = match.call(), tests = tests, family = family), model, prepared),
                  class = "mars_dta_paired")
}

#' Summarize pooled accuracy and paired diagnostic contrasts
#'
#' @param object A fitted [mars_dta_paired()] object.
#' @param level Confidence level between zero and one.
#' @param x A summary returned by `summary()`.
#' @param ... For `print()`, arguments passed to the table printer.
#'
#' @details
#' Pooled sensitivity and specificity are inverse logits of the fitted
#' mean logits for Gaussian fits. Multinomial fits sum the relevant joint
#' probabilities at zero study effects. Their intervals use a delta
#' approximation based on the observed information, with missing limits
#' when that information cannot be inverted.
#' Contrasts compare the second test with the first test
#' within each endpoint. They report an absolute difference in pooled
#' probabilities and the ratio of pooled odds. The intervals use the
#' full fixed-effect covariance, including the covariance between tests.
#' Odds-ratio intervals are formed on the log scale. Absolute differences
#' use the delta method with Wald limits that can extend outside
#' the range from -1 to 1.
#'
#' @return A summary with a `pooled` table of sensitivity and specificity
#'   and a `contrasts` table comparing the two tests, plus the number of
#'   studies, estimation method, and between-study covariance. Multinomial
#'   summaries also include the association odds ratios between tests.
#' @md
#' @export
summary.mars_dta_paired <- function(object, level = .95, ...) {
  mars_validate_inference_level(level)
  mars_check_convergence(object$fit, "stop")
  multinomial <- identical(object$family, "multinomial")
  beta <- if(multinomial) object$fit$coefficients else unname(stats::coef(object$fit))
  V <- if(multinomial) object$fit$vcov else stats::vcov(object$fit)
  critical <- stats::qnorm((1 + level) / 2)
  probability <- stats::plogis(beta)
  margin <- critical * sqrt(diag(V))
  endpoints <- c("sensitivity", "specificity")
  pooled <- data.frame(test = rep(object$tests, each = 2L), endpoint = rep(endpoints, 2L),
                       estimate = probability, lower = stats::plogis(beta - margin),
                       upper = stats::plogis(beta + margin))

  contrast <- cbind(-diag(2L), diag(2L))
  log_odds_ratio <- as.numeric(contrast %*% beta)
  odds_margin <- critical * sqrt(diag(contrast %*% V %*% t(contrast)))
  difference <- as.numeric(contrast %*% probability)
  gradient <- sweep(contrast, 2L, probability * stats::plogis(-beta), "*")
  diff_margin <- critical * sqrt(diag(gradient %*% V %*% t(gradient)))
  contrasts <- data.frame(endpoint = endpoints, test = object$tests[2L],
                          reference = object$tests[1L], difference = difference,
                          difference_lower = difference - diff_margin,
                          difference_upper = difference + diff_margin,
                          odds_ratio = exp(log_odds_ratio),
                          odds_ratio_lower = exp(log_odds_ratio - odds_margin),
                          odds_ratio_upper = exp(log_odds_ratio + odds_margin))

  structure(list(pooled = pooled, contrasts = contrasts,
                 studies = length(unique(object$joint_counts$study_id)),
                 method = object$fit$estimation_method, level = level, tau = object$tau,
                 family = if(multinomial) "multinomial" else "gaussian",
                 association = object$association),
            class = "summary.mars_dta_paired")
}

#' @rdname summary.mars_dta_paired
#' @export
print.summary.mars_dta_paired <- function(x, ...) {
  method <- if(identical(x$family, "multinomial")) paste("multinomial", x$method) else x$method
  cat("Paired diagnostic accuracy meta-analysis (", method, ")\n", sep = "")
  cat(x$studies, "studies with", paste0(format(100 * x$level), "%"), "confidence intervals\n\n")
  cat("Pooled accuracy\n")
  print(x$pooled, row.names = FALSE, ...)
  cat("\nPaired contrasts\n")
  print(x$contrasts, row.names = FALSE, ...)
  if(!is.null(x$association)) {
    cat("\nWithin-stratum association odds ratios\n")
    print(x$association, row.names = FALSE, ...)
  }
  invisible(x)
}
