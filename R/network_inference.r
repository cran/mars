# Shared treatment-test family, including unestimable hypotheses in its size.
nma_adjust_treatment_tests <- function(object, adjust) {
  adjust <- match.arg(adjust, c("none", "holm", "bonferroni"))
  e <- object$effects
  e$total_p_value <- 2*stats::pt(abs(e$total/e$total_se), df=e$total_df, lower.tail=FALSE)
  e$total_p_adjusted <- stats::p.adjust(e$total_p_value, method=adjust, n=nrow(e))
  object$effects <- e
  object$adjustment <- list(method=adjust,
    family="All unique treatment pairs across all reported outcome/time strata",
    size=nrow(e), interval_type="pointwise")
  object
}

# Diagnostic multiplicity is separate from treatment-effect multiplicity.
nma_adjust_diagnostic_tests <- function(result, adjust) {
  result$local$p_adjusted <- stats::p.adjust(result$local$p_value, method=adjust,
    n=nrow(result$local))
  result$adjustment <- list(method=adjust, size=nrow(result$local),
    family="All requested local design-deviation tests; nonestimable hypotheses retained")
  result
}

#' Coefficients and covariance of coherent network models
#'
#' @param object A fitted coherent network model, including repeated-effects fits.
#' @param ... Reserved; unused arguments are rejected.
#' @return `coef()` returns named basic treatment effects and moderator coefficients.
#'   `vcov()` returns their covariance, using the fit's model or CR1 inference.
#' @seealso [confint.nma_coherent()], [network_meta_coherent()]
#' @export
coef.nma_coherent <- function(object, ...) {
  if(length(list(...))) stop("Unused coefficient arguments.")
  stats::setNames(as.numeric(object$fit$beta), object$fit_coefficients$term)
}

#' @rdname coef.nma_coherent
#' @export
vcov.nma_coherent <- function(object, ...) {
  if(length(list(...))) stop("Unused covariance arguments.")
  V <- if(is.null(object$summary_inference)) object$fit$vcov else object$summary_inference$vcov
  dimnames(V) <- list(names(stats::coef(object)), names(stats::coef(object)))
  V
}

#' Confidence intervals for coherent network models
#'
#' @param object A fitted coherent network model.
#' @param parm Coefficient names or indices for `type="coefficients"`, or row
#'   indices for `type="contrasts"`. Selection occurs after defining the full family.
#' @param level Confidence level strictly between zero and one.
#' @param type `coefficients` for basic effects and moderator coefficients, or
#'   `contrasts` for all pairwise treatment effects at moderator zero.
#' @param adjust `none` for pointwise intervals or `bonferroni` for simultaneous
#'   intervals across all coefficients or all reported pair/stratum contrasts.
#' @inheritParams network_model_summary
#' @param ... Reserved; unused arguments are rejected.
#' @details Intervals condition on fitted heterogeneity. Model inference uses
#'   normal quantiles; CR1 uses a t reference with number of studies minus one df.
#'   Interval adjustment is explicit and independent of the fit's p-value adjustment.
#'   Holm-adjusted p-values do not imply Holm-adjusted confidence intervals.
#' @return For coefficients, a two-column matrix with coefficient row names.
#'   For contrasts, a data frame with treatments, outcome/time strata, estimate,
#'   standard error, df, lower and upper limits, and family metadata attributes.
#' @references Higgins, J. P. T., Jackson, D., Barrett, J. K., Lu, G., Ades,
#'   A. E., and White, I. R. (2012). Consistency and inconsistency in network
#'   meta-analysis: concepts and models for multi-arm studies. Research Synthesis
#'   Methods, 3, 98--110. \doi{10.1002/jrsm.1044}.
#'
#'   White, I. R., Barrett, J. K., Jackson, D., and Higgins, J. P. T. (2012).
#'   Consistency and inconsistency in network meta-analysis: model estimation
#'   using multivariate meta-regression. Research Synthesis Methods, 3, 111--125.
#'   \doi{10.1002/jrsm.1045}.
#' @seealso [network_meta()], [predict.nma_coherent()]
#' @examples
#' d <- data.frame(s=1:6,a=rep(c("A","A","B"),2),
#'   b=rep(c("B","C","C"),2),g=c(.2,.5,.3,.3,.6,.2),v=.04)
#' fit <- network_meta(d,"s","a","b","g","v",adjust="holm")
#' confint(fit)
#' confint(fit,type="contrasts",level=.90,adjust="bonferroni")
#' @export
confint.nma_coherent <- function(object, parm, level=.95,
                                type=c("coefficients","contrasts"),
                                adjust=c("none","bonferroni"), inference=NULL,test=NULL,
                                robust_type=NULL,cluster=NULL,hksj_adjust=NULL, ...) {
  if(length(list(...))) stop("Unused confidence interval arguments.")
  type <- match.arg(type); adjust <- match.arg(adjust)
  if(!is.numeric(level) || length(level)!=1L || !is.finite(level) || level<=0 || level>=1)
    stop("level must be between zero and one.")
  if(!is.null(inference) || !is.null(test) || !is.null(robust_type) || !is.null(cluster) || !is.null(hksj_adjust))
    object <- nma_summary_inference(object,inference,test,robust_type,hksj_adjust,cluster,level)
  if(type=="coefficients") {
    estimate <- stats::coef(object); se <- sqrt(pmax(diag(stats::vcov(object)),0))
    df <- if(is.null(object$summary_inference)) object$df else object$summary_inference$coefficients$df
  } else {
    estimate <- object$effects$total; se <- object$effects$total_se
    df <- object$effects$total_df
  }
  size <- length(estimate)
  alpha <- (1-level)/if(adjust=="bonferroni") size else 1
  critical <- stats::qt(1-alpha/2,df=df)
  lower <- estimate-critical*se; upper <- estimate+critical*se
  if(type=="coefficients") {
    out <- cbind(lower,upper)
    rownames(out) <- names(estimate)
    colnames(out) <- paste0(format(100*c((1-level)/2,(1+level)/2),trim=TRUE),"%")
  } else {
    out <- object$effects[,c("treatment_1","treatment_2",object$spec$stratum_cols),drop=FALSE]
    out$estimate <- estimate; out$std_error <- se; out$df <- df
    out$lower <- lower; out$upper <- upper
  }
  if(!missing(parm)) {
    if(!length(parm) || anyNA(parm)) stop("parm must select existing rows.")
    if(is.character(parm)) {
      if(type!="coefficients" || any(!parm %in% rownames(out))) stop("Unknown coefficient in parm.")
    } else if(!is.numeric(parm) || any(!is.finite(parm) | parm<1 | parm>size | parm!=as.integer(parm)))
      stop("parm must select existing rows.")
    out <- out[parm,,drop=FALSE]
  }
  attr(out,"level") <- level; attr(out,"adjust") <- adjust; attr(out,"family_size") <- size
  out
}
