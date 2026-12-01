#' Transform effect estimates and propagate uncertainty
#'
#' Applies a named scalar transformation or a supplied differentiable function.
#' The original object is retained; specialized variance conventions in
#' [compute_es()] are not silently substituted for delta-method propagation.
#' @param x A mars_es or mars_es_transform object.
#' @param transformation One of fisher_z, inverse_fisher, log, exp, logit,
#'   inverse_logit, or a function. Custom scalar functions are called once per
#'   estimate; with jacobian supplied, the function receives the full vector.
#' @param derivative Required analytic derivative function for a custom scalar
#'   transformation. Not used for named or multivariate transformations.
#' @param V Optional full sampling covariance matrix on the source scale.
#'   Defaults to x$sampling_covariance if available. An unnamed matrix follows
#'   source effect order; a named matrix must have both row/column effect IDs
#'   and is reordered to match. Its diagonal must agree with any finite source
#'   variances. It must be finite, symmetric and positive semidefinite.
#' @param target_scale Required label (or one label per output) for custom
#'   transformations. Named transformations derive labels from the source scale.
#' @param jacobian Optional analytic Jacobian function for a multivariate custom
#'   transformation. It returns an output-by-input matrix. A full V is required;
#'   missing covariances are never replaced with zeros.
#' @param output_ids Optional unique output IDs for a multivariate transformation.
#'   Scalar transformations retain source effect IDs.
#' @param conf_level Confidence level; defaults to the source setting or .95.
#' @param errors collect returns per-row diagnostics; stop fails on incomplete
#'   scalar results. Invalid function definitions or covariance matrices always fail.
#' @return A mars_es_transform object with data (transformed estimates, variances
#'   and delta-Wald limits), original_result, provenance, diagnostics, settings,
#'   and sampling_covariance. Without a full source V, transformed marginal
#'   variances are available but sampling_covariance remains NULL.
#' @details
#' Scalar variance is \eqn{[f'(y_i)]^2v_i}. Multivariate covariance is \eqn{DVD^T}.
#' These are first-order approximations for nonlinear functions. A zero derivative
#' is diagnosed rather than interpreted as zero uncertainty. No generic second-
#' order or bootstrap correction is inferred. Named Fisher transforms require
#' matching correlation/Fisher scales and never mix partial with semipartial r.
#'
#' For example, transforming COR's variance gives \eqn{1/(n-1)}, not the specialized
#' ZCOR variance \eqn{1/(n-3)}. Transforming SPCOR to Fisher z agrees with ZSPCOR's
#' variance because both use the same semipartial delta formula. All returned
#' intervals are symmetric delta-Wald intervals on the target scale; they differ
#' from transforming source confidence endpoints. The display component of
#' compute_es already provides endpoint back-transformations for interpretation.
#'
#' Transformations requiring additional uncertain parameters must include those
#' parameters in the input vector and their full covariance in V. The caller
#' must justify cross-metric model assumptions; calculus does not establish them.
#' @references
#' Oehlert, G. W. (1992). A note on the delta method.
#' *The American Statistician*, 46(1), 27--29.
#' \doi{10.1080/00031305.1992.10475842}.
#' @examples
#' x <- compute_es(data.frame(r=.3, n=100), measure="COR",
#'   design="independent_observations", input="correlation", r=r, n_total=n)
#' transform_es(x, "fisher_z")
#' @export
transform_es <- function(x, transformation, derivative=NULL, V=NULL,
                         target_scale=NULL, jacobian=NULL, output_ids=NULL,
                         conf_level=NULL, errors=c("collect","stop")) {
  if(!inherits(x,c("mars_es","mars_es_transform"))) stop("x must be a mars_es or mars_es_transform result.")
  errors <- match.arg(errors)
  if(is.null(conf_level)) conf_level <- if(is.null(x$settings$conf_level)) .95 else x$settings$conf_level
  if(!is.numeric(conf_level) || length(conf_level)!=1 || !is.finite(conf_level) || conf_level<=0 || conf_level>=1)
    stop("conf_level must be in (0,1).")
  source <- x$data; ids <- source$effect_id; y <- source$yi; n <- length(y)
  if(anyNA(ids) || anyDuplicated(ids)) stop("Source effect IDs must be unique and nonmissing.")
  custom <- is.function(transformation); multi <- !is.null(jacobian)
  if(multi && (!custom || !is.function(jacobian) || !is.null(derivative)))
    stop("A Jacobian requires a custom function and cannot be combined with derivative.")
  if(custom && !multi && !is.function(derivative)) stop("Custom scalar transformations require an analytic derivative function.")
  if(!custom && !is.null(derivative)) stop("Named transformations use their registered analytic derivatives.")
  if(custom && is.null(target_scale)) stop("Specify target_scale for custom transformations.")
  if(!multi && !is.null(output_ids)) stop("Scalar transformations retain source IDs; output_ids is multivariate-only.")
  named <- if(custom) NULL else match.arg(transformation,c("fisher_z","inverse_fisher","log","exp","logit","inverse_logit"))
  if(is.null(V)) V <- x$sampling_covariance
  V <- es_validate_transform_covariance(V,source)
  if(multi && is.null(V)) stop("Multivariate transformations require a full covariance matrix; unknown covariances cannot be assumed zero.")
  if(multi && (!n || any(!is.finite(y)))) stop("Multivariate transformations require nonempty finite source estimates.")
  if(multi) {
    value <- transformation(y); D <- jacobian(y)
    if(!is.numeric(value) || !is.null(dim(value)) || !length(value) || any(!is.finite(value)))
      stop("The multivariate function must return a nonempty finite numeric vector.")
    m <- length(value)
    if(!is.matrix(D) || !is.numeric(D) || !identical(dim(D),c(as.integer(m),as.integer(n))) || any(!is.finite(D)))
      stop("Jacobian must be a finite numeric output-by-input matrix.")
    if(is.null(output_ids)) output_ids <- paste0("transform",seq_len(m))
    if(length(output_ids)!=m || anyNA(output_ids) || anyDuplicated(output_ids) || any(!nzchar(as.character(output_ids))))
      stop("output_ids must be unique, nonmissing and match the outputs.")
    out_ids <- as.character(output_ids)
    propagated <- D %*% V %*% t(D)
    variances <- diag(propagated)
    status <- rep("ok",m); message <- rep("",m)
    zero_derivative <- rowSums(abs(D))==0
    status[zero_derivative] <- "derivative_degenerate"
    message[zero_derivative] <- "Zero Jacobian row: first-order propagation cannot establish uncertainty."
    source_scales <- rep("multiple_inputs",m)
  } else {
    m <- n; out_ids <- ids; value <- variances <- slopes <- rep(NA_real_,n)
    status <- rep("ok",n); message <- rep("",n)
    source_scales <- source$scale
    for(i in seq_len(n)) {
      fail <- function(code,msg) { status[i] <<- code; message[i] <<- msg }
      if(!is.finite(y[i])) { fail("input_unavailable","Source estimate is not finite."); next }
      if(!custom) {
        correlation <- source$scale[i] %in% c("correlation","partial_correlation","semipartial_correlation")
        fisher <- source$scale[i] %in% c("fisher_z","fisher_z_partial","fisher_z_semipartial")
        if((named=="fisher_z" && !correlation) || (named=="inverse_fisher" && !fisher)) {
          fail("incompatible_scale","Named Fisher transformations require a matching correlation/Fisher source scale."); next
        }
        domain <- switch(named,fisher_z=abs(y[i])<1,log=y[i]>0,logit=y[i]>0 && y[i]<1,TRUE)
        if(!domain) { fail("domain_error","Source estimate is outside the transformation domain."); next }
      }
      calculated <- tryCatch({
        if(custom) list(value=transformation(y[i]),slope=derivative(y[i])) else {
          v <- switch(named,fisher_z=atanh(y[i]),inverse_fisher=tanh(y[i]),log=log(y[i]),exp=exp(y[i]),
                      logit=stats::qlogis(y[i]),inverse_logit=stats::plogis(y[i]))
          g <- switch(named,fisher_z=1/(1-y[i]^2),inverse_fisher=1-v^2,log=1/y[i],exp=v,
                      logit=1/(y[i]*(1-y[i])),inverse_logit=v*(1-v))
          list(value=v,slope=g)
        }
      },error=function(e) e)
      if(inherits(calculated,"error")) { fail("transformation_error",conditionMessage(calculated)); next }
      scalar_finite <- function(z) is.numeric(z) && length(z)==1 && is.finite(z)
      if(!scalar_finite(calculated$value)) {
        fail("numerical_failure","Transformed estimate is not a finite numeric scalar."); next
      }
      value[i] <- calculated$value
      if(!scalar_finite(calculated$slope)) {
        fail("numerical_failure","Derivative is not a finite numeric scalar; transformed point retained."); next
      }
      slopes[i] <- calculated$slope
      if(slopes[i]==0) {
        if(custom) fail("derivative_degenerate","Zero derivative: first-order propagation cannot establish uncertainty.") else
          fail("numerical_failure","Named transformation saturated or its derivative underflowed.")
        next
      }
      variance <- if(is.null(V)) source$vi[i] else V[i,i]
      variances[i] <- (slopes[i]*sqrt(variance))^2
    }
    D <- slopes
    propagated <- if(is.null(V)) NULL else sweep(sweep(V,1,slopes,`*`),2,slopes,`*`)
  }
  bad <- status=="ok" & (!is.finite(variances) | variances<=0)
  status[bad] <- "variance_unavailable"; message[bad] <- "No positive finite transformed variance is available; point retained."
  variances[status!="ok"] <- NA_real_
  sei <- sqrt(variances); z <- stats::qnorm((1+conf_level)/2)
  lo <- value-z*sei; hi <- value+z*sei
  bad <- status=="ok" & (!is.finite(lo) | !is.finite(hi))
  status[bad] <- "numerical_failure"; message[bad] <- "Delta-Wald confidence limits overflowed."
  lo[bad] <- hi[bad] <- NA_real_
  if(!is.null(propagated)) {
    # Keep unresolved rows explicitly missing without damaging valid sub-blocks.
    unusable <- !is.finite(variances)
    propagated[unusable,] <- NA_real_; propagated[,unusable] <- NA_real_
    dimnames(propagated) <- list(out_ids,out_ids)
    if(any(is.infinite(propagated))) stop("Propagated covariance overflowed.")
  }
  if(is.null(target_scale)) target_scale <- es_transform_scale(source$scale,named)
  if(!is.character(target_scale) || !length(target_scale) %in% c(1L,m) || anyNA(target_scale) || any(!nzchar(target_scale)))
    stop("target_scale must be a nonempty label or one label per output.")
  if(length(target_scale)==1) target_scale <- rep(target_scale,m)
  data <- data.frame(effect_id=out_ids,yi=value,vi=variances,sei=sei,ci_lb=lo,ci_ub=hi,
    scale=target_scale,source_scale=source_scales,status=status,message=message,stringsAsFactors=FALSE)
  diagnostics <- data[data$status!="ok",c("effect_id","status","message"),drop=FALSE]
  if(errors=="stop" && nrow(diagnostics)) stop(paste(diagnostics$message,collapse="; "))
  provenance <- list(method="first_order_delta",transformation=if(custom) transformation else named,
    derivative=if(custom) derivative else "registered_analytic",
    derivative_values=if(multi) NULL else D,jacobian=if(multi) D else NULL,
    source_effect_ids=ids,source_covariance=if(is.null(V)) "marginal_variances_only; cross-effect dependence unknown" else "full_covariance",
    interval="target_scale_delta_wald",method_version="1.0.0")
  structure(list(data=data,original_result=x,provenance=provenance,diagnostics=diagnostics,
    sampling_covariance=propagated,source_inference_notes=if(is.null(x$inference_notes)) x$source_inference_notes else x$inference_notes,
    settings=list(conf_level=conf_level)),class="mars_es_transform")
}

es_transform_scale <- function(scale,transformation) {
  if(transformation %in% c("fisher_z","inverse_fisher")) {
    map <- c(correlation="fisher_z",partial_correlation="fisher_z_partial",semipartial_correlation="fisher_z_semipartial")
    if(transformation=="inverse_fisher") map <- setNames(names(map),unname(map))
    out <- unname(map[scale]); out[is.na(out)] <- paste0(transformation,"(",scale[is.na(out)],")")
    return(out)
  }
  if(transformation=="log") return(paste0("log_",scale))
  if(transformation=="exp") return(ifelse(startsWith(scale,"log_"),substring(scale,5),paste0("exp(",scale,")")))
  if(transformation=="logit") return(ifelse(scale=="proportion","logit_proportion",paste0("logit(",scale,")")))
  ifelse(scale=="logit_proportion","proportion",paste0("inverse_logit(",scale,")"))
}

es_validate_transform_covariance <- function(V,source) {
  if(is.null(V)) return(NULL)
  n <- nrow(source); ids <- source$effect_id
  if(!is.matrix(V) || !is.numeric(V) || !identical(dim(V),c(as.integer(n),as.integer(n))) || any(!is.finite(V)))
    stop("V must be a finite numeric square matrix matching the source rows.")
  if(!is.null(dimnames(V))) {
    if(is.null(rownames(V)) || is.null(colnames(V)) || anyDuplicated(rownames(V)) || anyDuplicated(colnames(V)) ||
       !setequal(rownames(V),ids) || !setequal(colnames(V),ids)) stop("V row and column names must match source effect IDs.")
    V <- V[ids,ids,drop=FALSE]
  }
  if(n) {
    magnitude <- max(abs(V))
    if(any(diag(V)<0) || max(abs(V-t(V)))>1e-10*magnitude) stop("V must be symmetric with nonnegative diagonal.")
    if(magnitude>0 && min(eigen(V/magnitude,symmetric=TRUE,only.values=TRUE)$values)< -1e-10)
      stop("V must be positive semidefinite.")
    known <- is.finite(source$vi)
    if(any(abs(diag(V)[known]-source$vi[known])>1e-8*pmax(abs(diag(V)[known]),abs(source$vi[known]))))
      stop("V diagonal must agree with source sampling variances.")
  }
  V
}

#' @rdname transform_es
#' @param ... Additional arguments passed to print.data.frame or as.data.frame.
#' @export
print.mars_es_transform <- function(x, ...) {
  cat("Delta-method transformations:\n")
  print(x$data,row.names=FALSE,...)
  invisible(x)
}

#' @rdname transform_es
#' @param row.names,optional Passed to as.data.frame.
#' @export
as.data.frame.mars_es_transform <- function(x,row.names=NULL,optional=FALSE,...) {
  as.data.frame(x$data,row.names=row.names,optional=optional,...)
}
