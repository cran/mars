#' Derived Effects from a Synthesized Path Model
#'
#' Compute products of directed coefficients, such as indirect effects, using
#' the joint coefficient covariance across regression equations.
#' @param object A fitted [path_model()] object.
#' @param paths Named list of character vectors of directed edges, for example
#'   `list(indirect=c("x -> m","m -> y"))`. A single edge gives a direct effect.
#' @param level Confidence level, strictly between zero and one.
#' @return A data frame of estimates, delta-method standard errors, pointwise
#'   normal confidence intervals and p-values, with a `vcov` attribute.
#' @details The gradient of each product is multiplied by the full joint
#'   directed-coefficient covariance. This retains uncertainty across equations.
#'   Wald intervals are approximations, especially for products near zero; no
#'   causal interpretation follows from pooled associations alone. If matched
#'   uncertainty is unavailable, estimates are returned with NA inference.
#' @examples
#' d <- data.frame(ID=1:5,N=200,m_x=.2,y_x=.3,y_m=.4)
#' synthesis <- mars(d,studyID="ID",effectID="numID",sample_size="N",
#'   effectsize_type="cor",variable_names=c("m_x","y_x","y_m"),
#'   varcov_type="weighted",estimation_method="FE")
#' fit <- path_model(synthesis,"m ~ x\ny ~ x+m")
#' path_effects(fit,list(indirect=c("x -> m","m -> y"),direct="x -> y"))
#' @export
path_effects <- function(object,paths,level=.95) {
  if(!inherits(object,"path") || !is.list(paths) || !length(paths) ||
     is.null(names(paths)) || any(!nzchar(names(paths))) || anyDuplicated(names(paths)))
    stop("Supply a path fit and a named list of directed-edge vectors.")
  if(!is.numeric(level) || length(level)!=1 || !is.finite(level) || level<=0 || level>=1)
    stop("level must be strictly between zero and one.")
  ref <- coeff_ref_map(object$parameter_estimates)
  b <- unlist(lapply(object$parameter_estimates,`[[`,"estimate"),use.names=FALSE)
  normalize <- function(x) gsub("\\s+","",x)
  ix <- lapply(paths,function(x) {
    if(!is.character(x) || !length(x)) stop("Each path must contain directed-edge names.")
    z<-match(normalize(x),normalize(ref$labels))
    if(anyNA(z)) stop("Unknown directed edge in paths.")
    z
  })
  estimates <- vapply(ix,function(z) prod(b[z]),numeric(1))
  J <- matrix(0,length(ix),length(b))
  for(i in seq_along(ix)) for(j in seq_along(ix[[i]])) {
    z<-ix[[i]];J[i,z[j]] <- J[i,z[j]]+prod(b[z[-j]])
  }
  V <- object$computed_vcov
  covariance <- matrix(NA_real_,length(ix),length(ix),dimnames=list(names(paths),names(paths)))
  if(!is.null(V)) for(i in seq_along(ix)) for(j in seq_along(ix)) {
    used <- which(J[i,]!=0 | J[j,]!=0)
    if(all(is.finite(V[used,used,drop=FALSE])))
      covariance[i,j] <- as.numeric(J[i,used,drop=FALSE]%*%V[used,used,drop=FALSE]%*%J[j,used])
  }
  se <- sqrt(pmax(diag(covariance),0));critical<-stats::qnorm((1+level)/2)
  out <- data.frame(effect=names(paths),estimate=estimates,std_error=se,
    ci_lower=estimates-critical*se,ci_upper=estimates+critical*se,
    p_value=2*stats::pnorm(abs(estimates/se),lower.tail=FALSE),row.names=NULL)
  out$p_value[!is.finite(se)|se<=0] <- NA_real_
  attr(out,"vcov") <- covariance
  out
}
