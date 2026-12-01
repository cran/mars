#' Egger-Type Small-Study-Effects Test
#'
#' Tests funnel asymmetry directly from an ordinary MARS fit, without fitting a
#' selection model. Retains the parent mean design and clusters inference by study.
#'
#' @param object Ordinary mars fit, or pub_bias fit whose ordinary parent is used.
#'   For network models use [network_bias_test()]. Penalized fits are unsupported.
#' @param cluster Optional column naming independent clusters. NULL uses the parent's
#'   robustID cluster when stored, otherwise studyID. This determines inference
#'   groups, not the regression weights. Missing cluster identifiers are rejected.
#' @param robust_args Named controls for the shared robust engine. Defaults to
#'   CR1S covariance and G-1 t inference. See [mars()] for available alternatives.
#' @returns A mars_egger list with ok, asymmetry intercept, SE, statistic, reference
#'   degrees of freedom, p_value, complete coefficient/design/covariance information,
#'   study counts and interpretation diagnostics. Unavailable tests have ok=FALSE
#'   and a reason. Print displays the asymmetry test and diagnostic notes.
#' @details Fits \eqn{y/\mathrm{SE}}{y/SE} on a constant asymmetry intercept and the original mean design
#'   divided by sampling SE, using ordinary least squares. No additional inverse-
#'   variance weights are applied on this standardized scale. With an intercept-only
#'   parent this equals raw-effect regression on sampling SE with inverse-variance
#'   weights. QR computation scales design columns for numerical stability.
#'   The null is a zero asymmetry coefficient, not absence of publication bias.
#'   Moderators are retained; study-cluster robust inference accommodates dependence
#'   within studies but does not remove confounding by unmodeled effect modifiers.
#'   Fewer than ten independent studies and little SE variation are flagged. Ten
#'   is a rule of thumb. Rank deficiency, invalid SEs or reference degrees of freedom
#'   make inference unavailable. Original Egger-type tests can show artefactual
#'   asymmetry for SMDs and odds ratios because effects and SEs can be coupled.
#'   Nonsignificance does not exclude missing evidence. Assess effect-measure
#'   suitability and interpret alongside study characteristics and funnel plots.
#' @references Egger et al. (1997). Bias in meta-analysis detected by a simple,
#'   graphical test. BMJ, 315, 629-634. \doi{10.1136/bmj.315.7109.629}.
#' @examples
#' fit <- mars(bcg,studyID="trial",effectID=NULL,sample_size=NULL,formula=yi~1,
#'   variance="vi",varcov_type="univariate",structure="univariate")
#' egger_test(fit)
#' @export
egger_test <- function(object,robust_args=list(type="CR1S",inference="naive-t"),cluster=NULL) {
  parent<-pb_ordinary_parent(object)
  pb_named_list(robust_args,"robust_args");resolve_robust_args(robust_args)
  ex<-pb_extract_model_inputs(parent)
  groups<-pb_egger_clusters(parent,ex,cluster)
  out<-pb_egger_test(ex$yi,ex$vi,groups,robust_args=robust_args,mean_design=ex$X)
  out$cluster_column<-attr(groups,"column")
  out$call<-match.call();class(out)<-c("mars_egger","list");out
}
#' @rdname egger_test
#' @param x Egger-test result.
#' @param digits Significant digits for printing.
#' @param ... Unsupported print arguments are rejected.
#' @export
print.mars_egger <- function(x,digits=4L,...) {
  if(length(list(...))) stop("Unsupported print arguments")
  cat("Egger-type small-study-effects test\n")
  if(!isTRUE(x$ok)) {cat("Unavailable:",x$message,"\n");return(invisible(x))}
  cat(x$method,"\n")
  print(data.frame(asymmetry=x$intercept,SE=x$intercept_se,statistic=x$statistic,
    df=x$df,p_value=x$p_value),row.names=FALSE,digits=digits)
  cat("Independent clusters:",x$n_clusters,"| Effects:",x$n_effects,"\n")
  if(x$diagnostics$few_studies) cat("Fewer than ten independent studies; interpret cautiously.\n")
  if(x$diagnostics$limited_se_variation) cat("Sampling SEs have little variation.\n")
  cat("Asymmetry does not establish publication bias.\n");invisible(x)
}

#' Trim-and-Fill Sensitivity Analysis
#'
#' Iteratively trims asymmetric extreme studies, estimates a symmetry center,
#' reflects their effects to impute studies and refits the augmented meta-analysis.
#' Implemented using base R; no additional runtime package is required.
#'
#' @param object Intercept-only univariate mars fit with one independent effect per
#'   study, or pub_bias fit whose ordinary parent is used. Moderator, multilevel,
#'   multivariate, scale-location, network and penalized models are unsupported.
#' @param side auto, left or right: the side on which studies are imputed. auto
#'   fits a raw-effect meta-regression on sampling SE with the parent's ML/REML
#'   covariance convention; negative SE slope chooses right, otherwise left.
#'   This is data-driven and is not an Egger significance test. Prespecifying a
#'   scientifically meaningful side and checking both directions is preferable.
#' @param estimator Missing-study rank estimator: L0 (default), R0 or Q0.
#' @param maxiter Positive integer maximum number of trim/refit iterations.
#' @param tol Numerical tolerance in (0,1) for scalar heterogeneity optimization.
#' @param level Confidence level in (0,1) for conventional normal-reference intervals.
#' @returns A mars_trimfill object with n_imputed, side, estimator, original and
#'   adjusted estimate/SE/tau2/interval summaries, reflection_center, iteration
#'   history, augmented data, source-row links and diagnostics. Filled records have
#'   imputed=TRUE and retain the sampling variance of their reflected source study.
#'   The ordinary parent is unchanged. [funnel_plot()] distinguishes filled points.
#' @details For n observed studies, orient effects so the candidate missing side
#'   is left, and sort ascending. At each iteration refit after excluding the
#'   current number of largest effects. Rank absolute deviations from that center
#'   using sequential ranks for ties; signed ranks use the deviation sign.
#'   If \eqn{T} is the sum of positive signed ranks and \eqn{r_-} the largest absolute
#'   negative rank, the estimates are \eqn{L_0=(4T-n(n+1))/(2n-1)},
#'   \eqn{R_0=n-r_{-}-1}{R_0 = n - r_minus - 1}, and \eqn{Q_0=n-1/2-\sqrt{2n^2-4T+1/4}}{Q_0 = n - 1/2 - sqrt(2n^2 - 4T + 1/4)}.
#'   Round to the nearest integer and truncate at zero. An all-zero-deviation
#'   configuration yields zero. Stop when the estimated count stabilizes.
#'   Negative Q0 radicands, fewer than two retained studies, cycles or iteration
#'   exhaustion are errors, not successful adjustments. At least three input studies
#'   are required. Reflect the largest n_imputed effects around the converged trimmed
#'   center, restore their original direction and refit all observed and filled data.
#'   Observed records keep their input order. Ties follow sorted effect order.
#'
#'   Each trimmed and augmented fit re-estimates constant heterogeneity by the
#'   parent's ML or REML method. REML adds \eqn{\log|X'V^{-1}X|}{log|X' V^(-1) X|} to the concentrated normal
#'   deviance; ML omits it. Scalar optimization compares an exact \eqn{\tau^2=0} boundary.
#'   A parent fixed \eqn{\tau^2} is held fixed, including zero. Parent robust inference does
#'   not transfer to imputed studies: displayed intervals are conventional normal
#'   intervals conditional on the augmented data, omitting uncertainty in the
#'   missing-study count and imputation. Both original and augmented summaries
#'   use inverse-variance mean SEs, \eqn{1/\sqrt{\sum_i 1/(v_i+\tau^2)}}{1/sqrt(sum_i(1/(v_i + tau^2)))}, rather than copying
#'   parent joint-Hessian or robust SEs; their intervals can differ from summary(parent).
#'   No missing-count SE or bias-test p-value
#'   is reported. L0, R0 and Q0 can produce materially different sensitivity results.
#'
#'   Filled points are hypothetical studies under funnel symmetry, not recovered
#'   unpublished observations or a verified count of missing studies. Heterogeneity,
#'   effect-SE coupling, direction choice and rank ties can affect the result.
#'   Sequential tie ranks can give positive fills even for exactly symmetric paired
#'   data; that count is not proof of missing studies.
#'   Zero imputed studies does not exclude publication bias. The algorithm follows
#'   the Duval--Tweedie rank/reflection construction; matched ML/REML, side and
#'   estimator settings can be compared with metafor::trimfill().
#' @references Duval and Tweedie (2000). Trim and fill: A simple funnel-plot-based
#'   method of testing and adjusting for publication bias in meta-analysis.
#'   Biometrics, 56, 455-463. \doi{10.1111/j.0006-341X.2000.00455.x}.
#' @examples
#' fit <- mars(bcg,studyID="trial",effectID=NULL,sample_size=NULL,formula=yi~1,
#'   variance="vi",varcov_type="univariate",structure="univariate")
#' sensitivity <- trim_fill(fit,side="left")
#' sensitivity
#' funnel_plot(fit,trim_fill=TRUE,trim_fill_args=list(side="left"))
#' @export
trim_fill <- function(object,side=c("auto","left","right"),estimator=c("L0","R0","Q0"),
                      maxiter=100L,tol=1e-8,level=.95) {
  side<-match.arg(side);estimator<-match.arg(estimator)
  pb_scalar(maxiter,"maxiter",1,integer=TRUE);pb_scalar(tol,"tol",0,1,strict=TRUE)
  pb_scalar(level,"level",0,1,strict=TRUE)
  parent<-pb_ordinary_parent(object)
  if(!identical(parent$structure,"univariate") || !is.null(parent$scale_formula))
    stop("Trim-and-fill supports independent intercept-only univariate models, without scale formulas")
  ex<-pb_extract_model_inputs(parent)
  if(ncol(ex$X)!=1L || any(ex$X[,1]!=1)) stop("Trim-and-fill requires an intercept-only mean model")
  if(anyDuplicated(ex$cluster) || any(lengths(lapply(ex$blocks,function(b)b$y))!=1L))
    stop("Trim-and-fill requires one independent effect per study")
  n<-length(ex$yi);if(n<3L) stop("Trim-and-fill requires at least three independent studies")
  method<-parent$estimator
  if(!method%in%c("MLE","REML","FE")) stop("Trim-and-fill requires an ML, REML or fixed-effect parent")
  fixed<-if(isTRUE(parent$fixed_tau2)) as.numeric(parent$est_values$Tau) else if(method=="FE") 0 else NULL
  if(!is.null(fixed)) pb_scalar(fixed,"parent fixed tau2",0)
  original<-pb_trim_mean_fit(ex$yi,ex$vi,method,fixed,tol)
  requested_side<-side
  if(side=="auto") {
    se<-sqrt(ex$vi)
    if(stats::sd(se)==0) stop("Automatic trim-and-fill side is unavailable with constant SEs; specify side")
    reg<-pb_trim_mean_fit(ex$yi,ex$vi,method,fixed,tol,cbind(1,as.numeric(scale(se))))
    side<-if(reg$coefficients[2]<0) "right" else "left"
  }
  direction<-if(side=="right") -1 else 1
  order_rows<-order(direction*ex$yi)
  y<-direction*ex$yi[order_rows];v<-ex$vi[order_rows]
  count<-0L;history<-list();seen<-integer()
  for(iter in seq_len(maxiter)) {
    if(n-count<2L) stop("Trim-and-fill leaves fewer than two studies")
    center<-pb_trim_mean_fit(y[seq_len(n-count)],v[seq_len(n-count)],method,fixed,tol)$estimate
    deviation<-y-center
    signed<-sign(deviation)*rank(abs(deviation),ties.method="first")
    positive<-sum(signed[signed>0])
    raw_count<-if(all(deviation==0) || max(y)==min(y)) 0 else switch(estimator,
      L0=(4*positive-n*(n+1))/(2*n-1),
      R0=if(any(signed<0)) n-max(abs(signed[signed<0]))-1 else n-1,
      Q0={discriminant<-2*n^2-4*positive+.25
        if(discriminant<0) stop("Trim-and-fill Q0 has a negative radicand")
        n-.5-sqrt(discriminant)})
    next_count<-max(0,round(raw_count))
    if(!is.finite(next_count) || next_count>n-2L) stop("Trim-and-fill leaves fewer than two studies")
    next_count<-as.integer(next_count)
    history[[iter]]<-data.frame(iteration=iter,trimmed=count,estimated_missing=next_count,
                               center=direction*center)
    if(next_count==count) break
    if(next_count%in%seen) stop("Trim-and-fill count entered a cycle")
    seen<-c(seen,count);count<-next_count
    if(iter==maxiter) stop("Trim-and-fill did not converge within maxiter")
  }
  source<-if(count) order_rows[seq.int(n-count+1L,n)] else integer()
  filled_y<-if(count) direction*(2*center-y[seq.int(n-count+1L,n)]) else numeric()
  data<-data.frame(effect=c(ex$yi,filled_y),variance=c(ex$vi,ex$vi[source]),
    se=sqrt(c(ex$vi,ex$vi[source])),imputed=c(rep(FALSE,n),rep(TRUE,count)),
    source_row=c(seq_len(n),source),study=c(ex$cluster,if(count) paste0("Filled ",seq_len(count)) else character()))
  adjusted<-if(count) pb_trim_mean_fit(data$effect,data$variance,method,fixed,tol) else original
  summarize<-function(z)data.frame(estimate=z$estimate,SE=z$SE,tau2=z$tau2,
    lower=z$estimate-qnorm((1+level)/2)*z$SE,upper=z$estimate+qnorm((1+level)/2)*z$SE)
  out<-list(call=match.call(),n_imputed=count,side=side,requested_side=requested_side,
    estimator=estimator,level=level,estimation_method=method,fixed_tau2=!is.null(fixed),
    original=summarize(original),adjusted=summarize(adjusted),reflection_center=direction*center,
    iterations=do.call(rbind,history),data=data,parent=parent,
    diagnostics=list(few_studies=n<10L,interpretation="Hypothetical symmetry-based augmentation; intervals omit imputation uncertainty"))
  class(out)<-"mars_trimfill";out
}
#' @rdname trim_fill
#' @param x Trim-and-fill result.
#' @param digits Significant digits for printing.
#' @param ... Unsupported print arguments are rejected.
#' @export
print.mars_trimfill <- function(x,digits=4L,...) {
  if(length(list(...))) stop("Unsupported print arguments")
  cat("Trim-and-fill sensitivity analysis\nEstimator:",x$estimator,"| Imputed side:",x$side,
      "| Hypothetical studies:",x$n_imputed,"\n")
  table<-rbind(original=x$original,augmented=x$adjusted)
  print(table,digits=digits)
  if(x$diagnostics$few_studies) cat("Fewer than ten independent studies; interpret cautiously.\n")
  cat("Intervals condition on augmented data and omit imputation uncertainty.\n")
  invisible(x)
}

pb_ordinary_parent <- function(object) {
  if(inherits(object,"pub_bias")) object<-object$mars_object
  if(!inherits(object,"mars") || inherits(object,"nma_mars") ||
     identical(object$estimator,"LASSO") || is.null(object$data) || is.null(object$design_matrix))
    stop("Requires an ordinary fitted mars model; use network_bias_test for network diagnostics")
  object
}

# Concentrated Gaussian mean likelihood, with variance optimized on a scale-free axis.
pb_trim_mean_fit <- function(y,v,method,fixed=NULL,tol=1e-8,X=matrix(1,length(y),1)) {
  scale<-max(stats::var(y),stats::median(v));if(!is.finite(scale) || scale<=0) stop("Invalid trim-and-fill scale")
  X<-as.matrix(X);p<-ncol(X)
  if(length(y)<=p || qr(X)$rank<p) stop("Trim-and-fill mean design is not estimable")
  fit_at<-function(q) {
    weights<-1/(v/scale+q)
    design<-X*sqrt(weights)
    QR<-qr(design);beta<-as.numeric(qr.coef(QR,y*sqrt(weights)))
    r<-y-drop(X%*%beta)
    value<-sum(log(v/scale+q)) + sum(weights*(r/sqrt(scale))^2)
    if(method=="REML") value<-value+2*sum(log(abs(diag(qr.R(QR)))))
    list(value=value,coefficients=beta,estimate=beta[1],tau2=q*scale,
      SE=sqrt(scale*chol2inv(chol(crossprod(design)))[1,1]))
  }
  if(!is.null(fixed)) return(fit_at(fixed/scale))
  upper<-10
  for(i in seq_len(20L)) {
    optimum<-stats::optimize(function(q)fit_at(q)$value,c(0,upper),tol=tol)
    if(optimum$minimum<.95*upper) break
    upper<-upper*4
    if(i==20L) stop("Trim-and-fill heterogeneity optimization failed to bracket its minimum")
  }
  candidate<-fit_at(optimum$minimum);zero<-fit_at(0)
  if(zero$value<=candidate$value) zero else candidate
}


pb_egger_clusters <- function(parent,ex,cluster=NULL) {
  if(is.null(cluster) && !is.null(parent$robust$cluster)) cluster<-parent$robust$cluster
  if(is.null(cluster)) cluster<-parent$study_id
  if(!is.character(cluster) || length(cluster)!=1L || is.na(cluster) || !cluster%in%names(parent$data))
    stop("Egger cluster must name a column in the parent's analysis data")
  groups<-as.character(parent$data[[cluster]])
  if(length(groups)!=length(ex$yi) || anyNA(groups)) stop("Egger clusters must be nonmissing and aligned with effects")
  attr(groups,"column")<-cluster;groups
}
