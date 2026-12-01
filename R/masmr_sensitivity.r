#' @importFrom stats setNames quantile
NULL

# Internal analysis-scale registry. Estimates are never silently transformed.
masmr_measure_info <- function(measure, units, outcomes) {
  codes <- c("SMD","GLASS","MD","COR","ZCOR","PCOR","ZPCOR","SPCOR","ZSPCOR",
             "OR","RR","RD","PR","PLO","PLN","IRR","ROM","HR")
  if(is.null(measure)) measure <- "UNSPECIFIED"
  expand <- function(x) {
    if(length(x)==1L && is.null(names(x))) return(rep(x,length(outcomes)))
    if(is.null(names(x)) || anyDuplicated(names(x)) || !setequal(names(x),outcomes)) stop("Provide a scalar or named values for every outcome.")
    unname(x[outcomes])
  }
  m <- toupper(expand(measure))
  if(anyNA(m) || any(!m %in% c(codes,"UNSPECIFIED"))) stop("Unknown measure; use a documented analysis-scale code.")
  scale <- es_family_scale(m)
  scale[m %in% c("SMD","GLASS")] <- "standardized_mean_difference"
  scale[m=="MD"] <- "raw_mean_difference"
  scale[m=="UNSPECIFIED"] <- "unspecified"
  if(is.null(units) && any(m=="MD")) stop("MD requires explicit units.")
  u <- if(is.null(units)) scale else expand(units)
  if(anyNA(u) || any(!nzchar(trimws(u)))) stop("Units must be nonempty.")
  data.frame(outcome=outcomes,measure=m,analysis_scale=scale,units=u,stringsAsFactors=FALSE)
}

masmr_covariance <- function(x,n) {
  x <- as.matrix(x)
  if(!is.numeric(x) || !identical(dim(x),c(n,n)) || any(!is.finite(x)) || !isSymmetric(x) ||
     inherits(try(chol(x),silent=TRUE),"try-error")) stop("Covariance must be finite, symmetric, positive definite and row-aligned.")
  x
}

#' Specify candidate response-surface departures
#' @param formula One-sided formula for additional functions, e.g. `~ S:M` or
#'   `~ I(M^2)`. The intercept is removed. Functions must be evaluable at targets.
#' @param by_outcome Use separate departure coefficients per multivariate outcome.
#' @return A departure specification for [masmr_sensitivity()].
#' @examples
#' masmr_departures(~ S:M)
#' @export
masmr_departures <- function(formula, by_outcome=FALSE) {
  if(!inherits(formula,"formula") || length(formula)!=2L) stop("departures require a one-sided formula.")
  if(!is.logical(by_outcome) || length(by_outcome)!=1L || is.na(by_outcome)) stop("by_outcome must be TRUE or FALSE.")
  structure(list(formula=stats::update(formula,~.-1),by_outcome=by_outcome),class="masmr_departures")
}

#' Record scientifically interpretable sensitivity bounds
#' @param lower,upper Named finite coefficient limits with identical names.
#' @param meaning,units,justification,source Nonempty text, scalar or one per term.
#'   Record what is bounded, coefficient units, scientific rationale and source.
#' @param status One of `"evidence_informed"`, `"elicited"`, or `"stress_test"`,
#'   scalar or one per term. This records provenance, not a quality guarantee.
#' @param analysis_scale Analysis scale, e.g. `"standardized_mean_difference"`
#'   or `"log_odds_ratio"`, scalar or one per term. Must match outcome metadata.
#' @param calibration Optional record of the calibration inputs and assumptions.
#' @return A bounds object retaining limits, rationale and calibration. No default
#'   numeric bounds are chosen. External confidence limits are not hard bounds.
#' @examples
#' masmr_bounds(
#'   lower = c("S:M" = -.1), upper = c("S:M" = .1),
#'   meaning = "Assessment-by-group interaction", units = "SMD",
#'   justification = "Illustrative bounds on a binary interaction",
#'   source = "Constructed example", status = "elicited",
#'   analysis_scale = "standardized_mean_difference"
#' )
#' @export
masmr_bounds <- function(lower,upper,meaning,units,justification,source,status,
                         analysis_scale,calibration=NULL) {
  if(!is.numeric(lower) || !length(lower) || is.null(names(lower)) || anyDuplicated(names(lower)) ||
     any(!nzchar(names(lower))) || !is.numeric(upper) || !identical(names(lower),names(upper)) ||
     any(!is.finite(c(lower,upper))) || any(lower>upper)) stop("Bounds need identically named finite lower <= upper limits.")
  n <- length(lower)
  txt <- function(x) {
    if(!is.character(x) || !length(x) || !length(x)%in%c(1L,n) || anyNA(x) || any(!nzchar(trimws(x)))) stop("Bound definitions, units, rationale, source, status and scale must be nonempty text per term.")
    if(length(x)>1L && !is.null(names(x))) {
      if(!setequal(names(x),names(lower)) || anyDuplicated(names(x))) stop("Named bound metadata must match terms.")
      x <- x[names(lower)]
    }
    rep(x,length.out=n)
  }
  tab <- data.frame(term=names(lower),lower=unname(lower),upper=unname(upper),meaning=txt(meaning),
    units=txt(units),justification=txt(justification),source=txt(source),status=txt(status),analysis_scale=txt(analysis_scale))
  if(any(!tab$status%in%c("evidence_informed","elicited","stress_test"))) stop("Invalid bound status.")
  structure(list(table=tab,calibration=calibration,fixed=TRUE),class="masmr_bounds")
}

#' Calibrate an interaction bound from two methodological shifts
#' @param term Name of the departure coefficient.
#' @param shift_a,shift_b Finite increasing lower/upper ranges for the
#'   methodological shift in substantive conditions A and B, in original units.
#' @param divisor Positive fixed conversion divisor, e.g. a justified reference
#'   SD. The bounds are `(shift_b - shift_a) / divisor`, using interval arithmetic.
#' @param ... Metadata passed to [masmr_bounds()]. Explain transportability and
#'   the conversion in justification. Inputs are endorsed ranges, not automatically
#'   converted confidence intervals. Conversion assumes one-unit binary contrasts.
#' @return A bounds object retaining the calibration inputs and formula.
#' @examples
#' masmr_bound_difference(
#'   "S:M", shift_a = c(.2, .6), shift_b = c(.6, 1.2), divisor = 10,
#'   meaning = "Assessment-by-group interaction", units = "SMD",
#'   justification = "Illustrative bounds on a binary interaction",
#'   source = "Constructed example", status = "elicited",
#'   analysis_scale = "standardized_mean_difference"
#' )
#' @export
masmr_bound_difference <- function(term,shift_a,shift_b,divisor=1,...) {
  good <- function(x) is.numeric(x)&&length(x)==2L&&all(is.finite(x))&&x[1]<=x[2]
  if(!is.character(term)||length(term)!=1L||!nzchar(term)||!good(shift_a)||!good(shift_b)||
     !is.numeric(divisor)||length(divisor)!=1L||!is.finite(divisor)||divisor<=0) stop("Invalid shift calibration.")
  masmr_bounds(stats::setNames((shift_b[1]-shift_a[2])/divisor,term),
    stats::setNames((shift_b[2]-shift_a[1])/divisor,term),...,
    calibration=list(shift_a=shift_a,shift_b=shift_b,divisor=divisor,
                     rule="[B_lower - A_upper, B_upper - A_lower] / divisor"))
}

masmr_departure_design <- function(object,departures,z) {
  if(!inherits(departures,"masmr_departures")) stop("Use masmr_departures().")
  d <- object$analysis_data
  allowed <- c(object$prediction_spec$substantive_variables,object$prediction_spec$methodology_variables,object$prediction_spec$outcome)
  if(any(!all.vars(departures$formula)%in%allowed)) stop("Departures must use recorded substantive or methodological target variables.")
  spec <- rs_design_spec(departures$formula,d)
  Q <- rs_design_matrix(spec,d)
  if(!ncol(Q) || any(!is.finite(Q))) stop("Departure basis must have finite columns.")
  base_names <- colnames(Q)
  out <- object$prediction_spec$outcome
  lev <- if(!is.null(out)) levels(d[[out]]) else NULL
  extend <- function(mm,dat) {
    if(!departures$by_outcome) return(mm)
    if(is.null(out)) stop("by_outcome requires an outcome-aware multivariate fit.")
    ans <- do.call(cbind,lapply(lev,function(o) mm*as.numeric(dat[[out]]==o)))
    colnames(ans) <- unlist(lapply(lev,function(o) paste(o,base_names,sep="::")))
    ans
  }
  Q <- extend(Q,d)
  qs <- lapply(z$rows,function(dat) extend(rs_design_matrix(spec,dat),dat))
  K <- crossprod(z$weights,qs[[2]]-qs[[1]])
  list(Q=Q,K=K,spec=spec)
}

#' Sensitivity of a substantive contrast to bounded methodological departures
#' @param object Fitted MASMR object with target-design support.
#' @param substantive,methodology,target_weights,outcome Target arguments as in
#'   [masmr_contrast()]. Omit outcome to return each multivariate outcome separately.
#' @param departures A [masmr_departures()] specification.
#' @param bounds Scientifically described [masmr_bounds()] object; names must
#'   match the evaluated departure columns, including outcome prefixes.
#' @param covariance `"fitted"` freezes fitted weights (approximate inference);
#'   `"known"` requires a known total covariance; `"refit"` re-estimates
#'   heterogeneity at specified departure values with sampling covariance fixed.
#' @param total_covariance Known total covariance in analysis_data row order,
#'   only for covariance="known". Includes sampling covariance AND heterogeneity.
#' @param inference `"model"`, `"KH"`, `"mKH"`, or `"robust"`. Known-covariance
#'   normal inference uses model only. KH variants require independent records.
#' @param level Confidence level.
#' @param grid Optional explicit departure grid (matrix with named columns).
#'   Required for refit; robust/KH fitted-weight intervals also require a grid.
#'   Such envelopes cover the declared finite grid only, not a continuous box.
#' @param threshold Substantive threshold in analysis-scale effect units, scalar
#'   or named per returned outcome.
#' @param rank_tol Relative singular-value tolerance for structural diagnostics.
#' @param adjustment Multiplicity control: none (pointwise) or bonferroni across
#'   returned outcome targets. Known-normal guarantees require fixed targets.
#' @return A masmr_sensitivity object with result, distortion components,
#'   estimability, information, target, bounds and optional grid evaluations.
#' @details With \eqn{A=(X'WX)^{-1}X'W}{A = (X'WX)^(-1) X'W},
#' \eqn{D=LAQ-K} and bias \eqn{D\gamma}{D gamma}, the fixed-weight
#'   corrected estimate is \eqn{LAy-D\gamma}{L A y - D gamma}. Box bounds give exact point ranges.
#'   Normal known-covariance union envelopes have at least nominal pointwise
#'   coverage if the true departure is inside the fixed class and errors are
#'   normal. Fitted and refit intervals are approximate. Bounds are not learned
#'   from the outcome; data-dependent elicitation is outside that guarantee.
#'   This is sensitivity to specified functions of recorded moderators, not
#'   correction for arbitrary unmeasured confounding or a new regression estimator.
#'   Different outcome scales are never averaged or silently back-transformed.
#' @details With shared EM-completed predictors, results have
#'   \code{inference_status = "conditional_single_completion"}, including
#'   known-covariance calculations. Imputation uncertainty is not propagated;
#'   known covariance does not supply an unconditional missing-data guarantee.
#' @examples
#' dat <- data.frame(study = 1:18, S = rep(c(0, 1, 0), each = 6),
#'                   M = rep(c(0, 0, 1), each = 6), vi = .0075)
#' dat$yi <- .20 + .15 * dat$S - .05 * dat$M + rep(seq(-.02, .02, length.out = 6), 3)
#' fit <- masmr(dat, "M", "S", formula = yi ~ 1, studyID = "study",
#'              variance = "vi", varcov_type = "univariate", measure = "SMD",
#'              structure = "univariate", tau2 = 0)
#' target <- list(A = data.frame(S = 0), B = data.frame(S = 1))
#' bounds <- masmr_bounds(
#'   lower = c("S:M" = -.1), upper = c("S:M" = .1),
#'   meaning = "Assessment-by-group interaction", units = "SMD",
#'   justification = "Illustrative bounds on a binary interaction",
#'   source = "Constructed example", status = "elicited",
#'   analysis_scale = "standardized_mean_difference"
#' )
#' masmr_sensitivity(fit, target, data.frame(M = 1),
#'                   masmr_departures(~ S:M), bounds)$result
#' @export
masmr_sensitivity <- function(object,substantive,methodology,departures,bounds,
                             target_weights=NULL,outcome=NULL,
                             covariance=c("fitted","known","refit"),total_covariance=NULL,
                             inference=c("model","KH","mKH","robust"),level=.95,
                             grid=NULL,threshold=0,rank_tol=1e-9,adjustment=c("none","bonferroni")) {
  covariance <- match.arg(covariance); inference <- match.arg(inference); adjustment <- match.arg(adjustment)
  if(covariance!="known" && !is.null(object$joint$optim_values$convergence) && object$joint$optim_values$convergence!=0) stop("Joint model did not converge.")
  if(inference=="robust" && covariance!="refit") stop("Robust sensitivity requires covariance='refit' to recompute covariance and contrast degrees of freedom.")
  rs_level(level)
  if(!is.numeric(threshold)||!length(threshold)||any(!is.finite(threshold))) stop("threshold must be finite.")
  if(!is.numeric(rank_tol)||length(rank_tol)!=1L||!is.finite(rank_tol)||rank_tol<=0||rank_tol>=1) stop("Invalid rank_tol.")
  if(!inherits(bounds,"masmr_bounds")) stop("Use masmr_bounds() with an explicit justification.")
  outcomes <- masmr_outcomes(object,outcome)
  if(length(threshold)>1L && (is.null(names(threshold)) || anyDuplicated(names(threshold)) || !setequal(names(threshold),outcomes))) stop("Use one threshold or named thresholds matching requested outcomes.")
  if(length(outcomes)>1L) {
    component_level <- if(adjustment=="bonferroni") 1-(1-level)/length(outcomes) else level
    ans <- lapply(outcomes,function(o) masmr_sensitivity(object,substantive,methodology,departures,bounds,
      target_weights,o,covariance,total_covariance,inference,component_level,grid,if(length(threshold)==1L) threshold else unname(threshold[o]),rank_tol))
    names(ans) <- outcomes
    Lall <- do.call(rbind,lapply(ans,`[[`,"contrast_matrix"))
    Xall <- as.matrix(object$joint$design_matrix)
    Wall <- if(covariance=="known") chol2inv(chol(total_covariance)) else as.matrix(object$joint$weight_matrix)
    Vall <- chol2inv(chol(crossprod(Xall,Wall%*%Xall)))
    return(structure(list(baseline_contrast_covariance=Lall%*%Vall%*%t(Lall),
      adjustment=adjustment,requested_level=level,component_level=component_level,result=do.call(rbind,lapply(ans,`[[`,"result")),outcomes=ans,bounds=bounds,
      note=if(adjustment=="none") "Outcome-specific pointwise results; no cross-scale aggregation or simultaneous guarantee." else "Bonferroni outcome family; practical estimated-covariance inference remains approximate."),class="masmr_sensitivity"))
  }
  z <- masmr_target_design(object,substantive,methodology,target_weights,outcome=outcomes)
  dep <- masmr_departure_design(object,departures,z); Q <- dep$Q; K <- dep$K
  bt <- bounds$table
  if(!setequal(bt$term,colnames(Q))) stop(paste("Bound terms must match departure columns:",paste(colnames(Q),collapse=", ")))
  bt <- bt[match(colnames(Q),bt$term),,drop=FALSE]
  info <- object$measure_info
  if(is.null(info)||any(info$analysis_scale=="unspecified")) stop("Refit with explicit measure metadata before sensitivity analysis.")
  # Outcome-specific coefficients have their own scales, even when another target is requested.
  expected <- if(departures$by_outcome) rep(info$analysis_scale,each=ncol(Q)/nrow(info)) else {
    if(length(unique(paste(info$analysis_scale,info$units)))>1L) stop("Mixed measures or units require by_outcome=TRUE departures.")
    rep(info$analysis_scale[1],ncol(Q))
  }
  if(any(bt$analysis_scale!=expected)) stop("Bound analysis_scale does not match outcome measure metadata.")
  X <- as.matrix(object$joint$design_matrix); y <- as.numeric(object$joint$effect_size)
  if(length(y)!=nrow(X)) stop("Outcome/design alignment unavailable.")
  if(!is.null(total_covariance)&&covariance!="known") stop("total_covariance is only used in known mode.")
  if(covariance=="known") {
    if(inference!="model") stop("Known-covariance guarantees require normal model inference.")
    W <- chol2inv(chol(masmr_covariance(total_covariance,nrow(X))))
  } else W <- as.matrix(object$joint$weight_matrix)
  bread <- chol2inv(chol(crossprod(X,W%*%X)))
  A <- bread%*%t(X)%*%W; L <- z$L
  contamination <- L%*%A%*%Q; D <- contamination-K
  estimate <- drop(L%*%A%*%y); se <- sqrt(drop(L%*%bread%*%t(L)))
  qres <- Q-X%*%(A%*%Q)
  sv <- svd(qres,nu=0,nv=ncol(Q))
  cutoff <- rank_tol*max(1,max(sv$d)); rank <- sum(sv$d>cutoff)
  null <- if(rank<ncol(Q)) sv$v[,seq.int(rank+1L,ncol(Q)),drop=FALSE] else matrix(0,ncol(Q),0)
  estimable <- !ncol(null) || max(abs(D%*%null))<=rank_tol*max(1,max(abs(D)))
  lo <- drop(sum(ifelse(D>=0,D*bt$lower,D*bt$upper)))
  hi <- drop(sum(ifelse(D>=0,D*bt$upper,D*bt$lower)))
  critical <- qnorm((1+level)/2)
  evaluation <- NULL
  if(covariance=="refit" || inference!="model") {
    if(is.null(grid)) stop("Supply an explicit finite departure grid for refit or KH/robust envelopes.")
    grid <- as.matrix(grid)
    if(!is.numeric(grid)||ncol(grid)!=ncol(Q)||!setequal(colnames(grid),colnames(Q))||any(!is.finite(grid))||!nrow(grid)) stop("Invalid departure grid.")
    grid <- grid[,colnames(Q),drop=FALSE]
    if(any(sweep(grid,2,bt$lower,`<`))||any(sweep(grid,2,bt$upper,`>`))) stop("Grid values lie outside declared bounds.")
    evaluation <- lapply(seq_len(nrow(grid)),function(i) {
      g <- grid[i,]; yy <- y-drop(Q%*%g)
      if(covariance=="refit") {
        f <- object$refit(yy)
      } else {
        # Fixed-fitted-weight component inference needs residual-dependent scale/robust covariance.
        f <- masmr_fixed_component(object,yy,A,bread)
      }
      obj <- object; obj$joint <- f
      cc <- masmr_contrast(obj,substantive,methodology,target_weights,inference,level,FALSE,outcome=outcomes)
      r <- cc$result
      data.frame(grid_row=i,estimate=r$estimate+drop(K%*%g),std_error=r$std_error,
        conf_low=r$conf_low+drop(K%*%g),conf_high=r$conf_high+drop(K%*%g),df=r$df)
    })
    evaluation <- do.call(rbind,evaluation)
    ci <- c(min(evaluation$conf_low),max(evaluation$conf_high))
  } else ci <- c(estimate-hi-critical*se,estimate-lo+critical*se)
  symmetric <- all(abs(bt$lower+bt$upper)<1e-12)
  B <- max(abs(c(lo,hi)))
  bounded <- c(NA_real_,NA_real_)
  if(symmetric && se>0 && inference=="model" && covariance!="refit") {
    cval <- stats::uniroot(function(c) pnorm(c-B/se)+pnorm(c+B/se)-1-level,
                    c(0,B/se+qnorm((1+level)/2)+2),tol=1e-10)$root
    bounded <- estimate+c(-1,1)*cval*se
  }
  radius <- if(!symmetric || covariance=="refit" || inference!="model") NA_real_ else
    if(abs(estimate-threshold)<=critical*se) 0 else if(B==0) Inf else (abs(estimate-threshold)-critical*se)/B
  null_bound <- masmr_null_bound(null,D,bt$lower,bt$upper)
  points <- if(covariance=="refit") range(evaluation$estimate) else c(estimate-hi,estimate-lo)
  result <- data.frame(outcome=outcomes,estimate=estimate,std_error=se,
    point_low=points[1],point_high=points[2],conf_low=ci[1],conf_high=ci[2],
    max_abs_distortion=if(covariance=="refit") NA_real_ else B,undetectable_shift_bound=null_bound$value,bounded_normal_low=bounded[1],bounded_normal_high=bounded[2],
    threshold=threshold,interval_change_multiplier=radius,expanded_estimable=estimable,
    covariance=covariance,interval_scope=if(is.null(evaluation))"continuous_box" else "finite_grid",
    inference_status=if(isTRUE(object$missing_data$em$applied)) "conditional_single_completion" else
      if(covariance=="known")"known_covariance_normal" else "approximate")
  structure(list(result=result,distortion=D,contamination=contamination,target_departure=K,
    conditional_information=crossprod(qres,W%*%qres),residual_departures=qres,
    rank=rank,rank_tolerance=rank_tol,estimable=estimable,null_bound=null_bound,bounds=bounds,
    target=list(substantive=substantive,methodology=methodology,weights=z$weights,outcome=outcomes),
    contrast_matrix=L,coefficient_map=A,contrast_variance=se^2,grid=evaluation,
    missing_data=object$missing_data,
    measure=info,note="Fixed bounds and targets; functional departures in recorded moderators; no causal bias-removal claim."),class="masmr_sensitivity")
}

masmr_fixed_component <- function(object,yy,A,bread) {
  f <- object$joint
  if(!is.null(f$robust)) stop("Fixed-weight robust component refits are unavailable; use covariance='refit'.")
  b <- drop(A%*%yy)
  if(!is.null(f$beta_r)) f$beta_r <- b else f$beta_fe <- b
  f$effect_size <- yy; f$varcov_beta <- bread
  f
}

#' @export
print.masmr_sensitivity <- function(x,...) {
  cat("MASMR bounded-departure sensitivity (analysis scale)\n")
  print(x$result,row.names=FALSE)
  cat("Bounds retain their scientific rationale; intervals are pointwise.\n")
  invisible(x)
}

# Exact vertex enumeration of the box intersected with the design null space.
# Large constrained problems are identified explicitly rather than approximated.
masmr_null_bound <- function(N,D,lower,upper) {
  r <- ncol(N)
  if(!r) return(list(value=if(all(lower<=0 & upper>=0)) 0 else NA_real_,status="no_null_directions"))
  if(all(abs(D%*%N)<1e-12) && all(lower<=0 & upper>=0)) return(list(value=0,status="target_invariant"))
  C <- rbind(N,-N); rhs <- c(upper,-lower)
  if(lchoose(nrow(C),r)>log(50000)) return(list(value=NA_real_,status="enumeration_limit_not_computed"))
  vertices <- utils::combn(nrow(C),r)
  values <- numeric()
  for(j in seq_len(ncol(vertices))) {
    take <- vertices[,j]
    if(qr(C[take,,drop=FALSE])$rank<r) next
    v <- solve(C[take,,drop=FALSE],rhs[take])
    if(all(drop(C%*%v)<=rhs+1e-9)) values <- c(values,drop(D%*%N%*%v))
  }
  if(!length(values)) return(list(value=NA_real_,status="empty_null_intersection"))
  list(value=max(abs(values)),status="exact_box_null_vertices")
}
