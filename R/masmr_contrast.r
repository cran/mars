#' Substantive contrasts under common methodological conditions
#'
#' Compare two complete substantive scenarios using the same methodological
#' profiles and target weights. The estimand is a standardized difference in
#' fitted mean effects, not a prediction interval for a new study.
#' @param object A fitted `masmr` object from the extended implementation.
#' @param substantive A named list of exactly two one-row data frames. The
#'   result is the second scenario minus the first. Supply every substantive
#'   variable, including substantive covariates held constant.
#' @param methodology A nonempty data frame containing all methodology
#'   variables. Each row defines one target profile. A single row defines a
#'   reference-profile contrast. No ideal profile is chosen automatically.
#' @param target_weights Nonnegative finite weights, one per target row, with
#'   positive sum. Normalized to sum to one; default equal profile weights.
#'   These are target weights, not the fitting precision weights. Repeated rows
#'   are retained, so study-level rather than effect-level targets must be built
#'   explicitly when studies contribute several effects.
#' @param inference One of `"model"` (normal), `"KH"`, `"mKH"`, or `"robust"`.
#'   KH variants require independent univariate fits. Robust inference uses the
#'   fitted robust covariance and recalculates degrees of freedom for the
#'   requested contrast using the fit's inference setting. No fallback occurs.
#' @param level Confidence level in (0,1).
#' @param warn_support Warn when positively weighted target rows have absent
#'   categorical combinations or lie outside observed continuous ranges.
#' @param outcome Outcome name(s) for an outcome-aware fit. NULL returns separate
#'   contrasts for every outcome, with cross-outcome covariance. No aggregation.
#' @returns A `masmr_contrast` list with `result`, `contrast_matrix`,
#'   `target`, `support`, and covariance of the contrast and two target means.
#'   Formula and outcome-aware workflows are supported. Outcome-specific targets
#'   require explicit outcome and measure metadata.
#'   Target profiles and weights are treated as fixed. Intervals are pointwise.
#' @details The contrast is L beta, with variance L V L'. Nonlinear terms and
#'   interactions are rebuilt with the fitted terms and factor coding.
#'   Unsupported profiles are never removed or reweighted. Diagnostics describe
#'   observed support; they do not establish exchangeability or causal effects.
#'   Numeric-coded categories are treated as continuous: use factors for
#'   categorical support checks. Range checks are necessary but not sufficient
#'   for multivariate overlap; leverage is descriptive, with no calibrated cutoff.
#' @examples
#' dat <- data.frame(study = 1:18, S = rep(c(0, 1, 0), each = 6),
#'                   M = rep(c(0, 0, 1), each = 6), vi = .0075)
#' dat$yi <- .20 + .15 * dat$S - .05 * dat$M + rep(seq(-.02, .02, length.out = 6), 3)
#' fit <- masmr(dat, "M", "S", formula = yi ~ 1, studyID = "study",
#'              variance = "vi", varcov_type = "univariate", measure = "SMD",
#'              structure = "univariate", tau2 = 0)
#' target <- list(A = data.frame(S = 0), B = data.frame(S = 1))
#' masmr_contrast(fit, target, data.frame(M = 0))$result
#' @export
masmr_contrast <- function(object, substantive, methodology, target_weights = NULL,
                           inference = c("model", "KH", "mKH", "robust"),
                           level = .95, warn_support = TRUE, outcome = NULL) {
  inference <- match.arg(inference)
  os <- masmr_outcomes(object,outcome)
  if(length(os)>1L) {
    ans <- lapply(os,function(o) masmr_contrast(object,substantive,methodology,target_weights,inference,level,warn_support,o))
    names(ans) <- os
    L <- do.call(rbind,lapply(ans,`[[`,"contrast_matrix"))
    V <- vcov.mars(object$joint,type=if(inference=="robust")"robust" else "model")
    return(structure(list(result=do.call(rbind,lapply(ans,`[[`,"result")),outcomes=ans,
      contrast_matrix=L,covariance=L%*%V%*%t(L)),class="masmr_contrast"))
  }
  z <- masmr_target_design(object, substantive, methodology, target_weights,os)
  if(length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be in (0,1).")
  fit <- object$joint
  if(!is.null(fit$optim_values$convergence) && fit$optim_values$convergence != 0)
    stop("The joint model did not converge.")
  b <- mars_fixed_coefficients(fit)
  A <- rbind(z$means, difference = z$L)
  V <- vcov.mars(fit, type = if(inference == "robust") "robust" else "model")
  df <- Inf
  scale <- 1
  if(inference %in% c("KH", "mKH")) {
    W <- as.matrix(fit$weight_matrix)
    X <- as.matrix(fit$design_matrix)
    # Restrict to the independent univariate workflow evaluated for KH here.
    if(!identical(object$workflow, "formula") ||
       !identical(fit$structure, "univariate") ||
       length(unique(object$analysis_data[[object$prediction_spec$studyID]])) != nrow(X) ||
       max(abs(W - diag(diag(W)))) > 1e-10)
      stop("KH and mKH require independent univariate effect records.")
    df <- nrow(X) - ncol(X)
    if(df <= 0) stop("No positive residual degrees of freedom.")
    r <- as.numeric(fit$effect_size) - drop(X %*% b)
    scale <- drop(crossprod(r, W %*% r))/df
    if(inference == "mKH") scale <- max(1, scale)
    V <- scale * V
  }
  if(inference == "robust") {
    rb <- fit$robust
    df <- robust_df_for_contrasts(rb$internals, z$L, rb$inference,
                                  rb$n_clusters, length(b))
  }
  if(length(df) != 1L || is.na(df) || df <= 0)
    stop("Contrast degrees of freedom are unavailable or nonpositive.")
  covariance <- A %*% V %*% t(A)
  variance <- covariance[3,3]
  if(!is.finite(variance) || variance < -1e-12)
    stop("Contrast covariance is invalid.")
  se <- sqrt(max(0, variance)); estimate <- drop(z$L %*% b)
  critical <- if(is.infinite(df)) qnorm((1+level)/2) else qt((1+level)/2, df)
  statistic <- if(se == 0) if(estimate == 0) 0 else sign(estimate)*Inf else estimate/se
  p <- if(is.infinite(df)) 2*pnorm(-abs(statistic)) else 2*stats::pt(-abs(statistic),df)
  support <- masmr_support_design(object, z)
  if(isTRUE(warn_support) && any(support$profiles$flagged & support$profiles$weight > 0))
    warning("Some target profiles have limited observed support; target weights were retained.")
  out <- list(result = data.frame(contrast = paste(names(substantive)[2], "-", names(substantive)[1]),
    estimate = estimate, std_error = se, conf_low = estimate-critical*se,
    conf_high = estimate+critical*se, df = df, p_value = p, inference = inference,
    level = level, scale = scale), contrast_matrix = z$L,
    target = list(outcome=os, substantive = substantive, methodology = methodology,
                  weights = z$weights, fixed = TRUE),
    target_means = stats::setNames(drop(z$means %*% b), names(substantive)),
    covariance = covariance, support = support)
  out$result$outcome <- os
  out$result$predictor_inference <- if(isTRUE(object$missing_data$em$applied))
    "conditional_single_completion" else "observed_predictors"
  out$measure <- if(!is.null(object$measure_info)) object$measure_info[object$measure_info$outcome==os,,drop=FALSE] else NULL
  class(out) <- "masmr_contrast"
  out
}

masmr_target_design <- function(object, substantive, methodology, target_weights, outcome=NULL) {
  if(!inherits(object,"masmr") || is.null(object$prediction_spec))
    stop("Target contrasts require the extended formula workflow; refit using formula and a specified sampling covariance.")
  sp <- object$prediction_spec
  if(!is.list(substantive) || length(substantive) != 2L ||
     is.null(names(substantive)) || any(!nzchar(names(substantive))) || anyDuplicated(names(substantive)))
    stop("substantive must be a named list of two distinct scenarios.")
  if(!is.data.frame(methodology) || nrow(methodology) < 1L || anyNA(methodology) ||
     !setequal(names(methodology),sp$methodology_variables))
    stop("methodology must contain exactly all methodology variables without missing values.")
  if(length(intersect(sp$methodology_variables,sp$substantive_variables)))
    stop("Raw variables cannot belong to both moderator roles for target contrasts.")
  n <- nrow(methodology)
  if(is.null(target_weights)) target_weights <- rep(1,n)
  if(!is.numeric(target_weights) || length(target_weights)!=n ||
     any(!is.finite(target_weights)) || any(target_weights<0) || sum(target_weights)<=0 ||
     !is.finite(sum(target_weights))) stop("Invalid target_weights.")
  w <- target_weights/sum(target_weights)
  rows <- lapply(substantive,function(s) {
    if(!is.data.frame(s) || nrow(s)!=1L || anyNA(s) ||
       !setequal(names(s),sp$substantive_variables))
      stop("Each scenario must supply exactly all substantive variables in one row.")
    nd <- cbind(s[rep(1L,n),,drop=FALSE],methodology)
    if(!is.null(sp$outcome)) {
      o <- masmr_outcomes(object,outcome)
      if(length(o)!=1L) stop("Select exactly one outcome for a target design.")
      nd[[sp$outcome]] <- factor(rep(o,n),levels=levels(object$analysis_data[[sp$outcome]]))
    }
    nd
  })
  matrices <- lapply(rows,function(d) {
    mf <- stats::model.frame(sp$terms,d,xlev=sp$xlevels,na.action=stats::na.fail)
    mm <- model.matrix(sp$terms,mf,contrasts.arg=sp$contrasts)
    if(!identical(colnames(mm),colnames(object$joint$design_matrix)) || any(!is.finite(mm)))
      stop("Target design differs from the fitted design or has nonfinite values.")
    mm
  })
  means <- do.call(rbind,lapply(matrices,function(mm) drop(crossprod(w,mm))))
  L <- means[2,,drop=FALSE]-means[1,,drop=FALSE]
  list(rows=rows,matrices=matrices,means=means,L=L,weights=w)
}

#' Diagnose support for a MASMR substantive contrast
#' @inheritParams masmr_contrast
#' @returns A list with profile-level flags, weighted flagged share by scenario,
#'   counts and substantive ranges by categorical methodological combination,
#'   and the substantive information matrix after partialling out methodology
#'   at the joint fitted weights. Counts of studies are not robust clusters.
#'   With EM completion, \code{data_basis} identifies completed-predictor geometry;
#'   imputed values do not establish observed support.
#' @examples
#' dat <- data.frame(study = 1:18, S = rep(c(0, 1, 0), each = 6),
#'                   M = rep(c(0, 0, 1), each = 6), vi = .0075)
#' dat$yi <- .20 + .15 * dat$S - .05 * dat$M + rep(seq(-.02, .02, length.out = 6), 3)
#' fit <- masmr(dat, "M", "S", formula = yi ~ 1, studyID = "study",
#'              variance = "vi", varcov_type = "univariate", measure = "SMD",
#'              structure = "univariate", tau2 = 0)
#' target <- list(A = data.frame(S = 0), B = data.frame(S = 1))
#' masmr_support(fit, target, data.frame(M = 0))
#' @export
masmr_support <- function(object, substantive, methodology, target_weights=NULL,outcome=NULL) {
  os <- masmr_outcomes(object,outcome)
  if(length(os)>1L) return(stats::setNames(lapply(os,function(o) masmr_support(object,substantive,methodology,target_weights,o)),os))
  masmr_support_design(object,masmr_target_design(object,substantive,methodology,target_weights,os))
}

masmr_support_design <- function(object,z) {
  d <- object$analysis_data; sp <- object$prediction_spec
  vars <- c(sp$substantive_variables,sp$methodology_variables,sp$outcome)
  cats <- vars[vapply(d[vars],function(x) is.factor(x)||is.character(x)||is.logical(x),logical(1))]
  nums <- setdiff(vars,cats)
  X <- as.matrix(object$joint$design_matrix)
  geometry <- solve(crossprod(X))
  reference_leverage <- rowSums((X %*% geometry)*X)
  profiles <- do.call(rbind,lapply(seq_along(z$rows),function(a) {
    nd <- z$rows[[a]]; mm <- z$matrices[[a]]
    do.call(rbind,lapply(seq_len(nrow(nd)),function(j) {
      keep <- rep(TRUE,nrow(d))
      for(v in cats) keep <- keep & as.character(d[[v]])==as.character(nd[[v]][j])
      absent <- !any(keep)
      outside <- FALSE
      if(!absent) for(v in nums) {
        lim <- range(d[[v]][keep]); x <- nd[[v]][j]
        outside <- outside || x < lim[1]-1e-10 || x > lim[2]+1e-10
      }
      data.frame(scenario=names(z$rows)[a],profile=j,weight=z$weights[j],
        n_records=sum(keep),n_studies=length(unique(d[[sp$studyID]][keep])),
        absent_combination=absent,outside_range=outside,flagged=absent||outside,
        leverage=drop(mm[j,,drop=FALSE]%*%geometry%*%mm[j,]),
        max_observed_leverage=max(reference_leverage))
    }))
  }))
  W <- as.matrix(object$joint$weight_matrix)
  C <- as.matrix(object$baseline$design_matrix)
  S <- X[,!colnames(X)%in%colnames(C),drop=FALSE]
  residual_S <- S-C%*%solve(crossprod(C,W%*%C),crossprod(C,W%*%S))
  info <- crossprod(residual_S,W%*%residual_S)
  flagged_profiles <- profiles
  flagged_profiles$weight <- profiles$weight * profiles$flagged
  flagged_share <- stats::aggregate(flagged_profiles["weight"],
    by = list(scenario = flagged_profiles$scenario), FUN = sum)
  names(flagged_share)[2] <- "flagged_target_weight"
  mcats <- intersect(cats,sp$methodology_variables)
  groups <- if(length(mcats)) interaction(d[mcats],drop=TRUE,sep=" / ") else factor(rep("all",nrow(d)))
  ranges <- do.call(rbind,lapply(levels(groups),function(g) {
    take <- groups==g
    out <- data.frame(methodology_group=g,n_records=sum(take),n_studies=length(unique(d[[sp$studyID]][take])))
    for(v in intersect(nums,sp$substantive_variables)) {
      out[[paste0(v,"_min")]] <- min(d[[v]][take]);out[[paste0(v,"_max")]] <- max(d[[v]][take])
    }
    out
  }))
  list(profiles=profiles,flagged_share=flagged_share,methodology_groups=ranges,
       substantive_information=info,
       data_basis=if(isTRUE(object$missing_data$em$applied)) "completed_predictors" else "observed_predictors",
       note=paste("Range and category flags are descriptive; no calibrated multivariate-overlap threshold is imposed.",
         if(isTRUE(object$missing_data$em$applied))
           "EM support describes completed-data geometry; imputed values are not observed evidence." else ""))
}

#' @export
print.masmr_contrast <- function(x,...) {
  cat("MASMR: substantive contrast under common methodology\n")
  print(x$result,row.names=FALSE)
  if(!is.null(x$outcomes)) {cat("Separate outcome targets; no cross-scale aggregation.\n");return(invisible(x))}
  cat("Target profiles:",nrow(x$target$methodology),"; weights treated as fixed.\n")
  print(x$support$flagged_share,row.names=FALSE)
  invisible(x)
}

# Resolve requested outcomes without conflating outcome identity and effect units.
masmr_outcomes <- function(object,outcome=NULL) {
  if(!inherits(object,"masmr") || is.null(object$prediction_spec)) stop("Target contrasts require a formula or outcome-aware fit with explicit outcome metadata.")
  id <- object$prediction_spec$outcome
  available <- if(is.null(id)) "effect" else levels(object$analysis_data[[id]])
  if(is.null(outcome)) return(available)
  if(!is.character(outcome)||!length(outcome)||anyNA(outcome)||anyDuplicated(outcome)||any(!outcome%in%available)) stop("Unknown or repeated outcome target.")
  outcome
}
