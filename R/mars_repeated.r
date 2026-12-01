mars_repeated_psd <- function(S, variances) {
  S <- (S + t(S)) / 2
  ee <- eigen(S, symmetric = TRUE)
  adjusted <- any(ee$values < -1e-8)
  ee$values <- pmax(ee$values, 1e-10)
  S <- ee$vectors %*% (ee$values * t(ee$vectors))
  scale <- sqrt(variances / pmax(diag(S), 1e-12))
  S <- diag(scale) %*% S %*% diag(scale)
  list(S = (S + t(S)) / 2, adjusted = adjusted)
}

#' Repeated-effects multivariate meta-analysis
#'
#' Synthesizes dependent effect sizes from studies reporting multiple outcomes,
#' treatment groups, or follow-up times. It constructs study covariance blocks
#' internally from explicit, user-chosen correlation assumptions and leaves
#' [mars()] unchanged.
#'
#' @param data Data frame with one row per effect size.
#' @param study_id,effect,variance Character strings naming the study, effect,
#'   and marginal sampling-variance columns.
#' @param outcome_id,group_id,control_id,time_id Optional character strings
#'   identifying outcome, treatment group/contrast, shared control, and time.
#' @param mean_structure Mean model: a common effect, or effects stratified by
#'   outcome, time, group, outcome-by-time, or outcome-by-group-by-time.
#' @param outcome_correlation Correlation for different outcomes from the same
#'   group. Choose `"independence"` or `"exchangeable"`.
#' @param time_correlation Correlation for different times from the same group.
#'   Choose `"independence"`, `"exchangeable"`, or `"ar1"`.
#' @param rho_outcome,rho_time Assumed correlations for the selected outcome and
#'   time structures. Values must be between minus one and one.
#' @param rho_shared_control Assumed correlation for effects from different
#'   groups with the same control identifier.
#' @param heterogeneity Either `"none"` or `"common"`. The latter estimates a
#'   common extra contrast-level variance by ML or REML.
#' @param estimation_method Either `"REML"` or `"ML"` for common heterogeneity.
#' @param ci_level Confidence level for mean-effect intervals.
#'
#' @return An object of class `mars_repeated` with coefficient summaries,
#'   internally constructed sampling covariance blocks, and recorded covariance
#'   assumptions.
#' @details The covariance is a separable working model. For two effects in the
#' same study, dependence is nonzero only when they share a group or a supplied
#' control identifier. Within-group dependence is the product of outcome and
#' time correlations. Different groups sharing a control receive the additional
#' `rho_shared_control` factor. The function uses a near-positive-semidefinite
#' adjustment when needed and records whether it was applied. This is a useful,
#' transparent working covariance model when full study covariance matrices are
#' unavailable; it is not a substitute for reported correlations or raw data.
#' @examples
#' dat <- data.frame(
#'   study = rep(c("S1", "S2", "S3"), each = 2),
#'   yi = c(.2, .3, .1, .25, .4, .5), vi = .04,
#'   outcome = rep(c("pain", "function"), 3)
#' )
#' mars_repeated(dat, "study", "yi", "vi", outcome_id = "outcome",
#'               outcome_correlation = "exchangeable", rho_outcome = .5)
#' @export
mars_repeated <- function(data, study_id, effect, variance,
                          outcome_id = NULL, group_id = NULL, control_id = NULL, time_id = NULL,
                          mean_structure = c("common", "by_outcome", "by_time", "by_group", "by_outcome_time", "by_outcome_group_time"),
                          outcome_correlation = c("independence", "exchangeable"),
                          time_correlation = c("independence", "exchangeable", "ar1"),
                          rho_outcome = 0, rho_time = 0, rho_shared_control = 0,
                          heterogeneity = c("none", "common"),
                          estimation_method = c("REML", "ML"), ci_level = .95) {
  mean_structure <- match.arg(mean_structure)
  outcome_correlation <- match.arg(outcome_correlation)
  time_correlation <- match.arg(time_correlation)
  heterogeneity <- match.arg(heterogeneity)
  estimation_method <- match.arg(estimation_method)
  required <- c(study_id, effect, variance, outcome_id, group_id, control_id, time_id)
  required <- unique(required[!is.null(required)])
  if(!is.data.frame(data) || length(setdiff(required, names(data))) > 0L) stop("data must contain all named columns.")
  if(any(!is.finite(data[[effect]])) || any(!is.finite(data[[variance]])) || any(data[[variance]] <= 0)) {
    stop("effect must be finite and variance must be finite and positive.")
  }
  rhos <- c(rho_outcome, rho_time, rho_shared_control)
  if(any(!is.finite(rhos)) || any(abs(rhos) > 1)) stop("All correlation parameters must be in [-1, 1].")
  dat <- data
  dat$.mr_study <- as.character(dat[[study_id]])
  dat$.mr_outcome <- if(is.null(outcome_id)) "overall" else as.character(dat[[outcome_id]])
  dat$.mr_group <- if(is.null(group_id)) "overall" else as.character(dat[[group_id]])
  dat$.mr_control <- if(is.null(control_id)) NA_character_ else as.character(dat[[control_id]])
  dat$.mr_time <- if(is.null(time_id)) "overall" else as.character(dat[[time_id]])
  dat$.mr_time_numeric <- if(is.null(time_id)) 0 else suppressWarnings(as.numeric(dat[[time_id]]))

  time_level <- match(dat$.mr_time, unique(dat$.mr_time))
  time_cor <- function(i, j) {
    if(dat$.mr_time[i] == dat$.mr_time[j]) return(1)
    if(time_correlation == "independence") return(0)
    if(time_correlation == "exchangeable") return(rho_time)
    ti <- dat$.mr_time_numeric[i]; tj <- dat$.mr_time_numeric[j]
    distance <- if(is.finite(ti) && is.finite(tj)) abs(ti - tj) else abs(time_level[i] - time_level[j])
    rho_time^distance
  }
  outcome_cor <- function(i, j) {
    if(dat$.mr_outcome[i] == dat$.mr_outcome[j]) 1 else if(outcome_correlation == "exchangeable") rho_outcome else 0
  }
  study_rows <- split(seq_len(nrow(dat)), dat$.mr_study)
  psd_adjusted <- logical(length(study_rows))
  S_blocks <- lapply(seq_along(study_rows), function(k) {
    idx <- study_rows[[k]]
    vv <- as.numeric(dat[[variance]][idx])
    S <- diag(vv, nrow = length(vv))
    if(length(idx) > 1L) for(a in seq_len(length(idx) - 1L)) for(b in (a + 1L):length(idx)) {
      i <- idx[a]; j <- idx[b]
      same_group <- dat$.mr_group[i] == dat$.mr_group[j]
      shared_control <- !is.na(dat$.mr_control[i]) && dat$.mr_control[i] == dat$.mr_control[j]
      group_cor <- if(same_group) 1 else if(shared_control) rho_shared_control else 0
      S[a, b] <- S[b, a] <- sqrt(vv[a] * vv[b]) * group_cor * outcome_cor(i, j) * time_cor(i, j)
    }
    psd <- mars_repeated_psd(S, vv)
    psd_adjusted[k] <<- psd$adjusted
    psd$S
  })

  # Study blocks follow split() order; place each block at its original rows so
  # covariance, response, design, fitted values and residuals stay aligned.
  S_full <- matrix(0, nrow(dat), nrow(dat))
  for(k in seq_along(study_rows)) {
    idx <- study_rows[[k]]
    S_full[idx, idx] <- S_blocks[[k]]
  }

  label <- switch(mean_structure,
    common = rep("common", nrow(dat)),
    by_outcome = dat$.mr_outcome,
    by_time = dat$.mr_time,
    by_group = dat$.mr_group,
    by_outcome_time = paste(dat$.mr_outcome, dat$.mr_time, sep = "::"),
    by_outcome_group_time = paste(dat$.mr_outcome, dat$.mr_group, dat$.mr_time, sep = "::")
  )
  if(length(unique(label)) == 1L) {
    X <- matrix(1, nrow(dat), 1L, dimnames = list(NULL, "mu_common"))
  } else {
    X <- stats::model.matrix(~ 0 + factor(label))
    colnames(X) <- sub("^factor\\(label\\)", "mu_", colnames(X))
  }
  y <- as.numeric(dat[[effect]])
  make_v <- function(tau2) S_full + diag(tau2, nrow(dat))
  fit_tau <- function(tau2, objective = FALSE) {
    V <- make_v(tau2)
    Vinv <- solve(V)
    XtVX <- crossprod(X, Vinv %*% X)
    beta <- solve(XtVX, crossprod(X, Vinv %*% y))
    residual <- y - X %*% beta
    if(!objective) return(list(beta = as.numeric(beta), vcov = solve(XtVX), V = V, residual = residual))
    ld_v <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
    ld_x <- if(estimation_method == "REML") as.numeric(determinant(XtVX, logarithm = TRUE)$modulus) else 0
    .5 * (ld_v + ld_x + as.numeric(crossprod(residual, Vinv %*% residual)))
  }
  tau2 <- 0
  if(heterogeneity == "common") {
    upper <- max(max(unlist(lapply(S_blocks, diag), use.names = FALSE)), 1e-6) * 1e4
    tau2 <- exp(stats::optimize(function(z) fit_tau(exp(z), TRUE), log(c(1e-10, upper)))$minimum)
  }
  fit <- fit_tau(tau2)
  z <- stats::qnorm((1 + ci_level) / 2)
  coefficients <- data.frame(term = colnames(X), estimate = fit$beta,
                             std_error = sqrt(pmax(diag(fit$vcov), 0)), stringsAsFactors = FALSE)
  coefficients$ci_lower <- coefficients$estimate - z * coefficients$std_error
  coefficients$ci_upper <- coefficients$estimate + z * coefficients$std_error
  out <- list(call = match.call(), data = dat, coefficients = coefficients, design_matrix = X,
              sampling_covariance = S_blocks, psd_adjusted = stats::setNames(psd_adjusted, names(study_rows)),
              tau2 = tau2, heterogeneity = heterogeneity, estimation_method = estimation_method,
              varcov = fit$vcov, fitted_values = as.numeric(X %*% fit$beta), residuals = as.numeric(fit$residual),
              assumptions = list(outcome_correlation = outcome_correlation, time_correlation = time_correlation,
                                 rho_outcome = rho_outcome, rho_time = rho_time,
                                 rho_shared_control = rho_shared_control))
  class(out) <- "mars_repeated"
  out
}

#' @export
print.mars_repeated <- function(x, ...) {
  cat("Repeated-effects multivariate meta-analysis\n")
  cat("Studies:", length(x$sampling_covariance), "  Heterogeneity:", x$heterogeneity, "\n")
  if(!is.null(x$summary_inference)) cat("Summary coefficient inference:",x$summary_inference$inference,x$summary_inference$covariance,x$summary_inference$test,"\n")
  print(x$coefficients, row.names = FALSE)
  invisible(x)
}

#' Summarize repeated-effects models with optional coefficient inference
#'
#' @param object A fitted `mars_repeated` object.
#' @inheritParams summary.mars
#' @param ... Reserved; unused arguments are rejected.
#' @details Model normal, expected-information Satterthwaite and cluster-robust
#' inference are supported. Model Satterthwaite requires positive estimated
#' common heterogeneity. Default robust clustering is by study. HKSJ and
#' residual-df model t inference are unsupported for dependent effects.
#' Overrides affect only coefficient tests and confidence intervals in a copy.
#' @seealso [mars_inference_options] for model-specific restrictions.
#' @return A `mars_repeated` copy with a coefficient table and inference metadata.
#' @export
summary.mars_repeated <- function(object, inference=NULL, test=NULL, robust_type=NULL,
                                  cluster=NULL, hksj_adjust=NULL, level=.95, ...) {
  if(length(list(...))) stop("Unsupported repeated-effects summary arguments.")
  mars_validate_inference_level(level)
  if(!is.null(hksj_adjust)) stop("HKSJ is unsupported for repeated-effects models.")
  test <- mars_inference_test(test)
  if(is.null(inference)) inference <- if(!is.null(robust_type) || !is.null(cluster)) "robust" else "model"
  inference <- match.arg(inference,c("model","robust"))
  if(identical(test,"t") && inference=="robust") test <- "naive-t"
  if(!is.null(test) && test %in% c("t","hksj")) stop("Model t and HKSJ are unsupported for repeated-effects models.")
  X <- object$design_matrix; data <- object$data; n <- nrow(X)
  S <- matrix(0,n,n); blocks <- split(seq_len(n),data$.mr_study)
  for(j in seq_along(blocks)) S[blocks[[j]],blocks[[j]]] <- object$sampling_covariance[[j]]
  W <- solve(S+diag(object$tau2,n)); V <- object$varcov
  if(inference=="model") {
    if(!is.null(cluster) || !is.null(robust_type)) stop("cluster and robust_type require inference='robust'.")
    if(is.null(test)) test <- "z"
    if(!test %in% c("z","Satterthwaite")) stop("Unsupported model repeated-effects test.")
    df <- rep(Inf,ncol(X)); covariance <- "gls"
    if(test=="Satterthwaite") {
      if(object$heterogeneity!="common" || object$tau2<=1e-8)
        stop("Model-based Satterthwaite requires interior estimated common heterogeneity.")
      df <- mars_model_satterthwaite(X,W,list(diag(n)),object$estimation_method)$df
    }
  } else {
    if(is.null(test)) test <- "Satterthwaite"
    if(is.null(cluster)) cluster <- ".mr_study"
    if(is.null(robust_type)) robust_type <- "CR2"
    adapter <- list(data=data,weight_matrix=W,design_matrix=X,residuals=object$residuals)
    robust <- mars_summary_robust(adapter,robust_type,cluster,test,level)
    V <- robust$vcov; df <- robust$df; covariance <- robust$type; test <- robust$inference
  }
  beta <- stats::setNames(object$coefficients$estimate,colnames(X))
  tab <- mars_inference_table(beta,V,df,level)
  object$coefficients <- data.frame(term=tab$attribute,estimate=tab$estimate,std_error=tab$SE,
    statistic=tab$statistic,df=tab$df,p_value=tab$p_value,ci_lower=tab$lower,ci_upper=tab$upper)
  object$summary_inference <- list(inference=inference,covariance=covariance,test=test,level=level,
    vcov=V,approximation=if(inference=="model" && test=="Satterthwaite") "Expected-information delta-method Satterthwaite" else NULL)
  object
}
