resolve_robust_args <- function(robust_args = list()) {
  defaults <- list(
    type = "CR2",
    inference = "Satterthwaite",
    joint_test = "HTZ",
    target = "model",
    level = 0.95,
    fallback = "CR1S",
    tol = 1e-8
  )
  if(is.null(robust_args)) robust_args <- list()
  if(!is.list(robust_args) || is.null(names(robust_args)) && length(robust_args) > 0L) {
    stop("robust_args must be a named list.")
  }
  unknown <- setdiff(names(robust_args), names(defaults))
  if(length(unknown) > 0L) {
    stop("Unknown robust_args: ", paste(unknown, collapse = ", "))
  }
  out <- utils::modifyList(defaults, robust_args)
  out$type <- toupper(as.character(out$type)[1])
  if(!out$type %in% c("CR0", "CR1", "CR1P", "CR1S", "CR2", "CR3")) {
    stop("robust_args$type must be one of CR0, CR1, CR1p, CR1S, CR2, or CR3.")
  }
  inference_map <- c(
    "z" = "z", "normal" = "z",
    "naive-t" = "naive-t", "naive_t" = "naive-t",
    "naive-tp" = "naive-tp", "naive_tp" = "naive-tp",
    "satterthwaite" = "Satterthwaite"
  )
  inf_key <- tolower(as.character(out$inference)[1])
  if(!inf_key %in% names(inference_map)) {
    stop("robust_args$inference must be z, naive-t, naive-tp, or Satterthwaite.")
  }
  out$inference <- unname(inference_map[inf_key])
  out$joint_test <- toupper(as.character(out$joint_test)[1])
  if(!out$joint_test %in% c("HTZ", "NAIVE-F", "CHI-SQUARE")) {
    stop("robust_args$joint_test must be HTZ, Naive-F, or chi-square.")
  }
  if(!identical(out$target, "model")) {
    stop("Only robust_args$target = 'model' is currently supported for MARS GLS fits.")
  }
  if(!is.numeric(out$level) || length(out$level) != 1L || !is.finite(out$level) ||
     out$level <= 0 || out$level >= 1) {
    stop("robust_args$level must be a number in (0, 1).")
  }
  out$fallback <- toupper(as.character(out$fallback)[1])
  if(!out$fallback %in% c("ERROR", "CR0", "CR1", "CR1P", "CR1S")) {
    stop("robust_args$fallback must be error, CR0, CR1, CR1p, or CR1S.")
  }
  if(out$fallback == "ERROR") out$fallback <- "error"
  if(!is.numeric(out$tol) || length(out$tol) != 1L || !is.finite(out$tol) || out$tol <= 0) {
    stop("robust_args$tol must be a positive number.")
  }
  out
}

robust_symmetric_power <- function(A, exponent, tol = 1e-8) {
  A <- (as.matrix(A) + t(as.matrix(A))) / 2
  ee <- eigen(A, symmetric = TRUE)
  cutoff <- tol * max(1, max(abs(ee$values)))
  if(any(ee$values <= cutoff)) {
    stop("a cluster leverage adjustment matrix is singular or non-positive definite")
  }
  ee$vectors %*% (t(ee$vectors) * (ee$values^exponent))
}

robust_contrast_influence <- function(internals, contrast) {
  contrast <- as.matrix(contrast)
  if(ncol(contrast) != ncol(internals$bread)) {
    stop("Contrast matrix is not conformable with the coefficient covariance.")
  }
  lapply(seq_along(internals$cluster_index), function(ii) {
    idx <- internals$cluster_index[[ii]]
    contrast %*% internals$bread %*%
      t(internals$X_white[idx, , drop = FALSE]) %*%
      internals$adjustments[[ii]] %*%
      internals$residual_maker[idx, , drop = FALSE]
  })
}

robust_df_for_contrasts <- function(internals, contrast, method,
                                    n_clusters, n_coefficients) {
  contrast <- as.matrix(contrast)
  q <- nrow(contrast)
  if(method == "z") return(rep(Inf, q))
  if(method == "naive-t") return(rep(n_clusters - 1, q))
  if(method == "naive-tp") return(rep(n_clusters - n_coefficients, q))

  influence <- robust_contrast_influence(internals, contrast)
  vapply(seq_len(q), function(jj) {
    P <- do.call(cbind, lapply(influence, function(D) as.numeric(D[jj, ])))
    gram <- crossprod(P)
    numerator <- sum(diag(gram))^2
    denominator <- sum(gram^2)
    if(!is.finite(denominator) || denominator <= 0) NA_real_ else numerator / denominator
  }, numeric(1))
}

mars_fixed_coefficients <- function(object) {
  beta <- object[["beta_r"]]
  if(is.null(beta)) beta <- object[["beta_fe"]]
  if(is.null(beta) && !is.null(object[["est_values"]])) beta <- object[["est_values"]][["mu"]]
  beta <- as.numeric(beta)
  nm <- colnames(object[["design_matrix"]])
  if(length(nm) != length(beta)) nm <- paste0("beta_", seq_along(beta))
  stats::setNames(beta, nm)
}

#' Extract MARS coefficient estimates
#'
#' @param object A fitted `mars` object.
#' @param ... Unused.
#' @export
coef.mars <- function(object, ...) {
  mars_fixed_coefficients(object)
}

#' Extract a model-based or cluster-robust covariance matrix
#'
#' @param object A fitted `mars` object.
#' @param type Either `"model"` or `"robust"`.
#' @param robust_type Optional stored robust variant: `"selected"`, `"CR0"`,
#'   `"CR1"`, or `"CR1S"`.
#' @param vcov_method Optional model covariance override: `"gls"` or `"observed"`.
#'   Defaults to the choice retained by the fit. Cannot be combined with robust type.
#' @param ... Unused.
#' @references
#' Hedges, L. V., Tipton, E., and Johnson, M. C. (2010). Robust variance
#' estimation in meta-regression with dependent effect size estimates.
#' *Research Synthesis Methods*, 1(1), 39--65. \doi{10.1002/jrsm.5}.
#' @export
vcov.mars <- function(object, type = c("model", "robust"),
                      robust_type = c("selected", "CR0", "CR1", "CR1S"),
                      vcov_method = NULL, ...) {
  type <- match.arg(type)
  if(type == "model") return(as.matrix(mars_select_vcov(object, vcov_method)[["varcov_beta"]]))
  if(!is.null(vcov_method)) stop("vcov_method selects model-based covariance; do not combine it with type=robust.")
  robust <- object[["robust"]]
  if(is.null(robust)) stop("This MARS fit does not contain a robust covariance matrix.")
  robust_type <- match.arg(robust_type)
  field <- switch(robust_type, selected = "vcov", CR0 = "vb_0", CR1 = "vb_1", CR1S = "vb_2")
  as.matrix(robust[[field]])
}

mars_robust_coefficient_table <- function(object, level = NULL) {
  robust <- object[["robust"]]
  if(is.null(robust)) stop("This MARS fit does not contain robust inference information.")
  beta <- mars_fixed_coefficients(object)
  V <- as.matrix(robust[["vcov"]])
  se <- sqrt(pmax(diag(V), 0))
  df <- as.numeric(robust[["df"]])
  if(length(df) != length(beta)) df <- rep(NA_real_, length(beta))
  statistic <- beta / se
  p_value <- ifelse(is.infinite(df),
                    2 * stats::pnorm(abs(statistic), lower.tail = FALSE),
                    2 * stats::pt(abs(statistic), df = df, lower.tail = FALSE))
  if(is.null(level)) level <- robust[["level"]]
  alpha <- 1 - level
  critical <- ifelse(is.infinite(df), stats::qnorm(1 - alpha / 2),
                     stats::qt(1 - alpha / 2, df = df))
  data.frame(
    attribute = names(beta), estimate = as.numeric(beta), SE = se,
    statistic = as.numeric(statistic), df = df, p_value = p_value,
    lower = as.numeric(beta) - critical * se,
    upper = as.numeric(beta) + critical * se,
    vcov_type = robust[["type"]], inference = robust[["inference"]],
    stringsAsFactors = FALSE
  )
}

#' Confidence intervals for MARS coefficients
#'
#' @param object A fitted `mars` object.
#' @param parm Coefficients to include. The default includes all coefficients.
#' @param level Confidence level.
#' @param type Either `"model"` or `"robust"`.
#' @param method `"wald"` (default) uses the selected coefficient covariance;
#'   `"profile"` computes ML profile-likelihood intervals for coefficients,
#'   re-estimating nuisance parameters at every grid point. REML coefficient
#'   profiles are unsupported, as are location-scale and fixed-heterogeneity
#'   profiles. Boundary and unbracketed intervals are flagged.
#' @param vcov_method Optional `"gls"` or `"observed"` override for model Wald
#'   intervals. Profile intervals use the likelihood and do not accept this option.
#' @inheritParams summary.mars
#' @param ... For profile intervals, arguments to [profile_likelihood()], such
#'   as `n_points`, `span`, `grid` and `control`.
#' @export
confint.mars <- function(object, parm, level = 0.95,
                         type = c("model", "robust"), method = c("wald", "profile"),
                         vcov_method = NULL, inference = NULL, test = NULL,
                         robust_type = NULL, hksj_adjust = NULL, cluster = NULL, ...) {
  supplied_type <- !missing(type)
  type <- match.arg(type)
  method <- match.arg(method)
  if(length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between zero and one.")
  beta <- mars_fixed_coefficients(object)
  explicit_inference <- !is.null(inference) || !is.null(test) || !is.null(robust_type) ||
    !is.null(hksj_adjust) || !is.null(cluster)
  if(explicit_inference) {
    if(method=="profile") stop("Profile intervals cannot be combined with coefficient inference overrides.")
    if(length(list(...))) stop("Unused coefficient inference arguments.")
    if(is.null(inference)) inference <- if(!is.null(robust_type) || !is.null(cluster)) "robust" else type
    if(supplied_type && type!=inference) stop("type and inference specify conflicting covariance frameworks.")
    info <- mars_coefficient_inference(object,inference,test,robust_type,hksj_adjust,cluster,level,vcov_method)
    out <- as.matrix(info$table[,c("lower","upper")])
    rownames(out) <- info$table$attribute
    colnames(out) <- paste0(format(100*c((1-level)/2,(1+level)/2),trim=TRUE),"%")
    if(!missing(parm)) out <- out[parm,,drop=FALSE]
    return(out)
  }
  if(method == "profile") {
    if(type != "model" || !is.null(vcov_method))
      stop("Profile intervals use the fitted likelihood; do not specify robust type or vcov_method.")
    selected <- if(missing(parm)) seq_along(beta) else {
      if(is.character(parm)) match(parm, names(beta)) else parm
    }
    if(anyNA(selected) || !length(selected) || any(selected < 1 | selected > length(beta)))
      stop("parm must select fitted coefficients.")
    pr <- profile_likelihood(object, parameters = selected, level = level, ...)
    out <- as.matrix(pr$summary[,c("ci_lower", "ci_upper"),drop=FALSE])
    rownames(out) <- names(beta)[selected]
    colnames(out) <- paste0(format(100*c((1-level)/2,1-(1-level)/2),trim=TRUE), "%")
    return(out)
  }
  if(type == "robust") {
    if(!is.null(vcov_method)) stop("vcov_method cannot be combined with robust intervals.")
    tab <- mars_robust_coefficient_table(object, level = level)
    out <- as.matrix(tab[, c("lower", "upper"), drop = FALSE])
    rownames(out) <- tab$attribute
  } else {
    V <- vcov.mars(object, type = "model", vcov_method = vcov_method)
    se <- sqrt(pmax(diag(V), 0))
    crit <- stats::qnorm((1 + level) / 2)
    out <- cbind(as.numeric(beta) - crit * se, as.numeric(beta) + crit * se)
    rownames(out) <- names(beta)
  }
  colnames(out) <- paste0(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2), trim = TRUE), "%")
  if(!missing(parm)) out <- out[parm, , drop = FALSE]
  out
}

robust_htz_moments <- function(internals, constraints) {
  D <- robust_contrast_influence(internals, constraints)
  q <- nrow(constraints)
  N <- ncol(D[[1]])
  P <- array(0, dim = c(q, q, N, N))
  for(g in seq_along(D)) {
    for(s in seq_len(q)) for(t in seq_len(q)) {
      raw <- tcrossprod(D[[g]][s, ], D[[g]][t, ])
      P[s, t, , ] <- P[s, t, , ] + (raw + t(raw)) / 2
    }
  }
  Omega <- matrix(0, q, q)
  for(s in seq_len(q)) for(t in seq_len(q)) Omega[s, t] <- sum(diag(P[s, t, , ]))
  Omega_nsqrt <- robust_symmetric_power(Omega, -0.5)
  B <- array(0, dim = dim(P))
  for(j in seq_len(q)) for(k in seq_len(q)) {
    acc <- matrix(0, N, N)
    for(s in seq_len(q)) for(t in seq_len(q)) {
      acc <- acc + Omega_nsqrt[j, s] * P[s, t, , ] * Omega_nsqrt[t, k]
    }
    B[j, k, , ] <- acc
  }
  var_mat <- matrix(0, q, q)
  for(s in seq_len(q)) for(t in seq_len(q)) {
    var_mat[s, t] <- sum(B[s, t, , ] * B[t, s, , ]) +
      sum(B[s, s, , ] * B[t, t, , ])
  }
  q * (q + 1) / sum(var_mat)
}

#' Cluster-robust Wald test for MARS coefficients
#'
#' @param object A fitted `mars` object containing robust inference information.
#' @param constraints A constraint matrix, coefficient names, or coefficient indices.
#' @param null Numeric null values.
#' @param test One of `"HTZ"`, `"Naive-F"`, or `"chi-square"`.
#' @examples
#' fit <- mars(school, studyID = "study", formula = effect ~ year,
#'             variance = "var", varcov_type = "univariate", structure = "univariate",
#'             estimation_method = "MLE", robustID = "district")
#' robust_wald(fit, constraints = 2)
#' @export
robust_wald <- function(object, constraints, null = 0,
                        test = c("HTZ", "Naive-F", "chi-square")) {
  robust <- object[["robust"]]
  if(is.null(robust)) stop("This MARS fit does not contain robust inference information.")
  beta <- mars_fixed_coefficients(object)
  p <- length(beta)
  if(is.character(constraints)) constraints <- diag(p)[match(constraints, names(beta)), , drop = FALSE]
  if(is.numeric(constraints) && is.null(dim(constraints))) constraints <- diag(p)[constraints, , drop = FALSE]
  constraints <- as.matrix(constraints)
  if(ncol(constraints) != p) stop("constraints must have one column per fitted coefficient.")
  q <- nrow(constraints)
  if(length(null) == 1L) null <- rep(null, q)
  if(length(null) != q) stop("null must have one value per constraint.")
  Vc <- constraints %*% as.matrix(robust[["vcov"]]) %*% t(constraints)
  inv <- tryCatch(solve(Vc), error = function(e) NULL)
  if(is.null(inv)) stop("The robust covariance of the constraints is singular.")
  diff <- as.numeric(constraints %*% beta) - null
  Q <- as.numeric(crossprod(diff, inv %*% diff))
  test <- match.arg(test)
  if(test == "chi-square") {
    return(data.frame(test = test, statistic = Q, df_num = q, df_denom = Inf,
                      p_value = stats::pchisq(Q, q, lower.tail = FALSE)))
  }
  if(test == "Naive-F") {
    df2 <- robust$n_clusters - 1
    return(data.frame(test = test, statistic = Q / q, df_num = q, df_denom = df2,
                      p_value = stats::pf(Q / q, q, df2, lower.tail = FALSE)))
  }
  nu <- tryCatch(robust_htz_moments(robust$internals, constraints), error = function(e) NA_real_)
  df2 <- nu - q + 1
  delta <- pmax((nu - q + 1) / nu, 0)
  Fstat <- delta * Q / q
  data.frame(test = "HTZ", statistic = Fstat, df_num = q, df_denom = df2,
             p_value = if(is.finite(df2) && df2 > 0) stats::pf(Fstat, q, df2, lower.tail = FALSE) else NA_real_)
}
