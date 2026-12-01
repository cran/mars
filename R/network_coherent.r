#' One-stage coherent network meta-analysis
#'
#' Fits a Gaussian contrast likelihood with separate sampling and heterogeneity
#' covariance. Effects are treatment_2 minus treatment_1. Studies are independent.
#' The default is common-effect GLS; common heterogeneity induces equal pairwise
#' heterogeneity variances and coherent multi-arm random effects.
#'
#' @param data Contrast data, one row per observation.
#' @param study_id,treatment_1,treatment_2,effect,variance Column names for study,
#'   treatments, effect (treatment_2 minus treatment_1), and sampling variance.
#' @param reference Network reference treatment; defaults to first sorted label.
#'   It need not occur in every study. Supplied basic-effect covariance must use
#'   this reference's coordinates. Printed models and summaries show treatment
#'   minus reference contrasts by default. Use `comparisons="all"` in `print()`
#'   or `summary()` to display every pair; all contrasts remain in `$effects`.
#' @param moderators Numeric covariate column names; effects are treatment interactions.
#' @param estimation_method ML or REML; MLE is accepted as ML.
#' @param inference Model covariance or study-cluster CR1.
#' @param ci_level Confidence level.
#' @param assume_independent Explicitly assume independent sampling errors for
#'   multiple observations within a study when covariance is unavailable.
#'   FALSE requires sampling covariance for such studies.
#' @param heterogeneity One of `none`, `common`, or `unstructured`.
#' @param outcome,time Optional columns defining outcome and time strata.
#' @param treatment_effects One of `common`, `by_outcome`, `by_time`,
#'   `by_outcome_time`. Each stratum has its own treatment network.
#' @param random_levels Optional grouping columns for additional signed treatment
#'   random effects within studies. Crossed groups are allowed. Each group adds
#'   one common contrast variance; IDs are interpreted within study.
#' @param inference `model` or study-cluster sandwich `CR1`. CR1 uses a K/(K-1)
#'   adjustment and t reference with K-1 degrees of freedom; it is not CR2.
#' @param diagnostics Compute design-by-treatment Wald incoherence tests with
#'   heterogeneity refitted by REML under the augmented model.
#' @param sampling_covariance Named full matrix or named study blocks. With NULL,
#'   sampling errors are independent. Covariance dimension names are observation IDs.
#' @param observation_id Column of unique observation IDs. Defaults to row numbers.
#' @param covariance_repair `error` or `roundoff`; the latter clips only tiny
#'   negative eigenvalues. Singular matrices are rejected without a supplied
#'   independent contrast basis.
#' @param tau2 Fixed nonnegative variance(s), or a named basic-effect covariance
#'   matrix in the requested reference/stratum coordinates. NULL estimates variance.
#' @param control List with `maxit` and `boundary_tol` for optimization diagnostics.
#' @details
#' Printed results include network counts, model settings and sampling-only
#' Q/I-squared summaries. See [network_model_summary] for count definitions,
#' diagnostic interpretation and reference/all-pair display selection.
#'
#' \strong{Computational safeguards.} Observation IDs must be unique and match
#' covariance dimension names. The supplied covariance diagonal must agree with
#' the variance column; variances must be finite and positive. Covariance is checked
#' for symmetry, positive semidefiniteness and absence of cross-study dependence.
#' The likelihood also rejects singular or numerically near-singular sampling
#' covariance: redundant contrasts require a justified independent basis, not
#' artificial diagonal noise. `covariance_repair="roundoff"` clips only tiny
#' negative eigenvalues; it does not permit materially invalid or singular input.
#'
#' The treatment/moderator design must have full column rank. A failure can indicate
#' disconnected treatments or nonestimable mean strata/interactions. Before estimating
#' heterogeneity, the covariance-kernel derivatives must be linearly independent,
#' and residual observations must remain after estimating the means. These checks
#' establish numerical/structural estimability, not precision of covariance estimates.
#'
#' Inspect `convergence$code`, `convergence$message`, and `convergence$boundary`.
#' Boundary flags mean a variance or covariance eigenvalue is near zero; this may
#' be a supported zero-variance solution or weak information, rather than an error.
#' Optimization success and valid input covariance do not establish transitivity,
#' coherence of evidence, or correct scientific dependence assumptions. Use
#' [network_transitivity()], [network_incoherence()], [network_nodesplit()], and
#' [network_covariance_sensitivity()] for the complementary assessments.
#' @return An `nma_coherent` object also inheriting from `nma_mars`, with aligned
#'   sampling covariance, fitted covariance, coefficients, contrasts, and diagnostics.
#'   `$design_incoherence` contains cached design-by-treatment tests when requested.
#'   `$incoherence` retains the same design-test list for compatibility; use
#'   [network_incoherence()] explicitly for independent direct/indirect splits.
#' @param adjust `none`, `holm`, or `bonferroni` for all unique treatment
#'   pairs across reported outcome/time strata. Intervals remain pointwise.
#' @references
#' Lu, G., and Ades, A. E. (2004). Combination of direct and indirect evidence
#' in mixed treatment comparisons. *Statistics in Medicine*, 23(20), 3105--3124.
#' \doi{10.1002/sim.1875}.
#'
#' Higgins, J. P. T., Jackson, D., Barrett, J. K., Lu, G., Ades,
#'   A. E., and White, I. R. (2012). Consistency and inconsistency in network
#'   meta-analysis: concepts and models for multi-arm studies. Research Synthesis
#'   Methods, 3, 98--110. \doi{10.1002/jrsm.1044}.
#'
#'   White, I. R., Barrett, J. K., Jackson, D., and Higgins, J. P. T. (2012).
#'   Consistency and inconsistency in network meta-analysis: model estimation
#'   using multivariate meta-regression. Research Synthesis Methods, 3, 111--125.
#'   \doi{10.1002/jrsm.1045}.
#'
#' White, I. R. (2015). Network meta-analysis.
#' *The Stata Journal*, 15(4), 951--985. \doi{10.1177/1536867X1501500403}.
#'
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#' fit <- network_meta_coherent(dat, "study", "a", "b", "yi", "vi")
#' coef(fit)
#' @export
network_meta_coherent <- function(data, study_id, treatment_1, treatment_2,
                                    effect, variance, reference = NULL,
                                    heterogeneity = c("none", "common", "unstructured"),
                                    sampling_covariance = NULL, observation_id = NULL,
                                    covariance_repair = c("error", "roundoff"),
                                    outcome = NULL, time = NULL,
                                    treatment_effects = c("common", "by_outcome", "by_time", "by_outcome_time"),
                                    moderators = NULL, random_levels = NULL,
                                    tau2 = NULL, estimation_method = "REML",
                                    inference = c("model", "CR1"), diagnostics = TRUE,
                                    ci_level = .95, control = list(), assume_independent = FALSE,
                                    adjust = c("none", "holm", "bonferroni")) {
  adjust <- match.arg(adjust)
  call <- match.call()
  if(!is.list(control)) stop("control must be a list.")
  heterogeneity <- match.arg(heterogeneity)
  treatment_effects <- match.arg(treatment_effects)
  covariance_repair <- match.arg(covariance_repair)
  inference <- match.arg(inference)
  if(identical(estimation_method, "MLE")) estimation_method <- "ML"
  estimation_method <- match.arg(estimation_method, c("ML", "REML"))
  if(length(ci_level) != 1L || !is.finite(ci_level) || ci_level <= 0 || ci_level >= 1)
    stop("ci_level must be between zero and one.")
  if(!is.null(moderators) && (!is.character(moderators) || any(!nzchar(moderators))))
    stop("moderators must be a character vector of numeric column names.")
  required <- unique(c(study_id, treatment_1, treatment_2, effect, variance,
                       outcome, time, moderators, random_levels))
  if(!is.data.frame(data) || any(!required %in% names(data))) stop("Missing requested data columns.")
  if(any(!stats::complete.cases(data[,required,drop=FALSE])))
    stop("Missing values in requested columns; subset data and covariance together explicitly.")
  if(!is.logical(assume_independent) || length(assume_independent)!=1L || is.na(assume_independent))
    stop("assume_independent must be TRUE or FALSE.")
  if(is.null(sampling_covariance) && anyDuplicated(data[[study_id]]) && !assume_independent)
    stop("Multiple contrasts within study require sampling_covariance or explicit assume_independent=TRUE.")
  ids <- nma_observation_ids(data, observation_id)
  dat <- data.frame(study_id = as.character(data[[study_id]]),
                    treatment_1 = as.character(data[[treatment_1]]),
                    treatment_2 = as.character(data[[treatment_2]]),
                    effect = data[[effect]], variance = data[[variance]],
                    .observation_id = ids, stringsAsFactors = FALSE)
  if(!is.numeric(dat$effect) || any(!is.finite(dat$effect)) ||
     any(dat$treatment_1 == dat$treatment_2) ||
     any(!nzchar(dat$treatment_1)) || any(!nzchar(dat$treatment_2)))
    stop("Effects must be finite numeric contrasts between distinct named treatments.")
  treatments <- sort(unique(c(dat$treatment_1, dat$treatment_2)))
  if(is.null(reference)) reference <- treatments[1L]
  if(length(reference) != 1L || !reference %in% treatments) stop("Unknown reference treatment.")
  if(treatment_effects %in% c("by_outcome", "by_outcome_time") && is.null(outcome)) stop("outcome is required.")
  if(treatment_effects %in% c("by_time", "by_outcome_time") && is.null(time)) stop("time is required.")
  stratum_cols <- switch(treatment_effects, common = character(), by_outcome = outcome,
                         by_time = time, by_outcome_time = c(outcome, time))
  # Store the actual key table rather than relying on separator parsing.
  keys <- if(length(stratum_cols)) unique(data[,stratum_cols,drop=FALSE]) else data.frame(.overall="overall")
  if(length(stratum_cols)) keys <- keys[do.call(order,lapply(keys,as.character)),,drop=FALSE]
  rownames(keys) <- NULL
  basic <- setdiff(treatments, reference)
  spec <- list(treatments=treatments, reference=reference, basic=basic,
               stratum_cols=stratum_cols, keys=keys, moderators=moderators)
  des <- nma_coherent_design(data, treatment_1, treatment_2, spec)
  X <- des$X; Z <- des$Z
  nma_require_estimable(X)
  S <- nma_input_covariance(data, ids, study_id, variance, sampling_covariance, covariance_repair)
  if(min(eigen(S, symmetric=TRUE, only.values=TRUE)$values) <= 1e-12 * max(diag(S)))
    stop("Singular sampling covariance: supply an independently constructed contrast basis.")
  blocks <- split(seq_len(nrow(dat)), dat$study_id)
  q <- ncol(Z)
  # Independent treatment-level deviations with variance tau2/2 induce common
  # pairwise contrast variance tau2, irrespective of the network reference.
  base_omega <- kronecker(diag(nrow(keys)), (diag(length(basic)) + 1)/2)
  dimnames(base_omega) <- list(colnames(Z), colnames(Z))
  kernels <- list(study = lapply(blocks, function(ii) Z[ii,,drop=FALSE] %*% base_omega %*% t(Z[ii,,drop=FALSE])))
  for(nm in random_levels) {
    kernels[[nm]] <- lapply(blocks, function(ii) {
      groups <- as.character(data[[nm]][ii])
      (Z[ii,,drop=FALSE] %*% base_omega %*% t(Z[ii,,drop=FALSE])) * outer(groups, groups, `==`)
    })
  }
  if(anyDuplicated(c("study", random_levels))) stop("random_levels must be unique and not named 'study'.")
  if(heterogeneity == "none" && length(random_levels)) stop("random_levels require heterogeneity='common'.")
  if(heterogeneity == "unstructured" && length(random_levels)) stop("Unstructured heterogeneity cannot be combined with random_levels.")
  fit <- nma_coherent_estimate(dat$effect, X, S, blocks, Z, kernels,
                                  heterogeneity, tau2, estimation_method, control)
  model_vcov <- fit$vcov
  df <- Inf
  if(inference == "CR1") {
    K <- length(blocks)
    if(K <= ncol(X)) stop("CR1 requires more independent studies than fixed coefficients.")
    scores <- lapply(blocks, function(ii) crossprod(X[ii,,drop=FALSE],
                                 fit$W[ii,ii,drop=FALSE] %*% fit$residuals[ii]))
    meat <- Reduce(`+`, lapply(scores, tcrossprod))
    fit$vcov <- model_vcov %*% meat %*% model_vcov * K/(K-1)
    df <- K-1
  }
  fit$model_vcov <- model_vcov
  fit$data <- dat; fit$design_matrix <- X; fit$beta_r <- fit$beta
  fit$varcov_beta <- fit$vcov; fit$weight_matrix <- fit$W
  fit$sampling_covariance <- S; fit$structure <- "network_consistent"
  fit$estimator <- estimation_method
  fit$est_values <- list(hessian_beta=sqrt(pmax(diag(fit$vcov),0)))
  coefficients <- data.frame(term=colnames(X), estimate=as.numeric(fit$beta),
                 std_error=sqrt(pmax(diag(fit$vcov),0)), df=df,
                 se_source=if(inference == "CR1") "cluster_robust_CR1" else "model_based")
  coefficients$z_value <- coefficients$estimate / coefficients$std_error
  coefficients$p_value <- 2*stats::pt(abs(coefficients$z_value), df=df, lower.tail=FALSE)
  out <- list(model_type="coherent", heterogeneity=heterogeneity, reference=reference,
              treatments=treatments, fit=fit, fit_coefficients=coefficients,
              spec=spec, random_levels=random_levels, inference=inference, df=df,
              fixed_tau2=tau2, control=control,
              moderators=moderators, ci_level=ci_level, call=call,
              sampling_assumption=if(is.null(sampling_covariance)) "independent" else "supplied covariance",
              covariance_adjustment=attr(S,"adjustment"),
              heterogeneity_summary=list(tau2=data.frame(component=names(fit$variances), tau2=fit$variances),
                covariance=fit$Omega,boundary=fit$boundary),
              fit_stats=data.frame(logLik=fit$logLik, method=estimation_method))
  out$coefficient_map <- nma_coefficient_map(spec, colnames(X), outcome, time)
  out$convergence <- list(code=fit$convergence,message=fit$message,boundary=fit$boundary)
  out$covariance_spec <- list(sampling=out$sampling_assumption, heterogeneity=heterogeneity,
    grouping=c("study",random_levels),coordinates=colnames(Z))
  out$grouping_labels <- stats::setNames(c("study",random_levels),c("study",random_levels))
  out$mean_spec <- spec
  out$inference_note <- "Coefficient and prediction intervals condition on fitted heterogeneity."
  out$refit_args <- list(data=data,study_id=study_id,treatment_1=treatment_1,treatment_2=treatment_2,
      effect=effect,variance=variance,reference=reference,heterogeneity=heterogeneity,
      sampling_covariance=S,observation_id=observation_id,covariance_repair=covariance_repair,
      outcome=outcome,time=time,treatment_effects=treatment_effects,moderators=moderators,
      random_levels=random_levels,tau2=tau2,estimation_method=estimation_method,
      inference=inference,diagnostics=diagnostics,ci_level=ci_level,control=control,assume_independent=assume_independent,adjust=adjust)
  class(out) <- c("nma_coherent", "nma_mars")
  pairs <- t(utils::combn(treatments,2))
  nd <- do.call(rbind, lapply(seq_len(nrow(keys)), function(j) {
    d <- data.frame(treatment_1=pairs[,1], treatment_2=pairs[,2])
    for(nm in stratum_cols) d[[nm]] <- keys[[nm]][j]
    for(nm in moderators) d[[nm]] <- 0
    d
  }))
  pred <- stats::predict(out, nd, se.fit=TRUE, interval="confidence", level=ci_level)
  out$effects <- pred
  names(out$effects)[match(c("estimate","se","lower","upper"),names(out$effects))] <-
    c("total","total_se","total_ci_lower","total_ci_upper")
  out$effects$total_df <- df
  if(nrow(keys) == 1L) {
    base_idx <- seq_along(basic)
    out$basic_effects <- stats::setNames(c(0,fit$beta[base_idx]),c(reference,basic))
    out$basic_effects_covariance <- fit$vcov[base_idx,base_idx,drop=FALSE]
    packed <- nma_pack_total_effects(out$basic_effects, out$basic_effects_covariance,
                                    treatments,reference, nma_safe_inverse(out$basic_effects_covariance))
    out$league_table <- packed$league_table; out$league_table_se <- packed$league_se_table
    out$ranking <- nma_treatment_ranking(treatments,reference,out$basic_effects,out$basic_effects_covariance)
  }
  out$league_tables <- lapply(seq_len(nrow(keys)),function(j) {
    ii <- ((j-1)*length(basic)+1):(j*length(basic))
    be <- stats::setNames(c(0,fit$beta[ii]),c(reference,basic))
    tab <- nma_pack_total_effects(be,fit$vcov[ii,ii,drop=FALSE],treatments,reference)
    critical <- stats::qt((1+ci_level)/2,df=df)
    list(league_table=tab$league_table,league_table_se=tab$league_se_table,
         league_table_ci_lower=tab$league_table-critical*tab$league_se_table,
         league_table_ci_upper=tab$league_table+critical*tab$league_se_table)
  })
  names(out$league_tables) <- if(length(stratum_cols)) apply(keys,1,paste,collapse=" / ") else "overall"
  if(nrow(keys)==1L) for(nm in names(out$league_tables[[1]])) out[[nm]] <- out$league_tables[[1]][[nm]]
  evidence <- nma_coherent_evidence(out)
  out$effects <- evidence$effects
  out$contribution_matrix <- evidence$contributions
  out$contribution_method <- "Study shares of model-based contrast variance, conditional on fitted covariance"
  out$indirect_se_note <- "Conditional GLS direct/indirect estimates retain their cross-covariance; heterogeneity is held fixed."
  critical <- stats::qnorm((1+ci_level)/2)
  for(type in c("direct","indirect")) {
    out$effects[[paste0(type,"_ci_lower")]] <- out$effects[[type]]-critical*out$effects[[paste0(type,"_se")]]
    out$effects[[paste0(type,"_ci_upper")]] <- out$effects[[type]]+critical*out$effects[[paste0(type,"_se")]]
  }
  out <- nma_adjust_treatment_tests(out, adjust)
  out$design_incoherence <- if(isTRUE(diagnostics)) network_design_incoherence(out) else NULL
  # Compatibility field: this remains the cached design test, not node-splitting.
  out$incoherence <- out$design_incoherence
  out
}

nma_coherent_design <- function(data, treatment_1, treatment_2, spec) {
  if(any(!c(treatment_1,treatment_2,spec$stratum_cols,spec$moderators) %in% names(data)))
    stop("Prediction data must include treatments, strata, and moderators.")
  a <- as.character(data[[treatment_1]]); b <- as.character(data[[treatment_2]])
  if(anyNA(a) || anyNA(b) || any(!c(a,b) %in% spec$treatments)) stop("Unknown or missing treatment.")
  B <- nma_design_matrix(data.frame(treatment_1=a,treatment_2=b), spec$basic)
  membership <- matrix(TRUE,nrow(data),nrow(spec$keys))
  for(j in seq_len(nrow(spec$keys))) for(nm in spec$stratum_cols)
    membership[,j] <- membership[,j] & as.character(data[[nm]]) == as.character(spec$keys[[nm]][j])
  if(anyNA(membership) || any(rowSums(membership) != 1)) stop("Unknown or missing outcome/time stratum.")
  Z <- do.call(cbind,lapply(seq_len(ncol(membership)),function(j) B * membership[,j]))
  colnames(Z) <- unlist(lapply(seq_len(ncol(membership)),function(j)
    paste0("d_",spec$basic,if(ncol(membership)>1) paste0("::stratum",j) else "")))
  X <- Z
  for(nm in spec$moderators) {
    v <- data[[nm]]
    if(!is.numeric(v) || any(!is.finite(v))) stop("Moderators must be finite numeric columns; encode factors explicitly.")
    XX <- Z*v; colnames(XX) <- paste0(colnames(Z),":",nm); X <- cbind(X,XX)
  }
  list(X=X,Z=Z)
}

# Column identities follow construction order, never parsed display labels.
nma_coefficient_map <- function(spec, columns, outcome, time) {
  base <- do.call(rbind, lapply(seq_len(nrow(spec$keys)), function(j) {
    data.frame(treatment_1 = spec$reference, treatment_2 = spec$basic,
      outcome = if(!is.null(outcome) && outcome %in% spec$stratum_cols)
        as.character(spec$keys[[outcome]][j]) else NA_character_,
      time = if(!is.null(time) && time %in% spec$stratum_cols)
        as.character(spec$keys[[time]][j]) else NA_character_)
  }))
  rows <- c(list(transform(base, role = "basic", moderator = NA_character_)),
    lapply(spec$moderators, function(nm) transform(base, role = "moderator", moderator = nm)))
  map <- do.call(rbind, rows)
  if(nrow(map) != length(columns)) stop("Network coefficient metadata do not match the fitted design.")
  map$column_index <- seq_along(columns)
  map$term <- columns
  rownames(map) <- NULL
  map
}

# Profiled Gaussian GLS; Cholesky solves avoid inverse(V) in coefficient fitting.
nma_profile_gls <- function(y, X, V, blocks, method) {
  p <- ncol(X); info <- matrix(0,p,p); rhs <- numeric(p); logdet <- 0
  W <- matrix(0,length(y),length(y))
  for(ii in blocks) {
    R <- chol(V[ii,ii,drop=FALSE]); Wi <- chol2inv(R)
    W[ii,ii] <- Wi
    info <- info + crossprod(X[ii,,drop=FALSE],Wi %*% X[ii,,drop=FALSE])
    rhs <- rhs + as.numeric(crossprod(X[ii,,drop=FALSE],Wi %*% y[ii]))
    logdet <- logdet + 2*sum(log(diag(R)))
  }
  Ri <- chol(info); vc <- chol2inv(Ri)
  beta <- as.numeric(vc %*% rhs); names(beta) <- colnames(X)
  residuals <- as.numeric(y-X %*% beta)
  Q <- as.numeric(crossprod(residuals,W %*% residuals))
  objective <- logdet + Q
  if(method == "REML") objective <- objective + 2*sum(log(diag(Ri)))
  list(beta=beta,vcov=vc,W=W,residuals=residuals,Q=Q,objective=objective,
       logLik=-.5*(objective+(length(y)-if(method=="REML") p else 0)*log(2*pi)))
}

nma_coherent_estimate <- function(y,X,S,blocks,Z,kernels,heterogeneity,tau2,method,control) {
  q <- ncol(Z); J <- length(kernels)
  fixed <- !is.null(tau2) || heterogeneity == "none"
  matrix_tau <- is.matrix(tau2)
  if(matrix_tau) {
    if(heterogeneity != "unstructured") stop("A supplied Omega requires heterogeneity='unstructured'.")
    if(!identical(dim(tau2),c(q,q)) || is.null(rownames(tau2)) || is.null(colnames(tau2)) ||
       !setequal(rownames(tau2),colnames(Z)) || !setequal(colnames(tau2),colnames(Z)))
      stop("Fixed Omega must have named basic-effect coordinates matching the design.")
    tau2 <- tau2[colnames(Z),colnames(Z),drop=FALSE]
    if(any(!is.finite(tau2)) || max(abs(tau2-t(tau2))) > 1e-10 ||
       min(eigen(tau2,symmetric=TRUE,only.values=TRUE)$values) < -1e-10)
      stop("Fixed Omega must be symmetric positive semidefinite.")
    if(J>1) stop("Fixed Omega cannot be combined with additional random_levels.")
  } else if(!is.null(tau2)) {
    if(!is.numeric(tau2) || length(tau2)!=J || any(!is.finite(tau2)) || any(tau2<0))
      stop("tau2 must supply one nonnegative variance per random level.")
    if(heterogeneity=="unstructured") stop("Use a named matrix for fixed unstructured heterogeneity.")
    if(!is.null(names(tau2))) {
      if(anyDuplicated(names(tau2)) || !setequal(names(tau2),names(kernels)))
        stop("Named tau2 must match grouping components.")
      tau2 <- tau2[names(kernels)]
    }
  }
  if(heterogeneity=="none" && !is.null(tau2) && any(tau2!=0)) stop("heterogeneity='none' requires zero heterogeneity.")
  lower_idx <- which(lower.tri(matrix(0,q,q),diag=TRUE),arr.ind=TRUE)
  unpack <- function(par) {
    if(matrix_tau) return(tau2)
    if(heterogeneity=="unstructured") {
      L <- matrix(0,q,q); L[lower_idx] <- par
      O <- tcrossprod(L); dimnames(O) <- list(colnames(Z),colnames(Z)); return(O)
    }
    NULL
  }
  build <- function(par) {
    V <- S; Omega <- unpack(par)
    for(j in seq_along(blocks)) {
      ii <- blocks[[j]]
      H <- if(!is.null(Omega)) Z[ii,,drop=FALSE] %*% Omega %*% t(Z[ii,,drop=FALSE]) else
        Reduce(`+`,lapply(seq_len(J),function(k) par[k]*kernels[[k]][[j]]))
      V[ii,ii] <- V[ii,ii] + H
    }
    V
  }
  if(!fixed) {
    # Covariance derivatives must identify distinct variance parameters across studies.
    derivatives <- if(heterogeneity=="unstructured") lapply(seq_len(nrow(lower_idx)),function(k) {
      E <- matrix(0,q,q); E[lower_idx[k,1],lower_idx[k,2]] <- 1; E <- E+t(E)
      unlist(lapply(blocks,function(ii) {
        H <- Z[ii,,drop=FALSE] %*% E %*% t(Z[ii,,drop=FALSE]); H[lower.tri(H,diag=TRUE)]
      }))
    }) else lapply(kernels,function(kk) unlist(lapply(kk,function(H) H[lower.tri(H,diag=TRUE)])))
    DD <- do.call(cbind,derivatives)
    if(qr(DD)$rank < ncol(DD)) stop("Heterogeneity covariance parameters are not identifiable in this network.")
    if(length(y) <= ncol(X)) stop("No residual information to estimate heterogeneity.")
  }
  objective <- function(par) tryCatch(nma_profile_gls(y,X,build(par),blocks,method)$objective,
                                       error=function(e) .Machine$double.xmax/100)
  convergence <- 0L; message <- "Fixed covariance"; gradient <- NULL
  if(fixed) {
    par <- if(matrix_tau) numeric() else if(is.null(tau2)) rep(0,J) else tau2
  } else {
    maxit <- if(is.null(control$maxit)) 1000 else control$maxit
    if(heterogeneity=="unstructured") {
      diagonal <- lower_idx[,1]==lower_idx[,2]
      start <- ifelse(diagonal,sqrt(mean(diag(S)))/2,0)
      lower <- ifelse(diagonal,0,-Inf)
    } else { start <- rep(mean(diag(S))/2,J); lower <- rep(0,J) }
    opt <- stats::optim(start,objective,method="L-BFGS-B",lower=lower,control=list(maxit=maxit,ndeps=rep(1e-6,length(start)),pgtol=1e-8))
    # A separate boundary start avoids excluding the exact common-effect solution.
    boundary <- stats::optim(start*0,objective,method="L-BFGS-B",lower=lower,control=list(maxit=maxit,ndeps=rep(1e-6,length(start)),pgtol=1e-8))
    if(boundary$value < opt$value) opt <- boundary
    if(heterogeneity == "common" && J == 1L) {
      upper <- max(stats::var(y),mean(diag(S)),1e-4)*4
      while(objective(upper) < objective(upper/2) && upper < 1e8) upper <- upper*2
      scalar <- stats::optimize(objective,c(0,upper),tol=1e-12)
      opt$par <- if(objective(0) <= scalar$objective) 0 else scalar$minimum
      opt$convergence <- 0L; opt$message <- "Bounded scalar optimization including zero"
    }
    par <- opt$par; convergence <- opt$convergence; message <- opt$message
    if(convergence != 0) warning("Network heterogeneity optimization did not converge.")
  }
  V <- build(par); fit <- nma_profile_gls(y,X,V,blocks,method)
  fit$V <- V; fit$blocks <- blocks; fit$Z <- Z; fit$kernels <- kernels
  fit$Omega <- unpack(par)
  fit$variances <- if(is.null(fit$Omega)) stats::setNames(par,names(kernels)) else numeric()
  fit$convergence <- convergence; fit$message <- message; fit$fixed_covariance <- fixed
  bt <- if(is.null(control$boundary_tol)) 1e-8 else control$boundary_tol
  fit$boundary <- if(is.null(fit$Omega)) par <= bt else eigen(fit$Omega,symmetric=TRUE,only.values=TRUE)$values <= bt
  fit
}

#' @rdname network_meta_coherent
#' @param object A fitted joint network model.
#' @param newdata Prediction treatment pairs, strata and covariates.
#' @param se.fit Return standard errors.
#' @param interval None, confidence, or prediction for a true treatment contrast.
#'   Prediction-interval data frames use the compact display documented in
#'   [network_prediction_intervals()]; `detailed=TRUE` at print time shows all fields.
#' @param level Prediction/confidence coverage.
#' @param new_levels Grouping levels contributing variance for new random units.
#'   Omitted levels are fixed at zero; this is not a conditional BLUP prediction.
#' @param ... Reserved prediction arguments.
#' @export
predict.nma_coherent <- function(object,newdata,se.fit=FALSE,
                                   interval=c("none","confidence","prediction"),level=.95,
                                   new_levels=c("study",object$random_levels),
                                   treatment_1="treatment_1",treatment_2="treatment_2",...) {
  interval <- match.arg(interval)
  if(length(level)!=1 || !is.finite(level) || level<=0 || level>=1) stop("Invalid interval level.")
  if(!is.null(object$grouping_labels)) {
    supplied <- match(new_levels,unname(object$grouping_labels))
    new_levels[!is.na(supplied)] <- names(object$grouping_labels)[supplied[!is.na(supplied)]]
  }
  if(any(!new_levels %in% c("study",object$random_levels)) || anyDuplicated(new_levels))
    stop("new_levels must select unique fitted grouping levels.")
  if(!is.null(object$moderator_design) && !all(object$moderator_design$generated %in% names(newdata))) {
    md <- object$moderator_design
    mf <- stats::model.frame(md$terms,newdata,na.action=stats::na.fail,xlev=md$xlevels)
    mm <- stats::model.matrix(md$terms,mf,contrasts.arg=md$contrasts)
    for(j in seq_along(md$generated)) newdata[[md$generated[j]]] <- mm[,md$columns[j]]
  }
  des <- nma_coherent_design(newdata,treatment_1,treatment_2,object$spec)
  X <- des$X; Z <- des$Z
  ans <- newdata
  ans$estimate <- as.numeric(X %*% object$fit$beta)
  ans$se <- if(se.fit || interval!="none") sqrt(pmax(rowSums((X %*% object$fit$vcov)*X),0)) else NA_real_
  ans$df <- object$df
  if(interval!="none") {
    v <- ans$se^2
    if(interval=="prediction") {
      Omega <- object$fit$Omega
      if(is.null(Omega)) {
        b <- length(object$spec$basic)
        Omega <- kronecker(diag(nrow(object$spec$keys)),(diag(b)+1)/2)*sum(object$fit$variances[new_levels])
      }
      if(!is.null(object$fit$Omega) && !"study" %in% new_levels) Omega <- Omega*0
      ans$prediction_target <- if(length(new_levels)) paste("New",paste(unname(object$grouping_labels[new_levels]),collapse=" / ")) else "Conditional mean (no new random units)"
      ans$tau2_prediction <- pmax(rowSums((Z %*% Omega)*Z),0)
      v <- v + ans$tau2_prediction
      ans$prediction_se <- sqrt(v)
    }
    critical <- stats::qt((1+level)/2,df=object$df)
    ans$lower <- ans$estimate-critical*sqrt(v); ans$upper <- ans$estimate+critical*sqrt(v)
  }
  if(interval=="prediction") ans <- nma_prediction_result(ans,level,
    identifiers=c(object$spec$stratum_cols,object$spec$moderators),
    contrast_cols=c(treatment_1,treatment_2))
  ans
}

#' Print and summarize joint network models
#'
#' Display treatment effects against the fitted reference by default, with an
#' explicit option for all pairwise comparisons.
#' @param x,object A fitted `nma_coherent` network model.
#' @param comparisons `reference` (default) displays each treatment minus the
#'   fitted reference, within every mean stratum. `all` displays all pairwise
#'   contrasts in the stored treatment_2-minus-treatment_1 direction.
#' @param digits Number of decimal places to display, an integer from 1 to
#'   22. Defaults to `getOption("digits")`. A summary remembers the requested
#'   precision; an explicit `print(..., digits=)` overrides it. This controls
#'   formatting only, not stored estimates or calculations. Counts and df remain
#'   integers and outcome/time identifiers remain unrounded. Trailing zeros
#'   are retained. Raw and adjusted p-values below 0.0001 display as `<0.0001`;
#'   other p-values use at least four decimal places (`max(4, digits)`). Full
#'   precision remains available in `$fit_coefficients` and `$effects`.
#' @param detailed Logical; show the complete coefficient table as well as the
#'   selected treatment contrasts. Defaults to `FALSE`: basic treatment
#'   coefficients are omitted, while moderator coefficients remain visible.
#'   A summary remembers this choice; explicit `print(..., detailed=)` overrides it.
#' @param ... Reserved additional print or summary arguments.
#' @details
#' Printed treatment comparisons have a `contrast` label of treatment_2 minus
#' treatment_1 (for example, `Metformin - Placebo`). Stored treatment identifiers
#' and estimates retain their original structure.
#' Reference display sets treatment_1 to the fitted reference and treatment_2 to
#' the other treatment. Estimates are negated and interval endpoints reversed
#' when the stored contrast has the opposite direction. Standard errors and
#' p-values are unchanged. Coefficients and variance summaries are displayed as
#' fitted. Moderator-zero evaluation and stratum definitions are unchanged.
#' Basic treatment coefficients reproduce the reference contrasts at moderator
#' zero. The default display therefore shows treatment results once, as contrasts.
#' For moderator models, additional interaction coefficients are displayed in a
#' separate table. `detailed=TRUE` restores all basic and moderator coefficients.
#' Treatment contrasts include `statistic = estimate / SE`; its reference
#' distribution (normal or t with the fitted df) is stated in the model settings.
#'
#' Display selection does not refit the model or restrict `$effects`, league
#' tables, confidence-interval methods, or incoherence diagnostic hypotheses.
#' Multiplicity-adjusted p-values retain the original fitted family, including
#' comparisons omitted from the display. This is not an adjustment over only
#' reference comparisons.
#'
#' `summary(object, comparisons="all")` records the display choice on the returned
#' copy. An explicit `print(..., comparisons=)` overrides that choice. The input
#' fitted object is unchanged.
#' Network counts use analyzed studies and their full treatment sets. Pairwise
#' comparisons count each unordered pair once per study, including multi-arm
#' comparisons implied by an independent contrast basis. Unique treatment pairs
#' count those pairs once across studies. Repeated outcomes/times do not create
#' additional studies or duplicate study pairs. Modeled contrast rows count the
#' actual analyzed rows; they may be correlated. Designs are unique study
#' treatment sets. Counts are independent of the reference and display selection.
#'
#' Residual variation uses [network_q_decomposition()]: sampling-covariance GLS
#' overall, within-design and between-design Q with residual/rank-increase df.
#' Overall Q reflects both within-design heterogeneity and between-design
#' incoherence. Q-based I-squared is `100 * max(0, 1 - df / Q)` for the overall
#' and within-design components when df is positive; Q=0 gives zero. With zero
#' df it is unavailable, not zero. Between-design I-squared is not reported.
#' These I-squared values are not additive, do not partition multivariate or
#' multilevel variance components, and do not use fitted random-effect covariance.
#' Shared moderators remain in the mean model, so these are residual diagnostics.
#' The random-effects Higgins design test is a separate assessment. Numerical
#' failure of the sampling-only calculation is labelled unavailable and does not
#' prevent printing the fitted model.
#'
#' @return `print()` invisibly returns its input. `summary()` returns the fitted
#'   object with `display_comparisons`, `display_digits` and `display_detailed` attributes for subsequent printing; its
#'   complete model results and classes are retained.
#' @name network_model_summary
#' @seealso [network_meta_coherent()], [network_league_table()], [confint.nma_coherent()],
#'   [mars_inference_options] for the model compatibility and argument tables.
#' @examples
#' d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),
#'   b=rep(c("B","C","C"),3),g=rep(c(.2,.6,.2),3),v=.04)
#' fit <- network_meta_coherent(d,"s","a","b","g","v",reference="B")
#' print(fit)
#' summary(fit, comparisons="all")
#' print(fit, comparisons="all")
#' summary(fit, digits=3)
#' print(summary(fit, digits=3), digits=5)
#' summary(fit, detailed=TRUE)
#' print(summary(fit, detailed=TRUE), detailed=FALSE)
#' @param inference Optional summary-only `model` or `robust` inference framework.
#' @param test Optional summary-only coefficient/total-contrast test: `z` or
#'   `Satterthwaite`; robust inference also accepts `naive-t` and `naive-tp`.
#' @param robust_type Optional summary-only sandwich covariance, e.g. CR2.
#' @param cluster Optional fitted contrast-data cluster column, default study_id.
#' @param hksj_adjust Unsupported for networks; supplied values raise an error.
#' @param level Optional summary-only coefficient/total-contrast confidence level.
#' @details Summary-only `inference='model'` or `inference='robust'` can select
#'   model normal, expected-information Satterthwaite, or cluster-robust inference.
#'   Model Satterthwaite requires converged interior estimated heterogeneity.
#'   HKSJ is unsupported. These overrides affect basic coefficients and total
#'   treatment contrasts only; all other calculations retain the fitted settings.
#' @export
print.nma_coherent <- function(x,...,comparisons=c("reference","all"),digits=getOption("digits"),detailed=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits",exact=TRUE)))
    digits <- attr(x,"display_digits",exact=TRUE)
  digits <- nma_validate_digits(digits)
  if(missing(comparisons) && !is.null(attr(x,"display_comparisons",exact=TRUE)))
    comparisons <- attr(x,"display_comparisons",exact=TRUE)
  comparisons <- match.arg(comparisons,c("reference","all"))
  if(missing(detailed) && !is.null(attr(x,"display_detailed",exact=TRUE)))
    detailed <- attr(x,"display_detailed",exact=TRUE)
  detailed <- nma_validate_design_detail(detailed)
  nma_print_header()
  cat("Joint coherent network meta-analysis\n")
  cat("====================================\n")
  info <- nma_network_overview(x)
  field <- function(label,value) cat(sprintf("  %-32s %s\n",paste0(label,":"),value))
  cat("\nNetwork overview\n")
  field("Studies",info$studies)
  field("Pairwise comparisons",info$pairwise_comparisons)
  field("Treatments",info$treatments)
  field("Designs",info$designs)
  field("Unique study treatment pairs",info$unique_pairs)
  field("Modeled contrast rows",info$contrast_rows)
  cat("  Pairwise comparisons count each treatment pair once per study,\n",
      "  including implied multi-arm pairs; unique pairs are counted once overall.\n",sep="")
  cat("\nModel settings\n")
  field("Interface",x$model_type)
  field("Reference treatment",x$reference)
  field("Effect direction",if(comparisons=="reference") paste("Treatment minus",x$reference) else
    "treatment_2 minus treatment_1")
  field("Estimation",x$fit$estimator)
  field("Sampling covariance",x$sampling_assumption)
  field("Heterogeneity structure",x$heterogeneity)
  field("Inference",x$inference)
  if(!is.null(x$summary_inference)) {
    info <- x$summary_inference
    field("Summary inference",paste(info$inference,info$covariance,info$test))
    if(!is.null(info$approximation)) cat(info$approximation,"\n")
    cat(info$scope,"\n")
  }
  if(is.null(x$summary_inference)) {
    field("Test reference distribution",if(is.finite(x$df)) paste0("t (df = ",x$df,")") else "Normal (z)")
  } else field("Summary test reference",if(all(is.infinite(x$summary_inference$contrasts$df))) "Normal (z)" else "t with coefficient/contrast-specific df")
  field("Convergence code",x$fit$convergence)
  field("Covariance boundary",any(x$fit$boundary))
  if(!is.null(x$adjustment)) {
    field("Treatment p-value adjustment",x$adjustment$method)
    field("Adjustment family size",x$adjustment$size)
  }
  cat("\nResidual variation (sampling covariance only)\n")
  variation <- tryCatch(nma_residual_variation(x),error=function(e)e)
  if(inherits(variation,"error")) {
    cat("  Unavailable:",conditionMessage(variation),"\n")
  } else {
    names(variation) <- c("Component","Q","df","p-value","I2 (%)")
    print(nma_format_output_table(variation,digits,decimal=TRUE),row.names=FALSE)
    cat("  Overall Q/I2 include within-design heterogeneity and between-design incoherence.\n",
        "  I2 is Q-based (%); overall and within-design I2 are not additive.\n",
        "  These are sampling-only diagnostics, separate from the random-effects Higgins test.\n",sep="")
  }
  cat("\nFitted variance components\n")
  if(!is.null(x$fit$Omega)) {
    omega <- x$fit$Omega
    shown <- matrix(nma_format_numeric(as.numeric(omega),digits,decimal=TRUE),nrow=nrow(omega),
      ncol=ncol(omega),dimnames=dimnames(omega))
    print(shown,quote=FALSE)
  } else print(nma_format_output_table(x$heterogeneity_summary$tau2,digits,decimal=TRUE),row.names=FALSE)
  coefficients <- x$fit_coefficients
  intervals <- if(is.null(x$summary_inference)) stats::confint(x, level=x$ci_level) else
    as.matrix(x$summary_inference$coefficients[,c("lower","upper")])
  coefficients$ci_lower <- intervals[,1]
  coefficients$ci_upper <- intervals[,2]
  if(!detailed) {
    # X begins with the basic treatment-by-stratum columns Z, followed by
    # moderator interactions. Select structurally, not by treatment-name text.
    coefficients <- coefficients[-seq_len(ncol(x$fit$Z)),,drop=FALSE]
  }
  if(nrow(coefficients)) {
    cat(if(detailed) "\nCoefficient tests: raw p-values; confidence intervals: pointwise\n" else
        "\nModerator coefficient tests: raw p-values; confidence intervals: pointwise\n")
    print(nma_format_output_table(coefficients,digits,decimal=TRUE),row.names=FALSE)
  }
  if(comparisons=="reference") {
    cat("\nTreatment contrasts (treatment minus ",x$reference,"; reference comparisons):\n",sep="")
  } else cat("\nTreatment contrasts (all pairs; treatment_2 minus treatment_1):\n")
  cat("Raw p-values; confidence intervals: pointwise.\n")
  shown <- nma_label_display_contrasts(nma_display_contrasts(x,comparisons))
  statistic <- "statistic"
  while(statistic %in% names(shown)) statistic <- paste0(".",statistic)
  shown[[statistic]] <- shown$total/shown$total_se
  columns <- append(setdiff(names(shown),statistic),statistic,after=match("total_se",names(shown)))
  print(nma_format_output_table(shown[,columns,drop=FALSE],digits,preserve=x$spec$stratum_cols,decimal=TRUE),row.names=FALSE)
  invisible(x)
}

# Structural counts use the analyzed study designs, not the chosen contrast basis.
nma_network_overview <- function(object) {
  f <- object$fit; d <- f$data
  sets <- lapply(f$blocks,function(ii)
    sort(unique(c(d$treatment_1[ii],d$treatment_2[ii]))))
  # Integer treatment coordinates avoid collisions in labels containing separators.
  coordinates <- lapply(sets,function(treatments) sort(match(treatments,object$treatments)))
  design <- vapply(coordinates,paste,collapse=":",FUN.VALUE=character(1))
  pairs <- unlist(lapply(coordinates,function(treatments) {
    if(length(treatments)<2L) return(character())
    apply(utils::combn(treatments,2),2,paste,collapse=":")
  }),use.names=FALSE)
  list(studies=length(sets),pairwise_comparisons=length(pairs),
    unique_pairs=length(unique(pairs)),treatments=length(object$treatments),
    designs=length(unique(design)),contrast_rows=nrow(d))
}

# Q-based I2 summarizes each residual component separately; it is not a variance
# partition for multilevel or multivariate random effects.
nma_residual_variation <- function(object) {
  q <- network_q_decomposition(object)
  i2 <- rep(NA_real_,nrow(q))
  for(j in seq_len(nrow(q))) if(q$component[j]!="between_designs" && q$df[j]>0L)
    i2[j] <- if(q$statistic[j]<=q$df[j]) 0 else 100*(1-q$df[j]/q$statistic[j])
  data.frame(component=c("Overall","Within designs","Between designs"),
    Q=q$statistic,df=q$df,p_value=q$p_value,I2_percent=i2)
}

#' @rdname network_model_summary
#' @export
summary.nma_coherent <- function(object,...,comparisons=c("reference","all"),digits=getOption("digits"),detailed=FALSE,
                                 inference=NULL,test=NULL,robust_type=NULL,cluster=NULL,
                                 hksj_adjust=NULL,level=NULL) {
  if(length(list(...))) stop("Unsupported network summary arguments.")
  if(!is.null(inference) || !is.null(test) || !is.null(robust_type) || !is.null(cluster) ||
     !is.null(hksj_adjust) || !is.null(level))
    object <- nma_summary_inference(object,inference,test,robust_type,hksj_adjust,cluster,level)
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_comparisons") <- match.arg(comparisons)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

# Select and orient only a display copy; the fitted contrast family is untouched.
nma_display_contrasts <- function(object,comparisons) {
  columns <- c("treatment_1","treatment_2",object$spec$stratum_cols,"total",
    "total_se","total_ci_lower","total_ci_upper","total_p_value","total_p_adjusted")
  if(!is.null(object$summary_inference)) columns <- c(columns,"total_df")
  out <- object$effects[,columns,drop=FALSE]
  if(comparisons=="reference") {
    ref <- object$reference
    out <- out[out$treatment_1==ref | out$treatment_2==ref,,drop=FALSE]
    reverse <- out$treatment_2==ref
    other <- ifelse(reverse,out$treatment_1,out$treatment_2)
    lower <- out$total_ci_lower
    out$total[reverse] <- -out$total[reverse]
    out$total_ci_lower[reverse] <- -out$total_ci_upper[reverse]
    out$total_ci_upper[reverse] <- -lower[reverse]
    out$treatment_1 <- ref
    out$treatment_2 <- other
  }
  rownames(out) <- NULL
  out
}

# Conditional Wald tests refit the augmented means while preserving the full V.
nma_coherent_diagnostics <- function(object) {
  fit <- object$fit; X <- fit$design_matrix; dat <- fit$data
  designs <- vapply(split(seq_len(nrow(dat)),dat$study_id),function(ii)
    paste(sort(unique(c(dat$treatment_1[ii],dat$treatment_2[ii]))),collapse=" | "),character(1))
  label <- designs[dat$study_id]
  extra <- do.call(cbind,lapply(unique(label),function(d) fit$Z*(label==d)))
  test <- function(E,edge=NULL) {
    aug <- X; added <- integer(); retained <- integer()
    for(j in seq_len(ncol(E))) {
      proposed <- cbind(aug,E[,j])
      if(qr(proposed)$rank > ncol(aug)) {
        aug <- proposed; added <- c(added,ncol(aug)); retained <- c(retained,j)
      }
    }
    if(!length(added)) return(data.frame(statistic=NA_real_,df=0L,p_value=NA_real_,estimable=FALSE))
    a <- nma_profile_gls(dat$effect,aug,fit$V,fit$blocks,"ML")
    stat <- as.numeric(crossprod(a$beta[added],solve(a$vcov[added,added,drop=FALSE],a$beta[added])))
    row <- data.frame(statistic=stat,df=length(added),p_value=stats::pchisq(stat,length(added),lower.tail=FALSE),estimable=TRUE)
    if(!is.null(edge)) attr(row,"local_coefficients") <- nma_side_split_coefficients(object,edge,
      a$beta[added],a$vcov[added,added,drop=FALSE],retained)
    row
  }
  edges <- nma_edge_label(object$effects$treatment_1,object$effects$treatment_2)
  local_results <- lapply(unique(edges),function(e) {
    r <- test(nma_local_design_deviation(object,e),edge=e)
    nma_side_split_row(r,object,e)
  })
  local <- do.call(rbind,lapply(local_results,`[[`,"test"))
  coefficients <- do.call(rbind,lapply(local_results,`[[`,"coefficients"))
  list(global=test(extra),local=local,local_coefficients=coefficients,
       method="Conditional model-based Wald tests: augmented mean refits, heterogeneity held fixed",
       assumption="Transitivity requires substantive assessment; loop closure is imposed, not tested by fitted effects.")
}

# Conditional direct/indirect summaries retain their cross-covariance. They do
# not refit heterogeneity; formal ML comparisons are network_design_incoherence().
nma_coherent_evidence <- function(object) {
  fit<-object$fit; dat<-fit$data; X<-fit$design_matrix; V<-fit$V
  effects<-object$effects
  target<-nma_coherent_design(effects,"treatment_1","treatment_2",object$spec)$X
  membership<-nma_stratum_membership(object)
  edges<-nma_edge_label(dat$treatment_1,dat$treatment_2)
  sign<-ifelse(dat$treatment_1<=dat$treatment_2,1,-1)
  linear_weights<-function(A,ii,c) {
    if(!length(ii)) return(NULL)
    W<-chol2inv(chol(V[ii,ii,drop=FALSE])); info<-crossprod(A,W%*%A)
    e<-eigen(info,symmetric=TRUE);keep<-e$values>max(e$values)*1e-10
    if(!any(keep)) return(NULL)
    B<-e$vectors[,keep,drop=FALSE]%*%(t(e$vectors[,keep,drop=FALSE])/e$values[keep])
    if(max(abs(info%*%B%*%c-c))>1e-7) return(NULL)
    w<-numeric(nrow(dat));w[ii]<-as.numeric(c%*%B%*%crossprod(A,W));w
  }
  contributions<-matrix(0,nrow(effects),length(fit$blocks),
    dimnames=list(paste(effects$treatment_1,effects$treatment_2,seq_len(nrow(effects))),names(fit$blocks)))
  for(nm in c("direct","direct_se","indirect","indirect_se","direct_indirect_covariance","incoherence_factor","if_se")) effects[[nm]]<-NA_real_
  effects$direct_n_studies<-effects$direct_n_effects<-0L
  for(j in seq_len(nrow(effects))) {
    c<-as.numeric(target[j,]); stratum<-which(vapply(seq_len(nrow(object$spec$keys)),function(k) {
      b<-length(object$spec$basic);any(c[((k-1)*b+1):(k*b)]!=0)
    },logical(1)))
    ii<-which(edges==nma_edge_label(effects$treatment_1[j],effects$treatment_2[j]) & membership[,stratum]==1)
    effects$direct_n_studies[j]<-length(unique(dat$study_id[ii]));effects$direct_n_effects[j]<-length(ii)
    A<-matrix(sign[ii],ncol=1)
    for(nm in object$spec$moderators) A<-cbind(A,sign[ii]*object$refit_args$data[[nm]][ii])
    direct<-linear_weights(A,ii,c(1,rep(0,length(object$spec$moderators))))
    jj<-setdiff(seq_len(nrow(dat)),ii)
    indirect<-linear_weights(X[jj,,drop=FALSE],jj,c)
    for(type in c("direct","indirect")) {
      w<-if(type=="direct") direct else indirect
      if(!is.null(w)) {
        effects[[type]][j]<-sum(w*dat$effect)
        effects[[paste0(type,"_se")]][j]<-sqrt(max(0,as.numeric(crossprod(w,V%*%w))))
      }
    }
    if(!is.null(direct) && !is.null(indirect)) {
      effects$direct_indirect_covariance[j]<-as.numeric(crossprod(direct,V%*%indirect))
      effects$incoherence_factor[j]<-effects$direct[j]-effects$indirect[j]
      w<-direct-indirect
      effects$if_se[j]<-sqrt(max(0,as.numeric(crossprod(w,V%*%w))))
    }
    w<-as.numeric(fit$W%*%X%*%fit$model_vcov%*%c)
    pieces<-vapply(fit$blocks,function(ii) as.numeric(crossprod(w[ii],V[ii,ii,drop=FALSE]%*%w[ii])),numeric(1))
    if(sum(pieces)>0) contributions[j,]<-100*pieces/sum(pieces)
  }
  list(effects=effects,contributions=contributions)
}
