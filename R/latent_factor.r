#' Exploratory Factor Analysis After Correlation Synthesis
#'
#' Fits an exploratory factor analysis (EFA) model from a synthesized
#' correlation matrix extracted from a fitted \code{mars} object.
#'
#' @param mars_object A fitted object returned by \code{\link{mars}}.
#' @param n_factors Number of latent factors for EFA.
#' @param rotation Rotation function or function name, or \code{"none"}.
#'   Rotation is applied after unrotated \code{\link[stats]{factanal}} extraction.
#' @param num_obs Optional descriptive size; it does not enable a single-sample
#'   chi-square test for synthesized correlations.
#' @param synthesis_method Correlation synthesis method: \code{"model"},
#'   \code{"average"}, or \code{"weighted"}.
#' @param synthesis_transform Optional pooling transform for
#'   \code{"average"}/\code{"weighted"}: \code{"none"} or \code{"fisher_z"}.
#' @param missing_corr Missing-correlation handling for synthesized matrices.
#'   One of \code{"available"}, \code{"pairwise"}, or \code{"em"}.
#' @param attenuation Attenuation-correction mode for synthesized correlations.
#'   One of \code{"none"} or \code{"correct"}.
#' @param reliability Reliability input used when \code{attenuation = "correct"}.
#' @param reliability_missing Strategy for missing reliability values.
#'   One of \code{"error"}, \code{"skip"}, \code{"impute_mean"},
#'   or \code{"assume_1"}.
#' @param pd_adjust Positive-definite repair for synthesized correlations:
#'   \code{"none"}, \code{"eigen_clip"}, or \code{"nearpd"}.
#' @param pd_tol Minimum eigenvalue tolerance used by
#'   \code{pd_adjust = "eigen_clip"}.
#' @param ... Additional arguments passed to \code{\link[stats]{factanal}}.
#'
#' @param se_method `"none"` (default) reports descriptive EFA. `"simulation"`
#'   or `"bootstrap"` propagates synthesis uncertainty through repeated EFA fits.
#' @param se_draws Number of uncertainty draws, an integer >= 50.
#' @param se_seed Optional seed; the caller's RNG state is restored.
#' @param vcov_source Model-based or robust pooled-correlation covariance.
#' @param factor_retention `"none"` or `"parallel"` for optional descriptive
#'   PCA parallel-analysis sensitivity; it does not select `n_factors` automatically.
#' @param parallel_n User-specified independent-unit count for the parallel-analysis
#'   reference distribution. Do not automatically substitute total participant N.
#' @param parallel_draws Number of independent normal reference matrices, >= 50.
#' @details
#' EFA uses maximum-likelihood extraction from [stats::factanal()] with no
#' single-sample chi-square test. For oblique rotation, communalities are the
#' diagonal of `L Phi L'`, and the implied matrix adds uniquenesses. `boundary`
#' flags uniquenesses near factanal's default lower bound; inspect the selected
#' factor count, rotation and residual matrix when this occurs.
#'
#' Loading uncertainty is conditional on the chosen count and rotation. Named
#' bootstrap correlation draws are used when available; otherwise independent
#' studies/clusters are resampled and the stored synthesis specification is refit.
#' Simulation uses the matched joint normal approximation to pooled correlations.
#' Each admissible loading matrix is aligned to the reference by optimal factor
#' permutation (up to seven factors) and sign matching; larger solutions use
#' greedy matching. Substantial rotational ambiguity requires sensitivity analysis.
#' SEs and loading covariance require at least 50 successful fits and an 80 percent
#' success rate. Alternative pooling or repaired point matrices have no matched
#' sampling covariance, so uncertainty is withheld. Draw matrices are not repaired.
#'
#' Parallel analysis compares the pooled matrix eigenvalues with the 95th percentile
#' from independent normal reference matrices. It is a descriptive PCA sensitivity
#' at the explicitly chosen unit count, not a calibrated factor-retention test for
#' synthesized correlations. Assess different counts and substantive interpretability.
#'
#' @returns An object of class \code{efa_mars}, with descriptive loadings,
#'   \code{factor_correlations}, \code{communalities}, \code{implied_matrix}
#'   and a \code{fit_note}. Oblique solutions use the factor correlation
#'   matrix in communalities and implied covariances. Sample-size-based
#'   chi-square tests are not available for a synthesized matrix.
#'
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = becker09,
#'   studyID = "ID",
#'   effectID = "numID",
#'   sample_size = "N",
#'   effectsize_type = "cor",
#'   varcov_type = "weighted",
#'   variable_names = c(
#'     "Cognitive_Performance",
#'     "Somatic_Performance",
#'     "Selfconfidence_Performance",
#'     "Somatic_Cognitive",
#'     "Selfconfidence_Cognitive",
#'     "Selfconfidence_Somatic"
#'   )
#' )
#' efa_from_synthesis(fit, n_factors = 1)
#' }
#'
#' @export
efa_from_synthesis <- function(mars_object,
                               n_factors = 1L,
                               rotation = "varimax",
                               num_obs = NULL,
                               synthesis_method = c("model", "average", "weighted"),
                               synthesis_transform = c("none", "fisher_z"),
                               missing_corr = c("available", "pairwise", "em"),
                               attenuation = c("none", "correct"),
                               reliability = NULL,
                               reliability_missing = c("error", "skip", "impute_mean", "assume_1"),
                               pd_adjust = c("none", "eigen_clip", "nearpd"),
                               pd_tol = 1e-8,
                               se_method=c("none","simulation","bootstrap"),
                               se_draws=1000L,se_seed=NULL,
                               vcov_source=c("model","robust"),
                               factor_retention=c("none","parallel"),
                               parallel_n=NULL,parallel_draws=200L,
                               ...) {
  if(inherits(mars_object,"mars_corr")) mars_object <- corr_to_mars(mars_object)
  se_method <- match.arg(se_method);vcov_source<-match.arg(vcov_source)
  factor_retention<-match.arg(factor_retention)
  if(!inherits(mars_object, "mars") && !is.list(mars_object)) {
    stop("mars_object must be a fitted 'mars' object")
  }
  synthesis_method <- match.arg(synthesis_method)
  synthesis_transform <- match.arg(synthesis_transform)
  missing_corr <- match.arg(missing_corr)
  attenuation <- match.arg(attenuation)
  reliability_missing <- match.arg(reliability_missing)
  if(!is.numeric(n_factors) || length(n_factors) != 1L || !is.finite(n_factors) || n_factors < 1L || n_factors != as.integer(n_factors)) {
    stop("n_factors must be a single integer >= 1")
  }

  model_stats <- extract_model(
    model = mars_object,
    variable_names = mars_object[["variable_names"]],
    synthesis_method = synthesis_method,
    synthesis_transform = synthesis_transform,
    missing_corr = missing_corr,
    attenuation = attenuation,
    reliability = reliability,
    reliability_missing = reliability_missing,
    pd_adjust = pd_adjust,
    pd_tol = pd_tol,vcov_source=vcov_source
  )
  R <- model_stats[["beta_matrix"]]

  if(!sem_strict_chol(R)$ok) stop("The synthesized correlation matrix must be positive definite; choose pd_adjust explicitly if needed")

  fit <- synthesis_factanal(
    covmat = R,
    factors = as.integer(n_factors),
    rotation = rotation,
    ...
  )

  load <- as.matrix(fit$loadings)
  Phi <- if(is.null(fit$rotmat)) diag(ncol(load)) else solve(crossprod(fit$rotmat))
  dimnames(Phi) <- list(colnames(load), colnames(load))
  common <- load %*% Phi %*% t(load)
  note <- paste("EFA describes the pooled matrix. A single sample size does not calibrate",
                "a factor-model chi-square test for synthesized correlations; the test is unavailable.")
  out <- list(
    fit = fit,
    factor_correlations = Phi,
    communalities = diag(common),
    implied_matrix = common + diag(fit$uniquenesses),
    fit_note = note,
    beta_matrix = R,
    synthesis = model_stats[["synthesis"]],
    call = match.call()
  )
  out$se_method <- se_method
  out$loading_se <- out$loading_vcov <- out$se_diagnostics <- NULL
  out$se_note <- NULL
  if(se_method!="none") {
    if(is.null(model_stats$var_matrix)) {
      out$se_note <- "EFA uncertainty unavailable: a matched correlation sampling covariance is required; alternative pooling or matrix repair has no matched uncertainty."
    } else {
      uncertainty <- synthesis_efa_uncertainty(mars_object,R,model_stats$var_matrix,
        fit,as.integer(n_factors),rotation,se_method,se_draws,se_seed,fit_args=list(...))
      out$loading_se <- uncertainty$se;out$loading_vcov<-uncertainty$vcov
      out$se_diagnostics <- uncertainty$diagnostics;out$se_note<-uncertainty$note
    }
  }
  lower_bound <- list(...)$control$lower
  if(is.null(lower_bound)) lower_bound <- .005
  out$boundary <- any(fit$uniquenesses<=lower_bound+1e-6)
  out$factor_retention <- if(factor_retention=="parallel")
    synthesis_parallel_analysis(R,parallel_n,parallel_draws,se_seed) else NULL
  class(out) <- "efa_mars"
  out
}

# Apply rotation outside factanal so function-valued rotations work on older R.
# Keep the rotation matrix in the same column order and signs as the loadings.
synthesis_factanal <- function(covmat, factors, rotation = "varimax", ...) {
  fit <- stats::factanal(covmat = covmat, factors = factors,
                        n.obs = NA, rotation = "none", ...)
  if(identical(rotation, "none")) return(fit)

  args <- list(...)
  rotate_args <- args$control$rotate
  if(!is.null(args$rotate)) rotate_args <- args$rotate
  load <- as.matrix(fit$loadings)
  rot <- do.call(match.fun(rotation), c(list(load), rotate_args))
  rotmat <- NULL
  if(is.list(rot)) {
    load <- rot$loadings
    rotmat <- if(inherits(rot, "GPArotation")) t(solve(rot$Th)) else rot$rotmat
    if(!is.null(rot$Phi)) attr(load, "covariance") <- rot$Phi
  } else load <- rot

  Phi <- attr(load, "covariance")
  ord <- order(-if(is.null(Phi)) colSums(load^2) else diag(Phi %*% crossprod(load)))
  cn <- colnames(fit$loadings)
  load <- load[, ord, drop = FALSE]
  signs <- ifelse(colSums(load) < 0, -1, 1)
  load <- sweep(load, 2L, signs, "*")
  colnames(load) <- cn
  if(!is.null(Phi)) attr(load, "covariance") <- Phi[ord, ord, drop = FALSE] * outer(signs, signs)
  if(!is.null(rotmat)) fit$rotmat <- sweep(rotmat[, ord, drop = FALSE], 2L, signs, "*")
  class(load) <- "loadings"
  fit$loadings <- load
  fit$call$rotation <- match.call()$rotation
  fit
}

#' @rdname efa_from_synthesis
#' @param object An object of class `"efa_mars"`.
#' @param ... Additional arguments passed to downstream summary or print methods.
#' @export
summary.efa_mars <- function(object, ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Coefficient inference overrides are not supported for this model family.")
  object[["fit"]]
}

#' @rdname efa_from_synthesis
#' @param x An object of class `"efa_mars"`.
#' @param digits Number of digits used when printing numeric results.
#' @param ... Additional arguments passed to `print.factanal()`.
#' @export
print.efa_mars <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("EFA From Correlation Synthesis\n")
  if(!is.null(x[["synthesis"]])) {
    cat("Synthesis:", x[["synthesis"]][["method"]],
        "| Transform:", x[["synthesis"]][["transform"]],
        "| PD adjust:", x[["synthesis"]][["pd_adjust"]], "\n")
  }
  cat(x$fit_note, "\n")
  if(!is.null(x$se_note)) cat(x$se_note,"\n")
  if(isTRUE(x$boundary)) cat("Uniqueness at the extraction boundary; assess factor-count sensitivity.\n")
  print(x[["fit"]], digits = digits, ...)
  invisible(x)
}

#' Confirmatory Factor Analysis After Correlation Synthesis
#'
#' Fit a confirmatory factor model with matched correlation-structure WLS when
#' sampling covariance is available, or explicitly fit the pooled matrix descriptively.
#'
#' @inheritParams path_model
#' @details See [path_model()] for the WLS objective, unit-variance constraints,
#'   expected-information uncertainty, global tests and supported syntax. The
#'   default provides WLS loading SEs when matched uncertainty is available.
#'   Descriptive latent delta SEs and single-sample global fit tests are withheld.
#'   Outputs distinguish marker-scaled raw loadings from standardized loadings;
#'   a raw loading above one is not by itself an inadmissible solution.
#'
#' @param mars_object A fitted object returned by \code{\link{mars}}.
#' @param model Lavaan-style latent model syntax.
#' @param num_obs Optional size for internal conditional calculations. It
#'   does not enable fit tests for synthesized correlations.
#' @param method_null Null model method passed to \code{\link{path_model}}.
#' @param synthesis_method Correlation synthesis method: \code{"model"},
#'   \code{"average"}, or \code{"weighted"}.
#' @param synthesis_transform Optional pooling transform for
#'   \code{"average"}/\code{"weighted"}: \code{"none"} or \code{"fisher_z"}.
#' @param missing_corr Missing-correlation handling for synthesized matrices.
#'   One of \code{"available"}, \code{"pairwise"}, or \code{"em"}.
#' @param attenuation Attenuation-correction mode for synthesized correlations.
#'   One of \code{"none"} or \code{"correct"}.
#' @param reliability Reliability input used when \code{attenuation = "correct"}.
#' @param reliability_missing Strategy for missing reliability values.
#'   One of \code{"error"}, \code{"skip"}, \code{"impute_mean"},
#'   or \code{"assume_1"}.
#' @param pd_adjust Positive-definite repair for synthesized correlations:
#'   \code{"none"}, \code{"eigen_clip"}, or \code{"nearpd"}.
#' @param pd_tol Minimum eigenvalue tolerance used by
#'   \code{pd_adjust = "eigen_clip"}.
#' @param ... Additional arguments passed to downstream methods.
#'
#' @returns A \code{path} object with additional class \code{cfa_mars}.
#'
#' @examples
#' d <- data.frame(ID=1:5,N=200,x2_x1=.56,x3_x1=.42,x4_x1=.63,
#'                 x3_x2=.48,x4_x2=.72,x4_x3=.54)
#' fit <- mars(d,studyID="ID",effectID="numID",sample_size="N",
#'   effectsize_type="cor",varcov_type="weighted",estimation_method="FE",
#'   variable_names=c("x2_x1","x3_x1","x4_x1","x3_x2","x4_x2","x4_x3"))
#' cfa <- cfa_from_synthesis(fit,"F =~ x1+x2+x3+x4")
#' cfa$standardized_loadings
#' cfa$fit_measures$Model
#'
#' @export
cfa_from_synthesis <- function(mars_object,
                               model,
                               num_obs = NULL,
                               method_null = "sem",
                               synthesis_method = c("model", "average", "weighted"),
                               synthesis_transform = c("none", "fisher_z"),
                               missing_corr = c("available", "pairwise", "em"),
                               attenuation = c("none", "correct"),
                               reliability = NULL,
                               reliability_missing = c("error", "skip", "impute_mean", "assume_1"),
                               pd_adjust = c("none", "eigen_clip", "nearpd"),
                               pd_tol = 1e-8,
                               fit_method=c("auto","wls","descriptive"),
                               se_method=c("delta","simulation","bootstrap"),
                               vcov_source=c("model","robust"),
                               se_draws=1000L,se_seed=NULL,
                               ...) {
  synthesis_method <- match.arg(synthesis_method)
  synthesis_transform <- match.arg(synthesis_transform)
  missing_corr <- match.arg(missing_corr)
  attenuation <- match.arg(attenuation)
  reliability_missing <- match.arg(reliability_missing)
  pd_adjust <- match.arg(pd_adjust)
  out <- path_model(
    mars_object = mars_object,
    model = model,
    num_obs = num_obs,
    adjust_se = TRUE,
    method_null = method_null,
    synthesis_method = synthesis_method,
    synthesis_transform = synthesis_transform,
    missing_corr = missing_corr,
    attenuation = attenuation,
    reliability = reliability,
    reliability_missing = reliability_missing,
    pd_adjust = pd_adjust,
    pd_tol = pd_tol,
    fit_method=fit_method,se_method=se_method,vcov_source=vcov_source,
    se_draws=se_draws,se_seed=se_seed,
    ...
  )
  class(out) <- c("cfa_mars", class(out))
  out
}

#' @rdname cfa_from_synthesis
#' @param x An object of class `"cfa_mars"`.
#' @param ... Additional arguments passed to downstream methods.
#' @export
print.cfa_mars <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}
