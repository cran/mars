#' Path Model Function
#'
#' Fit path or latent-variable models to a synthesized correlation matrix and
#' optionally propagate uncertainty from the meta-analytic synthesis into the
#' path coefficients.
#'
#' @param mars_object The mars fitted object, or an object returned by
#'   \code{\link{mixed_corr_meta}}.
#' @param model Model syntax in a lavaan-like format. Regression paths use
#'   \code{~}, latent measurement paths use \code{=~}, and residual variances or
#'   covariances use \code{~~}.
#' @param num_obs Optional size used only by internal descriptive calculations.
#'   It does not calibrate fit tests for synthesized correlations. WLS uses the
#'   supplied sampling covariance and does not use this argument.
#' @param adjust_se Logical; if \code{TRUE}, compute standard errors that
#'   reflect uncertainty in the synthesized correlation matrix when supported by
#'   \code{se_method}.
#' @param se_method `"delta"` uses expected WLS information for a WLS fit,
#'   or propagates the full correlation covariance through observed-variable
#'   descriptive regression coefficients. Descriptive latent delta SEs are
#'   withheld. `"simulation"` refits draws from the joint normal approximation
#'   to the pooled correlations; `"bootstrap"` refits named correlation draws
#'   or resamples independent studies/clusters and refits the original synthesis.
#'   Resampling requires at least 50 admissible fits and an 80 percent success
#'   rate. Failure counts and source-bootstrap diagnostics are returned.
#' @param vcov_source Source of pooled-correlation uncertainty. `"model"` uses
#'   the model-based covariance and `"robust"` uses the selected cluster-robust
#'   covariance stored in the MARS fit.
#' @param se_draws Number of draws/resamples used when
#'   \code{se_method = "simulation"} or \code{"bootstrap"}.
#' @param se_seed Optional random seed for \code{se_method}.
#' @param method_null Null-model method for observed-variable path models.
#'   Currently \code{"sem"} uses the SEM-style independence model implemented
#'   by \code{\link{model_fit}}. Latent-variable models use their internal
#'   independence-model calculation and ignore this argument.
#' @param synthesis_method Correlation synthesis method used to build the
#'   matrix supplied to latent/path modeling. One of \code{"model"} (default,
#'   use the fitted MARS coefficients), \code{"average"}, or \code{"weighted"}.
#' @param synthesis_transform Optional transform applied for
#'   \code{"average"}/\code{"weighted"} pooling. One of \code{"none"} or
#'   \code{"fisher_z"}.
#' @param missing_corr Missing-correlation handling for synthesized matrices.
#'   One of \code{"available"} (fallback to model-estimated pair), \code{"pairwise"}
#'   (pairwise pooling with simple fill for absent pairs), or \code{"em"}
#'   (iterative matrix completion, not likelihood-based EM).
#' @param attenuation Attenuation-correction mode for synthesized correlations.
#'   One of \code{"none"} or \code{"correct"}.
#' @param reliability Reliability input used when \code{attenuation = "correct"}.
#'   Accepts either a named numeric vector by variable or a data frame with
#'   variable/reliability columns (optionally with a study column).
#' @param reliability_missing Strategy for missing reliability values.
#'   One of \code{"error"}, \code{"skip"}, \code{"impute_mean"},
#'   or \code{"assume_1"}.
#' @param pd_adjust Positive-definite repair applied to the synthesized
#'   correlation matrix prior to model fitting. One of \code{"none"},
#'   \code{"eigen_clip"}, or \code{"nearpd"}.
#' @param pd_tol Minimum eigenvalue tolerance used by
#'   \code{pd_adjust = "eigen_clip"}.
#' @param ... Reserved for future extensions.
#'
#' @param fit_method `"auto"` selects `"wls"` when matched pooled-correlation
#'   sampling covariance is available, otherwise `"descriptive"`. Explicit WLS
#'   requires finite symmetric positive-definite sampling covariance. Singular
#'   weights cause an error; they are not silently regularized.
#' @details
#' The synthesized correlation vector is ordered by the column-major lower
#' triangle. The model and its sampling covariance must describe the same
#' estimator and variable pairs. Model pooling uses fitted means; average and
#' sample-size-weighted pooling reconstruct correlations from study data.
#' Alternative pooling, attenuation correction or positive-definite repair has
#' no matched sampling covariance in this workflow, so auto fitting is descriptive
#' and corresponding uncertainty is withheld. Repair magnitude and eigenvalues
#' are recorded in `synthesis`.
#'
#' WLS minimizes
#' \deqn{Q(\theta)=(\hat r-r(\theta))^T V_{\hat r}^{-1}(\hat r-r(\theta)).}
#' RAM matrices define the model-implied covariance. Observed residual variances
#' are computed to constrain all observed variances to one. Latent factors use
#' a marker loading of one unless a nonzero loading or positive factor variance
#' is fixed explicitly. Numeric fixed loadings and residual covariances are
#' supported; fixed endogenous variances, mean structures and equality labels
#' are not supported by this WLS interface. Variance bounds, covariance validity,
#' optimization convergence and local Jacobian rank are checked.
#' All specified paths are fit jointly; overidentified WLS coefficients need not
#' equal coefficients from separate regressions on the pooled matrix.
#'
#' For `q` correlations and Jacobian rank `d`, the asymptotic global test is
#' chi-square with `q-d` degrees of freedom, conditional on the estimated
#' sampling covariance. A saturated model has zero degrees of freedom and no
#' global p-value. CFI and TLI use an independence model with the same weights;
#' raw and bounded indices are returned. RMSEA is unavailable because a single
#' effective sample size is not specified for synthesized correlations. SRMR is
#' descriptive. Small numbers of studies, estimated heterogeneity and estimated
#' robust covariances limit the asymptotic calibration.
#'
#' WLS parameter covariance is the inverse expected information
#' \eqn{(J^T V_{\hat r}^{-1}J)^{-1}}, without a residual-scale multiplier.
#' This can differ from observed-Hessian standard errors. All directed paths
#' retain their joint covariance in `computed_vcov`; [path_effects()] uses it for
#' direct and indirect effects across equations. CFA also reports raw and
#' standardized loadings and marginal factor correlations. Fixed paths receive
#' no coefficient p-values. Normal Wald inference is pointwise and unadjusted.
#'
#' Descriptive observed-variable models compute standardized regression
#' coefficients from their correlation submatrices. Descriptive latent models
#' minimize a normal-theory covariance discrepancy, with log-scale variances.
#' Their chi-square, CFI, TLI and RMSEA are withheld for synthesized data even
#' when `num_obs` is provided. Supplying a sample size does not replace the
#' sampling covariance required for synthesis-aware inference.
#'
#' Simulation and bootstrap fits use the same fitting objective as the point
#' estimate. Invalid correlations and inadmissible fits are counted, not silently
#' repaired. The reported uncertainty conditions on accepted draws and on the
#' chosen synthesis/model specification; inspect acceptance rates and perform
#' sensitivity analyses when exclusions are substantial.
#'
#' @returns List output with class path; The output is the parameter estimates
#'  from the fitted path model, joint directed-coefficient covariance, fitting
#'  method, uncertainty diagnostics and standardized factor details.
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
#' path_model(fit, "Performance ~ Cognitive + Somatic + Selfconfidence")
#' }
#'
#' @export
path_model <- function(mars_object, model, num_obs = NULL, adjust_se = TRUE,
                       se_method = c("delta", "simulation", "bootstrap"),
                       vcov_source = c("model", "robust"),
                       se_draws = 1000,
                       se_seed = NULL,
                       method_null = 'sem',
                       synthesis_method = c("model", "average", "weighted"),
                       synthesis_transform = c("none", "fisher_z"),
                       missing_corr = c("available", "pairwise", "em"),
                       attenuation = c("none", "correct"),
                       reliability = NULL,
                       reliability_missing = c("error", "skip", "impute_mean", "assume_1"),
                       pd_adjust = c("none", "eigen_clip", "nearpd"),
                       pd_tol = 1e-8,
                       fit_method = c("auto","wls","descriptive"),
                       ...) {
  from_mars_corr <- inherits(mars_object, "mars_corr")

  if(from_mars_corr) {
    mars_object <- corr_to_mars(mars_object)
  }

  synthesis_method <- match.arg(synthesis_method)
  synthesis_transform <- match.arg(synthesis_transform)
  missing_corr <- match.arg(missing_corr)
  attenuation <- match.arg(attenuation)
  reliability_missing <- match.arg(reliability_missing)
  pd_adjust <- match.arg(pd_adjust)
  se_method <- match.arg(se_method)
  vcov_source <- match.arg(vcov_source)
  fit_method <- match.arg(fit_method)
  if(length(list(...))) stop("Unknown path-model arguments: ",paste(names(list(...)),collapse=", "))
  if(!is.numeric(se_draws) || length(se_draws) != 1 || !is.finite(se_draws) || se_draws < 2 || se_draws != as.integer(se_draws)) {
    stop("`se_draws` must be a single number >= 2.")
  }

  if(is.null(num_obs)) {
    N <- mars_object[['sample_size']]
  } else{
    N <- num_obs
  }
  fit_note <- NULL
  fit_N <- N

  model_stats <- extract_model(mars_object,
                               variable_names = mars_object[['variable_names']],
                               vcov_source = vcov_source,
                               synthesis_method = synthesis_method,
                               synthesis_transform = synthesis_transform,
                               missing_corr = missing_corr,
                               attenuation = attenuation,
                               reliability = reliability,
                               reliability_missing = reliability_missing,
                               pd_adjust = pd_adjust,
                               pd_tol = pd_tol)

  latent_syntax <- is_latent_model_syntax(model)
  if(fit_method=="auto") fit_method <- if(is.null(model_stats$var_matrix)) "descriptive" else "wls"
  if(fit_method=="wls") {
    fitted_model <- synthesis_model_wls(model,model_stats$beta_matrix,model_stats$var_matrix)
    fit_note <- fitted_model$global_test_note
  } else {
    fit_note <- paste("Descriptive fitting of the pooled matrix; not a stage-two WLS fit.",
      "Chi-square, CFI, TLI and RMSEA are unavailable for synthesized correlations.")
    if(is.null(fit_N)) fit_N <- 2
    fitted_model <- model_fit(model_input = model, R = model_stats[['beta_matrix']],
                            method_null = method_null,
                            N = fit_N)
    descriptive_srmr <- fitted_model$SRMR
    fitted_model <- blank_fit_statistics(fitted_model)
    fitted_model$SRMR <- descriptive_srmr
    fitted_model$fit_index_raw[["SRMR"]] <- descriptive_srmr
  }

  coefficients <- format_coefficients(fitted_model[['path_coefficients']])
  latent_syntax <- is_latent_model_syntax(model)
  conditional_se <- NULL
  se_note <- NULL
  se_diagnostics <- NULL
  if(adjust_se && is.null(model_stats$var_matrix)) {
    se_note <- model_stats$synthesis$uncertainty_note
    if(is.null(se_note)) se_note <- "Pooled-correlation sampling covariance is unavailable; SEs are not reported."
    adjust_se <- FALSE
  }


  if(adjust_se && se_method == "delta" && fit_method=="wls") {
    sizes <- vapply(coefficients,nrow,integer(1))
    computed_joint <- fitted_model$directed_vcov
    computed_se <- split_cov_by_blocks(computed_joint,sizes)
  } else if(adjust_se && se_method == "delta" && !latent_syntax) {
    ref <- coeff_ref_map(coefficients)
    evaluate <- function(vec) {
      rr <- lower_vector_to_symmetric(vec);diag(rr)<-1
      dimnames(rr)<-dimnames(model_stats$beta_matrix)
      flatten_coefficients_by_labels(format_coefficients(path_equation_coefs(model,rr)),ref$labels)
    }
    J <- synthesis_numeric_jacobian(evaluate,matrix_to_lower_vector(model_stats$beta_matrix))
    computed_joint <- J %*% model_stats$var_matrix %*% t(J)
    computed_se <- split_cov_by_blocks(computed_joint,ref$block_sizes)
  } else if(adjust_se && se_method == "delta" && latent_syntax) {
    directed_vcov <- fitted_model[['directed_vcov']]
    coef_sizes <- vapply(coefficients, nrow, integer(1))

    if(!is.null(directed_vcov) && length(coef_sizes) > 0) {
      conditional_se <- split_cov_by_blocks(directed_vcov, coef_sizes)
    }
    computed_se <- NULL
    se_note <- paste(
      "Latent-model delta SEs are conditional on the synthesized correlation matrix",
      "and are not reported. Use se_method = \"simulation\" or \"bootstrap\"",
      "to propagate correlation uncertainty."
    )
  } else {
    computed_se <- NULL
  }

  if(adjust_se && se_method != "delta") {
    resampled <- compute_resampled_se(
      model = model,
      fitted_model = fitted_model,
      reference_coef = coefficients,
      beta_matrix = model_stats[['beta_matrix']],
      var_matrix = model_stats[['var_matrix']],
      variable_names = colnames(model_stats[['beta_matrix']]),
      method = se_method,
      draws = se_draws,
      seed = se_seed,
      method_null = method_null,
      N = fit_N,
      mars_object = mars_object,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,fit_method=fit_method
    )
    computed_se <- resampled$covariance
    computed_joint <- resampled$joint_covariance
    se_diagnostics <- resampled$diagnostics
    se_note <- resampled$note
  }

  model_output <- list(beta_matrix = model_stats[['beta_matrix']],
                       parameter_estimates = coefficients,
                       fit_measures = fitted_model,
                       computed_var = computed_se,
                       computed_vcov = if(exists("computed_joint",inherits=FALSE)) computed_joint else NULL,
                       conditional_var = conditional_se,
                       model = model,
                       est_tau = mars_object[['est_values']][['Tau']],
                       synthesis = model_stats[['synthesis']],
                       se_method = se_method,
                       vcov_source = vcov_source,
                       se_note = se_note,
                       se_diagnostics = se_diagnostics,
                       fit_note = fit_note)
  details <- synthesis_factor_details(fitted_model)
  model_output$standardized_loadings <- details$loadings
  model_output$factor_correlations <- details$factor_correlations
  model_output$fit_method <- fit_method

  class(model_output) <- c('mars_path', 'path')

  model_output
}

#' Print a fitted path model
#'
#' @param x A fitted path model returned by [path_model()].
#' @param fit_measures Logical; include model-fit statistics in the printed
#'   summary.
#' @param ... Additional arguments passed to the summary printer.
#'
#' @return `x`, invisibly.
#' @export
print.mars_path <- function(x, fit_measures = TRUE, ...) {
  print(summary(x, fit_measures = fit_measures), ...)
  invisible(x)
}

#' @importFrom stats pnorm
#' @export
summary.path <- function(object, fit_measures = TRUE, digits = max(3, getOption("digits") - 3), ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Coefficient inference overrides are not supported for this model family.")

  fixed_coef <- do.call('rbind', object[['parameter_estimates']])
  standard_errors <- rep(NA_real_, nrow(fixed_coef))

  if(!is.null(object[['computed_var']]) && length(object[['computed_var']]) > 0) {
    computed_se <- lapply(seq_along(object[['computed_var']]), function(xx)
      sqrt(diag(object[['computed_var']][[xx]])))
    computed_se <- do.call('c', computed_se)
    standard_errors[seq_len(min(length(standard_errors), length(computed_se)))] <-
      computed_se[seq_len(min(length(standard_errors), length(computed_se)))]
  }

  fixed_coef[['standard_errors']] <- standard_errors
  fixed_coef[['standard_errors']][fixed_coef[['standard_errors']] == 0] <- NA_real_
  fixed_coef[['test_statistic']] <- fixed_coef[['estimate']] / fixed_coef[['standard_errors']]
  fixed_coef[['p_value']] <- stats::pnorm(abs(fixed_coef[['test_statistic']]), lower.tail = FALSE) * 2

  if(fit_measures) {
    fit_meas <- object[['fit_measures']]
    fit_meas[['path_coefficients']] <- NULL
  } else {
    fit_meas <- NULL
  }

  structure(list(beta_matrix = data.frame(object[['beta_matrix']]),
                 model = object[['model']],
                 fit_measures = fit_meas,
                 covariance = object[['est_tau']],
                 synthesis = object[['synthesis']],
                 fixed_coef = fixed_coef,
                 se_method = object[['se_method']],
                 vcov_source = object[['vcov_source']],
                 se_note = object[['se_note']],
                 se_diagnostics = object[['se_diagnostics']],
                 fit_note = object[['fit_note']]
                 ), class = "summary.path")

}

#' @export
print.summary.path <- function(x, digits = max(3, getOption("digits") - 3),
                                   signif.stars = getOption("show.signif.stars"),
                                   tidy = FALSE, ...) {

  if(tidy) {

  } else {
    cat("Results generated with MARS:")
    cat(paste('v', packageVersion("mars"), '\n'))
    cat(format(Sys.time(), "%A, %B %e, %Y"))
    cat('\n\nModel Type: \n')
      cat('multivariate')

    cat('\n \nAverage Correlation Matrix: \n')
    print(x[['beta_matrix']], digits = x[['digits']])
    if(!is.null(x[['synthesis']])) {
      cat('\nSynthesis options:\n')
      cat("  method:", x[['synthesis']][['method']], "\n")
      if(!is.null(x$synthesis$vcov_method)) cat("  pooled coefficient covariance:", x$synthesis$vcov_method, "\n")
      cat("  transform:", x[['synthesis']][['transform']], "\n")
      cat("  missing_corr:", x[['synthesis']][['missing_corr']], "\n")
      cat("  attenuation:", x[['synthesis']][['attenuation']], "\n")
      cat("  pd_adjust:", x[['synthesis']][['pd_adjust']], "\n")
      cat("  pd_adjusted:", x[['synthesis']][['pd_adjusted']], "\n")
      cat("  min eigen (before/after):",
          round(x[['synthesis']][['min_eigen_before']], digits), "/",
          round(x[['synthesis']][['min_eigen_after']], digits), "\n")
    }
    if(!is.null(x[['fit_measures']][['fit_index_flags']])) {
      flags <- x[['fit_measures']][['fit_index_flags']]
      if(any(as.logical(flags), na.rm = TRUE)) {
        cat("  fit index notes: bounded indices applied (raw values available in fit_index_raw)\n")
      }
    }
    if(!is.null(x[['se_note']])) {
      cat("  SE note:", x[['se_note']], "\n")
    }
    if(!is.null(x[['fit_note']])) {
      cat("  Fit note:", x[['fit_note']], "\n")
    }
    cat('\n \n Model Fitted: \n', x[['model']], "\n \n")
        cat('Fixed Effects: \n')
        print(x[['fixed_coef']], digits = x[['digits']])
        cat('\n \n Fit Statistics: \n')
        print(format_fit_stats(x[['fit_measures']]))
  }
}

format_fit_stats <- function(object, digits = 3) {
  fmt_num <- function(x) {
    val <- suppressWarnings(as.numeric(x))
    if(length(val) == 0 || !is.finite(val[1])) return(NA_character_)
    as.character(round(val[1], digits = digits))
  }

  fmt_chi <- function(chi, df, p = NULL) {
    chi_s <- fmt_num(chi)
    df_s <- fmt_num(df)
    if(is.na(chi_s) || is.na(df_s)) return(NA_character_)
    if(is.null(p)) return(paste0(chi_s, " (", df_s, ")"))
    p_s <- suppressWarnings(as.numeric(p))
    if(length(p_s) == 0 || !is.finite(p_s[1])) {
      return(paste0(chi_s, " (", df_s, ")"))
    }
    paste0(chi_s, " (", df_s, "), ", p_s[1])
  }

  data.frame(
    Type = c('Model Chi-Square', 'Null Model Chi-Square',
             'CFI', "TLI", "RMSEA", "SRMR",
             'CFI (raw)', 'TLI (raw)'),
    Value = c(
      fmt_chi(object[['Model']][['Chi2']], object[['Model']][['df']], object[['Model']][['pvalue']]),
      fmt_chi(object[['NullModel']][['Chi2Null']], object[['NullModel']][['dfNull']]),
      fmt_num(object[['CFI']]),
      fmt_num(object[['TLI']]),
      {
        rmsea_s <- fmt_num(object[['RMSEA']])
        ci <- suppressWarnings(as.numeric(object[['RMSEA_CI']]))
        if(is.na(rmsea_s) || length(ci) < 2 || any(!is.finite(ci[1:2]))) {
          NA_character_
        } else {
          paste0(rmsea_s, " [", paste(round(ci[1:2], digits = digits), collapse = ", "), "]")
        }
      },
      fmt_num(object[['SRMR']]),
      fmt_num(object[['fit_index_raw']][['CFI']]),
      fmt_num(object[['fit_index_raw']][['TLI']])
    ),
    stringsAsFactors = FALSE
  )
}

blank_fit_statistics <- function(fitted_model) {
  fitted_model$Model <- c(Chi2 = NA_real_, df = fitted_model$Model[["df"]], pvalue = NA_real_)
  fitted_model$NullModel <- c(Chi2Null = NA_real_, dfNull = fitted_model$NullModel[["dfNull"]])
  fitted_model$CFI <- NA_real_
  fitted_model$TLI <- NA_real_
  fitted_model$RMSEA <- NA_real_
  fitted_model$RMSEA_CI <- c(NA_real_, NA_real_)
  fitted_model$SRMR <- NA_real_
  fitted_model$fit_index_raw <- c(CFI = NA_real_, TLI = NA_real_, RMSEA = NA_real_, SRMR = NA_real_)
  fitted_model$fit_index_flags <- c(
    CFI_clipped = FALSE,
    TLI_clipped = FALSE,
    RMSEA_adjusted = FALSE,
    SRMR_clipped = FALSE
  )
  fitted_model
}

compute_resampled_se <- function(model, fitted_model, reference_coef, beta_matrix,
                                 var_matrix, variable_names, method, draws,
                                 seed, method_null, N, mars_object,
                                 pd_adjust, pd_tol,fit_method="descriptive") {
  if(!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if(had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(if(had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
            else if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
              rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  ref_map <- coeff_ref_map(reference_coef)
  mu <- as.numeric(matrix_to_lower_vector(beta_matrix))
  if(method == "bootstrap") {
    draw_vectors <- synthesis_bootstrap_vectors(mars_object,draws)
    pair_names <- mars_object$variable_names
    if(!is.matrix(draw_vectors) || !is.numeric(draw_vectors) ||
       ncol(draw_vectors) != length(mu) || is.null(colnames(draw_vectors)) ||
       anyDuplicated(colnames(draw_vectors)) ||
       !setequal(colnames(draw_vectors), pair_names)) {
      stop("Bootstrap requires named bootstrap_corr_draws columns matching variable_names in lower-triangle order; no simulation fallback is performed")
    }
    draw_vectors <- draw_vectors[, pair_names, drop = FALSE]
    if(nrow(draw_vectors) > draws)
      draw_vectors <- draw_vectors[sample.int(nrow(draw_vectors), draws), , drop = FALSE]
  } else {
    draw_vectors <- draw_corr_vectors(mu, var_matrix, draws)
  }
  out_coef <- matrix(NA_real_, nrow(draw_vectors), length(ref_map$labels))
  counts <- c(invalid_correlation = 0L, repair_failed = 0L, fit_failed = 0L,
              nonfinite_coefficients = 0L)
  repaired <- 0L
  sign_aligned <- 0L
  for(i in seq_len(nrow(draw_vectors))) {
    vec <- as.numeric(draw_vectors[i, ])
    if(any(!is.finite(vec)) || any(abs(vec) >= 1)) {
      counts['invalid_correlation'] <- counts['invalid_correlation'] + 1L
      next
    }
    R <- lower_vector_to_symmetric(vec, diag = FALSE)
    diag(R) <- 1
    dimnames(R) <- list(variable_names, variable_names)
    pd <- tryCatch(repair_corr_matrix(R, method = pd_adjust, tol = pd_tol),
                   error = function(e) NULL)
    if(is.null(pd) || !sem_strict_chol(pd$matrix)$ok) {
      counts['repair_failed'] <- counts['repair_failed'] + 1L
      next
    }
    repaired <- repaired + as.integer(pd$adjusted)
    fit_i <- tryCatch(if(fit_method=="wls") synthesis_model_wls(model,pd$matrix,var_matrix) else
      model_fit(model_input = model, R = pd$matrix,method_null = method_null, N = N),
                      error = function(e) NULL)
    if(is.null(fit_i) || (!is.null(fit_i$convergence) && fit_i$convergence != 0) ||
       (!is.null(fit_i$S_mat) && !sem_valid_covariance(fit_i$S_mat))) {
      counts['fit_failed'] <- counts['fit_failed'] + 1L
      next
    }
    vec_i <- tryCatch(flatten_coefficients_by_labels(
      format_coefficients(fit_i$path_coefficients), ref_map$labels),
      error = function(e) rep(NA_real_, length(ref_map$labels)))
    if(any(!is.finite(vec_i))) {
      counts['nonfinite_coefficients'] <- counts['nonfinite_coefficients'] + 1L
      next
    }
    aligned <- align_sem_draw_signs(vec_i, ref_map$labels, fit_i, fitted_model)
    sign_aligned <- sign_aligned + as.integer(any(aligned != vec_i))
    out_coef[i, ] <- aligned
  }
  keep <- rowSums(is.finite(out_coef)) == ncol(out_coef)
  accepted <- sum(keep)
  total <- nrow(out_coef)
  source_ok <- method != "bootstrap" || is.null(mars_object$bootstrap_diagnostics) ||
    isTRUE(mars_object$bootstrap_diagnostics$sufficient)
  sufficient <- accepted >= 50L && accepted >= 0.8 * total && source_ok
  diagnostics <- list(method = method, requested = draws, attempted = total,
                      seed=seed,source_bootstrap=mars_object$bootstrap_diagnostics,
                      accepted = accepted, rejected = total - accepted,
                      repaired = repaired, sign_aligned = sign_aligned, failure_counts = counts,
                      success_rate = if(total) accepted/total else 0,
                      minimum_accepted = 50L, minimum_success_rate = 0.8,
                      sufficient = sufficient)
  note <- if(!sufficient) {
    "Resampling SEs withheld: require at least 50 admissible fits, an 80% success rate, and sufficient upstream bootstrap draws. Inspect se_diagnostics."
  } else if(accepted < total || repaired > 0) {
    "Resampling excluded invalid fits or repaired matrices; inspect se_diagnostics and assess sensitivity before interpreting SEs."
  } else NULL
  joint <- if(sufficient) stats::cov(out_coef[keep,,drop=FALSE]) else NULL
  covariance <- if(sufficient) split_cov_by_blocks(joint,ref_map$block_sizes) else NULL
  list(covariance = covariance,joint_covariance=joint,diagnostics = diagnostics, note = note)
}

coeff_ref_map <- function(coefficients) {
  block_sizes <- vapply(coefficients, nrow, integer(1))
  labs <- unlist(lapply(coefficients, function(df)
    paste(df$predictor, df$outcome, sep = "->")), use.names = FALSE)
  list(labels = labs, block_sizes = block_sizes)
}

flatten_coefficients_by_labels <- function(coefficients, labels) {
  map <- setNames(
    unlist(lapply(coefficients, function(df) df$estimate), use.names = FALSE),
    unlist(lapply(coefficients, function(df) paste(df$predictor, df$outcome, sep = "->")), use.names = FALSE)
  )
  as.numeric(map[labels])
}

split_cov_by_blocks <- function(cov_all, block_sizes) {
  if(length(block_sizes) == 0) return(NULL)
  idx_end <- cumsum(block_sizes)
  idx_start <- idx_end - block_sizes + 1
  lapply(seq_along(block_sizes), function(i)
    cov_all[idx_start[i]:idx_end[i], idx_start[i]:idx_end[i], drop = FALSE])
}

draw_corr_vectors <- function(mu, Sigma, n_draws) {
  Sigma <- as.matrix(Sigma)
  if(!is.numeric(Sigma) || !identical(dim(Sigma), c(length(mu), length(mu))) ||
     any(!is.finite(Sigma)) || !isTRUE(all.equal(Sigma, t(Sigma), check.attributes = FALSE)) ||
     !sem_valid_covariance(Sigma)) stop("Pooled correlation covariance must be finite, symmetric, positive semidefinite and match the correlation vector")
  Sigma <- (Sigma + t(Sigma)) / 2
  eig <- eigen(Sigma, symmetric = TRUE)
  vals <- pmax(eig$values, 0)
  L <- eig$vectors %*% diag(sqrt(vals), nrow = length(vals))
  Z <- matrix(stats::rnorm(length(mu) * n_draws), nrow = n_draws, ncol = length(mu))
  sweep(Z %*% t(L), 2, mu, "+")
}

# Unit-variance scaling leaves a sign ambiguity when no fixed directed path
# anchors a factor. Reorient those draws to the reference measurement pattern.
align_sem_draw_signs <- function(values, labels, fit, reference) {
  tab <- reference$directed_table
  if(is.null(tab) || is.null(fit$directed_table)) return(values)
  nodes <- unique(c(tab$from, tab$to))
  orientation <- stats::setNames(rep(1, length(nodes)), nodes)
  factors <- unique(tab$from[tab$is_measurement])
  fitted <- fit$directed_table
  for(factor in factors) {
    anchored <- !tab$free & tab$estimate != 0 & (tab$from == factor | tab$to == factor)
    if(any(anchored)) next
    rows <- which(tab$is_measurement & tab$from == factor)
    index <- match(tab$label[rows], fitted$label)
    if(anyNA(index)) next
    if(sum(tab$estimate[rows] * fitted$estimate[index]) < 0) orientation[factor] <- -1
  }
  index <- match(labels, paste(tab$from, tab$to, sep = "->"))
  if(anyNA(index)) return(values)
  unname(values * orientation[tab$from[index]] * orientation[tab$to[index]])
}
