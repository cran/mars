#' Standardized Report for Correlation Synthesis and Latent Factors
#'
#' Builds a standardized report object with pooled correlations, uncertainty,
#' heterogeneity summaries, latent-factor solution tables, publication-ready
#' tables, plot-ready matrices, reproducibility metadata, and limitations.
#'
#' @param mars_object A fitted object returned by \code{\link{mars}}.
#' @param factor_method One of \code{"none"}, \code{"efa"}, or \code{"cfa"}.
#' @param n_factors Number of factors when \code{factor_method = "efa"}.
#' @param cfa_model Lavaan-style latent model syntax when
#'   \code{factor_method = "cfa"}.
#' @param group_var Retained for compatibility. When supplied, the report
#'   explains that multi-group invariance testing is unavailable. Separate
#'   group synthesis and joint estimation are required.
#' @param loading_threshold Absolute-value threshold used to flag salient
#'   loadings in publication-ready tables.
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
#' @param missing_sensitivity Logical; if \code{TRUE}, computes pooled-correlation
#'   sensitivity across missing-correlation handling methods.
#' @param attenuation_sensitivity Logical; if \code{TRUE}, computes pooled-correlation
#'   sensitivity across attenuation settings.
#' @param reliability_scenarios Optional named list of reliability inputs used
#'   when \code{attenuation_sensitivity = TRUE}. Each element should be a valid
#'   \code{reliability} object (named vector or data frame).
#' @param pd_adjust Positive-definite repair for synthesized correlations:
#'   \code{"none"}, \code{"eigen_clip"}, or \code{"nearpd"}.
#' @param pd_tol Minimum eigenvalue tolerance used by
#'   \code{pd_adjust = "eigen_clip"}.
#' @param include_publication_bias Logical; if \code{TRUE}, attempts an Egger-type
#'   small-study-effects check.
#' @param vcov_source `"model"` or `"robust"` pooled-correlation covariance,
#'   used consistently for reported intervals and downstream factor inference.
#' @param ... Additional arguments passed to \code{\link{efa_from_synthesis}} or
#'   \code{\link{cfa_from_synthesis}}.
#' @details
#' Correlation intervals are pointwise normal intervals centered on each pooled
#' correlation, using the matched coefficient covariance; endpoints may exceed
#' `[-1,1]` under this approximation. Alternative pooling and repaired matrices
#' have no matched sampling covariance, so their intervals are NA. Heterogeneity
#' entries are between-study standard deviations, not sampling standard errors.
#'
#' CFA defaults to correlation-structure WLS when matched covariance is available.
#' The loading table distinguishes raw marker-scaled and standardized loadings;
#' salient CFA loadings use the standardized values. EFA communalities and implied
#' matrices include oblique factor correlations. Optional EFA loading uncertainty
#' and CFA WLS uncertainty are retained in the report tables and factor fit.
#'
#' Model-based leave-one-study-out influence refits the original synthesis
#' specification. Average/weighted pooling is recomputed on the reduced data.
#' Attenuation, missing-correlation and repair options are preserved.
#' Frobenius change measures the matrix-wide shift; maximum absolute
#' change measures the largest cell shift. Neither is a significance test. Failed
#' refits are labelled with NA shifts, estimability and reasons. Objects without
#' a stored model-refit specification cannot provide model-based study influence.
#'
#' Optional parallel analysis is descriptive sensitivity, not calibrated factor
#' retention inference. Multi-group invariance testing is unavailable: valid tests
#' require separately synthesized group matrices, their joint sampling covariance,
#' and shared-parameter estimation. Supplying `group_var` returns this explanation.
#' Publication-bias checks are exploratory and do not establish selective reporting.
#' See [path_model()] and [efa_from_synthesis()] for inference assumptions and limits.
#'
#' @returns An object of class \code{synthesis_report}.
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
#' report <- synthesis_factor_report(fit, factor_method = "efa", n_factors = 1)
#' summary(report)
#' }
#'
#' @export
synthesis_factor_report <- function(mars_object,
                                    factor_method = c("none", "efa", "cfa"),
                                    n_factors = 1L,
                                    cfa_model = NULL,
                                    group_var = NULL,
                                    loading_threshold = 0.30,
                                    synthesis_method = c("model", "average", "weighted"),
                                    synthesis_transform = c("none", "fisher_z"),
                                    missing_corr = c("available", "pairwise", "em"),
                                    attenuation = c("none", "correct"),
                                    reliability = NULL,
                                    reliability_missing = c("error", "skip", "impute_mean", "assume_1"),
                                    missing_sensitivity = FALSE,
                                    attenuation_sensitivity = FALSE,
                                    reliability_scenarios = NULL,
                                    pd_adjust = c("none", "eigen_clip", "nearpd"),
                                    pd_tol = 1e-8,
                                    include_publication_bias = TRUE,
                                    vcov_source=c("model","robust"),
                                    ...) {
  factor_method <- match.arg(factor_method)
  synthesis_method <- match.arg(synthesis_method)
  synthesis_transform <- match.arg(synthesis_transform)
  missing_corr <- match.arg(missing_corr)
  attenuation <- match.arg(attenuation)
  reliability_missing <- match.arg(reliability_missing)
  pd_adjust <- match.arg(pd_adjust)
  vcov_source<-match.arg(vcov_source)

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
  p <- ncol(R)
  var_mat <- model_stats[["var_matrix"]]

  se_ci <- sr_se_ci_matrices(var_mat = var_mat, p = p,R=R)
  heter <- sr_heterogeneity(mars_object = mars_object, p = p)

  factor_fit <- NULL
  factor_solution <- NULL
  fit_indices <- NULL
  residual_matrix <- matrix(NA_real_, nrow = p, ncol = p, dimnames = dimnames(R))
  implied_matrix <- matrix(NA_real_, nrow = p, ncol = p, dimnames = dimnames(R))

  if(factor_method == "efa") {
    factor_fit <- efa_from_synthesis(
      mars_object = mars_object,
      n_factors = n_factors,
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      missing_corr = missing_corr,
      attenuation = attenuation,
      reliability = reliability,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,vcov_source=vcov_source,
      ...
    )
    load <- as.matrix(unclass(factor_fit$fit$loadings))
    communalities <- factor_fit$communalities
    factor_solution <- data.frame(
      indicator = rownames(load),
      load,
      communality = communalities,
      uniqueness = as.numeric(factor_fit$fit$uniquenesses),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if(!is.null(factor_fit$loading_se)) for(j in seq_len(ncol(load))) {
      factor_solution[[paste0(colnames(load)[j],"_se")]] <- factor_fit$loading_se[,j]
      factor_solution[[paste0(colnames(load)[j],"_ci_lower")]] <- load[,j]-stats::qnorm(.975)*factor_fit$loading_se[,j]
      factor_solution[[paste0(colnames(load)[j],"_ci_upper")]] <- load[,j]+stats::qnorm(.975)*factor_fit$loading_se[,j]
    }
    fit_indices <- data.frame(
      chi_square = sr_scalar_or_na(factor_fit$fit$STATISTIC),
      df = sr_scalar_or_na(factor_fit$fit$dof),
      p_value = sr_scalar_or_na(factor_fit$fit$PVAL),
      stringsAsFactors = FALSE
    )
    implied <- factor_fit$implied_matrix
    dimnames(implied) <- dimnames(R)
    implied_matrix <- implied
    residual_matrix <- R - implied
  }

  if(factor_method == "cfa") {
    if(is.null(cfa_model) || !nzchar(cfa_model)) {
      stop("cfa_model must be provided when factor_method = 'cfa'")
    }
    factor_fit <- cfa_from_synthesis(
      mars_object = mars_object,
      model = cfa_model,
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      missing_corr = missing_corr,
      attenuation = attenuation,
      reliability = reliability,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,vcov_source=vcov_source,
      ...
    )
    dtab <- factor_fit$fit_measures$directed_table
    if(!is.null(dtab) && nrow(dtab) > 0) {
      loads <- factor_fit$standardized_loadings
      factor_solution <- loads
    }
    fit_indices <- data.frame(
      chi_square = as.numeric(factor_fit$fit_measures$Model[["Chi2"]]),
      df = as.numeric(factor_fit$fit_measures$Model[["df"]]),
      p_value = as.numeric(factor_fit$fit_measures$Model[["pvalue"]]),
      CFI = as.numeric(factor_fit$fit_measures$CFI),
      TLI = as.numeric(factor_fit$fit_measures$TLI),
      RMSEA = as.numeric(factor_fit$fit_measures$RMSEA),
      SRMR = as.numeric(factor_fit$fit_measures$SRMR),
      stringsAsFactors = FALSE
    )
    if(!is.null(factor_fit$fit_measures$C_mat)) {
      implied_matrix <- factor_fit$fit_measures$C_mat
      residual_matrix <- R - implied_matrix
      dimnames(residual_matrix) <- dimnames(R)
      dimnames(implied_matrix) <- dimnames(R)
    }
  }

  multi_group <- NULL
  if(factor_method == "cfa" && !is.null(group_var)) {
    multi_group <- sr_multi_group_cfa_compare(
      mars_object = mars_object,
      group_var = group_var,
      cfa_model = cfa_model,
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      missing_corr = missing_corr,
      attenuation = attenuation,
      reliability = reliability,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,
      ...
    )
  }

  pooled_tbl <- sr_matrix_long(R, se_ci$se, se_ci$ci_lower, se_ci$ci_upper,
                               value_name = "pooled_r")
  heter_tbl <- sr_matrix_long(heter$heter_matrix, value_name = "heterogeneity")

  loading_tbl <- sr_loading_table(
    factor_solution = factor_solution,
    threshold = loading_threshold
  )

  influence <- sr_leave_one_out(
    mars_object = mars_object,
    R_full = R,
    method = synthesis_method,
    transform = synthesis_transform,
    extraction=list(missing_corr=missing_corr,attenuation=attenuation,reliability=reliability,
      reliability_missing=reliability_missing,pd_adjust=pd_adjust,pd_tol=pd_tol,vcov_source=vcov_source)
  )

  missing_sens <- NULL
  if(isTRUE(missing_sensitivity)) {
    missing_sens <- sr_missing_sensitivity(
      mars_object = mars_object,
      variable_names = mars_object[["variable_names"]],
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      attenuation = attenuation,
      reliability = reliability,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,
      baseline_method = missing_corr
    )
  }

  attn_sens <- NULL
  if(isTRUE(attenuation_sensitivity)) {
    attn_sens <- sr_attenuation_sensitivity(
      mars_object = mars_object,
      variable_names = mars_object[["variable_names"]],
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      missing_corr = missing_corr,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_tol = pd_tol,
      baseline_R = R,
      reliability = reliability,
      reliability_scenarios = reliability_scenarios
    )
  }

  pub_bias <- NULL
  if(isTRUE(include_publication_bias) &&
     exists("pb_extract_model_inputs", mode = "function") &&
     exists("pb_egger_test", mode = "function")) {
    pub_bias <- tryCatch({
      ex <- pb_extract_model_inputs(mars_object)
      pb_egger_test(ex$yi, ex$vi, pb_egger_clusters(mars_object,ex),mean_design=ex$X)
    }, error = function(e) {
      list(ok = FALSE, message = e$message)
    })
  }

  reproducibility <- list(
    call = if(!is.null(mars_object$call)) paste(deparse(mars_object$call), collapse = " ") else NULL,
    package_version = as.character(utils::packageVersion("mars")),
    seed = if(!is.null(factor_fit$se_diagnostics$seed)) factor_fit$se_diagnostics$seed else NA_integer_,
    convergence_warnings = sr_convergence_warnings(mars_object, factor_fit)
  )

  limitations <- list(
    factor_inference = "CFA WLS inference uses the matched estimated correlation sampling covariance. Descriptive fits and EFA have no sample-size-based global fit tests. Alternative pooling/repair has no matched sampling covariance; its SEs and CIs are unavailable.",
    dependence_assumptions = "Assumes modeled within-study dependence and random-effects structure are correctly specified for synthesized correlations.",
    small_study_publication_bias = if(is.null(pub_bias)) {
      "Not assessed."
    } else if(isTRUE(pub_bias$ok)) {
      paste0("Egger-type check p-value: ", signif(pub_bias$p_value, 4), ".")
    } else {
      paste0("Attempted but unavailable: ", pub_bias$message)
    },
    sensitivity_results = sr_sensitivity_text(influence$summary)
  )
  if(!is.null(missing_sens) && is.data.frame(missing_sens$comparison) && nrow(missing_sens$comparison) > 0) {
    limitations$missing_data_sensitivity <- paste(
      "Missing-correlation sensitivity (vs", missing_corr, "):",
      paste(
        apply(
          missing_sens$comparison[, c("method", "frobenius_change", "max_abs_change"), drop = FALSE],
          1,
          function(rw) paste0(rw[1], " (F=", signif(as.numeric(rw[2]), 4), ", max|\u0394|=", signif(as.numeric(rw[3]), 4), ")")
        ),
        collapse = "; "
      )
    )
  }
  if(!is.null(attn_sens) && is.data.frame(attn_sens$comparison) && nrow(attn_sens$comparison) > 0) {
    limitations$attenuation_sensitivity <- paste(
      "Attenuation sensitivity:",
      paste(
        apply(
          attn_sens$comparison[, c("scenario", "frobenius_change", "max_abs_change"), drop = FALSE],
          1,
          function(rw) paste0(rw[1], " (F=", signif(as.numeric(rw[2]), 4), ", max|\u0394|=", signif(as.numeric(rw[3]), 4), ")")
        ),
        collapse = "; "
      )
    )
  }

  out <- list(
    pooled_R = R,
    se_matrix = se_ci$se,
    ci_lower_matrix = se_ci$ci_lower,
    ci_upper_matrix = se_ci$ci_upper,
    heterogeneity_matrix = heter$heter_matrix,
    heterogeneity_cov = heter$heter_cov,
    model_decisions = list(
      synthesis_method = synthesis_method,
      synthesis_transform = synthesis_transform,
      missing_corr = missing_corr,
      attenuation = attenuation,
      reliability_missing = reliability_missing,
      pd_adjust = pd_adjust,
      pd_adjusted = model_stats$synthesis$pd_adjusted,
      vcov_source=vcov_source,
      missingness_handling = mars_object$missing_data$method
    ),
    factor_solution = factor_solution,
    factor_correlations = factor_fit$factor_correlations,
    fit_indices = fit_indices,
    multi_group = multi_group,
    missing_sensitivity = missing_sens,
    attenuation_sensitivity = attn_sens,
    publication_tables = list(
      pooled_correlation = pooled_tbl,
      heterogeneity = heter_tbl,
      factor_loadings = loading_tbl
    ),
    plots = list(
      pooled_R = R,
      implied_R = implied_matrix,
      heterogeneity = heter$heter_matrix,
      residuals = residual_matrix,
      influence = influence$summary,
      influence_detail = influence$detail
    ),
    reproducibility = reproducibility,
    limitations = limitations,
    publication_bias_check = pub_bias,
    factor_method = factor_method,
    factor_fit = factor_fit,
    call = match.call()
  )
  class(out) <- "synthesis_report"
  out
}

sr_se_ci_matrices <- function(var_mat, p,R) {
  empty <- matrix(NA_real_, nrow = p, ncol = p)
  if(is.null(var_mat) || !is.matrix(var_mat)) {
    diag(empty) <- 0
    interval <- empty;diag(interval)<-1
    return(list(se = empty, ci_lower = interval, ci_upper = interval))
  }
  se_vec <- sqrt(pmax(diag(var_mat), 0))
  se <- lower_vector_to_symmetric(se_vec, diag = FALSE)
  diag(se) <- 0
  ci_l <- R-stats::qnorm(.975)*se
  ci_u <- R+stats::qnorm(.975)*se
  diag(ci_l) <- diag(ci_u) <- 1
  list(se = se, ci_lower = ci_l, ci_upper = ci_u)
}

sr_heterogeneity <- function(mars_object, p) {
  tau <- mars_object[["est_values"]][["Tau"]]
  if(is.null(tau)) {
    return(list(
      heter_matrix = matrix(NA_real_, nrow = p, ncol = p),
      heter_cov = NULL
    ))
  }
  tau <- as.matrix(tau)
  v <- sqrt(pmax(diag(tau), 0))
  hm <- tryCatch(lower_vector_to_symmetric(v, diag = FALSE), error = function(e) matrix(NA_real_, nrow = p, ncol = p))
  diag(hm) <- NA_real_
  list(heter_matrix = hm, heter_cov = tau)
}

sr_matrix_long <- function(mat, se = NULL, ci_l = NULL, ci_u = NULL, value_name = "value") {
  if(is.null(mat) || !is.matrix(mat)) {
    return(data.frame())
  }
  if(is.null(rownames(mat))) rownames(mat) <- paste0("V", seq_len(nrow(mat)))
  if(is.null(colnames(mat))) colnames(mat) <- paste0("V", seq_len(ncol(mat)))
  idx <- which(upper.tri(mat), arr.ind = TRUE)
  out <- data.frame(
    var1 = rownames(mat)[idx[, 1]],
    var2 = colnames(mat)[idx[, 2]],
    stringsAsFactors = FALSE
  )
  out[[value_name]] <- mat[idx]
  if(!is.null(se) && is.matrix(se)) out$se <- se[idx]
  if(!is.null(ci_l) && is.matrix(ci_l)) out$ci_lower <- ci_l[idx]
  if(!is.null(ci_u) && is.matrix(ci_u)) out$ci_upper <- ci_u[idx]
  out
}

sr_loading_table <- function(factor_solution, threshold = 0.30) {
  if(is.null(factor_solution) || !is.data.frame(factor_solution) || nrow(factor_solution) == 0) {
    return(data.frame())
  }
  out <- factor_solution
  num_cols <- vapply(out, is.numeric, logical(1))
  if("communality" %in% names(out)) {
    load_cols <- setdiff(names(out)[num_cols], c("communality", "uniqueness"))
    load_cols <- load_cols[!grepl("_(se|ci_lower|ci_upper)$",load_cols)]
    out$salient <- apply(abs(as.matrix(out[, load_cols, drop = FALSE])) >= threshold, 1, any)
  } else if("loading" %in% names(out)) {
    out$salient <- abs(if("standardized_loading" %in% names(out)) out$standardized_loading else out$loading) >= threshold
  } else {
    out$salient <- NA
  }
  out
}

sr_scalar_or_na <- function(x) {
  if(is.null(x) || length(x) == 0 || !is.finite(as.numeric(x)[1])) {
    return(NA_real_)
  }
  as.numeric(x)[1]
}

sr_leave_one_out <- function(mars_object, R_full, method, transform,extraction=list()) {
  dat <- mars_object[["data"]]
  if(!is.data.frame(dat)) return(list(summary = data.frame(), detail = data.frame()))
  study_col <- mars_object[["study_id"]]
  if(is.null(study_col) || !study_col %in% names(dat)) {
    exclude_cols <- c(mars_object[["effect_size_name"]], mars_object[["effect_id"]],
                      mars_object[["sample_size_name"]])
    candidate_cols <- setdiff(names(dat), exclude_cols)
    repeated <- vapply(candidate_cols, function(nm) anyDuplicated(dat[[nm]]) > 0, logical(1))
    study_col <- candidate_cols[repeated][1]
  }
  if(is.null(study_col) || !study_col %in% names(dat)) return(list(summary = data.frame(), detail = data.frame()))
  studies <- unique(dat[[study_col]])
  if(length(studies) < 2) return(list(summary = data.frame(), detail = data.frame()))
  refit <- mars_object$cor_synthesis_args
  if(method=="model" && is.null(refit)) return(list(summary=data.frame(),detail=data.frame(),
    note="Study influence unavailable: original correlation-synthesis refit specification is required."))

  idx <- which(upper.tri(R_full), arr.ind = TRUE)
  pair_lbl <- paste0(rownames(R_full)[idx[, 1]], " ~~ ", colnames(R_full)[idx[, 2]])

  out <- lapply(studies, function(st) {
    keep <- dat[[study_col]] != st
    tmp <- mars_object
    tmp$data <- dat[keep, , drop = FALSE]
    error <- NULL
    R_loo <- tryCatch({
      if(method=="model") {
        args <- refit
        args$data <- args$data[as.character(args$data[[args$studyID]])!=as.character(st),,drop=FALSE]
        tmp <- do.call(mars,args)
      }
      do.call(extract_model,c(list(model=tmp,variable_names=tmp$variable_names,
        synthesis_method=method,synthesis_transform=transform),extraction))$beta_matrix
    },error=function(e) {error <<- conditionMessage(e);NULL})
    if(is.null(R_loo)) return(list(summary=data.frame(study=as.character(st),
      frobenius_change=NA_real_,max_abs_change=NA_real_,estimable=FALSE,reason=error),
      detail=data.frame(study=as.character(st),pair=pair_lbl,abs_delta=NA_real_)))
    sum_row <- data.frame(
      study = as.character(st),
      frobenius_change = sqrt(sum((R_full - R_loo)^2, na.rm = TRUE)),
      max_abs_change = max(abs(R_full - R_loo), na.rm = TRUE),
      estimable=TRUE,reason=NA_character_,
      stringsAsFactors = FALSE
    )
    delta <- R_full - R_loo
    det_row <- data.frame(
      study = as.character(st),
      pair = pair_lbl,
      abs_delta = abs(delta[idx]),
      stringsAsFactors = FALSE
    )
    list(summary = sum_row, detail = det_row)
  })
  list(
    summary = do.call(rbind, lapply(out, `[[`, "summary")),
    detail = do.call(rbind, lapply(out, `[[`, "detail"))
  )
}

sr_convergence_warnings <- function(mars_object, factor_fit) {
  w <- character(0)
  if(!is.null(mars_object$convergence) && is.numeric(mars_object$convergence) &&
     mars_object$convergence != 0) {
    w <- c(w, paste0("mars_object convergence code: ", mars_object$convergence))
  }
  if(inherits(factor_fit, "cfa_mars") &&
     !is.null(factor_fit$fit_measures$convergence) &&
     factor_fit$fit_measures$convergence != 0) {
    w <- c(w, paste0("cfa convergence code: ", factor_fit$fit_measures$convergence))
  }
  unique(w)
}

sr_sensitivity_text <- function(influence) {
  if(!is.data.frame(influence) || nrow(influence) == 0) {
    return("Leave-one-study-out influence was not available.")
  }
  good <- is.finite(influence$frobenius_change)&is.finite(influence$max_abs_change)
  if(!any(good)) return("Leave-one-study-out influence was unavailable: all refits failed.")
  influence <- influence[good,,drop=FALSE]
  paste0(
    "Leave-one-study-out max Frobenius change = ",
    signif(max(influence$frobenius_change, na.rm = TRUE), 4),
    "; max absolute cell change = ",
    signif(max(influence$max_abs_change, na.rm = TRUE), 4), "."
  )
}

sr_missing_sensitivity <- function(mars_object, variable_names, synthesis_method,
                                   synthesis_transform, pd_adjust, pd_tol,
                                   attenuation = "none", reliability = NULL,
                                   reliability_missing = "error",
                                   baseline_method = "available") {
  methods <- c("available", "pairwise", "em")
  mats <- setNames(vector("list", length(methods)), methods)
  for(mm in methods) {
    ms <- tryCatch(
      extract_model(
        model = mars_object,
        variable_names = variable_names,
        synthesis_method = synthesis_method,
        synthesis_transform = synthesis_transform,
        missing_corr = mm,
        attenuation = attenuation,
        reliability = reliability,
        reliability_missing = reliability_missing,
        pd_adjust = pd_adjust,
        pd_tol = pd_tol
      ),
      error = function(e) NULL
    )
    mats[[mm]] <- if(is.null(ms)) NULL else ms$beta_matrix
  }
  base_mat <- mats[[baseline_method]]
  if(is.null(base_mat)) {
    return(list(matrices = mats, comparison = data.frame()))
  }
  comp <- lapply(methods, function(mm) {
    m <- mats[[mm]]
    if(is.null(m)) {
      data.frame(method = mm, frobenius_change = NA_real_, max_abs_change = NA_real_, stringsAsFactors = FALSE)
    } else {
      data.frame(
        method = mm,
        frobenius_change = sqrt(sum((base_mat - m)^2, na.rm = TRUE)),
        max_abs_change = max(abs(base_mat - m), na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  })
  list(matrices = mats, comparison = do.call(rbind, comp))
}

sr_attenuation_sensitivity <- function(mars_object, variable_names, synthesis_method,
                                       synthesis_transform, missing_corr,
                                       reliability_missing,
                                       pd_adjust, pd_tol,
                                       baseline_R,
                                       reliability = NULL,
                                       reliability_scenarios = NULL) {
  scenarios <- list(
    none = list(attenuation = "none", reliability = NULL)
  )
  if(!is.null(reliability)) {
    scenarios[["correct_current"]] <- list(attenuation = "correct", reliability = reliability)
  }
  if(is.list(reliability_scenarios) && length(reliability_scenarios) > 0) {
    nm <- names(reliability_scenarios)
    if(is.null(nm)) nm <- paste0("scenario_", seq_along(reliability_scenarios))
    for(i in seq_along(reliability_scenarios)) {
      scenarios[[paste0("correct_", nm[i])]] <- list(
        attenuation = "correct",
        reliability = reliability_scenarios[[i]]
      )
    }
  }

  mats <- list()
  rows <- lapply(names(scenarios), function(sc) {
    cfg <- scenarios[[sc]]
    ms <- tryCatch(
      extract_model(
        model = mars_object,
        variable_names = variable_names,
        synthesis_method = synthesis_method,
        synthesis_transform = synthesis_transform,
        missing_corr = missing_corr,
        attenuation = cfg$attenuation,
        reliability = cfg$reliability,
        reliability_missing = reliability_missing,
        pd_adjust = pd_adjust,
        pd_tol = pd_tol
      ),
      error = function(e) NULL
    )
    if(is.null(ms) || !is.matrix(ms$beta_matrix)) {
      mats[[sc]] <<- NULL
      data.frame(
        scenario = sc,
        attenuation = cfg$attenuation,
        frobenius_change = NA_real_,
        max_abs_change = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      m <- ms$beta_matrix
      mats[[sc]] <<- m
      data.frame(
        scenario = sc,
        attenuation = cfg$attenuation,
        frobenius_change = sqrt(sum((baseline_R - m)^2, na.rm = TRUE)),
        max_abs_change = max(abs(baseline_R - m), na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  })
  list(matrices = mats, comparison = do.call(rbind, rows))
}

sr_multi_group_cfa_compare <- function(mars_object, group_var, cfa_model,
                                       synthesis_method, synthesis_transform, missing_corr,
                                       attenuation = "none", reliability = NULL,
                                       reliability_missing = "error",
                                       pd_adjust, pd_tol, ...) {
  list(ok = FALSE, group_var = group_var,
       message = paste("Multi-group invariance is unavailable: valid testing requires",
                       "separately synthesized group matrices and their sampling covariances,",
                       "then joint estimation with shared free loadings. Subsetting the data",
                       "does not refit a MARS model. Fit each group separately and use a",
                       "validated multi-group MASEM implementation."),
       fit_by_group = data.frame(), delta = data.frame(),
       configural_fits = list(), metric_fits = list())
}

#' @rdname synthesis_factor_report
#' @param object An object of class `"synthesis_report"`.
#' @param ... Additional arguments reserved for future summary methods.
#' @export
summary.synthesis_report <- function(object, ...) {
  object
}

# Extract fitted raw-scale covariance parameters; never infer residuals as
# 1-loading^2, which would be wrong for non-unit or cross-loading models.
sr_path_covariance_data <- function(fit, latent, observed) {
  S <- fit$fit_measures$S_mat
  empty <- list(edges = data.frame(from=character(), to=character(), value=numeric()),
                residuals = data.frame(node=character(), value=numeric()),
                variances = data.frame(node=character(), value=numeric(), fixed=logical()))
  if(!is.matrix(S) || is.null(rownames(S))) return(empty)
  latent <- intersect(latent, rownames(S))
  observed <- intersect(observed, rownames(S))
  if(length(latent) > 1) {
    ij <- utils::combn(latent, 2)
    values <- S[cbind(match(ij[1, ], rownames(S)), match(ij[2, ], colnames(S)))]
    keep <- is.finite(values) & values != 0
    empty$edges <- data.frame(from=ij[1,keep], to=ij[2,keep], value=values[keep])
  }
  empty$residuals <- data.frame(node=observed, value=diag(S)[match(observed, rownames(S))])
  free <- fit$fit_measures$wls_spec$free_params
  fixed <- vapply(latent, function(node) {
    j <- match(node, rownames(S))
    if(is.null(free)) return(FALSE)
    !any(free$matrix == "S" & free$row == j & free$col == j)
  }, logical(1))
  empty$variances <- data.frame(node=latent, value=diag(S)[match(latent, rownames(S))], fixed=fixed)
  empty
}

#' @rdname synthesis_factor_report
#' @param x An object of class `"synthesis_report"`.
#' @param digits Number of digits used when printing numeric tables.
#' @param ... Additional arguments passed through to lower-level plotting or printing functions where relevant.
#' @export
print.synthesis_report <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("Synthesis Factor Report\n")
  cat("Pooled correlation matrix dimension:", nrow(x$pooled_R), "x", ncol(x$pooled_R), "\n")
  cat("Factor method:", x$factor_method, "\n")
  cat("Model decisions:\n")
  cat("  method:", x$model_decisions$synthesis_method, "\n")
  cat("  transform:", x$model_decisions$synthesis_transform, "\n")
  cat("  missing_corr:", x$model_decisions$missing_corr, "\n")
  cat("  attenuation:", x$model_decisions$attenuation, "\n")
  cat("  pd_adjust:", x$model_decisions$pd_adjust,
      "| adjusted:", x$model_decisions$pd_adjusted, "\n")
  if(!is.null(x$fit_indices)) {
    cat("\nFit indices:\n")
    print(x$fit_indices, row.names = FALSE, digits = digits)
  }
  if(!is.null(x$publication_tables$factor_loadings) &&
     nrow(x$publication_tables$factor_loadings) > 0) {
    cat("\nFactor loadings table:\n")
    print(x$publication_tables$factor_loadings, row.names = FALSE, digits = digits)
  }
  if(!is.null(x$multi_group) && is.list(x$multi_group) && isTRUE(x$multi_group$ok)) {
    cat("\nMulti-group (configural vs metric):\n")
    print(x$multi_group$delta, row.names = FALSE, digits = digits)
  }
  if(!is.null(x$missing_sensitivity) && is.data.frame(x$missing_sensitivity$comparison)) {
    cat("\nMissing-correlation sensitivity:\n")
    print(x$missing_sensitivity$comparison, row.names = FALSE, digits = digits)
  }
  if(!is.null(x$attenuation_sensitivity) && is.data.frame(x$attenuation_sensitivity$comparison)) {
    cat("\nAttenuation sensitivity:\n")
    print(x$attenuation_sensitivity$comparison, row.names = FALSE, digits = digits)
  }
  if(!is.null(x$multi_group) && !isTRUE(x$multi_group$ok)) cat("\n", x$multi_group$message, "\n")
  cat("\nFactor inference:\n", x$limitations$factor_inference, "\n")
  cat("\nSensitivity:\n", x$limitations$sensitivity_results, "\n")
  invisible(x)
}

#' @rdname synthesis_factor_report
#' @param x An object of class `"synthesis_report"`.
#' @param type Plot type to display. One of `"pooled_r"`, `"heterogeneity"`,
#'   `"residuals"`, `"calibration"`, `"loadings"`, `"path"`, `"influence"`,
#'   `"influence_heatmap"`, or `"invariance"`.
#' @param main Optional plot title.
#' @param main_adj Horizontal title alignment in `[0, 1]`.
#' @param main_line Optional title line. If `NULL`, the graphics default is used.
#' @param invariance_legend_position Legend position for the invariance plot, or `"none"` to suppress it.
#' @param invariance_legend_title Optional legend title for the invariance plot.
#' @param path_center_latent Logical; if `TRUE`, center latent nodes above their indicators in path diagrams.
#' @param path_latent_x Optional numeric vector of x positions for latent variables in the path diagram.
#' @param path_observed_x Optional numeric vector of x positions for observed indicators in the path diagram.
#' @param path_latent_span Numeric length-2 vector giving the horizontal span used for latent nodes when positions are generated automatically.
#' @param path_observed_span Numeric length-2 vector giving the horizontal span used for observed nodes when positions are generated automatically.
#' @param path_latent_y Vertical position for latent nodes in the path diagram.
#' @param path_observed_y Vertical position for observed nodes in the path diagram.
#' @param path_latent_cex Text scaling for latent-node labels.
#' @param path_observed_cex Text scaling for observed-node labels.
#' @param path_arrow_col Arrow color for the path diagram.
#' @param path_arrow_lwd Arrow line width for the path diagram.
#' @param path_arrow_length Arrowhead length for the path diagram.
#' @param path_loading_cex Text scaling for path loading labels.
#' @param path_latent_min_gap Minimum horizontal spacing enforced between latent nodes when positions are generated automatically.
#' @param path_covariances Show nonzero latent covariances in CFA path plots.
#' @param path_residuals Show observed-indicator residual variance loops in CFA path plots.
#' @param path_factor_variances Show latent variances in a caption, marking fixed values.
#' @param path_digits Number of decimal places for CFA path parameter labels.
#'   Labels use the fitted (unstandardized) parameter scale. Unit factor
#'   variances make factor covariances equal correlations. Latent variances
#'   are disturbance variances when structural regressions predict factors.
#' @param ... Additional graphical arguments passed to the underlying plotting functions.
#' @export
plot.synthesis_report <- function(x,
                                  type = c("pooled_r", "heterogeneity", "residuals", "calibration", "loadings", "path", "influence", "influence_heatmap", "invariance"),
                                  main = NULL,
                                  main_adj = 0.5,
                                  main_line = NULL,
                                  invariance_legend_position = "bottomleft",
                                  invariance_legend_title = NULL,
                                  path_center_latent = TRUE,
                                  path_latent_x = NULL,
                                  path_observed_x = NULL,
                                  path_latent_span = c(0.2, 0.8),
                                  path_observed_span = c(0.1, 0.9),
                                  path_latent_y = 0.8,
                                  path_observed_y = 0.2,
                                  path_latent_cex = 1,
                                  path_observed_cex = 0.9,
                                  path_arrow_col = "gray40",
                                  path_arrow_lwd = 1,
                                  path_arrow_length = 0.08,
                                  path_loading_cex = 0.75,
                                  path_latent_min_gap = 0.06,
                                  path_covariances = TRUE,
                                  path_residuals = TRUE,
                                  path_factor_variances = TRUE,
                                  path_digits = 3,
                                  ...) {
  type <- match.arg(type)
  if(type %in% c("pooled_r", "heterogeneity", "residuals")) {
    mat <- switch(type,
                  pooled_r = x$plots$pooled_R,
                  heterogeneity = x$plots$heterogeneity,
                  residuals = x$plots$residuals)
    if(is.null(mat) || !is.matrix(mat)) stop("Requested matrix plot is unavailable.")
    mm <- mat
    mm[!is.finite(mm)] <- NA_real_
    legend_title <- switch(type,
                           pooled_r = "Correlation",
                           heterogeneity = "Heterogeneity",
                           residuals = "Residual")
    sr_plot_matrix_heatmap(
      mm = mm,
      main = if(is.null(main)) paste("Heatmap:", type) else main,
      main_adj = main_adj,
      main_line = main_line,
      legend_title = legend_title,
      palette = if(type == "heterogeneity") "sequential" else "diverging"
    )
    return(invisible(mm))
  }

  if(type == "influence") {
    inf <- x$plots$influence
    if(is.null(inf) || !is.data.frame(inf) || nrow(inf) == 0) stop("Influence results are unavailable.")
    graphics::plot(seq_len(nrow(inf)), inf$frobenius_change, type = "b", pch = 19,
                   xaxt = "n", xlab = "Left-out study", ylab = "Frobenius change",
                   main = "", ...)
    title_args <- list(main = if(is.null(main)) "Leave-One-Study-Out Influence" else main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    graphics::axis(1, at = seq_len(nrow(inf)), labels = inf$study, las = 2, cex.axis = 0.7)
    return(invisible(inf))
  }

  if(type == "influence_heatmap") {
    det <- x$plots$influence_detail
    if(is.null(det) || !is.data.frame(det) || nrow(det) == 0) stop("Influence detail is unavailable.")
    studies <- unique(det$study)
    pairs <- unique(det$pair)
    m <- matrix(NA_real_, nrow = length(studies), ncol = length(pairs),
                dimnames = list(studies, pairs))
    for(i in seq_len(nrow(det))) {
      m[det$study[i], det$pair[i]] <- det$abs_delta[i]
    }
    sr_plot_matrix_heatmap(
      mm = m,
      main = if(is.null(main)) "Influence Heatmap |\u0394r| (LOSO)" else main,
      main_adj = main_adj,
      main_line = main_line,
      legend_title = "|\u0394r|",
      palette = "sequential"
    )
    return(invisible(m))
  }

  if(type == "calibration") {
    obs <- x$plots$pooled_R
    imp <- x$plots$implied_R
    if(is.null(obs) || is.null(imp) || !is.matrix(obs) || !is.matrix(imp) || all(!is.finite(imp))) {
      stop("Calibration plot requires an implied correlation matrix (EFA/CFA report).")
    }
    idx <- upper.tri(obs)
    xval <- as.numeric(imp[idx])
    yval <- as.numeric(obs[idx])
    ok <- is.finite(xval) & is.finite(yval)
    xval <- xval[ok]
    yval <- yval[ok]
    graphics::plot(xval, yval, pch = 19, col = "#1F4E79",
                   xlab = "Implied correlation", ylab = "Observed pooled correlation",
                   main = "", ...)
    title_args <- list(main = if(is.null(main)) "Calibration: Observed vs Implied" else main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    graphics::abline(a = 0, b = 1, lty = 2, col = "gray40")
    if(length(xval) > 2) {
      fit <- stats::lowess(xval, yval, f = 2/3)
      graphics::lines(fit$x, fit$y, col = "#B22222", lwd = 2)
    }
    return(invisible(data.frame(implied = xval, observed = yval)))
  }

  if(type == "loadings") {
    tab <- x$publication_tables$factor_loadings
    if(is.null(tab) || !is.data.frame(tab) || nrow(tab) == 0) stop("Loading table is unavailable.")
    if("loading" %in% names(tab)) {
      graphics::barplot(height = tab$loading, names.arg = paste(tab$factor, tab$indicator, sep = ":"), las = 2,
                        ylab = "Loading", main = "", ...)
      title_args <- list(main = if(is.null(main)) "CFA Loadings" else main, adj = main_adj)
      if(!is.null(main_line)) title_args$line <- main_line
      do.call(graphics::title, title_args)
    } else {
      load_cols <- setdiff(names(tab), c("indicator", "communality", "uniqueness", "salient"))
      load_mat <- as.matrix(tab[, load_cols, drop = FALSE])
      graphics::matplot(load_mat, type = "h", lty = 1, lwd = 2,
                        main = "",
                        ylab = "Loading", xaxt = "n", ...)
      title_args <- list(main = if(is.null(main)) "EFA Loadings" else main, adj = main_adj)
      if(!is.null(main_line)) title_args$line <- main_line
      do.call(graphics::title, title_args)
      graphics::axis(1, at = seq_len(nrow(load_mat)), labels = tab$indicator, las = 2, cex.axis = 0.7)
    }
    return(invisible(tab))
  }

  if(type == "path") {
    if(!inherits(x$factor_fit, "cfa_mars")) stop("Path diagram is only available for CFA reports.")
    dtab <- x$factor_fit$fit_measures$directed_table
    loads <- dtab[dtab$is_measurement, c("from", "to", "estimate"), drop = FALSE]
    if(nrow(loads) == 0) stop("No CFA loading paths available for diagram.")
    latent <- unique(loads$from)
    obs <- unique(loads$to)
    if(length(path_digits) != 1L || !is.numeric(path_digits) ||
       !is.finite(path_digits) || path_digits < 0 || path_digits != floor(path_digits) || path_digits > 15) {
      stop("path_digits must be an integer between 0 and 15.")
    }
    covariance <- sr_path_covariance_data(x$factor_fit, latent, obs)
    label <- function(value) formatC(value, format = "f", digits = path_digits)
    if(!is.numeric(path_latent_span) || length(path_latent_span) != 2L || any(!is.finite(path_latent_span))) {
      stop("path_latent_span must be a numeric vector of length 2.")
    }
    if(!is.numeric(path_observed_span) || length(path_observed_span) != 2L || any(!is.finite(path_observed_span))) {
      stop("path_observed_span must be a numeric vector of length 2.")
    }
    path_latent_span <- sort(path_latent_span)
    path_observed_span <- sort(path_observed_span)

    if(is.null(path_observed_x)) {
      x_obs <- seq(path_observed_span[1], path_observed_span[2], length.out = length(obs))
    } else {
      if(!is.numeric(path_observed_x) || length(path_observed_x) != length(obs) || any(!is.finite(path_observed_x))) {
        stop("path_observed_x must be numeric with one value per observed indicator.")
      }
      x_obs <- as.numeric(path_observed_x)
    }
    names(x_obs) <- obs

    if(is.null(path_latent_x)) {
      if(isTRUE(path_center_latent)) {
        x_lat_raw <- vapply(latent, function(lat) {
          children <- unique(loads$to[loads$from == lat])
          mean(x_obs[children], na.rm = TRUE)
        }, numeric(1))
        x_lat <- sr_spread_positions(
          x = x_lat_raw,
          min_gap = path_latent_min_gap,
          lower = path_latent_span[1],
          upper = path_latent_span[2]
        )
      } else {
        x_lat <- seq(path_latent_span[1], path_latent_span[2], length.out = length(latent))
      }
    } else {
      if(!is.numeric(path_latent_x) || length(path_latent_x) != length(latent) || any(!is.finite(path_latent_x))) {
        stop("path_latent_x must be numeric with one value per latent construct.")
      }
      x_lat <- as.numeric(path_latent_x)
    }
    names(x_lat) <- latent

    graphics::plot(NA, NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
                   main = "", ...)
    title_args <- list(main = if(is.null(main)) "CFA Path Diagram" else main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    graphics::text(x_lat, rep(path_latent_y, length(latent)), labels = latent, cex = path_latent_cex)
    graphics::text(x_obs, rep(path_observed_y, length(obs)), labels = obs, cex = path_observed_cex)
    y_from <- path_latent_y - 0.05
    y_to <- path_observed_y + 0.05
    label_y <- (y_from + y_to) / 2
    for(i in seq_len(nrow(loads))) {
      lx <- x_lat[match(loads$from[i], latent)]
      ox <- x_obs[match(loads$to[i], obs)]
      graphics::arrows(lx, y_from, ox, y_to, length = path_arrow_length, col = path_arrow_col, lwd = path_arrow_lwd)
      graphics::text((lx + ox) / 2, label_y, labels = label(loads$estimate[i]), cex = path_loading_cex)
    }
    if(isTRUE(path_covariances) && nrow(covariance$edges)) {
      for(i in seq_len(nrow(covariance$edges))) {
        edge <- covariance$edges[i, ]
        t <- seq(0, 1, length.out = 80)
        xx <- (1-t)*x_lat[edge$from] + t*x_lat[edge$to]
        yy <- path_latent_y + .035 + 4*t*(1-t)*.09
        graphics::lines(xx, yy, col = path_arrow_col, lwd = path_arrow_lwd)
        graphics::arrows(xx[c(2,79)], yy[c(2,79)], xx[c(1,80)], yy[c(1,80)],
                         length = path_arrow_length, col = path_arrow_col, lwd = path_arrow_lwd)
        graphics::text(mean(range(xx)), max(yy)+.025, label(edge$value), cex = path_loading_cex)
      }
    }
    if(isTRUE(path_residuals) && nrow(covariance$residuals)) {
      for(i in seq_len(nrow(covariance$residuals))) {
        rr <- covariance$residuals[i, ]
        t <- seq(.75*pi, 2.25*pi, length.out = 80)
        xx <- x_obs[rr$node] + .023*cos(t)
        yy <- path_observed_y - .065 + .035*sin(t)
        graphics::lines(xx, yy, col = path_arrow_col, lwd = path_arrow_lwd)
        graphics::arrows(xx[79], yy[79], xx[80], yy[80], length = path_arrow_length,
                         col = path_arrow_col, lwd = path_arrow_lwd)
        graphics::text(x_obs[rr$node], path_observed_y-.125,
                       paste0("resid = ", label(rr$value)), cex = path_loading_cex)
      }
    }
    if(isTRUE(path_factor_variances) && nrow(covariance$variances)) {
      vv <- covariance$variances
      caption <- paste0(vv$node, " = ", label(vv$value), ifelse(vv$fixed, " (fixed)", ""))
      graphics::mtext(paste("Latent variances:", paste(caption, collapse = "; ")),
                      side = 1, line = 0, cex = path_loading_cex)
    }
    return(invisible(loads))
  }

  if(type == "invariance") {
    mg <- x$multi_group
    if(is.null(mg) || !is.list(mg) || !isTRUE(mg$ok)) {
      stop("Multi-group comparison is unavailable for this report.")
    }
    tbl <- mg$fit_by_group
    cfg <- tbl[tbl$model == "configural", ]
    met <- tbl[tbl$model == "metric", ]
    groups <- unique(tbl$group)
    cfg_cfi <- cfg$CFI[match(groups, cfg$group)]
    met_cfi <- met$CFI[match(groups, met$group)]
    y_rng <- range(c(cfg_cfi, met_cfi), finite = TRUE)
    graphics::plot(seq_along(groups), cfg_cfi, type = "b", pch = 19, col = "#1F77B4",
                   xaxt = "n", ylim = y_rng, xlab = "Group", ylab = "CFI",
                   main = "", ...)
    title_args <- list(main = if(is.null(main)) "Configural vs Metric Invariance (CFI)" else main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    graphics::lines(seq_along(groups), met_cfi, type = "b", pch = 17, col = "#D62728")
    graphics::axis(1, at = seq_along(groups), labels = groups, las = 2, cex.axis = 0.8)
    if(!identical(invariance_legend_position, "none")) {
      graphics::legend(invariance_legend_position, legend = c("Configural", "Metric"),
                       col = c("#1F77B4", "#D62728"), pch = c(19, 17), bty = "n",
                       title = invariance_legend_title)
    }
    return(invisible(data.frame(group = groups, CFI_configural = cfg_cfi, CFI_metric = met_cfi)))
  }

  invisible(NULL)
}

sr_plot_matrix_heatmap <- function(mm,
                                   main,
                                   main_adj,
                                   main_line,
                                   legend_title,
                                   palette = c("diverging", "sequential"),
                                   n_colors = 128) {
  palette <- match.arg(palette)
  x_labels <- colnames(mm)
  y_labels <- rev(rownames(mm))
  if(is.null(x_labels)) x_labels <- seq_len(ncol(mm))
  if(is.null(y_labels)) y_labels <- rev(seq_len(nrow(mm)))

  finite_vals <- mm[is.finite(mm)]
  if(length(finite_vals) == 0) {
    stop("Requested matrix plot is unavailable.")
  }

  if(palette == "diverging") {
    lim <- max(abs(finite_vals))
    zlim <- c(-lim, lim)
    cols <- grDevices::hcl.colors(n_colors, "Blue-Red 3", rev = TRUE)
  } else {
    zlim <- range(finite_vals)
    if(diff(zlim) == 0) zlim[2] <- zlim[1] + 1
    cols <- grDevices::hcl.colors(n_colors, "YlGnBu")
  }
  if(diff(zlim) == 0) zlim[2] <- zlim[1] + 1

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  x_axis_cex <- max(0.55, min(0.8, 9 / max(nchar(x_labels), 1L)))
  y_axis_cex <- max(0.55, min(0.8, 26 / max(nchar(y_labels), 1L)))
  mar <- old_par$mar
  mar[1] <- max(mar[1], 8 + 3 * x_axis_cex)
  mar[2] <- max(mar[2], 8 + 4 * y_axis_cex)
  mar[4] <- max(mar[4], 9)
  graphics::par(mar = mar, xpd = NA)

  graphics::image(
    seq_len(ncol(mm)),
    seq_len(nrow(mm)),
    t(mm[nrow(mm):1, , drop = FALSE]),
    col = cols,
    zlim = zlim,
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = ""
  )
  title_args <- list(main = main, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)
  graphics::axis(1, at = seq_len(ncol(mm)), labels = x_labels, las = 2, cex.axis = x_axis_cex)
  graphics::axis(2, at = seq_len(nrow(mm)), labels = y_labels, las = 1, cex.axis = y_axis_cex)
  graphics::box()

  usr <- graphics::par("usr")
  x_span <- usr[2] - usr[1]
  y_span <- usr[4] - usr[3]
  lx1 <- usr[2] + 0.08 * x_span
  lx2 <- usr[2] + 0.15 * x_span
  graphics::rasterImage(
    as.raster(matrix(cols, ncol = 1)),
    xleft = lx1, ybottom = usr[3],
    xright = lx2, ytop = usr[4]
  )
  breaks <- seq(zlim[1], zlim[2], length.out = 5)
  graphics::axis(
    4,
    at = seq(usr[3], usr[4], length.out = 5),
    labels = formatC(breaks, digits = 2, format = "f"),
    las = 2,
    line = 0.5,
    cex.axis = 0.8
  )
  graphics::text(
    x = (lx1 + lx2) / 2,
    y = usr[4] + 0.06 * y_span,
    labels = legend_title,
    cex = 0.9,
    font = 2,
    xpd = NA
  )
}

sr_spread_positions <- function(x, min_gap, lower, upper) {
  x <- as.numeric(x)
  n <- length(x)
  if(n <= 1L) {
    return(pmin(pmax(x, lower), upper))
  }
  if(!is.finite(min_gap) || min_gap < 0) {
    min_gap <- 0
  }
  ord <- order(x)
  xs <- x[ord]
  for(i in 2:n) {
    if(xs[i] - xs[i - 1] < min_gap) {
      xs[i] <- xs[i - 1] + min_gap
    }
  }
  overflow <- xs[n] - upper
  if(is.finite(overflow) && overflow > 0) {
    xs <- xs - overflow
  }
  underflow <- lower - xs[1]
  if(is.finite(underflow) && underflow > 0) {
    xs <- xs + underflow
  }
  xs <- pmin(pmax(xs, lower), upper)
  out <- numeric(n)
  out[ord] <- xs
  out
}

#' Export Synthesis Reports
#'
#' Convenience exporters for `synthesis_report` objects. These helpers create
#' manuscript-ready report text in markdown, HTML, or DOCX format.
#'
#' @rdname report_export
#' @name report_export
#' @param x A `synthesis_report` object.
#' @param ... Additional arguments reserved for future methods.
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
#' report <- synthesis_factor_report(fit, factor_method = "none")
#' markdown <- as_markdown(report)
#' html <- as_html(report)
#' as_docx(report, file = tempfile(fileext = ".docx"))
#' }
#'
#' @export
as_markdown <- function(x, ...) {
  UseMethod("as_markdown")
}

#' @rdname report_export
#' @param x A `synthesis_report` object.
#' @param file Optional output file path. If `NULL`, the markdown is returned without writing to disk.
#' @param digits Number of digits used in rendered numeric tables.
#' @param ... Additional arguments reserved for future methods.
#' @export
as_markdown.synthesis_report <- function(x, file = NULL, digits = 3, ...) {
  round_df_numeric <- function(df, digits) {
    if(!is.data.frame(df)) {
      return(df)
    }
    out <- df
    num_cols <- vapply(out, is.numeric, logical(1L))
    if(any(num_cols)) {
      out[num_cols] <- lapply(out[num_cols], round, digits = digits)
    }
    out
  }

  mg_block <- if(!is.null(x$multi_group) && is.list(x$multi_group) && isTRUE(x$multi_group$ok)) {
    c(
      "",
      "## Multi-Group Invariance (Configural vs Metric)",
      paste(capture.output(print(round_df_numeric(x$multi_group$delta, digits))), collapse = "\n")
    )
  } else if(!is.null(x$multi_group)) {
    c("", "## Multi-Group Invariance", x$multi_group$message)
  } else {
    character(0)
  }
  miss_block <- if(!is.null(x$missing_sensitivity) &&
                     is.data.frame(x$missing_sensitivity$comparison) &&
                     nrow(x$missing_sensitivity$comparison) > 0) {
    c(
      "",
      "## Missing-Correlation Sensitivity",
      paste(capture.output(print(round_df_numeric(x$missing_sensitivity$comparison, digits))), collapse = "\n")
    )
  } else {
    character(0)
  }
  attn_block <- if(!is.null(x$attenuation_sensitivity) &&
                     is.data.frame(x$attenuation_sensitivity$comparison) &&
                     nrow(x$attenuation_sensitivity$comparison) > 0) {
    c(
      "",
      "## Attenuation Sensitivity",
      paste(capture.output(print(round_df_numeric(x$attenuation_sensitivity$comparison, digits))), collapse = "\n")
    )
  } else {
    character(0)
  }
  lines <- c(
    "# Synthesis Factor Report",
    "",
    "## Model Decisions",
    paste0("- Synthesis method: `", x$model_decisions$synthesis_method, "`"),
    paste0("- Transform: `", x$model_decisions$synthesis_transform, "`"),
    paste0("- Missing-correlation handling: `", x$model_decisions$missing_corr, "`"),
    paste0("- Attenuation: `", x$model_decisions$attenuation, "`"),
    paste0("- Reliability missing strategy: `", x$model_decisions$reliability_missing, "`"),
    paste0("- PD adjustment: `", x$model_decisions$pd_adjust, "`"),
    paste0("- Missingness handling: `", x$model_decisions$missingness_handling, "`"),
    "",
    "## Fit Indices",
    if(!is.null(x$fit_indices)) {
      paste(capture.output(print(round_df_numeric(x$fit_indices, digits))), collapse = "\n")
    } else {
      "Not available."
    },
    "",
    "## Reproducibility",
    paste0("- Package version: `", x$reproducibility$package_version, "`"),
    paste0("- Seed marker: `", x$reproducibility$seed, "`"),
    paste0("- Convergence warnings: `", paste(x$reproducibility$convergence_warnings, collapse = "; "), "`"),
    "",
    "## Limitations",
    paste0("- Factor inference: ", x$limitations$factor_inference),
    paste0("- Dependence assumptions: ", x$limitations$dependence_assumptions),
    paste0("- Small-study/publication bias: ", x$limitations$small_study_publication_bias),
    paste0("- Sensitivity: ", x$limitations$sensitivity_results),
    mg_block,
    miss_block,
    attn_block
  )
  txt <- paste(lines, collapse = "\n")
  if(!is.null(file)) writeLines(txt, con = file)
  txt
}

#' @rdname report_export
#' @param x A `synthesis_report` object.
#' @param ... Additional arguments reserved for future methods.
#' @export
as_html <- function(x, ...) {
  UseMethod("as_html")
}

#' @rdname report_export
#' @param x A `synthesis_report` object.
#' @param file Optional output file path. If `NULL`, the HTML is returned without writing to disk.
#' @param digits Number of digits used in rendered numeric tables.
#' @param ... Additional arguments reserved for future methods.
#' @export
as_html.synthesis_report <- function(x, file = NULL, digits = 3, ...) {
  md <- as_markdown.synthesis_report(x, digits = digits)
  esc <- function(z) gsub("<", "&lt;", gsub(">", "&gt;", z, fixed = TRUE), fixed = TRUE)
  html <- paste0(
    "<html><head><meta charset='utf-8'><title>Synthesis Factor Report</title></head><body><pre>",
    esc(md),
    "</pre></body></html>"
  )
  if(!is.null(file)) writeLines(html, con = file)
  html
}

#' @rdname report_export
#' @param x A `synthesis_report` object.
#' @param ... Additional arguments reserved for future methods.
#' @export
as_docx <- function(x, ...) {
  UseMethod("as_docx")
}

#' @rdname report_export
#' @param x A `synthesis_report` object.
#' @param file Output DOCX file path. This argument is required for Word export.
#' @param digits Number of digits used in rendered numeric tables.
#' @param ... Additional arguments reserved for future methods.
#' @export
as_docx.synthesis_report <- function(x, file, digits = 3, ...) {
  if(missing(file) || is.null(file) || !nzchar(file)) {
    stop("Please provide an output file path for DOCX export.")
  }
  if(!requireNamespace("rmarkdown", quietly = TRUE) || !rmarkdown::pandoc_available()) {
    stop("DOCX export requires the rmarkdown package and pandoc.")
  }
  tmp_rmd <- tempfile(fileext = ".Rmd")
  md <- as_markdown.synthesis_report(x, digits = digits)
  rmd_lines <- c(
    "---",
    "title: \"Synthesis Factor Report\"",
    "output: word_document",
    "---",
    "",
    md
  )
  writeLines(rmd_lines, con = tmp_rmd)
  rmarkdown::render(tmp_rmd, output_file = basename(file), output_dir = dirname(file), quiet = TRUE)
  invisible(normalizePath(file, winslash = "/", mustWork = FALSE))
}
