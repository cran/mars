#' Methodology-Adjusted Substantive Meta-Regression (MASMR)
#'
#' Fits a methodology-only baseline and a joint meta-regression of the original
#' outcome on methodology and substantive moderators. Substantive associations
#' are estimated in the joint model, conditional on all included predictors.
#'
#' @param data Data frame used for analysis.
#' @param methodology_mods Character vector of methodology moderator terms.
#' @param substantive_mods Character vector of substantive moderator terms.
#' @param interactions Optional explicit substantive-by-methodology interaction
#'   terms, for example `"weeks:tester"`. These belong only to the joint model.
#' @param formula Optional formula input for univariate/multilevel analysis.
#' @param studyID Study identifier column name.
#' @param effectID Effect identifier column name (used for SMD-style workflow).
#' @param sample_size Sample-size column name (used for SMD-style workflow).
#' @param effectsize_type The non-formula workflow supports "smd". For other
#'   measures use formula or outcome-aware precomputed inputs.
#' @param effectsize_name Effect-size column name.
#' @param estimation_method Estimation method passed to \code{\link{mars}}.
#' @param variance Variance column name.
#' @param varcov_type Variance-covariance type passed to \code{\link{mars}}.
#' @param weights Optional user-defined weights.
#' @param structure Model structure passed to \code{\link{mars}}.
#' @param intercept Intercept flag passed to \code{\link{mars}}.
#' @param missing Missing-data mode: \code{"remove"}, \code{"keep"}, or
#'   \code{"em"}. EM completes continuous source predictors once across both
#'   moderator blocks (and scale predictors), then uses that same completed data
#'   in both models. Interactions and transformations are rebuilt afterward.
#'   Standard errors condition on the single completion; imputation uncertainty
#'   is not propagated. See Details for restrictions and diagnostics.
#' @param optim_method Optimization method passed to \code{\link{mars}}.
#' @param robustID Optional robust clustering ID passed to \code{\link{mars}}.
#' @param robust_args Named list of robust covariance and inference controls
#'   passed to both MARS stages.
#' @param lasso Must be FALSE; penalized inference is not supported.
#' @param lasso_args Unused because LASSO is not supported in MASMR.
#' @param tol Optimization tolerance passed to \code{\link{mars}}.
#' @param adjusted_effect_name Unused; MASMR fits the original outcome jointly.
#'   Supplying this argument produces a warning.
#' @param outcome Optional column naming outcomes for outcome-aware multivariate
#'   fits. Uses outcome-specific intercepts and moderator coefficients.
#' @param measure Analysis measure code, or a named code per outcome. OR, RR and
#'   HR denote already log-transformed estimates; ZCOR denotes Fisher z. No
#'   transformation is automatic. See [masmr_sensitivity()].
#' @param units Optional units, named per outcome; required for MD.
#' @param sampling_covariance Positive-definite sampling covariance in original
#'   input row order. Mutually exclusive with weights; heterogeneity is separate.
#' @param ... Additional arguments passed to \code{\link{mars}}.
#'
#' @returns An object of class \code{"masmr"} containing:
#' \describe{
#'   \item{baseline, joint}{Methodology-only and joint fitted MARS models.}
#'   \item{stage1, stage2}{Additional names for baseline and joint.}
#'   \item{analysis_data}{Original-outcome analysis data shared by both models.}
#'   \item{missing_data}{Missing-data method and EM diagnostics, including original
#'   and completed predictors and the missingness mask in original input order.
#'   With EM, both fitted models carry the same diagnostics.}
#'   \item{substantive_coefficients}{Joint substantive coefficients with model-based
#'   normal 95 percent intervals and two-sided p-values.}
#'   \item{substantive_test}{Joint model-based Wald chi-square test of all
#'   substantive design columns, conditional on methodology.}
#'   \item{workflow}{One of \code{"formula"}, \code{"multivariate"}, or
#'   \code{"smd"}.}
#' }
#'
#' @details
#' Use [masmr_contrast()] to compare substantive scenarios under an explicit
#' methodological profile or shared distribution. Target weights define the
#' estimand and are distinct from fitting weights. [masmr_support()] reports
#' support diagnostics. Existing coefficient summaries retain model-based normal
#' inference; contrast inference is selected explicitly in the contrast call.
#' Both models use the
#' original outcome and sampling covariance; no stage-1 residuals are refitted.
#' The moderator lists define the fixed predictors; formula supplies the outcome,
#' intercept convention and random terms. Terms may not overlap between lists.
#' The substantive table and test use model-based covariance, not robust
#' covariance. Robust results, when requested, remain available in the joint fit.
#' Inference is asymptotic and inherits the assumptions of MARS. Use ML, not REML
#' likelihood comparisons, when comparing different fixed predictor sets.
#' EM uses the shared MARS multivariate-normal completion helper once before
#' fitting. Missing predictors must be continuous; incomplete categorical
#' predictors are rejected. Repeated studies require study-level invariant
#' predictors. Missing outcomes and variances are not imputed. Complete scale
#' predictors and moderator variables condition the completion; outcome values
#' and additional auxiliary variables are not automatically included.
#' Completed source predictors are held fixed during sensitivity refits.
#' Support diagnostics describe completed-data geometry, not purely observed
#' support. EM convergence does not establish the missingness assumptions or
#' account for imputation uncertainty. Use external proper multiple imputation
#' and appropriate pooling for uncertainty-aware missing-data inference.
#' LASSO is not supported. SMD user weights and transformed calls
#' inside random terms are rejected explicitly. Create transformed random-slope
#' columns in the data before fitting.
#' @references
#' Dempster, A. P., Laird, N. M., and Rubin, D. B. (1977). Maximum likelihood
#' from incomplete data via the EM algorithm. *Journal of the Royal Statistical
#' Society: Series B (Methodological)*, 39(1), 1--22.
#' \doi{10.1111/j.2517-6161.1977.tb01600.x}.
#' @examples
#' out <- masmr(
#'   data = teacher_expectancy,
#'   methodology_mods = c("factor(tester)"),
#'   substantive_mods = c("year", "weeks", "factor(setting)"),
#'   formula = yi ~ 1 + year + weeks + factor(setting) + factor(tester),
#'   studyID = "study",
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#'
#' summary(out)
#'
#' @export
masmr <- function(data,
                  methodology_mods,
                  substantive_mods,
                  formula = NULL,
                  studyID,
                  effectID = NULL,
                  sample_size = NULL,
                  effectsize_type = NULL,
                  effectsize_name = NULL,
                  estimation_method = "REML",
                  variance = NULL,
                  varcov_type,
                  weights = NULL,
                  structure = "univariate",
                  intercept = FALSE,
                  missing = "remove",
                  optim_method = "L-BFGS-B",
                  robustID = NULL,
                  robust_args = list(),
                  lasso = FALSE,
                  lasso_args = list(
                    lambda_grid = 10^seq(1, -3, length.out = 5),
                    K = 5,
                    all_lasso_metrics = FALSE,
                    lambda_tolerance = 0
                  ),
                  tol = 1e7,
                  adjusted_effect_name = "yi_masmr",
                  interactions = NULL,
                  outcome = NULL, measure = NULL, units = NULL,
                  sampling_covariance = NULL,
                  ...) {

  validate_mods <- function(x, label) {
    if(!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(trimws(x))))
      stop(label, " must be a nonempty character vector of moderator terms.")
    labels <- attr(terms(build_cov_formula(x)), "term.labels")
    if(!length(labels)) stop(label, " must contain predictors, not only an intercept.")
    labels
  }
  methodology_mods <- validate_mods(methodology_mods, "methodology_mods")
  substantive_mods <- validate_mods(substantive_mods, "substantive_mods")
  if(length(intersect(methodology_mods, substantive_mods)))
    stop("Methodology and substantive moderator terms must not overlap.")
  if(isTRUE(lasso)) stop("MASMR joint-model inference does not support lasso.")
  missing <- tolower(as.character(missing[1]))
  if(is.na(missing) || !missing %in% c("remove", "keep", "em"))
    stop('missing must be one of "remove", "keep", or "em"')
  if(!missing(adjusted_effect_name))
    warning("adjusted_effect_name is unused: MASMR fits the original outcome jointly.")
  if(!is.null(sampling_covariance)) {
    if(!is.null(weights)) stop("Supply sampling_covariance or weights, not both.")
    sampling_covariance <- masmr_covariance(sampling_covariance, nrow(data))
    weights <- chol2inv(chol(sampling_covariance))
  }
  modern_mv <- !is.null(outcome)
  if(modern_mv) {
    if(!is.character(outcome) || length(outcome)!=1L || !outcome %in% names(data)) stop("outcome must name an outcome identifier column.")
    if(anyNA(data[[outcome]])) stop("Outcome identifiers must not be missing.")
    data[[outcome]] <- droplevels(factor(data[[outcome]]))
    if(nlevels(data[[outcome]]) < 2L) stop("Multivariate outcome must identify at least two outcomes.")
    if(!structure %in% c("UN","DIAG1","DIAG2")) stop("Outcome-aware multivariate fits require structure UN, DIAG1, or DIAG2.")
    if(is.null(effectsize_name)) {
      if(is.null(formula) || !is.symbol(formula[[2]])) stop("Supply effectsize_name or a single-outcome-column formula.")
      effectsize_name <- as.character(formula[[2]])
    }
    if(is.null(variance)) stop("Outcome-aware fits require a sampling variance column, even with sampling_covariance.")
    if(is.null(measure)) stop("Specify a measure for each multivariate outcome.")
    if(anyDuplicated(data[c(studyID,outcome)])) stop("UN/DIAG multivariate fits require one record per study and outcome; use a multilevel model for repeated records.")
  }
  workflow <- if(modern_mv) "multivariate" else if(!is.null(formula)) "formula" else "smd"
  if(workflow == "smd" && (is.null(effectsize_type) || effectsize_type != "smd"))
    stop("When formula is NULL, set effectsize_type = 'smd'.")
  if(workflow == "smd" && !is.null(weights))
    stop("User weights are not supported by the SMD backend; supply sampling variances/covariances instead.")

  if(!is.null(interactions)) interactions <- validate_mods(interactions, "interactions")
  if(length(interactions)) {
    mvars <- all.vars(build_cov_formula(methodology_mods))
    svars <- all.vars(build_cov_formula(substantive_mods))
    for(term in interactions) {
      vars <- all.vars(build_cov_formula(term))
      if(!grepl(":", term, fixed = TRUE) || !any(vars %in% mvars) ||
         !any(vars %in% svars) || any(!vars %in% c(mvars, svars)))
        stop("interactions must contain explicit substantive-by-methodology ':' terms.")
    }
  }
  all_mods <- unique(c(methodology_mods, substantive_mods, interactions))
  shared_missing <- NULL
  if(identical(missing, "em")) {
    # Include both moderator blocks and scale predictors in one completion.
    # Outcome/study identifiers are not predictor values to be imputed.
    prep <- mars_prepare_em(data, formula = build_cov_formula(all_mods),
      scale_formula = list(...)$scale_formula, studyID = studyID,
      exclude_columns = c(effectID, outcome))
    data <- prep$data
    shared_missing <- list(method = "em", em = prep$info)
    shared_missing$em$shared_across_models <- TRUE
    missing <- "remove"  # Both fits consume the same completion; no second EM.
  }
  if(modern_mv) {
    if(!is.null(formula) && length(masmr_formula_parts(formula[[3]])$random)) stop("Random terms with an outcome covariance are not supported by this backend; use formula multilevel with outcome-specific fixed terms.")
    if(outcome %in% c(all.vars(build_cov_formula(methodology_mods)),all.vars(build_cov_formula(substantive_mods)))) stop("Outcome identifier has its own role; do not include it in moderator lists.")
    fit_stage <- function(mods) {
      ff <- stats::as.formula(paste0("~ 0 + `", outcome, "` + `", outcome, "`:(", paste(mods,collapse=" + "), ")"))
      attr(ff,"mars_fixed_design") <- rs_design_spec(ff,data)
      mars(data=data,studyID=studyID,effectID=outcome,sample_size=sample_size,
        effectsize_type="precomputed",effectsize_name=effectsize_name,variance=variance,
        varcov_type=varcov_type,weights=weights,structure=structure,intercept=FALSE,
        estimation_method=estimation_method,missing=missing,optim_method=optim_method,
        robustID=robustID,robust_args=robust_args,multivariate_covs=ff,tol=tol,...)
    }
  } else if(workflow == "formula") {
    if(!inherits(formula, "formula") || length(formula) != 3L || !is.symbol(formula[[2]]))
      stop("formula must have a single outcome column on its left-hand side.")
    response_name <- as.character(formula[[2]])
    parts <- masmr_formula_parts(formula[[3]])
    env <- environment(formula)
    fixed <- as.formula(call("~", parts$fixed), env = env)
    has_intercept <- attr(terms(fixed), "intercept") == 1L
    # The MARS random-effects backend does not parse nested calls reliably.
    if(any(grepl("\\(", sub("^\\(", "", parts$random))))
      stop("Transformed/nested calls in random terms are not supported; create a data column first.")
    fit_stage <- function(mods) {
      f <- build_masmr_formula(response_name, mods, parts$random, has_intercept)
      environment(f) <- env
      mars(data = data, formula = f, studyID = studyID, variance = variance,
           varcov_type = varcov_type, weights = weights, structure = structure,
           estimation_method = estimation_method, missing = missing,
           optim_method = optim_method, robustID = robustID, robust_args = robust_args,
           tol = tol, ...)
    }
  } else {
    fit_stage <- function(mods) mars(
      data = data, studyID = studyID, effectID = effectID, sample_size = sample_size,
      effectsize_type = effectsize_type, effectsize_name = effectsize_name,
      estimation_method = estimation_method, variance = variance, varcov_type = varcov_type,
      structure = structure, intercept = intercept, missing = missing,
      optim_method = optim_method, robustID = robustID, robust_args = robust_args,
      multivariate_covs = build_cov_formula(mods), tol = tol, ...)
  }
  joint <- fit_stage(all_mods)
  baseline <- fit_stage(methodology_mods)
  if(!is.null(shared_missing)) {
    joint$missing_data <- baseline$missing_data <- shared_missing
  }
  if(!identical(joint$data, baseline$data))
    stop("Baseline and joint fits must use the same analysis rows and values.")
  X <- as.matrix(joint$design_matrix)
  if(qr(X)$rank < ncol(X)) stop("The joint moderator design is rank deficient.")
  ix <- which(!colnames(X) %in% colnames(baseline$design_matrix))
  if(!length(ix)) stop("Substantive terms add no identifiable columns to the joint design.")
  inference <- masmr_substantive_inference(joint, ix)
  out <- list(baseline = baseline, joint = joint,
              stage1 = baseline, stage2 = joint, analysis_data = joint$data,
              substantive_coefficients = inference$coefficients,
              substantive_test = inference$test,
              methodology_mods = methodology_mods, substantive_mods = substantive_mods,
              workflow = workflow)
  out$interactions <- interactions
  out$missing_data <- if(!is.null(shared_missing)) shared_missing else joint$missing_data
  if(workflow %in% c("formula","multivariate")) {
  fixed_formula <- if(modern_mv) stats::as.formula(paste0("~ 0 + `",outcome,"` + `",outcome,"`:(",paste(all_mods,collapse=" + "),")")) else build_cov_formula(all_mods)
  if(workflow == "formula" && !has_intercept)
    fixed_formula <- stats::update(fixed_formula, ~ . - 1)
  if(workflow == "smd" && !intercept)
    fixed_formula <- stats::update(fixed_formula, ~ . - 1)
  if(workflow == "formula") environment(fixed_formula) <- env
  mf <- stats::model.frame(fixed_formula, data = joint$data, na.action = stats::na.fail)
  tt <- attr(mf, "terms")
  mm <- model.matrix(tt, mf)
  if(!identical(colnames(mm), colnames(X)) || !isTRUE(all.equal(as.numeric(mm), as.numeric(X))))
    stop("Cannot reconstruct the fitted fixed-effect design for MASMR contrasts.")
  out$prediction_spec <- list(terms = tt,
    xlevels = stats::.getXlevels(tt, mf), contrasts = attr(mm, "contrasts"),
    methodology_variables = all.vars(build_cov_formula(methodology_mods)),
    substantive_variables = all.vars(build_cov_formula(substantive_mods)),
    studyID = studyID, outcome = outcome)
  }
  out$measure_info <- masmr_measure_info(measure, units, if(modern_mv) levels(data[[outcome]]) else "effect")
  if(!is.null(out$prediction_spec)) {
    out$refit <- function(new_y) {
      if(length(new_y)!=nrow(joint$data) || any(!is.finite(new_y))) stop("Invalid adjusted response.")
      refit_data <- joint$data
      response <- if(modern_mv) effectsize_name else as.character(formula[[2]])
      refit_data[[response]] <- new_y
      blocks <- lapply(seq_along(joint$Ss),function(i) {
        ss <- mars_sampling_block(joint$Ss[[i]],joint$yID[[i]])
        if(is.matrix(ss)) ss else diag(as.numeric(ss),nrow=length(ss))
      })
      frozen <- as.matrix(Matrix::bdiag(blocks))
      if(nrow(frozen)!=nrow(refit_data)) stop("Cannot align frozen sampling covariance.")
      runner <- fit_stage
      environment(runner) <- list2env(list(data=refit_data,weights=chol2inv(chol(frozen))),parent=environment(fit_stage))
      fitted <- runner(all_mods)
      if(!is.null(shared_missing)) fitted$missing_data <- shared_missing
      fitted
    }
  }
  class(out) <- "masmr"
  out
}

# Parse the language tree rather than matching the first closing parenthesis.
masmr_formula_parts <- function(expr) {
  random <- character()
  walk <- function(x) {
    if(!is.call(x)) return(x)
    op <- as.character(x[[1]])
    if(op == "|") {
      random <<- c(random, paste0("(", paste(deparse(x), collapse = " "), ")"))
      return(NULL)
    }
    if(op == "(") return(walk(x[[2]]))
    if(op %in% c("+", "-") && length(x) == 3L) {
      a <- walk(x[[2]]); b <- walk(x[[3]])
      if(is.null(a)) return(if(op == "-") call("-", b) else b)
      if(is.null(b)) return(a)
      return(call(op, a, b))
    }
    x
  }
  fixed <- walk(expr)
  list(fixed = if(is.null(fixed)) 1 else fixed, random = random)
}

masmr_substantive_inference <- function(fit, ix) {
  b <- if(!is.null(fit$beta_r)) fit$beta_r else fit$beta_fe
  b <- as.numeric(b)
  X <- as.matrix(fit$design_matrix)
  V <- fit$varcov_beta
  if(is.null(V) && identical(fit$estimator, "FE")) {
    V <- tryCatch(solve(crossprod(X, fit$weight_matrix %*% X)), error = function(e) NULL)
  }
  converged <- is.null(fit$optim_values$convergence) || fit$optim_values$convergence == 0
  q <- length(ix)
  se <- rep(NA_real_, q); stat <- pval <- NA_real_
  if(isTRUE(converged) && !is.null(V) && all(dim(V) == length(b)) && all(is.finite(V))) {
    Vs <- V[ix, ix, drop = FALSE]
    if(!inherits(try(chol(Vs), silent = TRUE), "try-error")) {
      se <- sqrt(diag(Vs))
      stat <- as.numeric(crossprod(b[ix], solve(Vs, b[ix])))
      pval <- pchisq(stat, q, lower.tail = FALSE)
    }
  }
  list(coefficients = data.frame(term = colnames(X)[ix], estimate = b[ix],
       std_error = se, conf_low = b[ix] - qnorm(.975)*se,
       conf_high = b[ix] + qnorm(.975)*se,
       p_value = 2*pnorm(abs(b[ix]/se), lower.tail = FALSE)),
       test = list(statistic = stat, df = q, p_value = pval,
                   method = "Model-based joint Wald chi-square test of substantive coefficients"))
}

extract_random_terms <- function(rhs) {
  masmr_formula_parts(str2lang(rhs))$random
}

build_masmr_formula <- function(outcome, mods, random_terms = character(0), include_intercept = TRUE) {
  fixed_terms <- c(if(isTRUE(include_intercept)) "1" else "0", mods)
  fixed_part <- paste(fixed_terms, collapse = " + ")
  rhs <- if(length(random_terms) > 0) {
    paste(c(fixed_part, random_terms), collapse = " + ")
  } else {
    fixed_part
  }
  stats::as.formula(paste(outcome, "~", rhs))
}

build_cov_formula <- function(mods) {
  stats::as.formula(paste("~", paste(mods, collapse = " + ")))
}

#' @rdname masmr
#' @param object An object of class `"masmr"`.
#' @param fit_measures Logical; if `TRUE`, request fit measures from stage summaries when available.
#' @param ... Additional arguments passed to summary or print methods for the stage models.
#' @export
summary.masmr <- function(object, fit_measures = TRUE, ...) {
  s1 <- summary(object$stage1, fit_measures = fit_measures, ...)
  s2 <- summary(object$stage2, fit_measures = fit_measures, ...)

  out <- list(
    workflow = object$workflow,
    interactions = object$interactions,
    methodology_mods = object$methodology_mods,
    substantive_mods = object$substantive_mods,
    stage1 = s1,
    stage2 = s2,
    substantive_coefficients = object$substantive_coefficients,
    substantive_test = object$substantive_test,
    missing_data = object$missing_data,
    inference_note = if(length(list(...))) "Stage coefficient summaries use requested inference; stored substantive contrasts and joint tests retain fitted settings." else NULL
  )
  class(out) <- "summary.masmr"
  out
}

#' @rdname masmr
#' @param x An object of class `"summary.masmr"`.
#' @param ... Additional arguments passed to printing methods for the stage summaries.
#' @export
print.summary.masmr <- function(x, ...) {
  cat("Methodology-Adjusted Substantive Meta-Regression (MASMR)\n")
  if(!is.null(x$inference_note)) cat(x$inference_note,"\n")
  cat("Workflow:", x$workflow, "\n")
  if(isTRUE(x$missing_data$em$applied))
    cat("Missing predictors: one shared EM completion; inference conditions on completed values.\n")
  cat("Methodology moderators:", paste(x$methodology_mods, collapse = ", "), "\n")
  cat("Substantive moderators:", paste(x$substantive_mods, collapse = ", "), "\n\n")
  if(length(x$interactions)) cat("Substantive-by-methodology interactions:", paste(x$interactions, collapse = ", "), "\n\n")
  cat("Baseline (Methodology Only)\n")
  if(inherits(x$stage1, "summary.mars")) {
    print(x$stage1, ...)
  } else {
    cat("Summary unavailable for stage 1; returning fitted object.\n")
  }
  cat("\nJoint Model (Methodology and Substantive Predictors)\n")
  if(inherits(x$stage2, "summary.mars")) {
    print(x$stage2, ...)
  } else {
    cat("Summary unavailable for stage 2; returning fitted object.\n")
  }
  cat("\nSubstantive associations (model-based 95% intervals)\n")
  print(x$substantive_coefficients, row.names = FALSE)
  print(x$substantive_test)
  invisible(x)
}
