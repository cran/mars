#' Random Forest Meta-Analysis Models
#'
#' Fits a study-bootstrap random forest for meta-analytic data without modifying
#' the core [estimation()] pipeline. The function borrows the same data
#' preparation patterns used in `mars` for univariate, multivariate, and
#' multilevel inputs, then trains a forest-style ensemble of weighted
#' regression trees with random predictor subsampling.
#'
#' All three paths use one additive weighted squared
#' error criterion for growing and pruning trees. Terminal leaves in multivariate
#' and multilevel forests are subsequently refined with GLS or profiled marginal
#' ML fits. Within-study covariance and random effects enter leaf fitting, not
#' the split criterion. The forest is an exploratory predictor, not a joint
#' likelihood model for all leaves.
#'
#' @param data Data used for analysis.
#' @param studyID Character string representing the study ID.
#' @param effectID Effect ID column for long-form SMD inputs. Correlation inputs
#'   generate canonical pair identities from variable_names and expose them as numID.
#' @param sample_size Character string representing study sample size.
#' @param effectsize_type Type of effect size being analyzed, such as `"cor"` or
#'   `"smd"`.
#' @param formula Predictor formula for univariate models. Multilevel models
#'   additionally require one nested random-intercept term, such as
#'   \code{(1 | district/study)}, with \code{studyID} naming the outermost
#'   group. Random slopes and crossed random terms are currently rejected.
#' @param variable_names Vector of variables used for correlation synthesis in
#'   multivariate models.
#' @param effectsize_name Character string naming the effect size column.
#' @param variance Character string naming the variance column for formula-based
#'   fits.
#' @param varcov_type Type of within-study sampling covariance. Correlation
#'   forests require raw-correlation \code{simple}, \code{weighted}, or
#'   \code{average} covariance (including their \code{cor_} aliases).
#'   Sampling covariance must be positive definite; invalid variances are rejected.
#' @param structure Structure label. Use `"univariate"` or `"multilevel"` for
#'   formula-based models. Multivariate models are inferred from
#'   `effectsize_type`.
#' @param intercept Coding option for the stored multivariate design matrix.
#'   Terminal prediction models always include a baseline.
#' @param missing Missing-data handling mode. Use `"remove"`, `"keep"`, or
#'   `"em"`. EM completes continuous missing moderators, using one record per
#'   study when moderators are study-level invariant. Within-study variation
#'   with missingness requires external multilevel imputation. EM completion
#'   does not propagate imputation uncertainty, and disables OOB evaluation.
#'   With \code{keep}, missing predictors follow a direction learned at each
#'   split; all observations contribute to split loss. Terminal linear models
#'   fill missing predictors using their training-leaf median or modal level.
#' @param multivariate_covs One-sided formula specifying moderator covariates for
#'   multivariate models.
#' @param num_trees Number of trees in the forest.
#' @param mtry Number of candidate moderators selected at each node (default) or
#'   once per tree. Defaults to \eqn{\max(1,\lfloor\sqrt{p}\rfloor)}{max(1, floor(sqrt(p)))} for \eqn{p} moderators, or zero
#'   for multivariate models without moderators. Effect identity is retained
#'   separately and does not consume this budget. Explicit interaction columns
#'   count as predictors.
#' @param selection `"node"` selects candidates at each split; `"tree"` selects a
#'   subset once for the entire tree. Terminal linear models use all available
#'   tree predictors, so node selection also yields a model-tree ensemble.
#' @param weighting Split-loss weights: `"sampling"` (default) uses inverse
#'   sampling variances; `"uniform"` weights each observation equally; `"random"`
#'   is univariate-only and uses inverse sampling variance plus a nonnegative
#'   profiled ML intercept-model heterogeneity estimate, fitted separately to each
#'   in-bag sample. A sample with fewer than two distinct studies uses sampling
#'   weights and records an unavailable weight_tau. Terminal covariance fits
#'   retain the specified sampling covariance regardless of split weighting.
#' @param min_studies Minimum distinct original resampling groups in each child
#'   node and for leaf variance estimation (which also requires at least two).
#'   Bootstrap copies do not count as additional independent groups.
#' @param prediction_scale Correlation-only fitting scale: `"fisher_z"` (default)
#'   fits \eqn{\operatorname{atanh}(r)}{atanh(r)}, using the delta covariance \eqn{JSJ^T}, with diagonal
#'   \eqn{J=1/(1-r^2)}, and returns \eqn{\tanh(\hat z)}{tanh(fitted z)}. This is a back-transformed location,
#'   not an integrated raw-scale random-effects expectation. `"raw"` fits r
#'   directly and can extrapolate beyond `[-1,1]`.
#' @param minsplit,minbucket Tree-growing control parameters.
#' @param cp Nonnegative fraction of the root weighted squared error required
#'   for a split. The same absolute penalty is used for cost-complexity pruning.
#' @param maxdepth Maximum tree depth.
#' @param sample_fraction Fraction of studies sampled with replacement for each
#'   tree.
#' @param seed Optional random seed; the caller's RNG state is restored afterward.
#' @param importance Logical; if `TRUE`, aggregate split-based variable
#'   importance across trees.
#' @param ... Additional arguments are rejected.
#'
#' @returns A list of class `"mars_rf"` containing the fitted forest, fitted and
#'   OOB predictions, variable importance, preprocessed data, and
#'   \code{fit_diagnostics} for terminal fits. Each tree records sampled units,
#'   their draw counts and its root variance estimates. \code{random_tau} is
#'   the componentwise median of multilevel tree-root estimates, not a
#'   confirmatory full-data variance estimate. Unsupported root fits are excluded;
#'   a component with no successful root fits is NA. Outcome-specific OOB metrics
#'   are returned in oob_by_effect. The stored refit_args permit grouped validation.
#'
#' @details
#' `mars_rf()` currently supports three analysis paths:
#'
#' * Univariate: weighted tree ensembles using study-level resampling and
#'   explicitly selected split-loss weights.
#' * Multivariate: weighted trees with terminal ML models for outcome-specific
#'   heterogeneity and within-study sampling covariance.
#' * Multilevel: weighted trees with nested-group bootstrap sampling and
#'   terminal random-intercept ML models. Child IDs are nested within their
#'   ancestors, so reused labels in different parents remain distinct.
#'
#' Bootstrap multiplicities are retained as independent copies of entire study
#' blocks. Correlation covariance pooling is repeated within each tree's
#' training sample. Variance components are fitted only to in-bag observations.
#' OOB predictions therefore exclude the held-out outcomes from tree fitting,
#' but remain conditional on the prepared predictor representation. Use external
#' grouped validation when preprocessing or tuning must also be validated.
#'
#' Terminal ML minimizes \eqn{\log|V| + (y-Xb)^T V^{-1}(y-Xb)}, profiling
#' \eqn{b} by GLS and constraining variance components to be nonnegative.
#' Nonconvergence, insufficient residual degrees of freedom, or indistinguishable
#' variance components trigger an explicitly diagnosed sampling-covariance GLS
#' fit. These likelihood values are never compared to choose tree splits.
#' Known groups receive leaf BLUPs; unknown or omitted group IDs receive zero
#' random-effect contributions. Predictor transformations are frozen at training.
#' Split importance averages retained weighted-error reductions over trees and
#' does not measure the additional contribution of terminal linear coefficients.
#'
#' The function is intended for exploratory moderator detection, nonlinear
#' pattern discovery, and structure-aware prediction inside meta-analytic data.
#' Users who need the exact likelihood-based estimators reported by the core
#' package should continue to use [mars()] for confirmatory model fitting.
#'

#' Prediction accepts `type = "response"`, `"working"` or `"matrix"`.
#' Multilevel `re_form = "population"` omits all BLUPs; `"conditional"` uses
#' known groups where available. For complete correlation predictions, provide
#' the internal study and effect columns (see study_id and effect_id).
#' `matrix_action = "warn"` checks bounds and positive semidefiniteness;
#' `"error"` rejects invalid matrices; `"none"` skips checks. Explicit
#' `"repair"` uses Matrix::nearPD on complete matrices and records minimum
#' eigenvalues and maximum changes. Fisher-z bounds alone do not guarantee a valid
#' joint correlation matrix. Incomplete predictions cannot be repaired.
#'
#' Multivariate ML leaves assume diagonal between-study heterogeneity by outcome;
#' sampling-error covariance remains fully represented. Leaf-specific likelihoods
#' do not define a single joint likelihood across the ensemble. Split importance
#' does not include terminal linear prediction. OOB errors and grouped validation
#' metrics use inverse raw sampling variances on the response scale, independent
#' of the split weighting option. Use [mars_rf_validate()] for complete grouped
#' validation and [rf_importance()] for held-out permutation importance. Tuning
#' against those results requires an additional outer validation loop.
#'
#' Formulas are parsed structurally. Parentheses retain ordinary predictors;
#' response expressions are evaluated in data; explicit interactions also enter
#' terminal linear models. Outcomes cannot be moderators. Specify moderators
#' explicitly rather than using dot formulas. Correlation moderator names that
#' conflict with generated fields are rejected with instructions to rename them.
#' `missing = "remove"` removes rows with missing required outcomes, variances
#' or moderators (whole matrices for wide correlation inputs); nonmissing invalid
#' variances are errors. `"keep"` only permits missing predictors, not targets or
#' covariance inputs. EM completes continuous moderators; future rows use the
#' training conditional-normal moments. Entirely missing categorical predictors
#' under keep are treated as constant predictors.

#' @references
#' Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5--32.
#' \doi{10.1023/A:1010933404324}.
#'
#' van Lissa, C. J. (2020). Small sample meta-analyses: Exploring heterogeneity
#' using MetaForest. In R. van de Schoot and M. Miočević (Eds.), *Small Sample
#' Size Solutions: A Guide for Applied Researchers and Practitioners*
#' (pp. 186--202). Routledge. \doi{10.4324/9780429273872-16}.
#' @examples
#' rf_uni <- mars_rf(
#'   data = teacher_expectancy,
#'   formula = yi ~ year + weeks + factor(setting) + factor(tester),
#'   studyID = "study",
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate",
#'   num_trees = 25,
#'   seed = 123
#' )
#' summary(rf_uni)
#'
#' rf_multi <- mars_rf(
#'   data = becker09,
#'   studyID = "ID",
#'   sample_size = "N",
#'   effectID = "numID",
#'   effectsize_type = "cor",
#'   varcov_type = "weighted",
#'   variable_names = c(
#'     "Cognitive_Performance",
#'     "Somatic_Performance",
#'     "Selfconfidence_Performance",
#'     "Somatic_Cognitive",
#'     "Selfconfidence_Cognitive",
#'     "Selfconfidence_Somatic"
#'   ),
#'   multivariate_covs = ~ Team,
#'   num_trees = 25,
#'   seed = 123
#' )
#' head(rf_importance(rf_multi))
#'
#' @export
mars_rf <- function(data, studyID, effectID = NULL, sample_size = NULL,
                    effectsize_type = NULL, formula = NULL,
                    variable_names = NULL, effectsize_name = NULL,
                    variance = NULL, varcov_type,
                    structure = "univariate", intercept = FALSE,
                    missing = "remove", multivariate_covs = NULL,
                    num_trees = 500L, mtry = NULL,
                    minsplit = 10L, minbucket = 5L,
                    cp = 0.001, maxdepth = 30L,
                    sample_fraction = 1,
                    seed = NULL, importance = TRUE,
                    weighting = c("sampling", "uniform", "random"),
                    selection = c("node", "tree"), min_studies = 2L,
                    prediction_scale = c("fisher_z", "raw"), ...) {
  call <- match.call()
  if(length(list(...))) stop("Unused arguments in ...: ", paste(names(list(...)), collapse = ", "))
  structure <- match.arg(structure, c("univariate", "multilevel", "multivariate"))
  if(!is.null(formula) && (!is.null(effectsize_type) || !is.null(multivariate_covs) || !is.null(variable_names)))
    stop("Formula inputs cannot also specify multivariate effect-size inputs")
  if(is.null(formula) && structure == "multilevel") stop("Multilevel forests require formula inputs")
  weighting <- match.arg(weighting)
  selection <- match.arg(selection)
  prediction_scale <- match.arg(prediction_scale)
  if(weighting == "random" && (is.null(formula) || structure != "univariate"))
    stop("Random-effects split weighting is supported for univariate forests")
  if(!is.logical(importance) || length(importance) != 1L || is.na(importance)) stop("importance must be TRUE or FALSE")
  if(!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if(had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(if(had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
            else if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
              rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }

  refit_args <- mget(setdiff(names(formals(mars_rf)), "..."), envir = environment())
  prep <- mars_rf_prepare_data(
    data = data,
    studyID = studyID,
    effectID = effectID,
    sample_size = sample_size,
    effectsize_type = effectsize_type,
    formula = formula,
    variable_names = variable_names,
    effectsize_name = effectsize_name,
    variance = variance,
    varcov_type = varcov_type,
    structure = structure,
    intercept = intercept,
    missing = missing,
    multivariate_covs = multivariate_covs
  )

  is_cor <- identical(prep$meta$effectsize_type, "cor")
  working_response <- if(is_cor && prediction_scale == "fisher_z") atanh(prep$response) else prep$response
  working_covariance <- prep$covariance_info
  if(is_cor && prediction_scale == "fisher_z") {
    working_covariance <- mars_rf_fisher_covariance(working_covariance, prep$response)
    working_covariance$correlation$working_scale <- "fisher_z"
  }
  forest <- mars_rf_fit_forest(
    x = prep$predictors,
    y = working_response,
    study = prep$study,
    resample_id = prep$resample_id,
    case_weights = prep$case_weights,
    covariance_info = working_covariance,
    structure = prep$meta$structure,
    row_context = prep$random_context,
    random_names = prep$meta$random_names,
    random_tau = prep$meta$random_tau,
    num_trees = num_trees,
    mtry = mtry,
    minsplit = minsplit,
    minbucket = minbucket,
    cp = cp,
    maxdepth = maxdepth,
    sample_fraction = sample_fraction,
    importance = importance,
    weighting = weighting, selection = selection, min_studies = min_studies
  )

  fitted <- mars_rf_predict_internal(
    forest,
    prep$predictors,
    row_context = prep$random_context
  )
  if(is_cor && prediction_scale == "fisher_z") {
    fitted <- tanh(fitted)
    forest$oob_predictions <- tanh(forest$oob_predictions)
  }
  residuals <- prep$response - fitted
  prep$meta$random_tau <- forest$random_tau
  oob_note <- "OOB predictions hold out complete resampling units; preprocessing is conditional on the prepared predictor representation."
  if(isTRUE(prep$missing_data$em$applied)) {
    forest$oob_predictions[] <- NA_real_
    forest$oob_counts[] <- 0L
    forest$oob_coverage <- 0
    oob_note <- "OOB evaluation is unavailable after full-data EM completion; use grouped external validation with imputation fitted inside each training fold."
  }

  out <- c(
    prep$meta,
    list(
      call = call, refit_args = refit_args,
      em_spec = mars_rf_em_spec(prep$model_data, prep$missing_data$em),
      forest = forest$trees,
      fitted = fitted,
      residuals = residuals,
      oob_predictions = forest$oob_predictions,
      oob_note = oob_note,
      fit_diagnostics = forest$diagnostics,
      algorithm = paste("study-bootstrap", selection, "predictor selection with terminal GLS/ML refinement"),
      weighting = weighting, selection = selection, min_studies = min_studies,
      prediction_scale = if(is_cor) prediction_scale else "response",
      working_response = working_response,
      control = list(num_trees = num_trees, mtry = mtry, minsplit = minsplit, minbucket = minbucket,
        cp = cp, maxdepth = maxdepth, sample_fraction = sample_fraction, importance = importance,
        weighting = weighting, selection = selection, min_studies = min_studies,
        prediction_scale = prediction_scale),
      oob_by_effect = if(!is.null(prep$effect_id)) mars_rf_metrics_by_effect(prep$response,
        forest$oob_predictions, prep$case_weights, prep$model_data[[prep$effect_id]]) else NULL,
      oob_counts = forest$oob_counts,
      oob_coverage = forest$oob_coverage,
      oob_rmse = mars_rf_weighted_rmse(prep$response, forest$oob_predictions, prep$case_weights),
      oob_r2 = mars_rf_weighted_r2(prep$response, forest$oob_predictions, prep$case_weights),
      variable_importance = forest$variable_importance,
      candidate_predictors = names(prep$predictors),
      predictor_spec = prep$predictor_spec,
      response_name = prep$response_name,
      study_id = prep$study_id,
      effect_id = prep$effect_id,
      resample_id = prep$resample_id,
      resample_id_name = prep$resample_id_name,
      missing_data = prep$missing_data,
      data = prep$model_data,
      predictors = prep$predictors,
      response = prep$response,
      case_weights = prep$case_weights
    )
  )
  class(out) <- "mars_rf"
  out
}

#' Univariate Random Forest Meta-Analysis
#'
#' Convenience wrapper around [mars_rf()] for formula-based univariate models.
#'
#' @inheritParams mars_rf
#' @examples
#' \donttest{
#' rf_fit <- mars_rf_univariate(
#'   data = teacher_expectancy,
#'   formula = yi ~ year + weeks,
#'   studyID = "study",
#'   variance = "vi",
#'   num_trees = 25,
#'   seed = 123
#' )
#' summary(rf_fit)
#' }
#'
#' @export
mars_rf_univariate <- function(data, formula, studyID, variance, structure = NULL,
                               varcov_type = "univariate",
                               missing = "remove", num_trees = 500L, mtry = NULL,
                               minsplit = 10L, minbucket = 5L, cp = 0.001,
                               maxdepth = 30L, sample_fraction = 1,
                               seed = NULL, importance = TRUE,
                               weighting = c("sampling", "uniform", "random"),
                               selection = c("node", "tree"), min_studies = 2L,
                               prediction_scale = c("fisher_z", "raw"), ...) {
  if(!is.null(structure) && !identical(structure, "univariate")) stop("This wrapper uses structure='univariate'")
  mars_rf(
    data = data,
    formula = formula,
    studyID = studyID,
    variance = variance,
    varcov_type = varcov_type,
    structure = "univariate",
    missing = missing,
    num_trees = num_trees,
    mtry = mtry,
    minsplit = minsplit,
    minbucket = minbucket,
    cp = cp,
    maxdepth = maxdepth,
    sample_fraction = sample_fraction,
    seed = seed,
    importance = importance,
    weighting = match.arg(weighting), selection = match.arg(selection), min_studies = min_studies,
    prediction_scale = match.arg(prediction_scale),
    ...
  )
}

#' Multivariate Random Forest Meta-Analysis
#'
#' Convenience wrapper around [mars_rf()] for multivariate correlation or SMD
#' inputs.
#'
#' @inheritParams mars_rf
#' @examples
#' \donttest{
#' rf_fit <- mars_rf_multivariate(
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
#'   ),
#'   multivariate_covs = ~ Team,
#'   num_trees = 25,
#'   seed = 123
#' )
#' rf_importance(rf_fit)
#' }
#'
#' @export
mars_rf_multivariate <- function(data, studyID, effectID = NULL, sample_size = NULL,
                                 effectsize_type, variable_names = NULL,
                                 effectsize_name = NULL, varcov_type,
                                 intercept = FALSE, missing = "remove",
                                 multivariate_covs = NULL,
                                 num_trees = 500L, mtry = NULL,
                                 minsplit = 10L, minbucket = 5L, cp = 0.001,
                                 maxdepth = 30L, sample_fraction = 1,
                                 seed = NULL, importance = TRUE,
                               weighting = c("sampling", "uniform", "random"),
                               selection = c("node", "tree"), min_studies = 2L,
                               prediction_scale = c("fisher_z", "raw"), ...) {
  mars_rf(
    data = data,
    studyID = studyID,
    effectID = effectID,
    sample_size = sample_size,
    effectsize_type = effectsize_type,
    variable_names = variable_names,
    effectsize_name = effectsize_name,
    varcov_type = varcov_type,
    intercept = intercept,
    missing = missing,
    multivariate_covs = multivariate_covs,
    num_trees = num_trees,
    mtry = mtry,
    minsplit = minsplit,
    minbucket = minbucket,
    cp = cp,
    maxdepth = maxdepth,
    sample_fraction = sample_fraction,
    seed = seed,
    importance = importance,
    weighting = match.arg(weighting), selection = match.arg(selection), min_studies = min_studies,
    prediction_scale = match.arg(prediction_scale),
    ...
  )
}

#' Multilevel Random Forest Meta-Analysis
#'
#' Convenience wrapper around [mars_rf()] for formula-based multilevel models.
#'
#' @inheritParams mars_rf
#' @examples
#' \donttest{
#' rf_fit <- mars_rf_multilevel(
#'   data = teacher_expectancy,
#'   formula = yi ~ year + (1 | study),
#'   studyID = "study",
#'   variance = "vi",
#'   num_trees = 25,
#'   seed = 123
#' )
#' summary(rf_fit)
#' }
#'
#' @export
mars_rf_multilevel <- function(data, formula, studyID, variance, structure = NULL,
                               varcov_type = "multilevel",
                               missing = "remove", num_trees = 500L, mtry = NULL,
                               minsplit = 10L, minbucket = 5L, cp = 0.001,
                               maxdepth = 30L, sample_fraction = 1,
                               seed = NULL, importance = TRUE,
                               weighting = c("sampling", "uniform", "random"),
                               selection = c("node", "tree"), min_studies = 2L,
                               prediction_scale = c("fisher_z", "raw"), ...) {
  if(!is.null(structure) && !identical(structure, "multilevel")) stop("This wrapper uses structure='multilevel'")
  mars_rf(
    data = data,
    formula = formula,
    studyID = studyID,
    variance = variance,
    varcov_type = varcov_type,
    structure = "multilevel",
    missing = missing,
    num_trees = num_trees,
    mtry = mtry,
    minsplit = minsplit,
    minbucket = minbucket,
    cp = cp,
    maxdepth = maxdepth,
    sample_fraction = sample_fraction,
    seed = seed,
    importance = importance,
    weighting = match.arg(weighting), selection = match.arg(selection), min_studies = min_studies,
    prediction_scale = match.arg(prediction_scale),
    ...
  )
}

mars_rf_prepare_data <- function(data, studyID, effectID = NULL, sample_size = NULL,
                                 effectsize_type = NULL, formula = NULL,
                                 variable_names = NULL, effectsize_name = NULL,
                                 variance = NULL, varcov_type,
                                 structure = "univariate", intercept = FALSE,
                                 missing = "remove", multivariate_covs = NULL, require_predictors = TRUE) {
  if(!is.data.frame(data) || anyDuplicated(names(data))) stop("data must be a data frame with distinct column names")
  if(!is.null(formula) && structure == "multivariate") stop("Use effectsize_type inputs for multivariate forests")
  missing <- tolower(as.character(missing[1]))
  if(!missing %in% c("remove", "keep", "em")) {
    stop("missing must be one of \"remove\", \"keep\", or \"em\"")
  }

  if(!is.null(formula)) {
    return(mars_rf_prepare_formula_data(
      data = data,
      formula = formula,
      studyID = studyID,
      variance = variance,
      varcov_type = varcov_type,
      structure = structure,
      missing = missing, require_predictors = require_predictors
    ))
  }

  if(is.null(effectsize_type)) {
    stop("Provide either `formula` or `effectsize_type`.")
  }

  return(mars_rf_prepare_effectsize_data(
    data = data,
    studyID = studyID,
    effectID = effectID,
    sample_size = sample_size,
    effectsize_type = effectsize_type,
    variable_names = variable_names,
    effectsize_name = effectsize_name,
    varcov_type = varcov_type,
    intercept = intercept,
    missing = missing,
    multivariate_covs = multivariate_covs
  ))
}

mars_rf_prepare_formula_data <- function(data, formula, studyID, variance,
                                         varcov_type, structure, missing, require_predictors = TRUE) {
  mars_rf_require_columns(data, c(studyID, variance))
  chunks <- mars_rf_parse_formula(formula)
  if(structure == "univariate" && length(chunks$randomeffect)) stop("Random terms require mars_rf_multilevel()")
  if("." %in% all.names(chunks$fixed)) stop("Specify moderators explicitly; dot formulas can include outcomes or identifiers")
  moderator_columns <- all.vars(chunks$fixed)
  if(any(moderator_columns %in% all.vars(formula[[2]]))) stop("Response variables cannot also be moderators")
  em_impute <- list(applied = FALSE, converged = NA, iterations = 0L, columns = character(0))
  if(missing == "em") {
    em_res <- em_impute_moderators(data = data, moderator_columns = moderator_columns,
      studyID = studyID, categorical_columns = em_categorical_columns(formula))
    data <- em_res$data
    em_impute <- em_res$info
  }

  model_formula_chunks <- mars_rf_parse_formula(formula)
  environment(model_formula_chunks$fixed) <- environment(formula)
  if(structure == "multilevel" && !length(model_formula_chunks$randomeffect))
    stop("Multilevel models require a nested random-intercept term")
  random_components <- NULL
  random_names <- NULL
  Z_list <- NULL
  dim_random <- NULL
  random_data <- NULL

  data <- mars_rf_complete_cases(
    data = data,
    required_columns = unique(c(studyID, variance, all.vars(formula[[2]]), moderator_columns,
      if(length(chunks$randomeffect)) parse_randomname(chunks$randomeffect) else character())),
    missing = missing
  )

  if(!is.numeric(data[[variance]]) || any(!is.finite(data[[variance]]) | data[[variance]] <= 0))
    stop("Sampling variances must be finite and strictly positive")
  response <- eval(formula[[2]], data, environment(formula))
  if(!is.numeric(response) || length(response) != nrow(data) || any(!is.finite(response)))
    stop("The response expression must produce one finite numeric value per row")
  if(".rf_response" %in% names(data)) stop(".rf_response is reserved for the evaluated response")
  data$.rf_response <- as.numeric(response)
  model_formula_chunks$outcome <- ".rf_response"

  if(structure == "multilevel" && length(model_formula_chunks[["randomeffect"]]) > 0) {
    random_components <- parse_randomeffect(model_formula_chunks[["randomeffect"]])
    random_names <- parse_randomname(model_formula_chunks[["randomeffect"]])
    if(length(model_formula_chunks$randomeffect) != 1L ||
       any(vapply(random_components, function(f) trimws(strsplit(as.character(f)[2], "|", fixed = TRUE)[[1]][1]) != "1", logical(1)))) {
      stop("Multilevel models currently support one nested random-intercept term; random slopes and crossed terms are unsupported")
    }
    if(!identical(random_names[1], studyID)) stop("studyID must be the outermost random-intercept group")
    mars_rf_require_columns(data, random_names)
    if(anyNA(data[, random_names, drop = FALSE])) stop("Random-effect group IDs must not be missing")
    nested_context <- mars_rf_group_context(data, random_names)
    dim_random <- lapply(nested_context, function(z) length(unique(z)))
    names(dim_random) <- random_names
    random_data <- unique(data[, random_names, drop = FALSE])
  }

  Ss <- within_varcov(
    data = data,
    effect_name = model_formula_chunks$outcome,
    study = studyID,
    N = NULL,
    type = varcov_type,
    variance = variance
  )

  response <- as.numeric(data[[model_formula_chunks$outcome]])
  predictors <- mars_rf_extract_formula_predictors(data = data, fixed_formula = model_formula_chunks$fixed, require_predictors = require_predictors)
  random_tau <- NULL
  covariance_info <- mars_rf_covariance_info(data, studyID, Ss)
  case_weights <- mars_rf_weights(covariance_info, nrow(data))
  if(any(!is.finite(response))) stop("Response values must be finite")

  meta <- list(
    structure = structure,
    estimator = "RF",
    formula = formula,
    random_names = random_names,
    dim_random = dim_random,
    random_data = random_data,
    Z_list = Z_list,
    Ss = Ss,
    random_tau = random_tau
  )

  list(
    model_data = data,
    predictors = predictors,
    response = response,
    response_name = model_formula_chunks$outcome,
    study = data[[studyID]],
    resample_id = if(structure == "multilevel" && !is.null(random_names) && length(random_names) > 0L) {
      data[[random_names[[1]]]]
    } else {
      data[[studyID]]
    },
    resample_id_name = if(structure == "multilevel" && !is.null(random_names) && length(random_names) > 0L) {
      random_names[[1]]
    } else {
      studyID
    },
    study_id = studyID,
    effect_id = NULL,
    case_weights = case_weights,
    random_context = if(!is.null(random_names) && length(random_names) > 0L) {
      mars_rf_group_context(data, random_names)
    } else {
      NULL
    },
    missing_data = list(method = missing, em = em_impute),
    meta = meta,
    covariance_info = covariance_info,
    predictor_spec = mars_rf_formula_spec(
      fixed_formula = model_formula_chunks$fixed,
      data = data,
      columns = names(predictors)
    )
  )
}

mars_rf_prepare_effectsize_data <- function(data, studyID, effectID, sample_size,
                                            effectsize_type, variable_names,
                                            effectsize_name, varcov_type,
                                            intercept, missing,
                                            multivariate_covs = NULL) {
  if(!is.character(effectsize_type) || length(effectsize_type) != 1L || is.na(effectsize_type))
    stop("effectsize_type must be cor or smd")
  if(!is.null(multivariate_covs) && (!inherits(multivariate_covs, "formula") ||
     length(multivariate_covs) != 2L || "." %in% all.names(multivariate_covs)))
    stop("Supply a one-sided moderator formula with explicit predictors; dot formulas are unsupported")
  effectsize_type <- tolower(effectsize_type)

  if(effectsize_type == "cor") {
    if(!varcov_type %in% c("simple", "weighted", "average", "cor_simple", "cor_weighted", "cor_average"))
      stop("Correlation inputs require a raw-correlation simple, weighted, or average covariance type")
    if(is.null(sample_size) || is.null(variable_names)) {
      stop("For correlation inputs, provide `sample_size` and `variable_names`.")
    }

    moderator_columns <- mars_rf_detect_moderator_columns(multivariate_covs = multivariate_covs)
    if(any(moderator_columns %in% variable_names)) stop("Correlation response columns cannot also be moderators")
    reserved <- c("Variable1", "Variable2", "numID", "ri", "outcome", "study", "var", ".rf_unit")
    if(sample_size != "N") reserved <- c(reserved, "N")
    if(any(moderator_columns %in% reserved)) stop("Moderator names collide with correlation fields: ",
      paste(intersect(moderator_columns, reserved), collapse = ", "), ". Rename these moderators before fitting.")
    em_impute <- list(applied = FALSE, converged = NA, iterations = 0L, columns = character(0))
    if(missing == "em") {
      em_res <- em_impute_moderators(data = data, moderator_columns = moderator_columns,
      studyID = studyID, categorical_columns = em_categorical_columns(multivariate_covs))
      data <- em_res$data
      em_impute <- em_res$info
    }

    needed <- unique(c(studyID, sample_size, variable_names, moderator_columns))
    data <- mars_rf_complete_cases(data = data, required_columns = needed, missing = missing)

    if(!is.numeric(data[[sample_size]]) || any(!is.finite(data[[sample_size]]) | data[[sample_size]] <= 3))
      stop("Correlation sample sizes must be finite and greater than three")
    model_data <- prep_data(
      data = data,
      studyID = studyID,
      samp_size_name = sample_size,
      variable_names = variable_names
    )
    model_data <- mars_rf_bind_multivariate_covariates(
      wide_data = data,
      long_data = model_data,
      studyID = studyID,
      sample_size = sample_size,
      variable_names = variable_names
    )

    response_name <- "ri"
    study_col <- "study"
    effect_col <- "numID"
    if(anyDuplicated(data[[studyID]])) stop("Correlation inputs require one matrix per study")
    if(any(!is.finite(model_data$ri) | abs(model_data$ri) >= 1)) stop("Correlations must be finite and strictly between -1 and 1")
    unique_n <- model_data$N
    Ss <- within_varcov(
      data = model_data,
      effect_name = response_name,
      study = study_col,
      N = unique_n,
      type = varcov_type,
      variance = NULL
    )
  } else if(effectsize_type == "smd") {
    if(is.null(effectID) || is.null(effectsize_name) || is.null(sample_size)) {
      stop("For SMD multivariate inputs, provide `effectID`, `effectsize_name`, and `sample_size`.")
    }

    moderator_columns <- mars_rf_detect_moderator_columns(multivariate_covs = multivariate_covs)
    em_impute <- list(applied = FALSE, converged = NA, iterations = 0L, columns = character(0))
    if(missing == "em") {
      em_res <- em_impute_moderators(data = data, moderator_columns = moderator_columns,
      studyID = studyID, categorical_columns = em_categorical_columns(multivariate_covs))
      data <- em_res$data
      em_impute <- em_res$info
    }

    if(effectsize_name %in% moderator_columns) stop("The response column cannot also be a moderator")
    needed <- unique(c(studyID, effectID, effectsize_name, sample_size, moderator_columns))
    data <- mars_rf_complete_cases(data = data, required_columns = needed, missing = missing)
    if(anyNA(data[[effectID]])) stop("Effect IDs must not be missing")
    model_data <- data
    response_name <- effectsize_name
    study_col <- studyID
    effect_col <- effectID
    unique_n <- data[[sample_size]]
    Ss <- within_varcov(
      data = model_data,
      effect_name = response_name,
      study = study_col,
      N = unique_n,
      type = varcov_type,
      variance = NULL
    )
  } else {
    stop("Unsupported `effectsize_type` for mars_rf(): ", effectsize_type)
  }

  if(anyDuplicated(model_data[, c(study_col, effect_col), drop = FALSE]))
    stop("Multivariate inputs require unique effect IDs within each study")
  covariance_info <- mars_rf_covariance_info(model_data, study_col, Ss)
  model_data$var <- mars_rf_variances(covariance_info, nrow(model_data))
  if(any(!is.finite(model_data[[response_name]]))) stop("Response values must be finite")
  if(effectsize_type == "cor") {
    covariance_info$correlation <- list(data = model_data, type = varcov_type)
  }

  predictors <- mars_rf_build_multivariate_matrix(
    data = model_data,
    effect_col = effect_col,
    study_col = study_col,
    intercept = intercept,
    multivariate_covs = multivariate_covs
  )
  case_weights <- mars_rf_weights(covariance_info, nrow(model_data))

  meta <- list(
    structure = "multivariate",
    estimator = "RF",
    effectsize_type = effectsize_type,
    effectsize_name = response_name,
    study_id = study_col,
    effect_id = effect_col,
    design_matrix = design_matrix(
      data = model_data,
      effectID = effect_col,
      studyID = study_col,
      intercept = intercept,
      unlist = TRUE,
      multivariate_covs = multivariate_covs
    ),
    Ss = Ss
  )

  list(
    model_data = model_data,
    predictors = predictors,
    response = as.numeric(model_data[[response_name]]),
    response_name = response_name,
    study = model_data[[study_col]],
    resample_id = model_data[[study_col]],
    resample_id_name = study_col,
    study_id = study_col,
    effect_id = effect_col,
    case_weights = case_weights,
    random_context = NULL,
    missing_data = list(method = missing, em = em_impute),
    meta = meta,
    covariance_info = covariance_info,
    predictor_spec = mars_rf_multivariate_spec(
      effect_col = effect_col,
      study_col = study_col,
      intercept = intercept,
      multivariate_covs = multivariate_covs,
      data = model_data,
      columns = names(predictors)
    )
  )
}

mars_rf_detect_moderator_columns <- function(formula = NULL, multivariate_covs = NULL) {
  cols <- character(0)
  if(!is.null(formula)) {
    formula_chunks <- mars_rf_parse_formula(formula)
    cols <- c(cols, all.vars(formula_chunks[["fixed"]]))
  }
  if(!is.null(multivariate_covs)) {
    cols <- c(cols, all.vars(multivariate_covs))
  }
  unique(cols)
}

mars_rf_complete_cases <- function(data, required_columns, missing) {
  mars_rf_require_columns(data, required_columns)
  if(missing %in% c("remove", "em")) {
    keep <- stats::complete.cases(data[, required_columns, drop = FALSE])
    data <- data[keep, , drop = FALSE]
  }
  data
}

mars_rf_bind_multivariate_covariates <- function(wide_data, long_data, studyID,
                                                 sample_size, variable_names) {
  ignore_cols <- unique(c(studyID, variable_names))
  extra_cols <- setdiff(names(wide_data), c(ignore_cols, names(long_data)))
  if(length(extra_cols) == 0L) {
    return(long_data)
  }

  reps <- nrow(long_data) / nrow(wide_data)
  extra_df <- wide_data[rep(seq_len(nrow(wide_data)), each = reps), extra_cols, drop = FALSE]
  rownames(extra_df) <- NULL
  cbind(long_data, extra_df)
}

mars_rf_extract_formula_predictors <- function(data, fixed_formula, require_predictors = TRUE) {
  mf <- stats::model.frame(fixed_formula, data = data, na.action = stats::na.pass)
  if(ncol(mf) == 0L && !require_predictors) return(mf)
  if(ncol(mf) == 0L) {
    stop("Random forest models require at least one predictor in the fixed-effects part of the formula.")
  }
  out <- mars_rf_formula_frame(mf)
  rownames(out) <- NULL
  out
}

mars_rf_build_multivariate_matrix <- function(data, effect_col, study_col,
                                              intercept, multivariate_covs = NULL) {
  out <- data.frame(
    effect_id = factor(data[[effect_col]]),
    stringsAsFactors = FALSE
  )
  if(!is.null(multivariate_covs)) {
    mf <- stats::model.frame(multivariate_covs, data = data, na.action = stats::na.pass)
    if(ncol(mf) > 0L) {
      out <- cbind(out, mf)
    }
  }
  out <- mars_rf_sanitize_predictor_frame(out)
  rownames(out) <- NULL
  out
}

mars_rf_drop_intercept <- function(mm) {
  mm <- as.matrix(mm)
  if("(Intercept)" %in% colnames(mm)) {
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  }
  mm
}

mars_rf_sanitize_matrix_names <- function(mm) {
  mm <- as.matrix(mm)
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  mm
}

mars_rf_sanitize_predictor_frame <- function(df) {
  pieces <- lapply(seq_along(df), function(j) {
    value <- df[[j]]
    if(is.matrix(value)) {
      out <- as.data.frame(value)
      names(out) <- if(ncol(out) == 1L) names(df)[j] else paste0(names(df)[j], ".", seq_len(ncol(out)))
    } else {
      out <- data.frame(value, stringsAsFactors = FALSE)
      names(out) <- names(df)[j]
    }
    out
  })
  out <- do.call(cbind, pieces)
  names(out) <- make.names(names(out), unique = TRUE)
  for(j in seq_along(out)) if(is.character(out[[j]])) out[[j]] <- factor(out[[j]])
  out
}

mars_rf_formula_spec <- function(fixed_formula, data, columns) {
  list(
    type = "formula",
    fixed_formula = fixed_formula,
    terms = attr(stats::model.frame(fixed_formula, data, na.action = stats::na.pass), "terms"),
    factor_levels = mars_rf_factor_levels(data, all.vars(fixed_formula)),
    columns = columns
  )
}

mars_rf_multivariate_spec <- function(effect_col, study_col, intercept,
                                      multivariate_covs, data, columns) {
  vars <- unique(c(effect_col, mars_rf_detect_moderator_columns(multivariate_covs = multivariate_covs)))
  list(
    type = "multivariate",
    effect_col = effect_col,
    study_col = study_col,
    intercept = intercept,
    multivariate_covs = multivariate_covs,
    terms = if(!is.null(multivariate_covs)) attr(stats::model.frame(multivariate_covs, data, na.action = stats::na.pass), "terms") else NULL,
    factor_levels = mars_rf_factor_levels(data, vars),
    columns = columns
  )
}

mars_rf_factor_levels <- function(data, vars) {
  vars <- unique(vars[vars %in% names(data)])
  out <- lapply(vars, function(vv) {
    if(is.factor(data[[vv]]) || is.character(data[[vv]])) {
      unique(as.character(data[[vv]])[!is.na(data[[vv]])])
    } else {
      NULL
    }
  })
  names(out) <- vars
  out[!vapply(out, is.null, logical(1))]
}

mars_rf_require_columns <- function(data, columns) {
  missing <- setdiff(columns, names(data))
  if(length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))
}

mars_rf_covariance_info <- function(data, block_col, Ss) {
  mars_rf_require_columns(data, block_col)
  if(anyNA(data[[block_col]])) stop("Study IDs must not be missing")
  rows <- split(seq_len(nrow(data)), data[[block_col]], drop = TRUE)
  if(length(Ss) != length(rows)) stop("Sampling covariance blocks do not match studies")
  if(!is.null(names(Ss))) {
    if(anyDuplicated(names(Ss)) || !setequal(names(Ss), names(rows))) stop("Sampling covariance block names do not match study IDs")
    Ss <- Ss[names(rows)]
  }
  blocks <- lapply(seq_along(rows), function(j) {
    z <- Ss[[j]]
    if(!is.matrix(z)) z <- diag(as.numeric(z), nrow = length(z))
    if(!identical(dim(z), rep(length(rows[[j]]), 2L))) stop("Sampling covariance block dimensions do not match observations")
    mars_rf_validate_covariance(z)
    z
  })
  names(blocks) <- names(rows)
  list(block_rows = rows, Ss = blocks)
}

mars_rf_validate_covariance <- function(z) {
  if(!is.numeric(z) || any(!is.finite(z)) || any(diag(z) <= 0) ||
     !isTRUE(all.equal(z, t(z), check.attributes = FALSE)) ||
     inherits(try(chol(z), silent = TRUE), "try-error"))
    stop("Sampling covariance must be finite, symmetric and positive definite, with strictly positive variances")
  invisible(z)
}

mars_rf_variances <- function(info, n) {
  out <- rep(NA_real_, n)
  for(j in seq_along(info$block_rows)) out[info$block_rows[[j]]] <- diag(info$Ss[[j]])
  if(any(!is.finite(out) | out <= 0)) stop("Sampling variances must be finite and strictly positive")
  out
}

mars_rf_weights <- function(info, n) {
  w <- 1/mars_rf_variances(info, n)
  w/mean(w)
}

mars_rf_case_weights_from_Ss <- function(Ss, varcov_type) {
  v <- unlist(lapply(Ss, function(z) if(is.matrix(z)) diag(z) else as.numeric(z)))
  if(any(!is.finite(v) | v <= 0)) stop("Sampling variances must be finite and strictly positive")
  w <- 1/v
  w/mean(w)
}

mars_rf_group_context <- function(data, random_names) {
  if(!length(random_names)) return(NULL)
  values <- lapply(random_names, function(nm) {
    if(nm %in% names(data)) as.character(data[[nm]]) else rep(NA_character_, nrow(data))
  })
  out <- data.frame(row.names = seq_len(nrow(data)))
  for(j in seq_along(values)) {
    missing <- Reduce(`|`, lapply(values[seq_len(j)], is.na))
    key <- do.call(paste, c(lapply(values[seq_len(j)], function(v) paste0(nchar(v), ":", v)), sep = "|"))
    key[missing] <- NA_character_
    out[[random_names[j]]] <- key
  }
  out
}

mars_rf_node_covariance_matrix <- function(global_index, covariance_info) {
  n <- length(global_index)
  if(!n) return(matrix(numeric(), 0, 0))
  if(anyDuplicated(global_index)) stop("Replicated observations require independent bootstrap covariance blocks")
  out <- matrix(0, n, n)
  covered <- logical(n)
  for(j in seq_along(covariance_info$block_rows)) {
    rows <- covariance_info$block_rows[[j]]
    local <- match(global_index, rows)
    pos <- which(!is.na(local))
    if(!length(pos)) next
    z <- covariance_info$Ss[[j]]
    if(!is.matrix(z)) z <- diag(as.numeric(z), nrow = length(z))
    out[pos, pos] <- z[local[pos], local[pos], drop = FALSE]
    covered[pos] <- TRUE
  }
  if(!all(covered)) stop("Missing observation-to-covariance mapping")
  out
}

mars_rf_dense_bdiag <- function(parts) {
  sizes <- vapply(parts, nrow, integer(1))
  out <- matrix(0, sum(sizes), sum(sizes))
  offset <- 0L
  for(j in seq_along(parts)) {
    idx <- offset + seq_len(sizes[j])
    out[idx, idx] <- parts[[j]]
    offset <- offset + sizes[j]
  }
  out
}

mars_rf_bootstrap_sample <- function(sampled_units, resample_id, covariance_info, row_context = NULL) {
  indices <- lapply(sampled_units, function(unit) which(as.character(resample_id) == unit))
  index <- unlist(indices, use.names = FALSE)
  replica <- rep(seq_along(indices), lengths(indices))
  # Each bootstrap copy is an independent copy of its entire covariance block.
  blocks <- lapply(indices, mars_rf_node_covariance_matrix, covariance_info = covariance_info)
  rows <- split(seq_along(index), factor(replica, levels = seq_along(indices)))
  names(blocks) <- names(rows)
  ci <- list(block_rows = rows, Ss = blocks)
  if(!is.null(covariance_info$correlation)) {
    dat <- covariance_info$correlation$data[index, , drop = FALSE]
    dat$.rf_unit <- factor(replica, levels = seq_along(indices))
    ss <- within_varcov(dat, N = dat$N, effect_name = "ri", study = ".rf_unit",
                        type = covariance_info$correlation$type, variance = NULL)
    ci <- mars_rf_covariance_info(dat, ".rf_unit", ss)
  }
  ci$original_unit <- as.character(resample_id[index])
  if(identical(covariance_info$correlation$working_scale, "fisher_z"))
    ci <- mars_rf_fisher_covariance(ci, dat$ri)
  context <- if(!is.null(row_context)) row_context[index, , drop = FALSE] else NULL
  if(!is.null(context)) context$.rf_replica <- replica
  list(index = index, covariance_info = ci, row_context = context, replica = replica)
}

mars_rf_fit_forest <- function(x, y, study, resample_id, case_weights,
                               covariance_info, structure,
                               row_context = NULL, random_names = NULL,
                               random_tau = NULL,
                               num_trees = 500L, mtry = NULL,
                               minsplit = 10L, minbucket = 5L,
                               cp = 0.001, maxdepth = 30L,
                               sample_fraction = 1, importance = TRUE,
                               weighting = "sampling", selection = "tree", min_studies = 2L) {
  x <- as.data.frame(x)
  integer_control <- function(value, minimum, label) {
    if(!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
       value < minimum || value != floor(value) || value > .Machine$integer.max)
      stop(label, " must be a finite integer >= ", minimum)
  }
  integer_control(num_trees, 1, "num_trees")
  integer_control(minsplit, 2, "minsplit")
  integer_control(minbucket, 1, "minbucket")
  integer_control(maxdepth, 0, "maxdepth")
  integer_control(min_studies, 1, "min_studies")
  if(length(cp) != 1L || !is.finite(cp) || cp < 0) stop("cp must be finite and nonnegative")
  if(length(sample_fraction) != 1L || !is.finite(sample_fraction) || sample_fraction <= 0)
    stop("sample_fraction must be finite and positive")
  if(!nrow(x) || !ncol(x) || length(y) != nrow(x) || any(!is.finite(y)))
    stop("A finite response and at least one predictor and observation are required")
  if(anyNA(resample_id)) stop("Resampling IDs must not be missing")
  moderator_names <- setdiff(names(x), if(structure == "multivariate") "effect_id" else character())
  if(is.null(mtry)) mtry <- if(length(moderator_names)) max(1L, floor(sqrt(length(moderator_names)))) else 0L
  integer_control(mtry, if(length(moderator_names)) 1 else 0, "mtry")
  if(mtry > length(moderator_names)) stop("mtry cannot exceed the number of moderator predictors")
  units <- sort(unique(as.character(resample_id)))
  n_draw <- ceiling(sample_fraction * length(units))
  if(!is.finite(n_draw) || n_draw > .Machine$integer.max) stop("sample_fraction requests too many draws")
  trees <- vector("list", num_trees)
  oob_sum <- numeric(length(y)); oob_count <- integer(length(y))
  vi <- setNames(numeric(ncol(x)), names(x))
  diagnostics <- list(); tau_roots <- list()
  for(tt in seq_len(num_trees)) {
    sampled <- sample(units, n_draw, replace = TRUE)
    boot <- mars_rf_bootstrap_sample(sampled, resample_id, covariance_info, row_context)
    index <- boot$index
    vars <- if(selection == "tree") {
      if(mtry) sample(moderator_names, mtry, replace = FALSE) else character()
    } else moderator_names
    # Outcome identity is structural in a multivariate leaf, not an optional moderator.
    if(structure == "multivariate") vars <- unique(c("effect_id", vars))
    train <- x[index, vars, drop = FALSE]
    weights <- mars_rf_split_weights(boot$covariance_info, y[index], weighting)
    weight_tau <- attr(weights, "tau")
    root_fit <- NULL
    if(structure == "multilevel" && length(random_names)) {
      root_fit <- mars_rf_leaf_fit(train, y[index], seq_along(index), boot$covariance_info,
                                    structure, boot$row_context, random_names, min_studies = min_studies)
      tau_roots[[tt]] <- if(root_fit$estimator == "ML") root_fit$tau else setNames(rep(NA_real_, length(root_fit$tau)), names(root_fit$tau))
    }
    fitted <- mars_rf_fit_tree(train, y[index], weights, seq_along(index), boot$covariance_info,
      structure, as.character(resample_id[index]), boot$row_context, random_names,
      minsplit = minsplit, minbucket = minbucket, cp = cp, maxdepth = maxdepth,
      root_fit = root_fit, selection = selection, mtry = mtry, min_studies = min_studies)
    trees[[tt]] <- list(fit = fitted, predictors = vars, sampled_units = sampled,
                       inbag_counts = table(factor(sampled, levels = units)),
                       weight_tau = weight_tau,
                       random_tau = if(!is.null(root_fit)) root_fit$tau else NULL,
                       root_diagnostic = if(!is.null(root_fit)) root_fit[c("estimator", "convergence", "diagnostic")] else NULL)
    dd <- fitted$diagnostics
    if(nrow(dd)) { dd$tree <- tt; diagnostics[[tt]] <- dd }
    if(importance) vi[names(fitted$variable_importance)] <- vi[names(fitted$variable_importance)] + fitted$variable_importance
    oob <- which(!as.character(resample_id) %in% sampled)
    if(length(oob)) {
      predictions <- mars_rf_predict_tree(fitted, x[oob, vars, drop = FALSE],
        if(!is.null(row_context)) row_context[oob, , drop = FALSE] else NULL)
      if(any(!is.finite(predictions))) stop("Nonfinite OOB prediction")
      oob_sum[oob] <- oob_sum[oob] + predictions
      oob_count[oob] <- oob_count[oob] + 1L
    }
  }
  oob <- rep(NA_real_, length(y))
  seen <- oob_count > 0L
  oob[seen] <- oob_sum[seen]/oob_count[seen]
  importance_df <- data.frame(predictor = names(vi), importance = unname(vi)/num_trees)
  importance_df <- importance_df[order(importance_df$importance, decreasing = TRUE), , drop = FALSE]
  list(trees = trees, oob_predictions = oob, oob_counts = oob_count,
       oob_coverage = mean(seen), variable_importance = importance_df,
       diagnostics = if(length(diagnostics)) do.call(rbind, diagnostics) else data.frame(),
       random_tau = if(length(tau_roots)) apply(do.call(rbind, tau_roots), 2, function(z) if(all(is.na(z))) NA_real_ else stats::median(z, na.rm = TRUE)) else NULL)
}

mars_rf_predict_internal <- function(forest, newdata, row_context = NULL) {
  n <- nrow(newdata)
  if(!n) return(numeric())
  pred <- lapply(forest$trees, function(tree) mars_rf_predict_tree(tree$fit,
    newdata[, tree$predictors, drop = FALSE], row_context))
  rowMeans(matrix(unlist(pred, use.names = FALSE), nrow = n, ncol = length(pred)))
}

mars_rf_weighted_rmse <- function(actual, predicted, weights) {
  keep <- is.finite(actual) & is.finite(predicted) & is.finite(weights)
  if(!any(keep)) return(NA_real_)
  sqrt(stats::weighted.mean((actual[keep]-predicted[keep])^2, weights[keep]))
}

mars_rf_weighted_r2 <- function(actual, predicted, weights) {
  keep <- is.finite(actual) & is.finite(predicted) & is.finite(weights)
  if(sum(keep) < 2L) return(NA_real_)
  mu <- stats::weighted.mean(actual[keep], weights[keep])
  total <- sum(weights[keep]*(actual[keep]-mu)^2)
  if(total <= 0) return(NA_real_)
  1-sum(weights[keep]*(actual[keep]-predicted[keep])^2)/total
}

mars_rf_align_newdata <- function(object, newdata) {
  spec <- object$predictor_spec
  newdata <- as.data.frame(newdata)
  if(is.null(spec$terms) && spec$type == "formula")
    stop("Refit this RF object to obtain a stored training transformation specification")
  needed <- if(spec$type == "formula") all.vars(spec$fixed_formula) else
    c(spec$effect_col, if(!is.null(spec$multivariate_covs)) all.vars(spec$multivariate_covs))
  mars_rf_require_columns(newdata, needed)
  if(!nrow(newdata)) return(object$predictors[FALSE, , drop = FALSE])
  newdata <- mars_rf_apply_factor_levels(newdata, spec$factor_levels)
  newdata <- mars_rf_em_predict(object$em_spec, newdata)
  if(spec$type == "formula") {
    frame <- mars_rf_formula_frame(stats::model.frame(spec$terms, newdata, na.action = stats::na.pass))
  } else {
    if(anyNA(newdata[[spec$effect_col]])) stop("Prediction effect IDs must not be missing")
    frame <- data.frame(effect_id = factor(newdata[[spec$effect_col]]))
    if(!is.null(spec$terms)) frame <- cbind(frame, stats::model.frame(spec$terms, newdata, na.action = stats::na.pass))
  }
  frame <- mars_rf_sanitize_predictor_frame(frame)
  mars_rf_align_frame_columns(frame, spec$columns, object$predictors)
}

mars_rf_align_frame_columns <- function(df, target_columns, template_df) {
  mars_rf_require_columns(df, target_columns)
  df <- df[, target_columns, drop = FALSE]
  for(nm in target_columns) {
    if(is.factor(template_df[[nm]])) {
      unknown <- !is.na(df[[nm]]) & !as.character(df[[nm]]) %in% levels(template_df[[nm]])
      if(any(unknown)) stop("Unknown factor levels for predictor ", nm)
      df[[nm]] <- factor(as.character(df[[nm]]), levels = levels(template_df[[nm]]))
    } else {
      df[[nm]] <- as.numeric(df[[nm]])
      if(any(!is.na(df[[nm]]) & !is.finite(df[[nm]]))) stop("Predictors must be finite or NA")
    }
  }
  df
}

mars_rf_weighted_loss <- function(y, weights) {
  sum(weights*(y-stats::weighted.mean(y, weights))^2)
}

mars_rf_fit_tree <- function(x, y, weights, global_index, covariance_info,
                             structure, resample_id, row_context = NULL, random_names = NULL,
                             random_tau = NULL, minsplit, minbucket, cp, maxdepth, root_fit = NULL,
                             selection = "tree", mtry = ncol(x), min_studies = 1L) {
  if(any(!is.finite(y)) || any(!is.finite(weights) | weights <= 0)) stop("Invalid tree responses or weights")
  for(j in seq_along(x)) if(is.numeric(x[[j]]) && any(!is.na(x[[j]]) & !is.finite(x[[j]]))) stop("Predictors must be finite or NA")
  root_risk <- mars_rf_weighted_loss(y, weights)
  penalty <- cp * root_risk
  build <- function(index, depth) {
    yy <- y[index]; ww <- weights[index]
    risk <- mars_rf_weighted_loss(yy, ww)
    node <- list(is_leaf = TRUE, prediction = stats::weighted.mean(yy, ww),
                 n = length(index), risk = risk, subtree_risk = risk, leaves = 1L,
                 complexity = Inf, training_index = index, random_effects = list(), linear_model = NULL)
    if(length(index) < minsplit || depth >= maxdepth || risk <= 0) return(node)
    candidate_names <- names(x)
    if(selection == "node") {
      moderators <- setdiff(candidate_names, if(structure == "multivariate") "effect_id" else character())
      candidate_names <- c(if(structure == "multivariate") "effect_id" else character(),
        if(mtry) sample(moderators, min(mtry, length(moderators))) else character())
    }
    split <- mars_rf_best_split(x[index, candidate_names, drop = FALSE], yy, ww, minbucket,
      resample_id[index], min_studies)
    if(is.null(split) || risk-split$risk <= penalty) return(node)
    node$is_leaf <- FALSE
    node$split_name <- split$name; node$split_type <- split$type
    node$split_value <- split$value; node$split_levels_left <- split$levels
    node$missing_direction <- split$missing_direction
    node$left <- build(index[split$left], depth+1L)
    node$right <- build(index[!split$left], depth+1L)
    node
  }
  tree <- build(seq_along(y), 0L)
  # Cost-complexity pruning uses the same additive loss as screening.
  refresh <- function(node) {
    if(node$is_leaf) return(node)
    node$left <- refresh(node$left); node$right <- refresh(node$right)
    node$subtree_risk <- node$left$subtree_risk + node$right$subtree_risk
    node$leaves <- node$left$leaves + node$right$leaves
    node$complexity <- (node$risk-node$subtree_risk)/(node$leaves-1)
    if(node$complexity <= penalty) {
      node$is_leaf <- TRUE; node$left <- node$right <- NULL
      node$leaves <- 1L; node$subtree_risk <- node$risk
    }
    node
  }
  tree <- refresh(tree)
  vi <- setNames(numeric(ncol(x)), names(x)); diagnostics <- list()
  refine <- function(node) {
    if(!node$is_leaf) {
      vi[node$split_name] <<- vi[node$split_name] + node$risk-node$left$risk-node$right$risk
      node$left <- refine(node$left); node$right <- refine(node$right)
    } else if(structure != "univariate") {
      i <- node$training_index
      fit <- if(length(i) == length(y) && !is.null(root_fit)) root_fit else
        mars_rf_leaf_fit(x[i, , drop = FALSE], y[i], global_index[i], covariance_info,
                         structure, if(!is.null(row_context)) row_context[i, , drop = FALSE] else NULL, random_names, min_studies = min_studies)
      node$linear_model <- fit$linear_model
      node$prediction <- fit$linear_model$coefficients[["(Intercept)"]]
      node$random_effects <- fit$random_effects
      node$node_estimator <- fit$estimator; node$tau <- fit$tau
      node$fit_diagnostic <- fit$diagnostic
      diagnostics[[length(diagnostics)+1L]] <<- data.frame(estimator = fit$estimator,
        convergence = fit$convergence, rank = fit$rank, n = length(i), studies = fit$n_studies, diagnostic = fit$diagnostic)
    }
    node$training_index <- NULL
    node
  }
  tree <- refine(tree)
  list(tree = tree, variable_importance = vi[vi > 0],
       diagnostics = if(length(diagnostics)) do.call(rbind, diagnostics) else data.frame())
}

mars_rf_best_split <- function(x, y, weights, minbucket, groups = seq_along(y), min_studies = 1L) {
  best <- NULL; best_risk <- Inf
  for(name in names(x)) {
    value <- x[[name]]; observed <- !is.na(value)
    if(is.factor(value)) {
      levels <- levels(value)[levels(value) %in% as.character(value[observed])]
      if(length(levels) < 2L) next
      if(length(levels) <= 8L) {
        candidates <- unlist(lapply(seq_len(floor(length(levels)/2)), function(k)
          utils::combn(levels, k, simplify = FALSE)), recursive = FALSE)
      } else {
        means <- vapply(levels, function(level) stats::weighted.mean(y[observed & value == level], weights[observed & value == level]), numeric(1))
        ordered <- levels[order(means)]
        candidates <- lapply(seq_len(length(levels)-1L), function(k) ordered[seq_len(k)])
      }
    } else {
      values <- sort(unique(value[observed]))
      if(length(values) < 2L) next
      candidates <- as.list(values[-length(values)]/2 + values[-1L]/2)
    }
    for(candidate in candidates) for(direction in if(any(!observed)) c("left", "right") else "left") {
      left <- if(is.factor(value)) as.character(value) %in% candidate else value <= candidate
      left[!observed] <- direction == "left"
      if(sum(left) < minbucket || sum(!left) < minbucket ||
         length(unique(groups[left])) < min_studies || length(unique(groups[!left])) < min_studies) next
      risk <- mars_rf_weighted_loss(y[left], weights[left]) + mars_rf_weighted_loss(y[!left], weights[!left])
      if(risk < best_risk) {
        best_risk <- risk
        best <- list(name = name, type = if(is.factor(value)) "factor" else "numeric",
          value = if(!is.factor(value)) candidate else NULL,
          levels = if(is.factor(value)) candidate else NULL, left = left,
          missing_direction = direction, risk = risk)
      }
    }
  }
  best
}

mars_rf_predict_tree <- function(tree_obj, newdata, row_context = NULL) {
  vapply(seq_len(nrow(newdata)), function(i) mars_rf_predict_row(tree_obj$tree,
    newdata[i, , drop = FALSE], if(!is.null(row_context)) row_context[i, , drop = FALSE] else NULL), numeric(1))
}

mars_rf_predict_row <- function(node, row, row_context = NULL) {
  if(!node$is_leaf) {
    value <- row[[node$split_name]][1]
    direction <- if(is.na(value)) node$missing_direction else if(node$split_type == "numeric") {
      if(value <= node$split_value) "left" else "right"
    } else if(as.character(value) %in% node$split_levels_left) "left" else "right"
    return(mars_rf_predict_row(node[[direction]], row, row_context))
  }
  value <- node$prediction
  if(!is.null(node$linear_model)) {
    mm <- mars_rf_build_node_model_matrix(node$linear_model, row)
    value <- drop(mm %*% node$linear_model$coefficients)
  }
  if(!is.null(row_context)) for(name in names(node$random_effects)) {
    key <- row_context[[name]][1]
    if(!is.na(key) && key %in% names(node$random_effects[[name]])) value <- value + node$random_effects[[name]][[key]]
  }
  value
}

mars_rf_leaf_design <- function(x) {
  x <- as.data.frame(x)
  fill <- list()
  for(name in names(x)) {
    if(is.factor(x[[name]])) {
      tab <- table(x[[name]])
      if(!length(tab)) {
        x[[name]] <- factor(rep("missing", nrow(x)), levels = "missing")
        tab <- table(x[[name]])
      }
      fill[[name]] <- names(tab)[which.max(tab)]
      x[[name]][is.na(x[[name]])] <- fill[[name]]
    } else {
      fill[[name]] <- if(all(is.na(x[[name]]))) 0 else stats::median(x[[name]], na.rm = TRUE)
      x[[name]][is.na(x[[name]])] <- fill[[name]]
    }
  }
  # A one-level factor contributes only the intercept in this leaf.
  keep <- names(x)[!vapply(x, function(z) is.factor(z) && length(unique(z)) < 2L, logical(1))]
  used <- x[, keep, drop = FALSE]
  terms <- if(length(keep)) stats::terms(~ ., data = used) else stats::terms(~ 1)
  mm <- stats::model.matrix(terms, used)
  xlevels <- lapply(used[vapply(used, is.factor, logical(1))], levels)
  list(matrix = mm, terms = terms, xlevels = xlevels, fill = fill, used = keep)
}

mars_rf_build_node_model_matrix <- function(linear_model, data) {
  data <- as.data.frame(data)
  for(name in linear_model$used) {
    if(is.factor(data[[name]]) || name %in% names(linear_model$xlevels)) {
      data[[name]] <- factor(as.character(data[[name]]), levels = linear_model$xlevels[[name]])
    }
    data[[name]][is.na(data[[name]])] <- linear_model$fill[[name]]
  }
  mm <- stats::model.matrix(linear_model$terms, data[, linear_model$used, drop = FALSE], xlev = linear_model$xlevels)
  out <- matrix(0, nrow(data), length(linear_model$coefficients), dimnames = list(NULL, names(linear_model$coefficients)))
  common <- intersect(colnames(mm), colnames(out))
  out[, common] <- mm[, common, drop = FALSE]
  out
}

mars_rf_leaf_fit <- function(x, y, index, covariance_info, structure,
                             row_context = NULL, random_names = NULL, maxit = 200L, min_studies = 2L) {
  design <- mars_rf_leaf_design(x)
  X <- design$matrix
  S <- mars_rf_node_covariance_matrix(index, covariance_info)
  mars_rf_validate_covariance(S)
  # Work in standardized coordinates for stable, unit-invariant rank decisions.
  center <- colMeans(X); center[1] <- 0
  scale <- sqrt(colMeans(sweep(X, 2, center)^2)); scale[scale == 0] <- 1
  XX <- sweep(sweep(X, 2, center), 2, scale, "/")
  qr_x <- qr(XX, tol = 1e-10)
  rank <- qr_x$rank
  columns <- sort(qr_x$pivot[seq_len(rank)])
  XX <- XX[, columns, drop = FALSE]
  bases <- list(); Z <- list(); key_maps <- list()
  if(structure == "multivariate") {
    for(level in levels(x$effect_id)) bases[[level]] <- diag(as.numeric(x$effect_id == level), nrow = length(y))
  } else if(structure == "multilevel" && length(random_names)) {
    replica <- if(".rf_replica" %in% names(row_context)) row_context$.rf_replica else rep(1L, length(y))
    for(name in random_names) {
      original <- row_context[[name]]
      key <- paste(replica, original, sep = ":")
      levels <- unique(key)
      z <- outer(key, levels, `==`)*1
      Z[[name]] <- z
      key_maps[[name]] <- original[match(levels, key)]
      bases[[name]] <- tcrossprod(z)
    }
  }
  evaluate <- function(tau, details = FALSE) {
    V <- S
    for(j in seq_along(bases)) V <- V + tau[j]*bases[[j]]
    ch <- chol(V)
    wx <- forwardsolve(t(ch), XX); wy <- forwardsolve(t(ch), y)
    qr_w <- qr(wx, tol = 1e-12)
    if(qr_w$rank != ncol(wx)) stop("Whitened leaf design is rank deficient")
    b <- qr.coef(qr_w, wy)
    residual <- as.numeric(wy-wx %*% b)
    value <- 2*sum(log(diag(ch))) + sum(residual^2)
    if(details) list(value = value, beta = b, V = V, chol = ch) else value
  }
  tau <- setNames(numeric(length(bases)), names(bases))
  estimator <- "GLS"; diagnostic <- ""; convergence <- 0L
  n_groups <- sum(vapply(covariance_info$block_rows, function(rows) any(rows %in% index), logical(1)))
  if(!is.null(covariance_info$original_unit)) n_groups <- length(unique(covariance_info$original_unit[index]))
  active <- which(vapply(bases, function(z) any(z != 0), logical(1)))
  independent <- !length(active) || qr(do.call(cbind, lapply(bases[active], as.numeric)))$rank == length(active)
  if(length(active) && independent && n_groups >= max(2L, min_studies) && length(y) > rank) {
    start <- rep(max(stats::var(y)*.1, 1e-4), length(active))
    objective <- function(par) { candidate <- tau; candidate[active] <- par; evaluate(candidate) }
    fit <- tryCatch(stats::optim(start, objective, method = "L-BFGS-B", lower = rep(0, length(active)),
      control = list(maxit = maxit, factr = 1e7)), error = function(e) e)
    if(!inherits(fit, "error") && fit$convergence == 0L && is.finite(fit$value)) {
      tau[active] <- fit$par; estimator <- "ML"
    } else {
      estimator <- "GLS_fallback"
      convergence <- if(inherits(fit, "error")) 99L else fit$convergence
      diagnostic <- if(inherits(fit, "error")) conditionMessage(fit) else "Variance optimization did not converge; used sampling-covariance GLS"
    }
  } else if(length(bases)) {
    estimator <- "GLS_insufficient"
    diagnostic <- if(!independent) "Variance components are indistinguishable in this leaf; used GLS" else
      "Insufficient distinct studies or residual degrees of freedom for variance estimation; used GLS"
  }
  result <- evaluate(tau, details = TRUE)
  standardized <- numeric(ncol(X)); standardized[columns] <- result$beta
  beta <- standardized/scale
  beta[1] <- beta[1]-sum(center*beta)
  beta <- setNames(beta, colnames(X))
  model <- c(design[c("terms", "xlevels", "fill", "used")], list(coefficients = beta))
  random_effects <- list()
  if(length(Z)) {
    residual <- y-as.numeric(X %*% beta)
    Vinv_residual <- backsolve(result$chol, forwardsolve(t(result$chol), residual))
    for(name in names(Z)) {
      u <- as.numeric(tau[[name]] * crossprod(Z[[name]], Vinv_residual))
      # Independent bootstrap copies predict the original group through their mean BLUP.
      random_effects[[name]] <- tapply(u, key_maps[[name]], mean)
    }
  }
  list(linear_model = model, random_effects = random_effects, tau = tau,
       estimator = estimator, convergence = convergence, diagnostic = diagnostic,
       rank = rank, n_studies = n_groups, objective = result$value)
}

mars_rf_apply_factor_levels <- function(data, factor_levels) {
  if(length(factor_levels) == 0L) {
    return(data)
  }
  for(nm in names(factor_levels)) {
    if(nm %in% names(data)) {
      unknown <- !is.na(data[[nm]]) & !as.character(data[[nm]]) %in% factor_levels[[nm]]
      if(any(unknown)) stop("Unknown factor levels for predictor ", nm)
      data[[nm]] <- factor(as.character(data[[nm]]), levels = factor_levels[[nm]])
    }
  }
  data
}

#' Predict from a Random Forest Meta-Analysis
#'
#' @param object Fitted mars_rf object.
#' @param newdata Data frame of raw predictors. NULL uses the prepared training data.
#'   Correlation matrix prediction additionally needs the internal effect and study
#'   ID columns named in object$effect_id and object$study_id.
#' @param type response returns predictions on the effect scale; working returns
#'   the forest fitting scale; matrix returns complete named correlation matrices.
#' @param re_form conditional includes available known-group BLUPs; population
#'   omits every random-effect contribution. Unknown groups receive zero BLUPs.
#' @param matrix_action warn checks complete correlation matrices and reports
#'   invalid predictions; error rejects them; none skips checks; repair explicitly
#'   projects complete matrices using Matrix::nearPD(corr=TRUE).
#' @param ... Additional arguments are rejected.
#' @returns A numeric vector or a list of correlation matrices. Matrix results
#'   include a diagnostics attribute with eigenvalues, repair indicators and
#'   maximum changes. Repaired vector results include matrix_diagnostics.
#' @details Back-transforming Fisher-z predictions ensures pairwise bounds but
#'   does not ensure joint matrix validity. Raw-scale extrapolation can violate
#'   bounds. Repair requires each group to contain every effect ID exactly once;
#'   checks on vector predictions inspect only complete groups. Transformations
#'   and EM conditional moments are frozen at training. These are point predictions,
#'   without prediction intervals or confirmatory inference.
#' @export
predict.mars_rf <- function(object, newdata = NULL,
                            type = c("response", "working", "matrix"),
                            re_form = c("conditional", "population"),
                            matrix_action = c("warn", "error", "repair", "none"), ...) {
  if(length(list(...))) stop("Unused prediction arguments")
  type <- match.arg(type); re_form <- match.arg(re_form); matrix_action <- match.arg(matrix_action)
  if(is.null(newdata)) {
    newdata <- object$data
    if(type == "response" && re_form == "conditional" && matrix_action == "none") return(object$fitted)
  }
  aligned <- mars_rf_align_newdata(object, newdata)
  ctx <- if(re_form == "conditional" && !is.null(object$random_names) && length(object$random_names) > 0L) {
    mars_rf_group_context(as.data.frame(newdata), object$random_names)
  } else {
    NULL
  }
  values <- mars_rf_predict_internal(
    forest = list(trees = object$forest),
    newdata = aligned,
    row_context = ctx
  )
  if(type == "working") return(values)
  if(identical(object$prediction_scale, "fisher_z")) values <- tanh(values)
  if(identical(object$effectsize_type, "cor"))
    return(mars_rf_correlation_predictions(object, newdata, values, type, matrix_action))
  if(type == "matrix") stop("Matrix prediction requires a correlation forest")
  values
}

#' @export
summary.mars_rf <- function(object, ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Coefficient inference overrides are not supported for this model family.")
  out <- list(
    call = object$call,
    structure = object$structure,
    num_trees = length(object$forest),
    predictors = object$candidate_predictors,
    oob_coverage = object$oob_coverage,
    oob_rmse = object$oob_rmse,
    oob_r2 = object$oob_r2,
    variable_importance = object$variable_importance,
    fit_diagnostics = object$fit_diagnostics,
    oob_note = object$oob_note,
    oob_by_effect = object$oob_by_effect, weighting = object$weighting, selection = object$selection
  )
  class(out) <- "summary.mars_rf"
  out
}

#' @export
print.summary.mars_rf <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("Random forest meta-analysis\n")
  cat("Structure:", x$structure, "\n")
  cat("Trees:", x$num_trees, "\n")
  cat("Predictor selection:", x$selection, "; split weighting:", x$weighting, "\n")
  cat("Predictors:", paste(x$predictors, collapse = ", "), "\n")
  if(!is.null(x$oob_note)) cat(x$oob_note, "\n")
  if(nrow(x$fit_diagnostics)) cat("Leaf fits with fallback:", sum(x$fit_diagnostics$estimator %in% c("GLS_fallback", "GLS_insufficient")), "\n")
  cat("OOB coverage:", round(100 * x$oob_coverage, digits), "%\n")
  cat("OOB RMSE:", round(x$oob_rmse, digits), "\n")
  cat("OOB R-squared:", round(x$oob_r2, digits), "\n")
  if(nrow(x$variable_importance) > 0L) {
    cat("\nTop variable importance:\n")
    print(utils::head(x$variable_importance, 10), row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.mars_rf <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' Random Forest Variable Importance
#'
#' Returns aggregated split-based variable importance for a fitted
#' \code{\link{mars_rf}}
#' object.
#'
#' @param object A fitted `"mars_rf"` object.
#' @param scale Logical or NULL. For split importance, NULL defaults to TRUE and
#'   returns relative importance summing to one when any reduction is positive.
#'   Permutation importance defaults to FALSE and cannot be normalized this way.
#' @param type Split-loss importance or held-out grouped permutation importance.
#' @param validation Optional `mars_rf_validate()` result with permutations,
#'   computed for this fitted workflow. Reuses its importance without refitting.
#' @param folds,repeats,seed Controls for grouped validation when validation is NULL.
#' @details Split importance omits terminal linear coefficients and can favor
#'   variables with many candidate splits. Permutation importance measures changes
#'   in held-out squared error, includes terminal prediction contributions, and
#'   is not a significance test. Correlated moderators may share importance.
#' @param ... Additional arguments are rejected.
#'
#' @returns A data frame of variable importance values.
#'
#' @examples
#' \donttest{
#' rf_fit <- mars_rf_univariate(
#'   data = teacher_expectancy,
#'   formula = yi ~ year + weeks,
#'   studyID = "study",
#'   variance = "vi",
#'   num_trees = 25,
#'   seed = 123
#' )
#' rf_importance(rf_fit)
#' }
#'
#' @export
rf_importance <- function(object, scale = NULL, ...) {
  UseMethod("rf_importance")
}

#' @rdname rf_importance
#' @export
rf_importance.mars_rf <- function(object, scale = NULL, type = c("split", "permutation"),
                                  validation = NULL, folds = 5L, repeats = 5L, seed = 1L, ...) {
  if(length(list(...))) stop("Unused importance arguments")
  type <- match.arg(type)
  if(is.null(scale)) scale <- type == "split"
  if(!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE")
  if(type == "permutation") {
    if(scale) stop("Permutation importance is reported as a change in squared error; use scale=FALSE")
    if(is.null(validation)) validation <- mars_rf_validate(object, folds, seed, permutation_repeats = repeats)
    if(!inherits(validation, "mars_rf_validation") || !nrow(validation$permutation_importance))
      stop("Supply validation computed with permutation_repeats > 0")
    return(validation$permutation_importance)
  }
  out <- object$variable_importance
  if(scale && nrow(out) > 0L) {
    total <- sum(out$importance)
    if(is.finite(total) && total > 0) {
      out$importance <- out$importance / total
    }
  }
  out
}
