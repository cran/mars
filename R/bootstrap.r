#' Bootstrap one independent-unit sample
#'
#' Resamples complete independent study or outer-cluster blocks and refits MARS.
#' Duplicate copies receive fresh study, random-group, and robust-cluster IDs.
#'
#' @param data Data used for analysis
#' @param studyID Character string representing the study ID
#' @param effectID Character string representing the effect size ID
#' @param sample_size Character string representing the sample size of the studies.
#' @param effectsize_type Type of effect size being analyzed
#' @param formula The formula used for specifying the fixed and random structure.
#' Used for univariate and multilevel structures.
#' @param variable_names Vector of character strings representing the attributes with
#'   correlations. The attributes that are correlated should be separated by an
#'   underscore.
#' @param effectsize_name Character string representing the name of the effect size
#'   column in the data.
#' @param estimation_method Estimator. NULL uses REML for ordinary models and
#'   MLE for LASSO. Explicit LASSO estimation must use MLE.
#' @param variance Character string representing the name of the variance of the effect size in the data.
#' @param varcov_type Sampling covariance type. NULL uses the formula structure
#'   or weighted correlation covariance. Specify the SMD covariance type explicitly.
#' @param weights User specified matrix of weights for analysis.
#' @param structure Between-study covariance structure. NULL infers univariate
#'   or multilevel from formula; effect-size inputs use UN, or multivariate for LASSO.
#' @param intercept Whether a model intercept should be specified, default is FALSE
#'  meaning no intercept. See details for more information.
#' @param missing Whether missing data should be removed, or kept. Default is
#' removing.
#' @param optim_method Optimization method that is passed to the optim function.
#'  Default is 'L-BFGS-B'.
#' @param robustID A character vector specifying the cluster group to use for computing the robust standard errors.
#' @param multivariate_covs A one-sided formula to specify the covariates used in a multivariate analysis.
#' @param lasso Fit the current mars_lasso() engine in every sample. Summaries
#'   describe coefficient and selection stability without inferential intervals.
#' @param lasso_args Named controls for mars_lasso(), including lambda_grid,
#'   folds, selection, seed, maxit and tol. Cross-validation preprocessing is
#'   learned separately within each training fold.
#' @param tol NULL retains the fitting engine's default: 1e7 factr for ordinary
#'   L-BFGS-B fits, or 1e-7 numerical tolerance for LASSO. Supply a LASSO
#'   tolerance here or in lasso_args, once.
#' @param ... Additional arguments forwarded to mars(), such as tau2 or robust_args.
#'
#' @examples
#' \donttest{
#' boot_fit <- bootstrap_mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' }
#'
#' @export
bootstrap_mars <- function(data, studyID, effectID = NULL, sample_size = NULL, effectsize_type = NULL,
                           formula = NULL,
                           variable_names = NULL, effectsize_name = NULL,
                           estimation_method = NULL, variance = NULL,
                           varcov_type = NULL, weights = NULL,
                           structure = NULL, intercept = FALSE,
                           missing = 'remove', optim_method = "L-BFGS-B",
                           robustID = NULL, multivariate_covs = NULL,
                           lasso = FALSE,
                           lasso_args = list(),
                           tol = NULL, ...) {

  args <- rs_prepare_args(rs_capture_args(bootstrap_mars, environment(), list(...)))
  info <- rs_groups(data, studyID, args$structure, args$formula, robustID)
  if(length(info$groups) < 2L) stop("Bootstrap requires at least two independent units.")
  selected <- sample.int(length(info$groups), length(info$groups), replace = TRUE)
  sampled <- rs_sample(data, info, selected, weights, bootstrap = TRUE,
                       effectsize_type = effectsize_type)
  args$data <- sampled$data
  args$weights <- sampled$weights
  rs_fit(args)
}

#' Replicate the bootstrap computations
#' @param number_bootstraps The number of bootstraps to perform, default is 999.
#' @param future_seed Seed control forwarded to \code{future.apply::future_lapply(future.seed = ...)}.
#' @param ... Additional function arguments to pass to the `bootstrap_mars()` function.
#' @param on_error How failed replicate fits are handled: warn and retain, stop,
#'   or keep silently. The original full-data fit must succeed.
#' @return A list of replicate fits, with original_fit and robust_type attributes.
#' @details Whole dependence blocks are sampled. Supplied weights must be positive
#'   definite, aligned with original rows, and independent between blocks. Supplied
#'   weights for expanded correlation data are unsupported. Fixed-effect factor
#'   levels, contrasts and transformed-predictor bases retain their original
#'   coordinates. Nonestimable original designs are recorded as failed fits.
#' @examples
#' \donttest{
#' boot_reps <- replicate_bootstrap(
#'   number_bootstraps = 5,
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' }
#'
#' @export
replicate_bootstrap <- function(number_bootstraps = 999,
                                future_seed = TRUE, on_error = c("warn", "stop", "keep"), ...) {
  number_bootstraps <- rs_count(number_bootstraps, "number_bootstraps")
  on_error <- match.arg(on_error)
  args <- list(...)
  original <- rs_original_fit(args)
  args <- rs_prepare_args(args, original)
  out <- apply_replicates(seq_len(number_bootstraps),
    function(xx) rs_try(function() do.call(bootstrap_mars, args), on_error), future_seed)
  rs_list(out, "bootstrap", original, match.call())
}

apply_replicates <- function(iterable, FUN, future_seed = TRUE) {
  future.apply::future_lapply(iterable, FUN, future.seed = future_seed)
}

resample_units <- function(data, structure, formula = NULL, studyID = NULL, robustID = NULL) {
  info <- rs_groups(data, studyID, structure, formula, robustID)
  if(structure == "univariate" && is.null(robustID) && !anyDuplicated(data[[studyID]]))
    seq_len(nrow(data)) else info$values
}

#' Jackknife mars wrapper
#'
#' This is a wrapper around \code{mars()} to perform leave-one-out jackknife
#' estimation for a single omitted unit.
#'
#' @param leave_out Unit to omit from the dataset. For single-level models this
#' with one row per study this is a row index. Otherwise it is a study ID,
#' outermost random-group value, or robustID value, matching replicate_jackknife().
#' @param data Data used for analysis.
#' @param studyID Character string representing the study ID.
#' @param effectID Character string representing the effect size ID.
#' @param sample_size Character string representing the sample size of the studies.
#' @param effectsize_type Type of effect size being analyzed.
#' @param formula The formula used for specifying the fixed and random structure.
#' @param variable_names Vector of character strings representing the attributes with
#'   correlations. The attributes that are correlated should be separated by an
#'   underscore.
#' @param effectsize_name Character string representing the name of the effect size
#'   column in the data.
#' @param estimation_method Estimator. NULL uses REML for ordinary models and MLE for LASSO.
#' @param variance Character string representing the variance column name.
#' @param varcov_type Type of variance covariance matrix computed.
#' @param weights User specified matrix of weights for analysis.
#' @param structure Between-study covariance structure; NULL infers it from formula.
#' @param intercept Whether a model intercept should be specified.
#' @param missing Whether missing data should be removed, or kept.
#' @param optim_method Optimization method passed to \code{optim()}.
#' @param robustID A character vector specifying the cluster group to use for robust standard errors.
#' @param multivariate_covs A one-sided formula for multivariate analysis covariates.
#' @param jackknife_target Analysis to fit after each leave-one-out omission.
#'   Use \code{"complete_data"} for the standard MARS re-fit, or one of
#'   \code{"beta_selection"}, \code{"beta_binomial"}, or
#'   \code{"logistic_selection"} to refit the omitted dataset and then apply
#'   \code{\link{publication_bias}} with that method.
#' @param publication_bias_args Optional named list of extra arguments passed to
#'   \code{\link{publication_bias}} when \code{jackknife_target} is a
#'   publication-bias method.
#' @param lasso Refit mars_lasso(); summaries describe selection stability.
#' @param lasso_args Named controls for mars_lasso(), such as folds and selection.
#' @param tol NULL retains the fitting engine's default tolerance.
#' @param ... Additional arguments passed to \code{\link{mars}} for each
#'   jackknife re-fit.
#'
#' @examples
#' \donttest{
#' jack_fit <- sample_jackknife(
#'   leave_out = 1,
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' }
#'
#' @export
sample_jackknife <- function(leave_out, data, studyID, effectID = NULL, sample_size = NULL, effectsize_type = NULL,
                             formula = NULL,
                             variable_names = NULL, effectsize_name = NULL,
                             estimation_method = NULL, variance = NULL,
                             varcov_type = NULL, weights = NULL,
                             structure = NULL, intercept = FALSE,
                             missing = 'remove', optim_method = "L-BFGS-B",
                             robustID = NULL, multivariate_covs = NULL,
                             jackknife_target = c("complete_data", "beta_selection", "beta_binomial", "logistic_selection"),
                             publication_bias_args = list(),
                             lasso = FALSE,
                             lasso_args = list(),
                             tol = NULL, ...) {
  jackknife_target <- match.arg(jackknife_target)

  args <- rs_prepare_args(rs_capture_args(sample_jackknife, environment(), list(...)))
  info <- rs_groups(data, studyID, args$structure, args$formula, robustID)
  units <- resample_units(data, args$structure, args$formula, studyID, robustID)
  if(length(leave_out) != 1L || anyNA(leave_out) || !leave_out %in% units)
    stop("leave_out must identify exactly one existing resampling unit.")
  selected <- setdiff(seq_along(info$groups), match(leave_out, units))
  if(!length(selected)) stop("Jackknife omission removed all rows from data.")
  sampled <- rs_sample(data, info, selected, weights, effectsize_type = effectsize_type)
  args$data <- sampled$data
  args$weights <- sampled$weights
  rs_fit(args)
}

#' Replicate the jackknife computations
#' @param data Data used for analysis.
#' @param structure Between-study covariance structure; NULL infers it from formula.
#' @param formula The formula used for specifying the fixed and random structure.
#' @param future_seed Seed control forwarded to \code{future.apply::future_lapply(future.seed = ...)}.
#' @param ... Additional function arguments passed to \code{sample_jackknife()}.
#' @param on_error How failed replicate fits are handled: warn and retain, stop,
#'   or keep silently. The original full-data fit must succeed.
#' @return A named list of omission fits, with the full-data original_fit attribute.
#' @examples
#' \donttest{
#' jack_reps <- replicate_jackknife(
#'   data = teacher_expectancy,
#'   structure = "univariate",
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate"
#' )
#' }
#'
#' @export
replicate_jackknife <- function(data, structure = NULL, formula = NULL,
                                future_seed = TRUE, on_error = c("warn", "stop", "keep"), ...) {
  on_error <- match.arg(on_error)
  args <- c(list(data = data, structure = structure, formula = formula), list(...))
  model_args <- rs_mars_args(args)
  units <- resample_units(data, model_args$structure, formula, args$studyID, args$robustID)
  if(length(units) < 2L) stop("Jackknife requires at least two independent units.")
  original <- rs_original_fit(args)
  args <- rs_prepare_args(args, original)
  out <- apply_replicates(units, function(u)
    rs_try(function() do.call(sample_jackknife, c(list(leave_out = u), args)), on_error), future_seed)
  names(out) <- as.character(units)
  rs_list(out, "jackknife", original, match.call())
}

#' Permutation mars wrapper
#'
#' This is a wrapper around \code{mars()} to perform one permutation replicate.
#' Independent univariate mean models permute effect signs. Global moderator
#' tests permute entire moderator blocks relative to effects and sampling variances.
#' Dependent, scale, LASSO, and supplied-weight models are rejected.
#'
#' @param data Data used for analysis
#' @param studyID Character string representing the study ID
#' @param effectID Character string representing the effect size ID
#' @param sample_size Character string representing the sample size of the studies.
#' @param effectsize_type Type of effect size being analyzed
#' @param formula The formula used for specifying the fixed and random structure.
#' @param variable_names Vector of character strings representing the attributes with
#'   correlations. The attributes that are correlated should be separated by an
#'   underscore.
#' @param effectsize_name Character string representing the name of the effect size
#'   column in the data.
#' @param estimation_method MLE or REML; NULL uses REML.
#' @param variance Character string representing the name of the variance of the effect size in the data.
#' @param varcov_type Type of variance covariance matrix computed.
#' @param weights User specified matrix of weights for analysis.
#' @param structure Between-study covariance structure; NULL infers it from formula.
#' @param intercept Whether a model intercept should be specified.
#' @param missing Whether missing data should be removed, or kept.
#' @param optim_method Optimization method that is passed to the optim function.
#' @param robustID A character vector specifying the cluster group to use for computing the robust standard errors.
#' @param multivariate_covs A one-sided formula to specify the covariates used in a multivariate analysis.
#' @param lasso Must be FALSE; LASSO permutation inference is unsupported.
#' @param lasso_args Named controls for mars_lasso(), such as folds and selection.
#' @param tol NULL retains the fitting engine's default tolerance.
#' @param ... Additional arguments forwarded to mars(), such as tau2 or robust_args.
#' @param scheme auto selects sign changes for intercept-only models and moderator
#'   permutation otherwise. sign requires independent symmetric errors around zero.
#' @param assume_exchangeable Set TRUE only when moderator blocks are exchangeable
#'   relative to effects and variances under the global null of all slopes zero.
#' @details This function returns one transformed fit. Use replicate_permutation()
#'   for inference, which retains the observed model and null statistics.
#' @examples
#' \donttest{
#' perm_fit <- permutation_mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' }
#'
#' @export
permutation_mars <- function(data, studyID, effectID = NULL, sample_size = NULL, effectsize_type = NULL,
                             formula = NULL,
                             variable_names = NULL, effectsize_name = NULL,
                             estimation_method = NULL, variance = NULL,
                             varcov_type = NULL, weights = NULL,
                             structure = NULL, intercept = FALSE,
                             missing = 'remove', optim_method = "L-BFGS-B",
                             robustID = NULL, multivariate_covs = NULL,
                             lasso = FALSE,
                             lasso_args = list(),
                             tol = NULL, scheme = c("auto", "sign", "moderators"),
                             assume_exchangeable = FALSE, ...) {
  args <- rs_capture_args(permutation_mars, environment(), list(...))
  spec <- rs_permutation_spec(args, scheme, assume_exchangeable)
  spec$args$data <- rs_permutation_data(spec, rs_random_transform(spec))
  rs_fit(spec$args)
}

#' Replicate the permutation computations
#' @param number_permutations The number of permutations to perform, default is 999.
#' @param future_seed Seed control forwarded to \code{future.apply::future_lapply(future.seed = ...)}.
#' @param ... Additional function arguments passed to the \code{permutation_mars()} function.
#' @param scheme auto selects sign changes for intercept-only models and moderator
#'   permutation otherwise. sign requires independent symmetric errors around zero.
#' @param assume_exchangeable Set TRUE only when moderator blocks are exchangeable
#'   relative to effects and variances under the global null of all slopes zero.
#' @param exact Enumerate every sign pattern or row permutation. Default FALSE.
#' @param max_exact Maximum number of exact transformations, default 50000.
#' @param alternative Coefficient-test tail: two.sided, greater, or less. The global
#'   moderator Wald statistic always uses its upper tail.
#' @return A list with original_fit, robust_type, and permutation-statistic attributes.
#' @details number_permutations counts random transformations; the observed fit is
#'   included once more to prevent zero p-values. Exact enumeration includes every
#'   transformation, including the identity. Any failed or non-estimable statistic
#'   withholds that test's p-value. Moderator p-values test the global null, not
#'   partial hypotheses conditional on nuisance moderators. Null-statistic quantiles
#'   are not confidence intervals. No permutation confidence intervals are supplied.
#' @examples
#' \donttest{
#' perm_reps <- replicate_permutation(
#'   number_permutations = 5,
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' }
#'
#' @export
replicate_permutation <- function(number_permutations = 999,
                                  future_seed = TRUE, exact = FALSE,
                                  scheme = c("auto", "sign", "moderators"),
                                  assume_exchangeable = FALSE,
                                  alternative = c("two.sided", "greater", "less"),
                                  max_exact = 50000L, ...) {
  rs_permutation_test(list(...), number_permutations, future_seed, exact,
                      scheme, assume_exchangeable, alternative, max_exact, match.call())
}

#' Deprecated permutation wrapper
#'
#' Use [replicate_permutation()] for the same arguments and results.
#' @inheritParams replicate_permutation
#' @param ... Additional arguments passed to [replicate_permutation()].
#' @return The result of [replicate_permutation()].
#' @export
conduct_permutation <- function(number_permutations = 999,
                                future_seed = TRUE, ...) {
  .Deprecated("replicate_permutation")
  replicate_permutation(number_permutations = number_permutations,
                        future_seed = future_seed, ...)
}

#' Bootstrap network meta-analysis
#'
#' Performs one study-level bootstrap resample and refits \code{\link{network_meta}}.
#' All rows from sampled studies are retained together. When a study is sampled
#' more than once, copied study IDs are relabeled so the replicated blocks are
#' treated as independent bootstrap studies.
#'
#' @param data A contrast-level network meta-analysis data frame.
#' @param study_id Character string naming the study ID column.
#' @param treatment_1 Character string naming the first treatment column.
#' @param treatment_2 Character string naming the second treatment column.
#' @param effect Character string naming the effect-size column.
#' @param variance Character string naming the sampling-variance column.
#' @param on_error How fitting errors should be handled. \code{"warn"} returns
#'   an error object with a warning, \code{"keep"} returns the error object
#'   silently, and \code{"stop"} throws the fitting error.
#' @param ... Additional arguments passed to \code{\link{network_meta}}.
#'
#' @return A fitted \code{"nma_mars"} object, or an \code{"nma_resample_error"}
#'   object when \code{on_error} is \code{"warn"} or \code{"keep"} and fitting
#'   fails.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' boot_fit <- bootstrap_network_meta(
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#'
#' @export
bootstrap_network_meta <- function(data,
                                   study_id,
                                   treatment_1,
                                   treatment_2,
                                   effect,
                                   variance,
                                   on_error = c("warn", "stop", "keep"),
                                   ...) {
  nma_resample_check_data(data, study_id)
  on_error <- match.arg(on_error)
  studies <- unique(data[[study_id]])
  if(length(studies) < 2L) stop("Bootstrap requires at least two independent studies.")
  sampled <- studies[sample.int(length(studies), length(studies), replace=TRUE)]
  groups <- lapply(sampled, function(s) which(data[[study_id]] == s))
  prepared <- nma_resample_covariance(data, study_id, variance, nma_resample_args(data, treatment_1, treatment_2, list(...)), groups, bootstrap=TRUE)
  do.call(nma_fit_resample, c(list(data=prepared$data, study_id=study_id,
    treatment_1=treatment_1, treatment_2=treatment_2, effect=effect,
    variance=variance, on_error=on_error), prepared$args))
}

#' Replicate network meta-analysis bootstraps
#'
#' @param number_bootstraps Number of bootstrap replications.
#' @param future_seed Seed control forwarded to
#'   \code{future.apply::future_lapply(future.seed = ...)}.
#' @param ... Additional arguments passed to \code{\link{bootstrap_network_meta}}.
#'
#' @return A list of fitted \code{"nma_mars"} replicate objects.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' boot_reps <- replicate_network_bootstrap(
#'   number_bootstraps = 2,
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#'
#' @export
replicate_network_bootstrap <- function(number_bootstraps = 999,
                                        future_seed = TRUE, ...) {
  number_bootstraps <- rs_count(number_bootstraps, "number_bootstraps")
  args <- list(...)
  original <- do.call(network_meta, args[setdiff(names(args), "on_error")])
  if(!is.null(original$fit$convergence) && original$fit$convergence != 0L)
    stop("Original network optimization did not converge.")
  args$reference <- original$reference
  out <- apply_replicates(seq_len(number_bootstraps),
    function(xx) do.call(bootstrap_network_meta, args), future_seed)
  out <- nma_resample_list(out, type = "bootstrap", call = match.call())
  attr(out, "original_fit") <- original
  out
}

#' Jackknife network meta-analysis
#'
#' Performs one leave-one-study-out jackknife omission and refits
#' \code{\link{network_meta}}.
#'
#' @param leave_out Study ID value to omit.
#' @inheritParams bootstrap_network_meta
#'
#' @return A fitted \code{"nma_mars"} object, or an \code{"nma_resample_error"}
#'   object when fitting fails and errors are retained.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' jack_fit <- jackknife_network_meta(
#'   leave_out = "S1",
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#'
#' @export
jackknife_network_meta <- function(leave_out,
                                   data,
                                   study_id,
                                   treatment_1,
                                   treatment_2,
                                   effect,
                                   variance,
                                   on_error = c("warn", "stop", "keep"),
                                   ...) {
  nma_resample_check_data(data, study_id)
  on_error <- match.arg(on_error)
  if(length(leave_out) != 1L || anyNA(leave_out) || !leave_out %in% data[[study_id]])
    stop("leave_out must identify one existing study.")
  studies <- setdiff(unique(data[[study_id]]), leave_out)
  if(!length(studies)) stop("Jackknife omission removed all rows from data.")
  groups <- lapply(studies, function(s) which(data[[study_id]] == s))
  prepared <- nma_resample_covariance(data, study_id, variance, nma_resample_args(data, treatment_1, treatment_2, list(...)), groups, bootstrap=FALSE)
  do.call(nma_fit_resample, c(list(data=prepared$data, study_id=study_id,
    treatment_1=treatment_1, treatment_2=treatment_2, effect=effect,
    variance=variance, on_error=on_error), prepared$args))
}

#' Replicate network meta-analysis jackknife omissions
#'
#' @inheritParams replicate_network_bootstrap
#' @inheritParams bootstrap_network_meta
#'
#' @return A named list of fitted \code{"nma_mars"} replicate objects, named by
#'   the omitted study.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' jack_reps <- replicate_network_jackknife(
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#'
#' @export
replicate_network_jackknife <- function(data, study_id, future_seed = TRUE, ...) {
  nma_resample_check_data(data, study_id)
  units <- unique(data[[study_id]])
  if(length(units) < 2L) stop("Jackknife requires at least two independent studies.")
  args <- c(list(data = data, study_id = study_id), list(...))
  original <- do.call(network_meta, args[setdiff(names(args), "on_error")])
  if(!is.null(original$fit$convergence) && original$fit$convergence != 0L)
    stop("Original network optimization did not converge.")
  args$reference <- original$reference
  out <- apply_replicates(units, function(u)
    do.call(jackknife_network_meta, c(list(leave_out = u), args)), future_seed)
  names(out) <- as.character(units)
  out <- nma_resample_list(out, type = "jackknife", call = match.call())
  attr(out, "original_fit") <- original
  out
}

#' Primary network meta-analysis alternative-estimation function
#'
#' @param type Network resampling method: \code{"bootstrap"} or \code{"jackknife"}.
#' @param ... Additional arguments passed to the selected network resampling
#'   replicate function.
#'
#' @return A list of fitted \code{"nma_mars"} replicate objects.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' nma_reps <- network_alt_estimation(
#'   type = "bootstrap",
#'   number_bootstraps = 2,
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#'
#' @export
network_alt_estimation <- function(type = c("bootstrap", "jackknife"), ...) {
  if (identical(type, "permutation")) {
    stop("Network permutation inference is unsupported; use bootstrap or jackknife sensitivity analyses.",
         call. = FALSE)
  }
  type <- match.arg(type)
  switch(type,
         bootstrap = replicate_network_bootstrap(...),
         jackknife = replicate_network_jackknife(...))
}

#' Compute summaries from network meta-analysis resampling replications
#'
#' @param object A list of fitted \code{"nma_mars"} objects from network
#'   bootstrap or jackknife replications.
#' @param type Type of alternative estimation summary to compute.
#' @param quantiles Quantiles for distribution summaries.
#'
#' @return An \code{"nma_boot"} object containing replicate estimates,
#'   quantiles, bootstrap uncertainty or jackknife sensitivity summaries, and
#'   a separate \code{moderator_summary} table when moderators are fitted.
#' @param level Coverage for bootstrap percentile CIs, jackknife model-fit CIs,
#'   and descriptive jackknife ranges.
#' @param original_fit Optional original full-data network fit.
#' @details Summaries retain treatment, outcome, and time identities. Full-data
#'   reference selection is retained by replicate wrappers. Fits losing treatments
#'   are recorded as failed rather than changing the estimand. Moderator coefficients
#'   retain their treatment, moderator, outcome, and time coordinates across fits.
#'   Bootstrap \code{boot_repl} contains the empirical draws; \code{quantiles} gives
#'   their percentiles and \code{bootstrap_se} is their sample standard deviation.
#'   Bootstrap SEs and CIs require at least two finite draws and an 80 percent
#'   per-quantity success rate. Jackknife summaries describe changes from the
#'   original fit, omission minima/maxima, and maximum absolute changes.
#'   \code{jackknife_comparisons} retains each omitted fit's estimates, SEs, CIs,
#'   and signed changes from full-data inference. \code{jackknife_uncertainty}
#'   summarizes SE ranges and maximum changes in SEs and confidence limits.
#'   These use the inference from each fitted model, including its degrees of
#'   freedom, without computing another SE from the omission distribution.
#'   \code{omission_changes} retains signed changes
#'   indexed by omitted study. Inspect \code{complete} and \code{n_valid} for
#'   incomplete omissions; the reported ranges describe available fits only.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#'
#' nma_reps <- replicate_network_bootstrap(
#'   number_bootstraps = 2,
#'   data = nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' compute_network_alt_stats(nma_reps)
#' }
#'
#' @export
compute_network_alt_stats <- function(object, type = NULL,
                                      quantiles = c(0.025, 0.5, 0.975), level = .95,
                                      original_fit = NULL) {
  if(is.null(type)) type <- attr(object, "robust_type", exact = TRUE)
  if(is.null(type)) stop("Supply type for a manually assembled resample list.")
  type <- match.arg(type, c("bootstrap", "jackknife", "permutation"))
  calculate_network_resampling(object, type, quantiles, level, original_fit)
}

nma_resample_list <- function(object, type, call = NULL) {
  attr(object, "robust_type") <- type
  attr(object, "call") <- call
  class(object) <- c("nma_resamples", class(object))
  object
}

nma_resample_check_data <- function(data, study_id) {
  if(!is.data.frame(data) || !nrow(data)) stop("data must be a non-empty data frame.")
  if(!is.character(study_id) || length(study_id) != 1L || is.na(study_id) ||
     !study_id %in% names(data)) stop("study_id must name a column in data.")
  if(anyNA(data[[study_id]]) || any(!nzchar(as.character(data[[study_id]]))))
    stop("Study IDs must be nonmissing and nonempty.")
  invisible(TRUE)
}

nma_fit_resample <- function(data, study_id, treatment_1, treatment_2, effect, variance,
                             on_error = c("warn", "stop", "keep"),
                             .expected_treatments = NULL, ...) {
  on_error <- match.arg(on_error)
  fit <- tryCatch({
    treatments <- sort(unique(c(as.character(data[[treatment_1]]), as.character(data[[treatment_2]]))))
    if(!is.null(.expected_treatments) && !setequal(treatments, .expected_treatments))
      stop("Resample lost original treatments; network parameters and rankings are not jointly estimable.")
    z <- network_meta(data, study_id, treatment_1, treatment_2, effect, variance, ...)
    if(!is.null(z$fit$convergence) && z$fit$convergence != 0L)
      stop("Network resample optimization did not converge.")
    z
  }, error = function(e) e)
  if(!inherits(fit, "error")) return(fit)
  if(on_error == "stop") stop(fit)
  err <- structure(list(message = conditionMessage(fit), call = fit$call), class = "nma_resample_error")
  if(on_error == "warn") warning("Network resample fit failed: ", err$message, call. = FALSE)
  err
}

calculate_network_resampling <- function(object,
                                         type = c("bootstrap", "jackknife", "permutation"),
                                         quantiles = c(0.025, 0.5, 0.975), level = .95,
                                         original_fit = NULL) {
  type <- match.arg(type)
  if(type == "permutation") stop("Network permutation inference is unsupported.")
  if(!is.list(object) || !length(object)) stop("object must be a non-empty list of network replications.")
  quantiles <- rs_quantiles(quantiles)
  if(is.null(original_fit)) original_fit <- attr(object, "original_fit", exact = TRUE)
  ok <- vapply(object, inherits, logical(1), what = "nma_mars")
  if(is.null(original_fit) && !any(ok)) stop("No successful network replications or original fit were found.")
  successful <- object[ok]
  if(length(successful)) {
    references <- vapply(successful, function(z) z$reference, character(1))
    if(length(unique(c(references, original_fit$reference))) > 1L)
      stop("Network resampling cannot combine fits with different reference treatments.")
  }
  f <- rs_frame(object, original_fit, nma_resample_numeric_elements, "nma_resample_error")
  summary_ci <- rs_distribution(f$data, type, f$original, level)
  maps <- lapply(c(if(!is.null(original_fit)) list(original_fit), successful),
                 function(z) attr(nma_resample_numeric_elements(z), "parameter_map"))
  map <- do.call(rbind, maps)
  map <- map[!duplicated(map$id), , drop = FALSE]
  quantile_summary <- matrix(unlist(lapply(f$data, function(x) {
    x <- x[is.finite(x)]
    if(length(x)) as.numeric(stats::quantile(x, quantiles, names = FALSE)) else rep(NA_real_, length(quantiles))
  })), nrow = ncol(f$data), byrow = TRUE,
  dimnames = list(colnames(f$data), paste0(format(quantiles*100, trim = TRUE), "%")))
  effects_map <- map[map$effect_type %in% c("direct", "indirect", "total"), , drop = FALSE]
  effects_summary <- cbind(effects_map[, c("effect_type", "treatment_1", "treatment_2", "outcome", "time"), drop = FALSE],
                          summary_ci[effects_map$id, , drop = FALSE])
  basic_map <- map[map$effect_type == "basic_effects", , drop = FALSE]
  basic_summary <- cbind(data.frame(treatment = basic_map$treatment_2),
                        summary_ci[basic_map$id, , drop = FALSE])
  moderator_map <- map[map$effect_type == "moderator", , drop = FALSE]
  moderator_summary <- cbind(moderator_map[, c("term", "treatment_1", "treatment_2", "moderator", "outcome", "time"), drop = FALSE],
                             summary_ci[moderator_map$id, , drop = FALSE])
  rownames(moderator_summary) <- moderator_map$id
  first <- if(!is.null(original_fit)) original_fit else successful[[1L]]
  out <- list(summary = summary_ci, effects_summary = effects_summary,
    basic_effects_summary = basic_summary, moderator_summary = moderator_summary,
    parameter_map = map, quantiles = quantile_summary,
    number_repl = length(object), number_success = sum(ok), number_failed = sum(!ok),
    robust_type = type, level = rs_level(level),
    interval_method = if(type == "jackknife") "model-fit confidence intervals; leave-out sensitivity" else "percentile bootstrap",
    boot_repl = if(type == "bootstrap") f$data else NULL,
    jack_repl = if(type == "jackknife") f$data else NULL,
    omission_changes = if(type == "jackknife") rs_omission_changes(f$data, f$original) else NULL,
    failures = object[!ok], original_fit = original_fit,
    model_information = nma_resample_model_information(first))
  if(type == "jackknife") {
    inference <- rs_jackknife_inference(object, original_fit, nma_resample_inference,
      "nma_resample_error", level)
    out$jackknife_comparisons <- inference$comparisons
    out$jackknife_uncertainty <- inference$summary
  }
  class(out) <- c("nma_boot", "mars_boot")
  out
}

nma_resample_numeric_elements <- function(object) {
  out <- numeric(); rows <- list()
  add <- function(id, value, kind, t1 = NA_character_, t2 = NA_character_,
                  outcome = NA_character_, time = NA_character_,
                  moderator = NA_character_, term = NA_character_) {
    if(id %in% names(out)) stop("Duplicate network parameter identifiers: ", id)
    out[id] <<- as.numeric(value)
    rows[[length(rows)+1L]] <<- data.frame(id = id, effect_type = kind,
      treatment_1 = t1, treatment_2 = t2, outcome = outcome, time = time,
      moderator = moderator, term = term)
  }
  if(!is.null(object$basic_effects)) for(nm in names(object$basic_effects))
    add(paste0("basic_effects.", nma_resample_clean_label(nm)), object$basic_effects[[nm]],
        "basic_effects", object$reference, nm)
  if(length(object$moderators)) {
    map <- object$coefficient_map
    beta <- as.numeric(object$fit$beta)
    if(is.null(map) || nrow(map) != length(beta) ||
       !identical(map$column_index, seq_along(beta)))
      stop("Network moderator summaries require coefficient metadata from a current fit.")
    strata_id <- function(value) if(is.na(value)) "N" else paste0("V", nma_resample_clean_label(value))
    for(j in which(map$role == "moderator")) {
      id <- paste0("moderator.", nma_resample_clean_label(map$treatment_1[j]), "_vs_",
        nma_resample_clean_label(map$treatment_2[j]), "::", nma_resample_clean_label(map$moderator[j]),
        "::outcome=", strata_id(map$outcome[j]), "::time=", strata_id(map$time[j]))
      add(id, beta[map$column_index[j]], "moderator", map$treatment_1[j], map$treatment_2[j],
          map$outcome[j], map$time[j], map$moderator[j], map$term[j])
    }
  }
  effects <- object$effects
  if(is.data.frame(effects)) for(j in seq_len(nrow(effects))) {
    t1 <- as.character(effects$treatment_1[j]); t2 <- as.character(effects$treatment_2[j])
    strata <- object$spec$stratum_cols
    suffix <- if(length(strata)) paste0("::", paste(vapply(strata, function(nm)
      paste0(nma_resample_clean_label(nm), "=", nma_resample_clean_label(effects[[nm]][j])), character(1)), collapse = "::")) else ""
    label <- paste0(nma_resample_comparison_label(nma_resample_clean_label(t1), nma_resample_clean_label(t2)), suffix)
    outcome_name <- object$refit_args$outcome; time_name <- object$refit_args$time
    outcome <- if(!is.null(outcome_name) && outcome_name %in% names(effects)) as.character(effects[[outcome_name]][j]) else NA_character_
    time <- if(!is.null(time_name) && time_name %in% names(effects)) as.character(effects[[time_name]][j]) else NA_character_
    for(kind in intersect(c("direct", "indirect", "total"), names(effects)))
      add(paste0(kind, ".", label), effects[[kind]][j], kind, t1, t2, outcome, time)
  }
  ranking <- object$ranking$rankings
  if(is.data.frame(ranking)) for(col in names(ranking)[vapply(ranking, is.numeric, logical(1))])
    for(j in seq_len(nrow(ranking))) add(paste0("ranking.", col, ".", nma_resample_clean_label(ranking$treatment[j])),
      ranking[[col]][j], "ranking", t2 = as.character(ranking$treatment[j]))
  stats <- object$fit_stats
  if(is.data.frame(stats) && nrow(stats)) for(nm in names(stats)[vapply(stats, is.numeric, logical(1))])
    add(paste0("fit_stats.", nm), stats[[nm]][1L], "fit_stats")
  heterogeneity <- object$heterogeneity_summary$tau2
  if(is.data.frame(heterogeneity)) for(nm in names(heterogeneity)[vapply(heterogeneity, is.numeric, logical(1))])
    for(j in seq_len(nrow(heterogeneity))) add(paste0("heterogeneity.", nm, ".", nma_resample_clean_label(heterogeneity$component[j])),
      heterogeneity[[nm]][j], "heterogeneity")
  attr(out, "parameter_map") <- do.call(rbind, rows)
  out
}

nma_resample_inference <- function(object, level) {
  values <- nma_resample_numeric_elements(object)
  map <- attr(values, "parameter_map")
  rows <- list()
  source <- if(object$inference == "CR1") "cluster_robust_CR1" else "model_based"
  basic <- map[map$effect_type == "basic_effects", , drop = FALSE]
  if(nrow(basic)) {
    se <- stats::setNames(rep(0, length(object$basic_effects)), names(object$basic_effects))
    se[object$spec$basic] <- sqrt(pmax(diag(object$basic_effects_covariance), 0))
    rows[[length(rows)+1L]] <- rs_inference_rows(basic$id, values[basic$id],
      se[basic$treatment_2], level, object$df, source)
  }
  moderator <- map[map$effect_type == "moderator", , drop = FALSE]
  if(nrow(moderator)) {
    coef <- object$fit_coefficients[match(moderator$term, object$fit_coefficients$term), , drop = FALSE]
    rows[[length(rows)+1L]] <- rs_inference_rows(moderator$id, coef$estimate,
      coef$std_error, level, coef$df, source)
  }
  for(kind in c("direct", "indirect", "total")) {
    effects <- map[map$effect_type == kind, , drop = FALSE]
    if(nrow(effects)) rows[[length(rows)+1L]] <- rs_inference_rows(effects$id,
      values[effects$id], object$effects[[paste0(kind, "_se")]], level,
      df = if(kind == "total") object$effects$total_df else Inf,
      se_source = if(kind == "total") source else "conditional_GLS")
  }
  do.call(rbind, rows)
}

nma_resample_comparison_label <- function(treatment_1, treatment_2) {
  paste0(as.character(treatment_1), "_vs_", as.character(treatment_2))
}

nma_resample_clean_label <- function(x) {
  vapply(as.character(x), function(z) {
    if(grepl("^[[:alnum:]]+$", z)) z else
      paste0("@", paste(as.character(charToRaw(enc2utf8(z))), collapse = ""))
  }, character(1), USE.NAMES = FALSE)
}

nma_resample_model_information <- function(object) {
  parameters <- attr(nma_resample_numeric_elements(object), "parameter_map")
  list(
    object = list(
      structure = object$model_type,
      estimation_method = object$fit$estimator,
      formula = object$call,
      fit_stats = object$fit_stats
    ),
    dimensions = list(
      number_effectsize = if(!is.null(object$fit$data)) nrow(object$fit$data) else NA_integer_,
      number_fixed = ncol(object$fit$design_matrix),
      number_random = NA_integer_
    ),
    beta = data.frame(
      attribute = parameters$id[parameters$effect_type %in% c("basic_effects", "moderator")],
      stringsAsFactors = FALSE
    ),
    analysis_type = "network_meta"
  )
}

#' @rdname compute_network_alt_stats
#' @param digits Decimal places for network resampling output, from 1 to 22.
#' @param ... Additional arguments passed to compute_network_alt_stats().
#' @export
summary.nma_resamples <- function(object, type = NULL,
                                  quantiles = c(0.025, 0.5, 0.975), level = .95, digits = 4, ...) {
  summary(compute_network_alt_stats(object, type, quantiles, level, ...),digits=digits)
}

#' @rdname compute_network_alt_stats
#' @export
summary.nma_boot <- function(object, digits = 4, ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Analytic inference overrides are not supported for resampling summaries; summarize the fitted model separately.")
  attr(object,"display_digits") <- nma_validate_digits(digits)
  object
}

#' @rdname compute_network_alt_stats
#' @param x A computed network resampling summary.
#' @export
print.nma_boot <- function(x, ..., digits=if(is.null(attr(x,"display_digits"))) 4 else attr(x,"display_digits")) {
  digits <- nma_validate_digits(digits)
  object <- x
  if(!inherits(object, "nma_boot")) {
    stop("Object must be of class 'nma_boot'.")
  }
  method_label <- switch(object$robust_type,
                         bootstrap = "Bootstrap",
                         permutation = "Permutation",
                         jackknife = "Jackknife",
                         "Network resampling")
  cat("Network meta-analysis alternative estimation\n\n")
  cat("Robust Method:\n")
  cat(method_label, "\n\n")
  cat("Replications:\n")
  cat("Successful:", object$number_success, "\n")
  cat("Failed:", object$number_failed, "\n\n")
  if(object$robust_type == "jackknife")
    cat("Leave-out sensitivity: changes are relative to the full-data fit; ranges are descriptive.\n\n")

  if(!is.null(object$effects_summary) && nrow(object$effects_summary) > 0L) {
    cat("Comparison Effects:\n")
    effect_out <- object$effects_summary
    print(nma_format_output_table(effect_out,digits), row.names = FALSE)
  } else {
    cat("Replicate Distribution Summary:\n")
    print(nma_format_nested(object$summary,digits))
  }
  if(nrow(object$moderator_summary)) {
    cat("\nModerator coefficients:\n")
    print(nma_format_output_table(object$moderator_summary,digits), row.names = FALSE)
  }
  if(object$robust_type == "jackknife" && nrow(object$jackknife_uncertainty)) {
    cat("\nLeave-out SE and confidence interval comparisons:\n")
    print(nma_format_output_table(object$jackknife_uncertainty,digits), row.names = FALSE)
  }
  invisible(object)
}

#' Plot alternative-estimation replications
#'
#' Visualize replicate estimates from bootstrap, jackknife, or permutation
#' output on a single base R figure.
#'
#' @param x A \code{"mars_boot"} object created by \code{compute_alt_stats()}.
#' @param terms Optional character vector of terms to plot. Defaults to the fixed
#'   effect terms stored in the model summary when available, otherwise all
#'   replicated terms.
#' @param xlab Label for the x-axis.
#' @param ylab Label for the y-axis.
#' @param main Optional plot title. If \code{NULL}, a title is generated from the
#'   alternative-estimation type.
#' @param breaks Histogram breaks passed to \code{hist()}.
#' @param col Fill color for the histograms.
#' @param border Border color for the histograms.
#' @param panel_layout Optional length-2 numeric vector giving the
#'   \code{mfrow} panel layout. By default a near-square layout is chosen.
#' @param ... Additional arguments passed to the underlying base plotting call.
#'
#' @return Invisibly returns the matrix of replicated estimates that was plotted.
#' @examples
#' \donttest{
#' boot_reps <- replicate_bootstrap(
#'   number_bootstraps = 5,
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' boot_stats <- compute_alt_stats(boot_reps)
#' plot(boot_stats, terms = "(Intercept)")
#' }
#'
#' @export
plot.mars_boot <- function(x, terms = NULL,
                           xlab = "Estimate",
                           ylab = "Frequency",
                           main = NULL,
                           breaks = "Sturges",
                           col = "grey85",
                           border = "white",
                           panel_layout = NULL,
                           ...) {

  if (!inherits(x, "mars_boot")) {
    stop("`x` must be a 'mars_boot' object.")
  }

  repl_df <- x[["boot_repl"]]
  if (is.null(repl_df)) {
    repl_df <- x[["jack_repl"]]
  }
  if (is.null(repl_df) || !is.data.frame(repl_df) || nrow(repl_df) == 0) {
    stop("No replication estimates were found to plot.")
  }


  if (is.null(terms)) {
    beta_terms <- NULL
    if (!is.null(x[["model_information"]][["beta"]][["attribute"]])) {
      beta_terms <- x[["model_information"]][["beta"]][["attribute"]]
    }

    terms <- if (!is.null(beta_terms) && any(beta_terms %in% colnames(repl_df))) {
      beta_terms[beta_terms %in% colnames(repl_df)]
    } else {
      colnames(repl_df)
    }
  }

  terms <- unique(as.character(terms))
  terms <- terms[terms %in% colnames(repl_df)]
  if (length(terms) == 0) {
    stop("None of the requested `terms` were found in the replication estimates.")
  }

  plot_df <- repl_df[, terms, drop = FALSE]
  plot_mat <- as.matrix(plot_df)
  storage.mode(plot_mat) <- "numeric"

  if (is.null(main)) {
    robust_type <- x[["robust_type"]]
    robust_label <- switch(robust_type,
                           bootstrap = "Bootstrap",
                           permutation = "Permutation",
                           jackknife = "Jackknife",
                           "Alternative estimation")
    main <- if(robust_type == "permutation") "Permutation null-statistic distributions" else
      paste(robust_label, "replicate estimate distributions")
  }
  if(identical(x$robust_type, "permutation") && missing(xlab)) xlab <- "Null statistic"

  n_panels <- ncol(plot_mat)
  if (is.null(panel_layout)) {
    n_row <- ceiling(sqrt(n_panels))
    n_col <- ceiling(n_panels / n_row)
    panel_layout <- c(n_row, n_col)
  }
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::par(mfrow = panel_layout, oma = c(0, 0, 2, 0))
  for (ii in seq_len(n_panels)) {
    x_i <- plot_mat[, ii]
    x_i <- x_i[is.finite(x_i)]
    if(!length(x_i)) {
      graphics::plot.new()
      graphics::title(main = colnames(plot_mat)[ii])
      graphics::text(.5, .5, "No finite replicates")
      next
    }
    graphics::hist(
      x_i,
      breaks = breaks,
      col = col,
      border = border,
      xlab = xlab,
      ylab = ylab,
      main = colnames(plot_mat)[ii],
      ...
    )
  }
  graphics::mtext(main, side = 3, outer = TRUE, line = 0.5, font = 2)

  invisible(plot_mat)
}

rs_tau_components <- function(object) {
  Tau <- object$est_values$Tau
  if(is.null(Tau)) return(NULL)
  if(object$structure == "univariate") return(Tau)
  if(object$structure == "multilevel") return(diag(Tau))
  labels <- object$variable_names
  if(is.null(labels) && !is.null(object$effect_id))
    labels <- levels(factor(object$data[[object$effect_id]]))
  if(is.null(labels)) labels <- rownames(Tau)
  if(length(labels) != nrow(Tau) || anyDuplicated(labels))
    stop("Multivariate heterogeneity requires distinct outcome identifiers.")
  indices <- which(lower.tri(Tau, diag = TRUE), arr.ind = TRUE)
  keys <- vapply(seq_len(nrow(indices)), function(j) {
    a <- indices[j,1]; b <- indices[j,2]
    if(a == b) paste0("variance.", nma_resample_clean_label(labels[a])) else
      paste0("covariance.", nma_resample_clean_label(labels[b]), ".", nma_resample_clean_label(labels[a]))
  }, character(1))
  return(stats::setNames(Tau[indices], keys))
}

alt_model_information <- function(object) {
  if(inherits(object, "mars_lasso")) return(list(
    object = list(structure = object$structure, estimation_method = "ML",
                  formula = object$refit_args$formula),
    dimensions = list(number_effectsize = nrow(object$data),
      number_fixed = length(object$coefficients), number_random = length(object$tau)),
    beta = data.frame(attribute = names(object$coefficients)), analysis_type = "lasso"))
  if (inherits(object, "pub_bias")) {
    fit_obj <- object[["mars_object"]]
    est_method <- NULL
    fit_formula <- NULL
    if (inherits(fit_obj, "mars")) {
      est_method <- fit_obj[["estimator"]]
      fit_formula <- fit_obj[["formula"]]
    }

    return(list(
      object = list(
        structure = object[["structure"]],
        estimation_method = est_method,
        formula = fit_formula,
        fit_stats = NULL
      ),
      dimensions = list(
        number_effectsize = object[["n_effects"]],
        number_fixed = nrow(object[["coefficients"]]),
        number_random = length(object[["selection"]])
      ),
      correlations = data.frame(
        term = names(object[["selection"]]),
        stringsAsFactors = FALSE
      ),
      beta = data.frame(
        attribute = object[["coefficients"]][["term"]],
        stringsAsFactors = FALSE
      ),
      analysis_type = "publication_bias",
      publication_bias_method = object[["method"]]
    ))
  }

  summary_extract(object)
}

#' Compute summaries from alternative estimation replications
#'
#' @param object A list of fitted replication models from bootstrap, jackknife, or permutation.
#' @param type Type of alternative estimation summary to compute.
#' @param quantiles Quantiles for descriptive replicate-distribution summaries.
#' @param level Coverage for bootstrap percentile CIs, jackknife model-fit CIs,
#'   and descriptive jackknife ranges,
#'   independent of the displayed quantiles.
#' @param original_fit Optional original full-data fit; normally retained by the replicate wrapper.
#' @details Bootstrap draws are retained in \code{boot_repl}; \code{quantiles}
#'   contains empirical percentiles and \code{bootstrap_se} is the sample standard
#'   deviation of each quantity's finite draws. Bootstrap CIs are percentile intervals.
#'   Bootstrap SEs and intervals require at least two finite estimates
#'   and an 80 percent per-term success rate; these are minimum computation guards,
#'   not calibration guarantees. Coefficient identities are preserved; other
#'   quantities use stable \code{statistic.} keys to prevent collisions across omissions.
#'   Jackknife summaries report the original estimate, omission minima/maxima,
#'   descriptive sensitivity quantiles, and maximum absolute changes from the
#'   original fit. \code{omission_changes} retains signed changes indexed by omitted
#'   unit. \code{jackknife_comparisons} contains each omitted fit's estimates,
#'   SEs, CIs, and signed changes from the original inference.
#'   \code{jackknife_uncertainty} summarizes SE ranges and maximum changes in
#'   SEs and confidence limits. Model-based and cluster-robust inference are
#'   labelled separately, with robust degrees of freedom retained. These compare
#'   the inference from fitted models without computing another sampling SE from
#'   the omission distribution. \code{complete} and \code{n_valid}
#'   identify incomplete omission sequences; ranges describe the available fits.
#'   type defaults to retained method metadata; supply it for manually assembled lists.
#'   LASSO summaries report descriptive quantiles and nonzero-coefficient frequencies
#'   for penalized terms; unpenalized baselines have no selection frequency. They
#'   do not report confidence intervals or jackknife standard errors.
#'   Multivariate heterogeneity includes outcome-labelled variances and covariances.
#' @examples
#' \donttest{
#' boot_reps <- replicate_bootstrap(
#'   number_bootstraps = 5,
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' compute_alt_stats(boot_reps, type = "bootstrap")
#' }
#'
#' @export
compute_alt_stats <- function(object, type = NULL,
                              quantiles = c(0.025, 0.5, 0.975), level = .95,
                              original_fit = NULL) {
  if(is.null(type)) type <- attr(object, "robust_type", exact = TRUE)
  if(is.null(type)) stop("Supply type for a manually assembled resample list.")
  type <- match.arg(type, c("bootstrap", "jackknife", "permutation"))
  if(type == "permutation") return(rs_permutation_summary(object, quantiles))
  rs_summary(object, type, quantiles, level, original_fit)
}

#' @export
summary.mars_boot <- function(object, digits = 4, ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Analytic inference overrides are not supported for resampling summaries; summarize the fitted model separately.")
  if(!inherits(object, "mars_boot")) stop("Object must be of class 'mars_boot'.")
  cat("Results generated with MARS: v", as.character(utils::packageVersion("mars")), "\n\n")
  cat("Robust Method:", tools::toTitleCase(object$robust_type), "\n")
  cat("Number of Replications:", object$number_repl, "\n")
  cat("Successful:", object$number_success, "; Failed:", object$number_failed, "\n")
  if(!is.null(object$interval_method)) cat("Interval method:", object$interval_method, "\n")
  if(object$robust_type == "jackknife" && !identical(object$model_information$analysis_type, "lasso"))
    cat("Leave-out sensitivity: changes are relative to the full-data fit; ranges are descriptive.\n")
  info <- object$model_information
  if(identical(info$analysis_type, "publication_bias"))
    cat("Analysis Target: publication_bias(", info$publication_bias_method, ")\n", sep = "")
  out <- object$summary
  numeric <- vapply(out, is.numeric, logical(1))
  out[numeric] <- lapply(out[numeric], round, digits)
  print(out)
  if(object$robust_type == "jackknife" && nrow(object$jackknife_uncertainty)) {
    cat("\nLeave-out SE and confidence interval comparisons:\n")
    uncertainty <- object$jackknife_uncertainty
    numeric <- vapply(uncertainty, is.numeric, logical(1))
    uncertainty[numeric] <- lapply(uncertainty[numeric], round, digits)
    print(uncertainty, row.names = FALSE)
  }
  invisible(object)
}


#' Primary main alternative estimation function
#' @param type Type of alternative estimation to use.
#' @param ... Additional function arguments passed to each individual alternative functions.
#' @examples
#' \donttest{
#' alt <- mars_alt_estimation(
#'   type = "jackknife",
#'   data = teacher_expectancy,
#'   structure = "univariate",
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate"
#' )
#' summary(alt)
#' }
#'
#' @export
mars_alt_estimation <- function(type = c("bootstrap", "jackknife", "permutation"), ...) {
  type <- match.arg(type)
  switch(type, bootstrap = replicate_bootstrap(...),
         jackknife = replicate_jackknife(...), permutation = replicate_permutation(...))
}

flatten_numeric_elements <- function(x, prefix = "") {
  out <- list()

  if (is.numeric(x)) {
    vals  <- as.numeric(x)
    nms_x <- names(x)

    if (length(vals) == 1L) {
      if (!is.null(nms_x) && length(nms_x) == 1L && nzchar(nms_x[1])) {
        nm <- if (nzchar(prefix)) paste0(prefix, "_", nms_x[1]) else nms_x[1]
      } else {
        nm <- if (nzchar(prefix)) prefix else "value"
      }
      out[[nm]] <- vals

    } else {
      for (i in seq_along(vals)) {
        # base label: use element name if available, otherwise index
        base <- if (!is.null(nms_x) && nzchar(nms_x[i])) nms_x[i] else i

        nm <- if (nzchar(prefix)) {
          paste0(prefix, "_", base)
        } else {
          as.character(base)
        }

        out[[nm]] <- vals[i]
      }
    }

  } else if (is.list(x)) {
    nm_list <- names(x)
    if (is.null(nm_list)) nm_list <- seq_along(x)

    for (i in seq_along(x)) {
      child_name <- as.character(nm_list[i])
      subprefix <- if (nzchar(prefix)) paste0(prefix, ".", child_name) else child_name
      out <- c(out, flatten_numeric_elements(x[[i]], subprefix))
    }
  }

  out
}

# Rebuild whole independent blocks and assign fresh identities to bootstrap copies.
nma_resample_covariance <- function(data, study_id, variance, args, groups, bootstrap) {
  if(is.null(args$sampling_covariance)) args$sampling_covariance <- attr(data, "sampling_covariance", exact = TRUE)
  ids <- nma_observation_ids(data, args$observation_id)
  S <- if(!is.null(args$sampling_covariance)) nma_input_covariance(data, ids, study_id,
    variance, args$sampling_covariance, if(is.null(args$covariance_repair)) "error" else args$covariance_repair) else NULL
  covariance <- list()
  out <- lapply(seq_along(groups), function(j) {
    ii <- groups[[j]]; d <- data[ii,,drop=FALSE]
    attr(d, "sampling_covariance") <- NULL
    sid <- if(bootstrap) paste0("resample__boot",j) else as.character(d[[study_id]][1])
    d[[study_id]] <- sid
    if(bootstrap) for(nm in setdiff(unique(c(args$random_levels, args$nested_levels)), study_id))
      d[[nm]] <- paste0("resample_", j, "__", as.character(d[[nm]]))
    new_ids <- paste0("resample_",j,"_",seq_along(ii))
    d[[".nma_resample_id"]] <- new_ids
    if(!is.null(S)) {
      B <- S[ii,ii,drop=FALSE]; dimnames(B) <- list(new_ids,new_ids)
      covariance[[sid]] <<- B
    }
    d
  })
  args$observation_id <- ".nma_resample_id"
  if(!is.null(S)) args$sampling_covariance <- covariance
  list(data=do.call(rbind,out),args=args)
}
