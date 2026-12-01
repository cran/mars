#' Fit MARS Meta-Analytic Models
#'
#' Primary interface for fitting univariate, multivariate/correlation,
#' standardized-mean-difference, and multilevel meta-analytic models. The
#' function inspects the supplied modeling arguments and routes the data to the
#' appropriate estimator.
#'
#' @param data Data frame containing the effect sizes, sampling variances or
#'   inputs needed to construct sampling covariance matrices, study identifiers,
#'   and any moderators.
#' @param studyID Character string naming the study-level cluster column.
#' @param effectID Character string naming an effect-size or outcome identifier
#'   column for dependent-effect workflows. Use \code{NULL} for one effect size
#'   per study or when the structure does not require a separate effect ID.
#' @param sample_size Character string naming the study sample-size column. This
#'   is required for correlation and some standardized-mean-difference
#'   covariance estimators and can be \code{NULL} for formula-based univariate
#'   or multilevel models with an observed \code{variance} column.
#' @param effectsize_type Optional effect-size family for non-formula workflows.
#'   Use \code{"cor"} for correlation synthesis. Other values, such as
#'   \code{"smd"}, \code{"md"}, \code{"rom"}, \code{"rate"}, or
#'   \code{"reliability"}, use \code{effectsize_name} with the selected
#'   \code{varcov_type}. Leave \code{NULL} for formula-based univariate or
#'   multilevel models.
#' @param formula Model formula used for univariate and multilevel models. The
#'   left-hand side is the effect-size column. Fixed-effect moderators appear on
#'   the right-hand side. Multilevel models can add random effects with
#'   lme4-style syntax such as \code{effect ~ 1 + x + (1 | district/study)}.
#' @param scale_formula Optional one-sided formula for modeling the
#'   log-heterogeneity in location-scale models. Currently supported for
#'   \code{structure = "univariate"} and \code{structure = "multilevel"}.
#'   Univariate scale models require one observation per study. Their fitted
#'   variances are aligned to observations when constructing covariance.
#'   For multilevel models, this can be either a single one-sided formula
#'   applied to every random-effect component or a list of one-sided formulas
#'   aligned to the random-effect components. Multilevel scale predictors must
#'   be invariant within the top-level \code{studyID} cluster.
#' @param variable_names Vector of character strings naming effect-size columns
#'   for multivariate/correlation workflows. For correlations, names should
#'   identify the variable pair separated by an underscore, for example
#'   \code{"Cognitive_Performance"}.
#' @param effectsize_name Character string representing the name of the effect size
#'   column in the data.
#' @param estimation_method Estimation method. Use \code{"REML"} for restricted
#'   maximum likelihood or \code{"MLE"} for maximum likelihood. REML is the
#'   default for ordinary model fitting. With lasso=TRUE, omitting this argument
#'   uses ML; an explicit value must be MLE.
#' @param variance Character string naming the sampling-variance column for
#'   formula-based models.
#' @param varcov_type Type of within-study variance-covariance matrix to use or
#'   construct. Common values include \code{"univariate"} for one supplied
#'   variance per row, \code{"multilevel"} for formula-based dependent effects,
#'   \code{"weighted"} or \code{"cor_weighted"} for correlation synthesis, and
#'   \code{"smd_outcome"} for standardized mean differences. Additional
#'   metric-aware options include shared-control continuous outcomes
#'   (\code{"mean_diff"}, \code{"log_response_ratio"}), repeated-measures
#'   standardized change (\code{"standardized_mean_change"}), binary and rate
#'   outcomes (\code{"log_rr"}, \code{"log_or"}, \code{"log_rate_ratio"},
#'   \code{"rate_difference"}), survival summaries (\code{"log_hr"}),
#'   transformed proportions (\code{"logit_proportion"},
#'   \code{"arcsine_proportion"}, \code{"freeman_tukey_proportion"}),
#'   partial correlations (\code{"partial_cor"}, \code{"partial_fisher_z"}),
#'   reliability coefficients (\code{"reliability"}, \code{"log_reliability"}),
#'   and Fisher-z correlation-matrix options
#'   (\code{"fisher_z_simple"}, \code{"fisher_z_weighted"},
#'   \code{"fisher_z_average"}). See the
#'   \code{Within-Study-VarCov-Metrics} vignette for metric-specific options.
#' @param weights Optional positive-definite inverse sampling covariance matrix,
#'   aligned with original input rows. It replaces within-study sampling covariance;
#'   fitted heterogeneity is added separately. Matrices coupling study blocks and
#'   supplied weights for expanded correlation inputs are unsupported.
#'   When supplied, these weights override the internally constructed
#'   within-study covariance for the corresponding analysis path.
#' @param structure Between-study heterogeneity structure. Use
#'   \code{"univariate"} for single-effect models, \code{"multilevel"} for
#'   random-effect formulas, \code{"UN"} for an unstructured multivariate
#'   covariance, \code{"DIAG1"} for outcome-specific diagonal heterogeneity, or
#'   \code{"DIAG2"} for a common diagonal heterogeneity component.
#' @param intercept Logical; controls whether the multivariate design matrix
#'   includes an intercept. Formula-based univariate and multilevel models use
#'   the intercept implied by \code{formula}.
#' @param missing Missing-data handling mode. Use \code{"remove"} to drop
#'   incomplete rows, \code{"keep"} to keep rows as-is, or \code{"em"} to
#'   complete continuous missing moderators after multivariate-normal EM fitting.
#'   Repeated studies require study-level invariant moderators. Categorical
#'   missingness, unidentified models and nonconvergence are rejected. Other
#'   incomplete rows are dropped afterward. A warning identifies single-completion
#'   inference: standard errors do not propagate imputation uncertainty.
#'   Shared preparation completes source variables before constructing transformed
#'   or interaction columns. \code{missing_data$em} retains original/completed
#'   predictors and their missingness mask in original input row order.
#'   Outcome identifiers are excluded from the completion predictors.
#' @param optim_method Optimization method that is passed to the optim function.
#'  Default is 'L-BFGS-B'.
#' @param robustID Optional character string naming a cluster variable for
#'   cluster-robust standard errors when supported by the fitted workflow.
#' @param robust_args Named list controlling robust covariance and small-sample
#'   inference. Defaults to CR2 covariance with Satterthwaite coefficient tests.
#' @param multivariate_covs Optional one-sided formula specifying moderators for
#'   multivariate/correlation workflows, for example \code{~ publication_year +
#'   setting}.
#' @seealso [mars_lasso()] for a dedicated penalized meta-regression interface
#'   with unpenalized baselines and grouped cross-validation.
#' @param lasso Logical. TRUE delegates to [mars_lasso()] and returns one
#'   mars_lasso object with selected point estimates, paths and CV diagnostics.
#'   It does not also fit an ordinary model. Both interfaces use the same
#'   unpenalized baselines, sampling covariance, preprocessing and penalty scale.
#' @param lasso_args Named list of tuning arguments accepted by [mars_lasso()],
#'   such as lambda_grid, folds, selection, lambda, penalty_factor, standardize,
#'   heterogeneity, prediction_scale, outcome_specific, seed, maxit and tol.
#'   An empty list uses that function's defaults, including selection='1se'.
#'   K is an alias for folds; supplying both is an error. All fold diagnostics
#'   are retained. all_lasso_metrics=FALSE and lambda_tolerance=0 are accepted
#'   as inert controls; other values are rejected. No smaller-lambda tolerance
#'   rule is applied: selection='min' resolves exact ties toward larger lambda.
#' @param tau2 Optional user-supplied between-study variance or covariance.
#'   If \code{NULL}, heterogeneity is estimated. For univariate models, supply
#'   one non-negative value. For multilevel models, supply one non-negative
#'   value per random-effect component. For multivariate \code{DIAG2} models,
#'   supply one common value; for \code{DIAG1}, one value per outcome; and for
#'   \code{UN}, a positive semidefinite covariance matrix.
#' @param tol Optimization tolerance forwarded to the L-BFGS-B \code{factr}
#'   control for ordinary fitting. With lasso=TRUE, an explicitly supplied tol
#'   is the numerical convergence tolerance in mars_lasso(); its default is
#'   1e-7. Supply it either here or in lasso_args, not both.
#' @param control Named ordinary-optimizer controls. The default allows 1000
#'   iterations. For example, `list(maxit=2000)` increases that allowance.
#'   An explicit `control$factr` overrides `tol`. Nonconvergence emits a warning
#'   and is printed in summaries; downstream correlation synthesis rejects it.
#' @param vcov_method Model-based coefficient covariance: `"gls"` (default)
#'   uses conditional GLS/expected information; `"observed"` uses the coefficient
#'   block of the inverse full observed ML information. Observed information
#'   requires a converged ML fit and a positive-definite full Hessian, and is
#'   withheld at heterogeneity boundaries. With supplied fixed `tau2`, both
#'   methods use the conditional coefficient covariance. This choice is retained
#'   for summaries, Wald intervals/tests and downstream correlation/CFA models.
#'   Cluster-robust covariance remains a separate inference choice.
#' @param ... Reserved for future extensions.
#'
#' @importFrom Matrix bdiag sparseMatrix sparseVector
#' @importFrom matrixcalc elimination.matrix svd.inverse vec
#' @importFrom utils combn
#' @importFrom grDevices as.raster
#' @importFrom stats coef residuals weighted.mean
#' @importFrom utils capture.output
#'
#' @details
#' With lasso=TRUE, the fit is exactly the [mars_lasso()] analysis for the same
#' inputs and tuning controls. Formula inputs default to structure='univariate';
#' specify 'multilevel' for a nested random-intercept formula. Effect-size inputs
#' accept the omitted structure or an explicit
#' 'multivariate' or 'DIAG1', all using outcome-specific diagonal heterogeneity.
#' Explicit UN and DIAG2 structures are unsupported for LASSO. Only cor and smd
#' effect-size families are supported. Correlations use Fisher-z fitting by
#' default, with matched transformed sampling covariance and response-scale
#' predictions. Responses in formula fits are not automatically standardized;
#' reported coefficients retain the supplied response and predictor units.
#' See [mars_lasso()] for the normalized penalized ML objective, grouped CV,
#' convergence checks and selection interpretation.
#'
#' LASSO does not support scale_formula, weights, tau2, robustID, nonempty
#' robust_args, intercept=TRUE or optimizers other than L-BFGS-B. These options
#' are rejected rather than ignored. Use heterogeneity='none' in lasso_args to
#' fix all heterogeneity components at zero. Its result supports summary(),
#' coef(), predict() and plot() methods for mars_lasso; ordinary mars inference
#' and diagnostics do not apply. An ordinary fit of selected terms requires a
#' separate lasso=FALSE call and does not account for moderator selection.
#'
#' The main analysis paths are:
#' \itemize{
#'   \item Formula-based univariate models: provide \code{formula},
#'   \code{variance}, \code{varcov_type = "univariate"}, and
#'   \code{structure = "univariate"}.
#'   \item Formula-based multilevel models: provide a random-effect
#'   \code{formula}, \code{variance}, \code{varcov_type = "multilevel"}, and
#'   \code{structure = "multilevel"}.
#'   \item Correlation synthesis: provide \code{effectsize_type = "cor"},
#'   \code{sample_size}, \code{variable_names}, and an appropriate correlation
#'   \code{varcov_type}.
#'   \item Non-correlation metric workflows: provide \code{effectsize_type},
#'   \code{effectsize_name}, and the columns required by the selected
#'   metric-specific \code{varcov_type}.
#' }
#'
#' When multiple effect sizes are available within a study, \code{effectID},
#' \code{variable_names}, random-effect terms, and the selected
#' \code{varcov_type} determine how within-study dependence and between-study
#' heterogeneity are represented. If a user-supplied \code{weights} matrix or
#' \code{tau2} value is provided, \code{mars()} treats those as fixed inputs for
#' the corresponding part of the model rather than estimating or constructing
#' them internally.
#'
#' The core estimator treats the observed effect-size vector in study \eqn{i}
#' as approximately multivariate normal,
#' \deqn{
#' y_i \sim N(X_i \beta, V_i),
#' }
#' where \eqn{X_i} is the fixed-effect design matrix and \eqn{V_i} is the
#' model-implied marginal covariance matrix. The matrix \eqn{V_i} is the sum of
#' the within-study sampling covariance matrix \eqn{S_i} and a between-study
#' heterogeneity component. For univariate models this component is a scalar
#' \eqn{\tau^2}; for multivariate models it is the selected covariance structure
#' across outcomes; and for multilevel models it is assembled from random-effect
#' design matrices as
#' \deqn{
#' V_i = S_i + \sum_j \tau_j^2 Z_{ij} Z_{ij}'.
#' }
#' Location-scale models replace constant heterogeneity components with
#' log-linear variance models, so study-specific components are computed as
#' \eqn{\tau_i^2 = \exp(W_i \gamma)}.
#'
#' For maximum likelihood (\code{estimation_method = "MLE"}), \code{mars()}
#' minimizes the deviance-scale objective
#' \deqn{
#' \sum_i \left\{\log |V_i| +
#' (y_i - X_i \beta)' V_i^{-1} (y_i - X_i \beta)\right\},
#' }
#' omitting constants that do not affect the optimizer. For restricted maximum
#' likelihood (\code{estimation_method = "REML"}), the objective adds the usual
#' fixed-effect adjustment
#' \deqn{
#' \log |X' V^{-1} X|,
#' }
#' where \eqn{X' V^{-1} X = \sum_i X_i' V_i^{-1} X_i}. This penalizes the
#' likelihood for estimating the fixed effects and is the default estimator.
#'
#' Optimization is performed with \code{\link[stats]{optim}}. The default
#' \code{optim_method = "L-BFGS-B"} is used because variance components and
#' covariance-structure parameters require box constraints. Variance parameters
#' are constrained to be positive with a lower bound of \code{1e-6}; correlation
#' parameters in structured covariance models are bounded to their allowable
#' ranges when the structure supplies such bounds. The objective is evaluated
#' using Cholesky decompositions, so \eqn{\log |V_i|} is computed from the
#' Cholesky diagonal and quadratic forms are computed by triangular solves
#' rather than by explicitly inverting \eqn{V_i}. The main likelihood paths pass
#' analytic gradients to \code{optim()}, and the fitted Hessian is retained for
#' downstream uncertainty calculations when available. The \code{tol} argument
#' is forwarded to the L-BFGS-B \code{factr} control; smaller values request
#' tighter convergence.
#'
#'
#' @returns With lasso=TRUE, a [mars_lasso()] object. Otherwise, a list with
#'   class \code{"mars"}. Common ordinary-model components include:
#' \itemize{
#'   \item \code{data}: analysis data after the selected missing-data handling.
#'   \item \code{formula}, \code{study_id}, \code{outcome_name}, and
#'   \code{structure}: stored model specification.
#'   \item \code{beta_r} and \code{varcov_beta}: fixed-effect estimates and
#'   their estimated covariance matrix.
#'   \item \code{est_values}: estimated heterogeneity, covariance, or
#'   scale-location parameters.
#'   \item \code{fit_stats}: model-fit statistics such as deviance, AIC, BIC,
#'   and related criteria when available.
#'   \item \code{QE}: sampling-weighted common-effect homogeneity statistic.
#'   Multivariate fits additionally store \code{QE$components} (separate
#'   marginal outcome tests) and \code{QE$joint_contributions} (signed,
#'   additive outcome allocations of joint Q, with no separate tests).
#'   Marginal tests do not generally sum to joint Q for correlated outcomes.
#'   These data frames can be exported with \code{utils::write.csv()}.
#'   \item \code{residuals}, \code{fitted_values}, \code{relative_weights}, and
#'   heterogeneity summaries used by diagnostics and plotting helpers.
#' }
#'
#' The exact component set varies by analysis path because univariate,
#' multivariate and multilevel fits retain different intermediate
#' matrices for downstream diagnostics and summaries.
#'
#' @references
#' Harville, D. A. (1977). Maximum likelihood approaches to variance
#' component estimation and to related problems. *Journal of the American
#' Statistical Association*, 72(358), 320--338.
#' \doi{10.1080/01621459.1977.10480998}.
#'
#' Patterson, H. D., and Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. *Biometrika*, 58(3), 545--554.
#' \doi{10.1093/biomet/58.3.545}.
#'
#' Viechtbauer, W. (2005). Bias and efficiency of meta-analytic variance
#' estimators in the random-effects model. *Journal of Educational and
#' Behavioral Statistics*, 30(3), 261--293.
#' \doi{10.3102/10769986030003261}.
#'
#' Dempster, A. P., Laird, N. M., and Rubin, D. B. (1977). Maximum likelihood
#' from incomplete data via the EM algorithm. *Journal of the Royal Statistical
#' Society: Series B (Methodological)*, 39(1), 1--22.
#' \doi{10.1111/j.2517-6161.1977.tb01600.x}.
#'
#' Sidik, K., and Jonkman, J. N. (2007). A comparison of heterogeneity variance
#' estimators in combining results of studies. *Statistics in Medicine*,
#' 26(9), 1964--1981. \doi{10.1002/sim.2688}.
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' summary(fit)
#'
#' mv_fit <- mars(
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
#' summary(mv_fit)
#'
#' ml_fit <- mars(
#'   data = school,
#'   formula = effect ~ 1 + (1 | district/study),
#'   studyID = "district",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   variance = "var",
#'   varcov_type = "multilevel",
#'   structure = "multilevel",
#'   estimation_method = "MLE"
#' )
#' summary(ml_fit)
#' }
#'
#' @export
mars <- function(data, studyID, effectID, sample_size, effectsize_type = NULL,
                 formula = NULL,
                 scale_formula = NULL,
                 variable_names = NULL, effectsize_name = NULL,
                 estimation_method = 'REML', variance = NULL,
                 varcov_type, weights = NULL,
                 structure = 'UN', intercept = FALSE,
                 missing = 'remove', optim_method = "L-BFGS-B",
                 robustID = NULL, robust_args = list(), multivariate_covs = NULL,
                 lasso = FALSE,
                 lasso_args = list(),
                 tau2 = NULL,
                 tol = 1e7, control = list(maxit = 1000L),
                 vcov_method = c("gls", "observed"), ...) {

  if(!is.logical(lasso) || length(lasso)!=1L || is.na(lasso))
    stop("lasso must be TRUE or FALSE")
  if(lasso) {
    if(!missing(control) || !missing(vcov_method)) stop("Ordinary inference controls are not supported with lasso=TRUE; use lasso_args.")
    if(!missing(estimation_method) && !identical(estimation_method,"MLE"))
      stop("LASSO uses ML; estimation_method must be 'MLE' or omitted")
    if(!is.null(scale_formula) || !is.null(weights) || !is.null(tau2) ||
       !is.null(robustID) || length(robust_args) || !identical(intercept,FALSE) ||
       !identical(optim_method,"L-BFGS-B"))
      stop("LASSO does not support scale_formula, weights, tau2, robustID, robust_args, intercept=TRUE or alternative optim_method")
    if(length(list(...))) stop("Put LASSO tuning controls in lasso_args; unsupported ... arguments")
    if(!is.null(formula)) {
      lasso_structure <- if(missing(structure)) "univariate" else structure
    } else {
      if(!missing(structure) && !structure %in% c("multivariate","DIAG1"))
        stop("Multivariate LASSO uses diagonal heterogeneity; use structure='multivariate' or 'DIAG1', or omit it")
      lasso_structure <- "multivariate"
    }
    controls <- mars_lasso_controls(lasso_args)
    if(!missing(tol)) {
      if("tol" %in% names(controls)) stop("Supply tol once, either directly or in lasso_args")
      controls$tol <- tol
    }
    inputs <- list(data=data,studyID=studyID,formula=formula,variance=variance,
      structure=lasso_structure,effectID=if(missing(effectID)) NULL else effectID,
      sample_size=if(missing(sample_size)) NULL else sample_size,
      effectsize_type=effectsize_type,variable_names=variable_names,
      effectsize_name=effectsize_name,varcov_type=if(missing(varcov_type)) NULL else varcov_type,
      multivariate_covs=multivariate_covs,missing=missing)
    fit <- do.call(mars_lasso,c(inputs,controls))
    fit$call <- match.call()
    return(fit)
  }

  if(!is.null(formula)) {
    if(structure == 'univariate') {
      est <- mars_univariate(data = data, formula = formula,
                             scale_formula = scale_formula,
                             studyID = studyID,
                             variance = variance, varcov_type = varcov_type,
                             weights = weights,
                             structure = structure, estimation_method = estimation_method,
                             missing = missing, optim_method = optim_method,
                             robustID = robustID, robust_args = robust_args,
                             lasso = lasso, lasso_args = lasso_args,
                             tau2 = tau2,
                             tol = tol, control = control, vcov_method = vcov_method)
    }
    if(structure == 'multilevel') {
      est <- mars_multilevel(data = data, formula = formula,
                             scale_formula = scale_formula,
                             studyID = studyID,
                             variance = variance, varcov_type = varcov_type,
                             weights = weights,
                             structure = structure, estimation_method = estimation_method,
                             missing = missing, optim_method = optim_method,
                             robustID = robustID, robust_args = robust_args,
                             lasso = lasso,lasso_args = lasso_args,
                             tau2 = tau2,
                             tol = tol, control = control, vcov_method = vcov_method)
    }
  }

  if(!is.null(effectsize_type)) {
    if(effectsize_type == "cor" && !is.null(weights))
      stop("Supplied weights for expanded correlation data are unsupported; use computed sampling covariance.")
    if(effectsize_type == 'cor') {

      est <- mars_cor(data = data, studyID = studyID, effectID = effectID,
                      sample_size = sample_size, variable_names = variable_names,
                      estimation_method = estimation_method, varcov_type = varcov_type,
                      structure = structure, intercept = intercept,
                      missing = missing, optim_method = optim_method,
                      robustID = robustID, robust_args = robust_args,
                      multivariate_covs = multivariate_covs,
                      lasso = lasso,lasso_args = lasso_args,
                      tau2 = tau2,
                      tol = tol, control = control, vcov_method = vcov_method)
    } else {
      if(is.null(effectsize_name)) {
        stop("For non-correlation effect-size workflows, provide `effectsize_name`.")
      }
      est <- mars_smd(data = data, studyID = studyID, effectID = effectID,
                      sample_size = sample_size, effectsize_name = effectsize_name,
                      estimation_method = estimation_method, varcov_type = varcov_type,
                      variance = variance, weights = weights,
                      structure = structure, intercept = intercept,
                      missing = missing, optim_method = optim_method,
                      robustID = robustID, robust_args = robust_args,
                      multivariate_covs = multivariate_covs,
                      lasso = lasso,lasso_args = lasso_args,
                      tau2 = tau2,
                      tol = tol, control = control, vcov_method = vcov_method)
    }
  }

  class(est) <- 'mars'

  return(est)
}

mars_cor <- function(data, studyID, effectID, sample_size, variable_names,
                     estimation_method = 'REML', varcov_type,
                     structure = "UN", intercept = FALSE,
                     missing = 'remove', optim_method = "L-BFGS-B",
                     robustID = NULL, robust_args = list(), multivariate_covs = NULL,
                     lasso = FALSE,
                     lasso_args = list(
                       lambda_grid = 10^seq(1, -3, length.out = 5),
                       K = 5,
                       all_lasso_metrics = FALSE,
                       lambda_tolerance = 0
                     ),
                     tau2 = NULL,
                     tol = 1e7, control = list(maxit = 1000L),
                 vcov_method = c("gls", "observed"), ...) {
  if(!sample_size %in% names(data) || !is.numeric(data[[sample_size]]) ||
     any(!is.finite(data[[sample_size]]) | data[[sample_size]] <= 3))
    stop("Correlation synthesis requires finite study sample sizes greater than three.")
  if(anyNA(data[[studyID]]) || anyDuplicated(data[[studyID]]))
    stop("Each correlation-matrix row must have a distinct nonmissing study ID.")
  data_input <- prep_data(data, studyID = studyID, samp_size_name = sample_size,
                          variable_names = variable_names)

  q <- length(unique(data_input[['numID']]))

  unique_n <- NULL
  robust_internal <- if(identical(robustID,studyID)) "study" else robustID

    mod <- estimation(effect_name = 'ri', data = data_input,
                      studyID = 'study',
                      effectID = 'numID',
                      estimation_method = estimation_method,
                      varcov_type = varcov_type,
                      structure = structure,
                      intercept = intercept,
                      N = "N", missing = missing,
                      optim_method = optim_method,
                      robustID = robust_internal, robust_args = robust_args,
                      unique_n = unique_n,
                      multivariate_covs = multivariate_covs,
                      lasso = lasso,lasso_args = lasso_args,
                      tau2 = tau2,
                      tol = tol, control = control, vcov_method = vcov_method)

    pairs <- utils::combn(extract_var_names(variable_names),2)
    canonical_names <- paste(pairs[2,],pairs[1,],sep="_")
    c(mod,
         list(variable_names = canonical_names,
         sample_size = sum(data[[sample_size]]),
         cor_synthesis_args=list(data=data,studyID=studyID,effectID=effectID,
           sample_size=sample_size,variable_names=variable_names,effectsize_type="cor",
           estimation_method=estimation_method,varcov_type=varcov_type,structure=structure,
           intercept=intercept,missing=missing,optim_method=optim_method,
           robustID=robustID,robust_args=robust_args,multivariate_covs=multivariate_covs,
           control=control,vcov_method=vcov_method,
           lasso=lasso,lasso_args=lasso_args,tau2=tau2,tol=tol)))

}

mars_smd <- function(data, studyID, effectID, sample_size,
                     effectsize_name,
                     estimation_method = 'REML', varcov_type,
                     variance = NULL, weights = NULL,
                     structure = 'UN', intercept = FALSE,
                     missing = 'remove', optim_method = "L-BFGS-B",
                     robustID = NULL, robust_args = list(), multivariate_covs = NULL,
                     lasso = FALSE,
                     lasso_args = list(
                       lambda_grid = 10^seq(1, -3, length.out = 5),
                       K = 5,
                       all_lasso_metrics = FALSE,
                       lambda_tolerance = 0
                     ),
                     tau2 = NULL,
                     tol = 1e7, control = list(maxit = 1000L),
                 vcov_method = c("gls", "observed"), ...) {

  mod <- estimation(effect_name = effectsize_name, data = data,
             studyID = studyID,
             effectID = effectID,
             variance = variance, weights = weights,
             estimation_method = estimation_method,
             varcov_type = varcov_type,
             structure = structure,
             intercept = intercept,
             N = sample_size, missing = missing,
             optim_method = optim_method,
             robustID = robustID, robust_args = robust_args,
             multivariate_covs = multivariate_covs,
             lasso = lasso,lasso_args = lasso_args,
             tau2 = tau2,
             tol = tol, control = control, vcov_method = vcov_method)

  return(mod)

}

mars_univariate <- function(data, formula, studyID,
                            scale_formula = NULL,
                            variance, varcov_type,
                            weights,
                            structure, estimation_method,
                            missing = 'remove', optim_method = "L-BFGS-B",
                            robustID = NULL,
                            robust_args = list(),
                            tol = 1e7, control = list(maxit = 1000L),
                            vcov_method = c("gls", "observed"), lasso = FALSE,
                            lasso_args = list(
                              lambda_grid = 10^seq(1, -3, length.out = 5),
                              K = 5,
                              all_lasso_metrics = FALSE,
                              lambda_tolerance = 0
                            ), tau2 = NULL, ...) {

  mod <- estimation(formula = formula,
                    scale_formula = scale_formula,
                    data = data, studyID = studyID,
                    variance = variance, varcov_type = varcov_type,
                    weights = weights,
                    structure = structure,
                    estimation_method = estimation_method,
                    missing = missing, optim_method = optim_method,
                    robustID = robustID, robust_args = robust_args,
                    lasso = lasso, lasso_args = lasso_args,
                    tau2 = tau2,
                    tol = tol, control = control, vcov_method = vcov_method)

  return(mod)
}

mars_multilevel <- function(data, formula, studyID,
                            scale_formula = NULL,
                            variance, varcov_type,
                            weights,
                            structure, estimation_method,
                            missing = 'remove', optim_method = "L-BFGS-B",
                            robustID = NULL,
                            robust_args = list(),
                            lasso = FALSE,
                            lasso_args = list(
                              lambda_grid = 10^seq(1, -3, length.out = 5),
                              K = 5,
                              all_lasso_metrics = FALSE,
                              lambda_tolerance = 0
                            ),
                            tau2 = NULL,
                            tol = 1e7, control = list(maxit = 1000L),
                 vcov_method = c("gls", "observed"), ...) {

  mod <- estimation(formula = formula,
                    scale_formula = scale_formula,
                    data = data, studyID = studyID,
                    variance = variance, varcov_type = varcov_type,
             weights = weights,
             structure = structure,
             estimation_method = estimation_method,
             missing = missing, optim_method = optim_method,
             robustID = robustID, robust_args = robust_args,
             lasso = lasso,lasso_args = lasso_args,
             tau2 = tau2,
             tol = tol, control = control, vcov_method = vcov_method)

  return(mod)
}

#' @importFrom stats sd terms
summary_extract <- function(object,
                            digits = max(3, getOption("digits") - 3),
                            level = 0.95) {
  if(is.null(object[['estimator']]) && !is.null(object[['error']]) &&
     !is.null(object[['error']][['estimator']])) {
    object <- object[['error']]
  }
  if(is.null(object[['estimator']])) {
    stop("Input object does not contain a valid 'estimator' field.")
  }

  if(object[['estimator']] != 'FE') {
    if(is.null(object[['random_names']])) {
      if(object[['structure']] == 'univariate') {
        tau_vals <- object[['est_values']][['Tau']]
        if(!is.null(object[['scale_formula']]) && length(tau_vals) > 1) {
          correlations <- data.frame(
            term = c("min", "median", "max"),
            var = c(min(tau_vals), stats::median(tau_vals), max(tau_vals)),
            SD = sqrt(c(min(tau_vals), stats::median(tau_vals), max(tau_vals)))
          )
        } else {
          correlations <- data.frame(term = 'intercept',
                                     var = diag(tau_vals),
                                     SD = sqrt(diag(tau_vals))
          )
        }
      } else {
        correlations <- cov2cor(object[['est_values']][['Tau']])

        names_dim <- paste0(object[['effect_size_name']], "_", gsub("^factor\\(.+\\)", "",
                                                                    colnames(object[['design_matrix']][1:object[['q_r']], 1:object[['q_r']]])))

        correlations[upper.tri(correlations, diag = TRUE)] <- object[['est_values']][['Tau']][upper.tri(object[['est_values']][['Tau']], diag = TRUE)]
        colnames(correlations) <- rownames(correlations) <- names_dim
      }
    } else {
      correlations <- data.frame(term = object[['random_names']],
                                 var = diag(object[['est_values']][['Tau']]),
                                 SD = sqrt(diag(object[['est_values']][['Tau']]))
      )
    }
  } else {
    correlations <- NULL
  }


  if(is.null(object[['beta_r']])) {
    if(object[['structure']] == 'multivariate') {
      names_dim <- paste0(object[['effect_size_name']], "_", gsub("^factor\\(.+\\)", "",
                                                                  colnames(object[['design_matrix']])))
    } else {
      names_dim <- paste0(gsub("^factor\\(.+\\)", "",
                               colnames(object[['design_matrix']])))
    }

    beta <- cbind.data.frame(names_dim,
                             object[['beta_fe']])
    fixed_effect <- TRUE
  } else {
    if(object[['structure']] == 'multivariate') {
      names_dim <- paste0(object[['effect_size_name']], "_", gsub("^factor\\(.+\\)", "",
                                                                  colnames(object[['design_matrix']])))
    } else {
      names_dim <- paste0(gsub("^factor\\(.+\\)", "",
                               colnames(object[['design_matrix']])))
    }
    if(is.null(object[['lambda']])) {
      beta <- cbind.data.frame(names_dim,
                               object[['beta_r']])
      fixed_effect <- FALSE
    } else {
      model_formula_chunks <- parse_formula(object[['formula']])
      X_terms <- object[['orig_data']][attr(terms(model_formula_chunks[['fixed']]), "term.labels")]
      num_cols <- unlist(lapply(X_terms, is.numeric))
      sd_x <- lapply(X_terms[num_cols], sd)

      beta <- cbind.data.frame(names_dim,
                               object[['est_values']][['mu']])
      if(any(names_dim %in% attr(terms(model_formula_chunks[['fixed']]), "term.labels"))) {

        rows <- beta[['names_dim']] %in% attr(terms(model_formula_chunks[['fixed']]), "term.labels")

        beta[[2]][rows] <- unstandardize_coefficients(beta[[2]][rows],
                                 sdy = 1, sdx = unlist(sd_x))
      }

      fixed_effect <- FALSE
    }

  }

  names(beta) <- c("attribute", 'estimate')
  if(object[['estimator']] != 'LASSO') {
    varcov_beta <- object[['varcov_beta']]
    if(is.null(varcov_beta) && !is.null(object[['design_matrix']]) &&
       !is.null(object[['weight_matrix']])) {
      varcov_beta <- covb_mix(object[['design_matrix']], object[['weight_matrix']])
    }
    if(is.null(varcov_beta)) {
      se_vals <- rep(NA_real_, nrow(beta))
    } else {
      se_vals <- sqrt(diag(varcov_beta))
    }
    beta <- cbind(beta, SE = se_vals)
    beta <- cbind(beta, z_test = beta[['estimate']] / beta[['SE']])
    beta <- cbind(beta, p_value = pnorm(abs(beta[['z_test']]), lower.tail = FALSE) * 2,
                  lower = beta[['estimate']] + qnorm(.025, lower.tail = TRUE) * beta[['SE']],
                  upper = beta[['estimate']] + qnorm(.975, lower.tail = TRUE) * beta[['SE']])

    robust_vcov <- object[['robust']]
    if(is.null(robust_vcov)) {
      robust_vcov <- object[['robust_se']]
    }
    if(!is.null(robust_vcov)) {
      if(!is.null(robust_vcov[['vcov']]) && !is.null(robust_vcov[['inference']])) {
        beta_robust <- mars_robust_coefficient_table(object)
        names(beta_robust)[names(beta_robust) == "statistic"] <- "z_test"
      } else {
        beta_robust <- data.frame(beta[, c("attribute", 'estimate')])
        beta_robust <- cbind(beta_robust, SE = sqrt(diag(as.matrix(robust_vcov[['vb_1']]))))
        beta_robust <- cbind(beta_robust, z_test = beta_robust[['estimate']] / beta_robust[['SE']])
        beta_robust <- cbind(beta_robust, p_value = pnorm(abs(beta_robust[['z_test']]), lower.tail = FALSE) * 2,
                             lower = beta_robust[['estimate']] + qnorm(.025, lower.tail = TRUE) * beta_robust[['SE']],
                             upper = beta_robust[['estimate']] + qnorm(.975, lower.tail = TRUE) * beta_robust[['SE']])
      }
    } else{
      beta_robust = NULL
    }
  } else {
    beta_robust <- NULL
  }
  if(is.null(object[['beta_r']])) {
    dimensions <- list(
      number_random = 0,
      number_fixed = length(object[['beta_fe']]),
      number_effectsize = nrow(object[['design_matrix']]),
      dim_random = unlist(object[['dim_random']])
    )
  } else {
    dimensions <- list(
      number_random = nrow(correlations),
      number_fixed = length(object[['est_values']][['mu']]),
      number_effectsize = nrow(object[['design_matrix']]),
      dim_random = unlist(object[['dim_random']])
    )
  }

  if(!is.null(object[['random_names']])) {

    #min_length_r <- object[['dim_random']][which.min(object[['dim_random']])]
    length_r <- aggregate(object[['random_data']],
                          by = list(object[['random_data']][, names(object[['random_data']][which.min(object[['dim_random']])])]),
                          length)[, 1:2]
    names(length_r) <- c(names(object[['dim_random']][which.min(object[['dim_random']])]),
                         'length')

    random_stats <- list(
      min_length = min(length_r[['length']]),
      med_length = median(length_r[['length']]),
      max_length = max(length_r[['length']])
    )
  } else {
    random_stats <- NULL
  }

  qe_info <- object[['QE']]
  if(!is.list(qe_info) || is.null(qe_info[['value']]) ||
     is.null(qe_info[['df']]) || is.null(qe_info[['p']])) {
    qe_info <- list(value = NA_real_, df = NA_integer_, p = NA_real_,
                    p_r = "p unavailable")
  } else {
    qe_info[['p_r']] <- ifelse(qe_info[['p']] < .0001,
                               'p < 0.0001',
                               paste0('p = ', round(qe_info[['p']], 4)))
  }
  object[['QE']] <- qe_info

  if(is.function(object[['I2_within']])) object[['I2_within']] <- NULL
  if(is.function(object[['I2_jackson']])) object[['I2_jackson']] <- NULL
  if(is.function(object[['I2_between']])) object[['I2_between']] <- NULL

  summarize_scale_i2 <- function(x) {
    vals <- if(is.matrix(x)) {
      if(nrow(x) == ncol(x)) diag(x) else as.numeric(x)
    } else {
      as.numeric(x)
    }
    vals <- vals[is.finite(vals)]
    if(length(vals) == 0L) {
      return(NULL)
    }
    data.frame(
      term = c("min", "median", "max"),
      values = c(min(vals), median(vals), max(vals)),
      row.names = NULL
    )
  }

  if(length(object[['I2_within']]) > 1) {
    if(object[['structure']] == 'multilevel') {
      object[['I2_within']] <- data.frame(names = names(dimensions[['dim_random']]),
                                          values = object[['I2_within']])
    } else if(object[['structure']] == 'univariate' && !is.null(object[['scale_formula']])) {
      object[['I2_within']] <- summarize_scale_i2(object[['I2_within']])
    } else {
      names_dim <- paste0(object[['effect_size_name']], "_", gsub("^factor\\(.+\\)", "",
                                                                  colnames(object[['design_matrix']][1:object[['q_r']], 1:object[['q_r']]])))
      object[['I2_within']] <- data.frame(names = names_dim,
                                          values = object[['I2_within']])
    }
  }
  if(object[['estimator']] == 'FE') {
    i2_fe <- object[['QE']][['value']] / object[['QE']][['df']]
    i2_fe_part2 <- as.numeric(((i2_fe - 1) / i2_fe) * 100)
  } else {
    i2_fe_part2 <- NULL
  }
  if(length(object[['I2_jackson']]) > 1) {
    if(object[['structure']] == 'multilevel') {
      object[['I2_jackson']] <- data.frame(names = names(dimensions[['dim_random']]),
                                           values = object[['I2_jackson']])
    } else {
      names_dim <- paste0(object[['effect_size_name']], "_", gsub("^factor\\(.+\\)", "",
                                                                  colnames(object[['design_matrix']])))
      object[['I2_jackson']] <- data.frame(names = names_dim,
                                           values = object[['I2_jackson']])
    }
  }
  if(object[['estimator']] == 'LASSO') {
    lambda = object[['lambda']]
  } else {
    lambda = NULL
  }

  residual_diag <- tryCatch(
    residual_diagnostics(object),
    error = function(e) NULL
  )

  scale_beta <- NULL
  if(!is.null(object[['scale_coefficients']])) {
    scale_beta <- object[['scale_coefficients']]
    vcov_scale <- object[['varcov_scale']]
    if(!is.null(vcov_scale)) {
      se_vals <- sqrt(pmax(diag(vcov_scale), 0))
      se_vals[!is.finite(se_vals)] <- NA_real_
      scale_beta <- cbind(scale_beta, SE = se_vals)
      scale_beta <- cbind(scale_beta, z_test = scale_beta[['estimate']] / scale_beta[['SE']])
      critical <- stats::qnorm((1 + level) / 2)
      scale_beta <- cbind(scale_beta, p_value = pnorm(abs(scale_beta[['z_test']]), lower.tail = FALSE) * 2,
                          lower = scale_beta[['estimate']] - critical * scale_beta[['SE']],
                          upper = scale_beta[['estimate']] + critical * scale_beta[['SE']])
    }
  }

  list(object = object,
       correlations = correlations,
       random_stats = random_stats,
       fixed_effect = fixed_effect,
       beta = beta,
       beta_robust = beta_robust,
       dimensions = dimensions,
       digits = digits,
       i2_fe_part2 = i2_fe_part2,
       lambda = lambda,
       scale_beta = scale_beta,
       residual_diagnostics = residual_diag)
}

#' Summarize an ordinary MARS fit
#'
#' @param object A fitted ordinary `mars` object.
#' @param fit_measures Retained for compatibility.
#' @param digits Display precision.
#' @param vcov_method Optional `"gls"` or `"observed"` covariance override for
#'   this summary only. Set the choice in `mars()` to propagate it downstream.
#' @param inference NULL preserves the usual summary; `model` or `robust`
#'   explicitly selects the coefficient inference framework for this summary only.
#' @param test NULL uses normal model inference or the stored robust test.
#'   Options are `z`, `t`, `Satterthwaite`, and `hksj` (`knha` alias).
#'   Robust inference additionally accepts `naive-t` and `naive-tp`;
#'   robust `t` means `naive-t` (clusters minus one df).
#' @param robust_type Optional robust covariance, such as `CR2` or `CR3`.
#'   Defaults to the stored selection, or CR2 with an explicit cluster.
#' @param hksj_adjust `standard` (default) or `modified`, which floors the
#'   Hartung-Knapp variance multiplier at one. Only valid with `test='hksj'`.
#' @param cluster Optional column name in the fitted analysis data identifying
#'   independent robust clusters. Defaults to the stored robust clustering column.
#' @param level Pointwise confidence level for location and scale coefficients,
#'   default 0.95.
#' @param ... Reserved; unused arguments are rejected.
#' @details
#' Summary inference does not refit or modify the fitted object. The default
#' retains the existing model and, where fitted, robust coefficient tables.
#' An explicit selection returns one selected coefficient table, including df,
#' and `inference_details` with its covariance, method and adjustment.
#' Model `t` and HKSJ require independent univariate models without a scale
#' formula. HKSJ additionally requires estimated heterogeneity and GLS covariance;
#' its multiplier is the fitted weighted residual sum of squares divided by n-p.
#' Model-based Satterthwaite uses conditional GLS covariance, covariance
#' derivatives and inverse expected ML/REML covariance-parameter information:
#' \eqn{\mathrm{df}=2v^2/(g'I^{-1}g)}{df = 2v^2/(g' I^(-1) g)}, where \eqn{v} is a coefficient variance
#' and \eqn{g} is its gradient.
#' It supports interior, identifiable ordinary univariate, multivariate and
#' multilevel covariance models; location-scale and fixed-heterogeneity fits
#' are excluded. This expected-information approximation is distinct from
#' observed-Hessian Satterthwaite and from robust CR2/Satterthwaite.
#' Robust overrides require independent clusters and never silently fall back
#' from a requested covariance type. Unsupported combinations raise errors.
#' Only mean-coefficient inference changes: existing heterogeneity, scale,
#' prediction, joint model-fit tests and downstream analyses are unchanged.
#' Bootstrap, jackknife and permutation computations remain explicit through
#' [mars_alt_estimation()] and their own summary methods.
#' Use the same options in [confint.mars()] for matching coefficient intervals.
#' @references
#' Tipton, E. (2015). Small sample adjustments for robust variance estimation
#' with meta-regression. *Psychological Methods*, 20(3), 375--393.
#' \doi{10.1037/met0000011}.
#'
#' Pustejovsky, J. E., and Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed
#' effects models. *Journal of Business & Economic Statistics*, 36(4),
#' 672--683. \doi{10.1080/07350015.2016.1247004}.
#'
#' Sidik, K., and Jonkman, J. N. (2002). A simple confidence interval for
#' meta-analysis. *Statistics in Medicine*, 21(21), 3153--3159.
#' \doi{10.1002/sim.1262}.
#'
#' Knapp, G., and Hartung, J. (2003). Improved tests for a random effects
#' meta-regression with a single covariate. *Statistics in Medicine*, 22(17),
#' 2693--2710. \doi{10.1002/sim.1482}.
#'
#' Röver, C., Knapp, G., and Friede, T. (2015). Hartung-Knapp-Sidik-Jonkman
#' approach and its modification for random-effects meta-analysis with few
#' studies. *BMC Medical Research Methodology*, 15, 99.
#' \doi{10.1186/s12874-015-0091-1}.
#' @seealso [mars_inference_options] for the model compatibility table and
#'   supported argument combinations.
#' @return A native MARS summary including covariance method and optimizer status.
#' @importFrom stats pnorm cov2cor aggregate median
#' @export
summary.mars <- function(object, fit_measures = TRUE,
                         digits = max(3, getOption("digits") - 3),
                         vcov_method = NULL, inference = NULL, test = NULL,
                         robust_type = NULL, hksj_adjust = NULL, cluster = NULL,
                         level = 0.95, ...) {

  if(length(list(...))) stop("Unsupported summary arguments.")
  mars_validate_inference_level(level)
  explicit_inference <- !is.null(inference) || !is.null(test) || !is.null(robust_type) ||
    !is.null(hksj_adjust) || !is.null(cluster) || level != .95

  is_model_fit <- function(x) {
    is.list(x) &&
      !is.null(x[['estimator']]) &&
      !is.null(x[['design_matrix']])
  }
  collect_model_entries <- function(x, default_name = NULL) {
    if(is_model_fit(x)) {
      return(list(list(model = x, name = default_name)))
    }
    if(!is.list(x)) {
      return(list())
    }
    out <- list()
    nm <- names(x)
    for(ii in seq_along(x)) {
      next_name <- if(!is.null(nm) && nzchar(nm[[ii]])) nm[[ii]] else default_name
      entry <- x[[ii]]
      if(is_model_fit(entry)) {
        out[[length(out) + 1]] <- list(model = entry, name = next_name)
      } else if(is.list(entry)) {
        nested <- collect_model_entries(entry, default_name = next_name)
        if(length(nested) > 0) {
          out <- c(out, nested)
        }
      }
    }
    out
  }

  model_entries <- collect_model_entries(object)
  if(length(model_entries) == 0) {
    stop("Input object does not contain a valid mars model fit.")
  }

  results_extract <- lapply(model_entries, function(entry) {
    selected <- mars_select_vcov(entry[['model']], vcov_method)
    # Collection entries can be plain lists; retain MARS method dispatch.
    if(!inherits(selected, "mars")) class(selected) <- c("mars", class(selected))
    out <- summary_extract(selected, digits = digits, level = level)
    if(explicit_inference) {
      info <- mars_coefficient_inference(selected, inference, test, robust_type,
        hksj_adjust, cluster, level, vcov_method)
      out$beta <- info$table
      names(out$beta)[names(out$beta)=="statistic"] <- if(all(is.infinite(info$table$df))) "z_test" else "t_test"
      out$beta_robust <- NULL
      out$object$summary_inference <- info
    }
    out[['lasso_name']] <- entry[['name']]
    out
  })


  # Compute number of studies within the higher level

  summaries <- lapply(seq_along(results_extract), function(ii)
    structure(list(formula = results_extract[[ii]][['object']][['formula']],
                   structure = results_extract[[ii]][['object']][['structure']],
                   tau2_cor = results_extract[[ii]][['correlations']],
                   random_stats = results_extract[[ii]][['random_stats']],
                   fixed_effect = results_extract[[ii]][['fixed_effect']],
                   beta = results_extract[[ii]][['beta']],
                   beta_robust = results_extract[[ii]][['beta_robust']],
                   fit_measures = results_extract[[ii]][['object']][['fit_stats']],
                   QE = results_extract[[ii]][['object']][['QE']],
                   QE_w = results_extract[[ii]][['object']][['QE_w']],
                   QM = results_extract[[ii]][['object']][['QM']],
                   dimensions = results_extract[[ii]][['dimensions']],
                   digits = results_extract[[ii]][['digits']],
                   estimator = results_extract[[ii]][['object']][['estimator']],
                   I2 = list('I2_within' = results_extract[[ii]][['object']][['I2_within']],
                             'I2_jackson' = results_extract[[ii]][['object']][['I2_jackson']],
                             'I2_between' = results_extract[[ii]][['object']][['I2_between']]
                   ),
                   I2_fixed = results_extract[[ii]][['i2_fe_part2']],
                   lambda = results_extract[[ii]][['lambda']],
                   scale_formula = results_extract[[ii]][['object']][['scale_formula']],
                   scale_beta = results_extract[[ii]][['scale_beta']],
                   residual_diagnostics = results_extract[[ii]][['residual_diagnostics']],
                   fixed_tau2 = isTRUE(results_extract[[ii]][['object']][['fixed_tau2']]),
                   vcov_method = results_extract[[ii]][['object']][['vcov_method']],
                   inference_details = results_extract[[ii]][['object']][['summary_inference']],
                   convergence = results_extract[[ii]][['object']][['optim_values']][['convergence']],
                   convergence_message = results_extract[[ii]][['object']][['optim_values']][['message']],
                   lasso_name = results_extract[[ii]][['lasso_name']]
    ), class = "summary.mars")
  )

  if(length(summaries) == 1) {
    summaries[[1]]
  } else {
    summaries
  }
}

#' @importFrom utils packageVersion
#' @export
print.summary.mars <- function(x,
                               signif.stars = getOption("show.signif.stars"),
                               tidy = FALSE, ...) {

  if(tidy) {

  } else {
    cat("Results generated with MARS:")
    cat(paste('v', packageVersion("mars"), '\n'))
    cat(format(Sys.time(), "%A, %B %e, %Y"))
    cat('\n\nModel Type: \n')
    if(x[['structure']] %in% c('univariate', 'multilevel')) {
      cat(paste0(x[['structure']]))
    } else {
      cat('multivariate')
    }
    cat("\n\nEstimation Method: \n")
    if(x[['estimator']] == 'REML') {
      cat("Restricted Maximum Likelihood")
    } else if(x[['estimator']] == 'MLE') {
      cat("Maximum Likelihood")
    } else if(x[['estimator']] == 'LASSO') {
      if(!is.null(x[['lasso_name']]) && nzchar(x[['lasso_name']])) {
        cat(paste0("LASSO, optimized with ", x[['lasso_name']], ": Lambda = "))
      } else {
        cat("LASSO: Lambda = ")
      }
      cat(paste0(round(x[['lambda']], 3)))
    } else {
      cat("Fixed/Common Effect")
    }
    cat('\n\nCoefficient covariance: ', if(is.null(x$vcov_method)) 'gls' else x$vcov_method, '\n', sep = '')
    if(!is.null(x$inference_details)) {
      info <- x$inference_details
      cat('Summary inference: ', info$inference, '; covariance: ', info$covariance,
          '; test: ', info$test, '; level: ', info$level, '\n', sep='')
      if(info$test=="hksj") cat('Hartung-Knapp adjustment: ', info$hksj_adjust,
                               '; variance multiplier: ', info$adjustment, '\n', sep='')
      if(!is.null(info$approximation)) cat(info$approximation, '\n')
      cat(info$scope, '\n')
    }
    if(!is.null(x$convergence)) {
      cat('Optimizer convergence code: ', x$convergence, '\n', sep = '')
      if(x$convergence != 0) cat('WARNING: optimization did not converge; inference is provisional. ', x$convergence_message, '\n', sep = '')
    }
    cat('\n\nModel Formula: \n')
    print(x[['formula']], digits = x[['digits']])
    if(!is.null(x[['scale_formula']])) {
      cat('\nScale Formula: \n')
      print(x[['scale_formula']], digits = x[['digits']])
    }
    cat('\nData Summary: \n')
    cat('Number of Effect Sizes: ')
          cat(x[['dimensions']][['number_effectsize']])
          cat('\nNumber of Fixed Effects: ')
          cat(x[['dimensions']][['number_fixed']])
          cat('\nNumber of Random Effects: ')
          cat(x[['dimensions']][['number_random']])
    if(!is.null(x[['random_stats']])) {
      cat("\n\nRandom Data Summary: \n")
      cat(paste(lapply(seq_along(x[['dimensions']][['dim_random']]),
                   function(xx) paste0("Number unique ", names(x[['dimensions']][['dim_random']][xx]), ": ", x[['dimensions']][['dim_random']][xx])),
            collapse = " \n"))
    }
    cat('\n\nRandom Components: \n')
    if(isTRUE(x[['fixed_tau2']])) {
      cat('Between-study variance/covariance fixed by user-supplied tau2.\n')
    }
    print(x[['tau2_cor']], row.names = FALSE, digits = x[['digits']])
    # cat('Variance Estimates: \n', x$variance, "\n \n")
    # cat('Covariance Estimates: \n', x$covariance, "\n \n")
    cat('\nFixed Effects Estimates: \n')
    print(x[['beta']], row.names = FALSE, digits = x[['digits']])
    if(!is.null(x[['scale_beta']])) {
      cat('\n\nScale Effects Estimates: \n')
      print(x[['scale_beta']], row.names = FALSE, digits = x[['digits']])
    }
    if(!is.null(x[['beta_robust']])) {
      cat('\n\nFixed Effects Estimates with Robust SEs: \n')
      print(x[['beta_robust']], row.names = FALSE, digits = x[['digits']])
    }
    # data.frame(x$fixed_coef[, 1:2], printCoefmat(x$fixed_coef[, 3:ncol(x$fixed_coef)], digits = digits, signif.stars = signif.stars,
    #              has.Pvalue = TRUE, cs.ind = 1:2, tst.ind = 3, P.values = TRUE))
    cat("\nModel Fit Statistics: \n")
    print(x[['fit_measures']], row.names = FALSE, digits = x[['digits']])
    cat("\nQ Error: ")
    if(is.null(x[['QE']]) || is.na(x[['QE']][['value']]) || is.na(x[['QE']][['df']])) {
      cat("unavailable")
    } else {
      cat(paste0(round(x[['QE']][['value']], 3), ' (', x[['QE']][['df']], "), ", x[['QE']][['p_r']]))
    }
    cat("\n\nI2 (General): ")
    if(x[['estimator']] == 'FE') {
      cat("\n")
      cat(round(x[['I2_fixed']], x[['digits']]))
    } else {
      if(x[['structure']] != 'univariate') {
        cat("\n")
        if(is.null(x[['I2']][['I2_within']])) {
          cat("not available")
        } else {
          print(x[['I2']][['I2_within']], row.names = FALSE, digits = x[['digits']])
        }
        cat("\nI2 (Jackson): ")
        if(is.null(x[['I2']][['I2_jackson']])) {
          cat("not available")
        } else if(is.data.frame(x[['I2']][['I2_jackson']])) {
          cat("\n")
          print(x[['I2']][['I2_jackson']], row.names = FALSE, digits = x[['digits']])
        } else {
          cat(x[['I2']][['I2_jackson']])
        }
        cat("\nI2 (Between): ")
        if(is.null(x[['I2']][['I2_between']])) {
          cat("not available")
        } else {
          cat(x[['I2']][['I2_between']])
        }
      } else {
        if(is.null(x[['I2']][['I2_within']])) {
          cat("not available")
        } else if(is.data.frame(x[['I2']][['I2_within']])) {
          cat("\n")
          print(x[['I2']][['I2_within']], row.names = FALSE, digits = x[['digits']])
        } else {
          cat(x[['I2']][['I2_within']])
        }
      }
    }

    print_mars_residual_diagnostics(x[['residual_diagnostics']], digits = x[['digits']])

  }

}
