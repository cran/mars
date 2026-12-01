#' Master Estimation Function
#'
#' The primary estimation function for conducting the optimization. The function
#' is typically called through the \link{mars} function, but can be called here
#' directly.
#'
#' @param formula The formula used for specifying the fixed and random structure.
#' Used for univariate and multilevel structures.
#' @param scale_formula Optional one-sided formula for modeling the
#'   log-heterogeneity in location-scale models. Currently supported for
#'   \code{structure = "univariate"} and \code{structure = "multilevel"}.
#'   For multilevel models, this can be either a single one-sided formula
#'   applied to every random-effect component or a list of one-sided formulas
#'   aligned to the random-effect components. Multilevel scale predictors must
#'   be invariant within the top-level \code{studyID} cluster.
#' @param effect_name Character string representing the name of the effect size
#'   column in the data.
#' @param studyID Character string representing the study ID
#' @param estimation_method Type of estimation used, either "REML" or "MLE", REML is the default
#' @param optim_method Optimization method that is passed to the optim function.
#'  Default is 'L-BFGS-B'.
#' @param structure Between studies covariance structure, default is "UN" or unstructured. See details for more specifics.
#' @param tol Tolerance of the optimization, default is 1E-10.
#' @param data Data used for analysis
#' @param effectID Character string representing the effect size ID
#' @param variance Character string representing the name of the variance of the effect size in the data.
#' @param varcov_type Type of variance covariance matrix computed. Default is
#' 'cor_weighted' for correlations or 'smd_outcome' for standardized mean differences.
#' @param weights User specified matrix of weights.
#' @param intercept Whether a model intercept should be specified, default is FALSE
#'  meaning no intercept. See details for more information.
#' @param N Character string representing the sample size of the studies.
#' @param missing What to do with missing data. Use \code{"remove"} to
#'   drop incomplete rows, \code{"keep"} to keep rows as-is, or
#'   \code{"em"} to impute missing moderator values via a multivariate-normal
#'   EM routine before dropping any remaining incomplete rows.
#'   Only continuous missing moderators are supported. Repeated studies require
#'   study-level invariant moderators. Single completion does not propagate
#'   imputation uncertainty; a warning and metadata flag identify conditional inference.
#' @param robustID A character vector specifying the cluster group to use for computing the robust standard errors.
#' @param robust_args Named list controlling robust covariance and inference.
#'   Supported entries include `type`, `inference`, `joint_test`, `target`,
#'   `level`, `fallback`, and `tol`.
#' @param unique_n A numeric vector of unique sample sizes, calculated internally.
#' @param lasso TRUE/FALSE indicator that specifies if lasso results are returned.
#'    TRUE means lasso results will be run, if number of predictors is less than number of effect sizes,
#'    both lasso and non-lasso results will be returned, if number of predictors is equal to or greater
#'    than the number of effect sizes, the lasso results will only be returned.
#' @param lasso_args A list of LASSO specific arguments.
#'   `lambda_tolerance` controls tie-breaking across lambda values by choosing
#'   the smaller lambda when CV metrics are within this tolerance.
#' @param multivariate_covs A one-sided formula to specify the covariates used in a multivariate analysis.
#' @param tau2 Optional user-supplied between-study variance or covariance.
#'   If \code{NULL}, heterogeneity is estimated. For univariate models, supply
#'   one non-negative value. For multilevel models, supply one non-negative
#'   value per random-effect component. For multivariate \code{DIAG2} models,
#'   supply one common value; for \code{DIAG1}, one value per outcome; and for
#'   \code{UN}, a positive semidefinite covariance matrix.
#' @param tol Tolerance for estimating, passed to `optim`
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
#' @param ... Additional arguments to pass to `optim`.
#'
#' @importFrom stats na.omit optim
#'
#' @returns Output is a named list; The output returns the estimated parameters,
#'    fit statistics, estimation inputs.
#'    For multivariate fits, `QE$components` contains marginal homogeneity
#'    tests for each outcome, fitted separately using its sampling covariance.
#'    These tests do not generally sum to the joint Q. `QE$joint_contributions`
#'    allocates the joint Q by outcome as sums of \eqn{r \odot (S^{-1}r)}; these
#'    contributions can be negative and have no separate chi-square test.
#'    Both are data frames that can be exported with [utils::write.csv()].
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
#' @examples
#' \donttest{
#' fit <- estimation(
#'   formula = yi ~ 1,
#'   effect_name = "yi",
#'   studyID = "study",
#'   variance = "vi",
#'   data = teacher_expectancy,
#'   structure = "univariate",
#'   varcov_type = "univariate"
#' )
#' fit$coefficients
#' }
#'
#' @export
estimation <- function(formula = NULL,
                       scale_formula = NULL,
                       effect_name = NULL, studyID = NULL,
                       effectID = NULL,
                       variance = NULL,
                       data,
                       estimation_method = 'REML',
                       optim_method = "L-BFGS-B",
                       structure = 'UN',
                       varcov_type,
                       weights = NULL,
                       intercept = FALSE,
                       N = NULL,
                       missing = 'remove',
                       robustID = NULL,
                       robust_args = list(),
                       unique_n = NULL,
                       lasso = FALSE,
                       lasso_args = list(
                         lambda_grid = 10^seq(1, -3, length.out = 5),
                         K = 5,
                         all_lasso_metrics = FALSE,
                         lambda_tolerance = 0
                       ),
                       multivariate_covs = NULL,
                       tau2 = NULL,
                       tol = 1E-10, control = list(maxit = 1000L),
                       vcov_method = c("gls", "observed"), ...) {

  optim_control <- mars_optim_control(control, tol)
  vcov_method <- match.arg(vcov_method)
  if(vcov_method == "observed" && !identical(estimation_method, "MLE"))
    stop("Observed-information coefficient covariance currently requires an ML (MLE) fit.")
  missing <- tolower(as.character(missing[1]))
  if(!missing %in% c("remove", "keep", "em")) {
    stop("missing must be one of \"remove\", \"keep\", or \"em\"")
  }
  if(!is.null(scale_formula) && !identical(structure, "univariate") &&
     !identical(structure, "multilevel")) {
    stop("scale_formula is currently supported only for structure = \"univariate\" or \"multilevel\".")
  }
  if(!is.null(scale_formula) && identical(structure, "multilevel") && isTRUE(lasso)) {
    stop("scale_formula with structure = \"multilevel\" is not yet supported for lasso fits.")
  }
  if(!is.null(tau2) && !is.null(scale_formula)) {
    stop("tau2 cannot be supplied with scale_formula because heterogeneity is fixed by tau2.")
  }
  if(!is.null(tau2) && isTRUE(lasso)) {
    stop("tau2 cannot be supplied with lasso = TRUE.")
  }

  moderator_columns <- detect_moderator_columns(
    formula = formula,
    scale_formula = scale_formula,
    multivariate_covs = multivariate_covs
  )
  weight_rows <- seq_len(nrow(data))
  supplied_covariance <- NULL
  if(!is.null(weights)) {
    W <- as.matrix(weights)
    if(!is.numeric(W) || !identical(dim(W), c(nrow(data), nrow(data))) ||
       any(!is.finite(W)) || !isSymmetric(W) ||
       inherits(try(chol(W), silent = TRUE), "try-error"))
      stop("weights must be a finite positive-definite inverse sampling covariance aligned with original data rows.")
    supplied_covariance <- solve(W)
  }
  em_impute <- list(
    applied = FALSE,
    converged = NA,
    iterations = 0L,
    columns = character(0)
  )
  if(missing == "em") {
    em_res <- mars_prepare_em(data, formula = formula, scale_formula = scale_formula,
      multivariate_covs = multivariate_covs, studyID = studyID,
      exclude_columns = effectID)
    data <- em_res$data
    em_impute <- em_res$info
  }

  if(!is.null(effectID)) data[[effectID]] <- droplevels(factor(data[[effectID]]))
  model_formula_chunks <- parse_formula(formula)
  random_components <- NULL
  random_names <- NULL
  Z_list <- NULL
  dim_random <- NULL
  random_data <- NULL
  D_blocks <- NULL
  scale_design <- NULL
  scale_design_study <- NULL
  q_scale <- 0L

  if(missing %in% c("remove", "em")) {
    weight_rows <- weight_rows[stats::complete.cases(data)]
    data <- na.omit(data)
  }

  if(length(model_formula_chunks[['randomeffect']]) > 0) {
    random_components <- parse_randomeffect(model_formula_chunks[['randomeffect']])
    random_names <- parse_randomname(model_formula_chunks[['randomeffect']])
  }

  # Every block-diagonal consumer uses split() study order. Align the response,
  # sampling covariance, fixed design and nested random units once, together.
  order_columns <- unique(c(studyID, random_names))
  row_order <- do.call(order, data[, order_columns, drop = FALSE])
  if(length(unique_n) == nrow(data)) unique_n <- unique_n[row_order]
  data <- data[row_order, , drop = FALSE]
  weight_rows <- weight_rows[row_order]

  if(length(model_formula_chunks[['randomeffect']]) > 0) {
    Z_list <- Z_matrix_structured_general(random_components, data = data)
    dim_random <- lapply(seq_along(random_names), function(xx)
      length(unique(data[, random_names, drop = FALSE][, xx])))
    names(dim_random) <- random_names
    random_data <- unique(data[, random_names, drop = FALSE])
    D_blocks <- precompute_D_blocks(Z_list)
  }

  Ss <- within_varcov(data, effect_name = effect_name, study = studyID,
                      N = if(is.null(unique_n)) N else unique_n,
                      type = varcov_type,
                      variance = variance)

  if(!is.null(supplied_covariance)) {
    S <- supplied_covariance[weight_rows, weight_rows, drop = FALSE]
    across <- outer(as.character(data[[studyID]]), as.character(data[[studyID]]), "!=")
    if(any(abs(S[across]) > 1e-10 * max(1, max(abs(S)))))
      stop("Supplied weights couple study blocks; cross-study sampling covariance is unsupported.")
    groups <- split(seq_len(nrow(data)), data[[studyID]])
    Ss <- lapply(groups, function(i) S[i,i,drop=FALSE])
  }

  # Sampling blocks index observations, not global outcome/comparison categories.
  if(!is.null(effectID)) {
    local_sizes <- lengths(split(seq_len(nrow(data)), data[[studyID]]))
    if(length(Ss) == length(local_sizes)) {
      Ss <- lapply(seq_along(Ss), function(i) {
        block <- Ss[[i]]
        size <- if(is.matrix(block)) nrow(block) else length(block)
        if(size == local_sizes[i]) attr(block, "observation_local") <- TRUE
        block
      })
    }
  }

  nStudy <- length(unique(data[[studyID]]))
  lambda_tolerance <- lasso_args[['lambda_tolerance']]
  if (is.null(lambda_tolerance)) {
    lambda_tolerance <- 0
  }

  if(!is.null(effectID)) {
    yID_split <- split(as.numeric(data[[effectID]]), data[[studyID]])
    yID <- yID_split
    q <- length(unique(data[[effectID]]))

    X_full <- design_matrix(data = data, effectID = effectID,
                            studyID = studyID, intercept = intercept,
                            unlist = TRUE,
                            multivariate_covs = NULL)
    X_full_int <- design_matrix(data = data, effectID = effectID,
                                studyID = studyID, intercept = TRUE,
                                unlist = TRUE)
    X_design <- design_matrix(data = data, effectID = effectID,
                              studyID = studyID, intercept = intercept,
                              unlist = FALSE,
                              multivariate_covs = multivariate_covs)
    if(!is.null(multivariate_covs)) {
      q_f <- ncol(X_design[[1]])
    } else {
      q_f <- q
      }
    # q <- ncol(X_full)
    sampling_variance <- numeric(nrow(data))
    study_rows <- split(seq_len(nrow(data)), data[[studyID]])
    for(ii in seq_along(Ss)) {
      block <- mars_sampling_block(Ss[[ii]], yID[[ii]])
      sampling_variance[study_rows[[ii]]] <- if(is.matrix(block)) diag(block) else as.numeric(block)
    }
    QE_w <- QE_within(data, effectID = effectID,
                      effectsize_name = effect_name,
                      S_name = sampling_variance)
  }
  if(!is.null(formula)) {
    if(!is.null(scale_formula)) {
      if(identical(structure, "multilevel")) {
        scale_design_study <- build_multilevel_scale_designs(
          data = data,
          studyID = studyID,
          scale_formula = scale_formula,
          random_names = random_names
        )
        q_scale <- sum(vapply(scale_design_study, ncol, integer(1L)))
      } else {
        scale_design <- design_matrix(data = data, formula = scale_formula,
                                      unlist = FALSE, studyID = studyID)
        q_scale <- ncol(scale_design[[1]])
      }
    }
    if(structure == 'multilevel') {
      yID <- lapply(Ss, seq_length_ncol)
    } else {
      yID <- lapply(Ss, function(xx) !is.na(xx))
    }

    if(lasso) {

      exclude_cols <- c(variance, studyID)
      char_fact_columns <- vapply(
        data,
        function(x) is.factor(x) || is.character(x),
        logical(1L)
      ) | (names(data) %in% exclude_cols)
      s_data <- data

      transform_terms <- lapply(s_data[!char_fact_columns], compute_standardized_terms)

      s_data[!char_fact_columns] <- lapply(s_data[!char_fact_columns], standardize_attributes)

      X_full <- X_full_int <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                            unlist = TRUE, studyID = studyID)
      X_design <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                unlist = FALSE, studyID = studyID)
      effect_name <- model_formula_chunks[['outcome']]
      QE_w <- NULL
    } else {
      X_full <- X_full_int <- design_matrix(data = data, formula = model_formula_chunks[['fixed']],
                                            unlist = TRUE, studyID = studyID)
      X_design <- design_matrix(data = data, formula = model_formula_chunks[['fixed']],
                                unlist = FALSE, studyID = studyID)
      effect_name <- model_formula_chunks[['outcome']]
      QE_w <- NULL
    }
  }


  invS <- inverse_psi(varcov = Ss, Tau_est = NULL,
                      num_studies = nStudy,
                      yID = yID,
                      structure = structure)
  if(!lasso) {
    beta_fe <- b_fe(X = X_full, invS = invS, Y = data[[effect_name]])

    # beta_fe is expressed in X_full's coding, not X_full_int's coding.
    # The matrices coincide in ordinary univariate/formula fits.
    QE <- QE_compute(X = X_full, b = beta_fe,
                     Y = data[[effect_name]], invS = invS)
    if(!is.null(effectID)) {
      QE <- c(QE, QE_components(X_full, beta_fe, data[[effect_name]], invS,
                               data[[effectID]]))
    }
  }


  if(structure == 'multilevel') {
    q_f <- ncol(X_full)
    q_r <- Z_mat_helper(random_components, data = data)
    q <- q_f + q_r
    params <- params_helper(q_f = q_f,
                            q_r = q_r,
                            structure = structure,
                            q_scale = q_scale,
                            scale_model = !is.null(scale_formula),
                            q_f_start = 0,
                            q_r_start = 1)
  } else if(structure == 'univariate') {
    q_f <- ncol(X_full)
    q_r <- 1
    q <- q_f + q_r
    params <- params_helper(q_f = q_f,
                            q_r = q_r,
                            structure = structure,
                            q_scale = q_scale,
                            scale_model = !is.null(scale_formula))
  } else {
    q_r <- length(unique(data[[effectID]]))
    params <- params_helper(q_f = q_f, q_r = q_r, structure = structure)
  }

  # Start the joint likelihood at the common-effect GLS mean, not an arbitrary
  # zero vector whose distance depends on the treatment reference coding.
  if(!lasso && length(beta_fe) == q_f && all(is.finite(beta_fe))) {
    params[['params']][seq_len(q_f)] <- as.numeric(beta_fe)
  }

  user_tau2 <- resolve_user_tau2(
    tau2 = tau2,
    structure = structure,
    q_r = q_r,
    random_names = random_names
  )


  if(estimation_method == "REML") {
    if(!is.null(formula)) {
      X <- design_matrix(data = data, formula = model_formula_chunks[['fixed']],
                         unlist = FALSE, studyID = studyID)
    } else {
      X <- design_matrix(data, effectID, studyID, intercept = intercept,
        multivariate_covs = if(!is.null(attr(multivariate_covs, "mars_fixed_design", exact=TRUE))) multivariate_covs else NULL)
    }
  } else {
    X <- NULL
  }

  effect_size_split <- split(data[[effect_name]], data[[studyID]])


  if(estimation_method != 'FE') {

    if(!is.null(user_tau2)) {
      invPsi <- inverse_psi(varcov = Ss, Tau_est = user_tau2[['Tau']],
                            num_studies = nStudy,
                            yID = yID,
                            Z_list = Z_list,
                            structure = structure)
      beta_fixed_tau <- b_mix(X = do.call("rbind", X_design), invPsi = invPsi,
                              Y = data[[effect_name]])
      varcov_fixed_tau <- covb_mix(do.call("rbind", X_design), invPsi)
      fixed_tau_objective <- fixed_tau2_objective(
        Tau = user_tau2[['Tau']],
        Ss = Ss,
        nStudy = nStudy,
        yID = yID,
        Z_list = Z_list,
        structure = structure,
        X_design = X_design,
        X = X,
        effect_size = effect_size_split,
        beta = beta_fixed_tau,
        estimation_method = estimation_method
      )
      optim_values <- list(
        par = as.numeric(beta_fixed_tau),
        value = fixed_tau_objective,
        convergence = 0L,
        message = "Between-study variance/covariance fixed by tau2.",
        hessian = NULL
      )
      est_values <- list(
        mu = as.numeric(beta_fixed_tau),
        Tau = user_tau2[['Tau']],
        Tau_by_study = NULL,
        gamma = NULL,
        hessian_beta = sqrt(pmax(diag(varcov_fixed_tau), 0)),
        hessian_tau = rep(NA_real_, user_tau2[['n_tau']]),
        hessian_gamma = NULL,
        hessian_info = list(
          vcov = NULL,
          se = NULL,
          ok = TRUE,
          method = "fixed_tau2",
          scale = 1,
          message = "Between-study variance/covariance was fixed by tau2."
        )
      )
      orig_output <- c(mars_output(est_values = est_values, Ss = Ss, nStudy = nStudy,
                                   yID = yID, Z_list = Z_list, structure = structure,
                                   invS = invS, X_design = X_design, data = data,
                                   effect_name = effect_name,
                                   X_full = X_full, X_full_int = X_full_int,
                                   optim_values = optim_values,
                                   estimation_method = estimation_method,
                                   q = q, robustID = robustID, robust_args = robust_args, intercept = intercept,
                                   scale_formula = scale_formula,
                                   scale_design = if(!is.null(scale_design)) scale_design else scale_design_study,
                                   D_blocks = D_blocks,
                                   studyID = studyID,
                                   effectID = effectID,
                                   variance = variance,
                                   sample_size_name = N),
                       'estimator' = estimation_method
      )
    } else if(is.null(Z_list)) {
      optim_values <- optim(par = params[['params']], q_f = q_f, q_r = q_r,
                            nStudy = nStudy, yID = yID,
                            effect_name = data[[effect_name]], Ss = Ss, StudyID = data[[studyID]], X = X,
                            effect_size = effect_size_split,
                            X_design = X_design,
                            scale_design = scale_design,
                            estimation_method = estimation_method, structure = structure,
                            fn = loglikef,
                            gr = grad_loglikef,
                            lower = params[['lower']], upper = params[['upper']],
                            method = optim_method, control = optim_control,
                            hessian = TRUE,
                            ...)

      if(lasso) {
        cv_lasso_output <- cv_lasso_meta_parallel(lambda_grid = lasso_args[['lambda_grid']],
                                         K = lasso_args[['K']],
                                         params_init = params, data = data,
                                         variance = variance,
                                         effect_name = NULL,
                                         q_f = q_f,
                                         q_r = q_r,
                                         yID = yID, Ss = Ss, nStudy = nStudy,
                                         StudyID = studyID,
                                         X_design = NULL,
                                         estimation_method = estimation_method,
                                         structure = structure,
                                         X_full_int = NULL,
                                         Z = NULL,
                                         model_formula_chunks = model_formula_chunks,
                                         all_metrics = lasso_args[['all_lasso_metrics']],
                                         lambda_tolerance = lambda_tolerance)
        best_lasso_values <- cv_lasso_output[grep("best", names(cv_lasso_output))]
        lasso_names <- sub(".*_", "", names(best_lasso_values))

        lasso_optim_cv <- vector("list", length(best_lasso_values))
        warm_start <- params[['params']]
        for(ii in seq_along(best_lasso_values)) {
          fit <- optim(par = warm_start, q_f = q_f, q_r = q_r,
                       nStudy = nStudy, yID = yID,
                       effect_name = s_data[[effect_name]], Ss = Ss, StudyID = s_data[[studyID]],
                       X_design = X_design,
                       estimation_method = estimation_method, structure = structure,
                       fn = loglikef_lasso, lambda = best_lasso_values[[ii]],
                       lower = params[['lower']], upper = params[['upper']],
                       method = optim_method, control = optim_control,
                       hessian = FALSE,
                       ...)
          lasso_optim_cv[[ii]] <- fit
          warm_start <- fit[['par']]
        }
        lasso_est_values <- lapply(seq_along(lasso_optim_cv), function(ii)
          return_estimates(q_f = q_f, q_r = q_r,
                           estimated_pars = lasso_optim_cv[[ii]][['par']],
                           hessian = optim_values[['hessian']],
                           structure = structure, lasso = lasso))

        lasso_output <- lapply(seq_along(lasso_est_values), function(ii)
          c(mars_output(est_values = lasso_est_values[[ii]], Ss = Ss, nStudy = nStudy,
                      yID = yID, Z_list = Z_list, structure = structure,
                      invS = invS, X_design = X_design, data = s_data,
                      effect_name = effect_name,
                      X_full = X_full, X_full_int = X_full_int,
                      optim_values = lasso_optim_cv[[ii]],
                      estimation_method = estimation_method,
                      q = q, robustID = robustID, robust_args = robust_args, intercept = intercept, lasso = TRUE,
                      studyID = studyID,
                      effectID = effectID,
                      variance = variance,
                      sample_size_name = N),
            'estimator' = "LASSO",
            'lambda' = best_lasso_values[[ii]],
            'cv_lasso_errors' = cv_lasso_output['cv_results'],
            'formula' = formula,
            list('orig_data' = data),
            'effect_size_name' = effect_name,
            'missing_data' = list(method = missing, em = em_impute),
            list('QE' = QE)
            )
        )
        names(lasso_output) <- lasso_names
      }

      if(structure == 'univariate') {
        est_values <- return_estimates(q_f = q_f, q_r = q_r,
                                       estimated_pars = optim_values[['par']],
                                       hessian = optim_values[['hessian']],
                                       structure = structure,
                                       q_scale = q_scale,
                                       scale_model = !is.null(scale_formula),
                                       scale_design = if(!is.null(scale_design)) do.call("rbind", scale_design) else scale_design_study,
                                       component_names = random_names)
      } else {
        est_values <- return_estimates(q_f = q_f, q_r = q_r,
                                       estimated_pars = optim_values[['par']],
                                       hessian = optim_values[['hessian']],
                                       structure = structure,
                                       q_scale = q_scale,
                                       scale_model = !is.null(scale_formula),
                                       scale_design = if(!is.null(scale_design)) do.call("rbind", scale_design) else scale_design_study,
                                       component_names = random_names)
      }

      invPsi <- if(!is.null(scale_formula) && identical(structure, "multilevel")) {
        multilevel_scale_inverse_psi(
          Ss = Ss,
          Tau_by_study = est_values[['Tau_by_study']],
          D_blocks = D_blocks,
          inverse = TRUE
        )
      } else {
        inverse_psi(varcov = Ss, Tau_est = est_values[['Tau']],
                    num_studies = nStudy,
                    yID = yID,
                    structure = structure,
                    scale_model = !is.null(scale_formula))
      }

      orig_output <- c(mars_output(est_values = est_values, Ss = Ss, nStudy = nStudy,
                                   yID = yID, Z_list = Z_list, structure = structure,
                                   invS = invS, X_design = X_design, data = data,
                                   effect_name = effect_name,
                                   X_full = X_full, X_full_int = X_full_int,
                                   optim_values = optim_values,
                                   estimation_method = estimation_method,
                                   q = q, robustID = robustID, robust_args = robust_args, intercept = intercept,
                                   scale_formula = scale_formula,
                                   scale_design = if(!is.null(scale_design)) scale_design else scale_design_study,
                                   D_blocks = D_blocks,
                                   studyID = studyID,
                                   effectID = effectID,
                                   variance = variance,
                                   sample_size_name = N),
                       'estimator' = estimation_method
      )
    } else {
      if(lasso) {
        cv_lasso_output <- cv_lasso_meta_parallel(lambda_grid = lasso_args[['lambda_grid']],
                                         K = lasso_args[['K']],
                                         params_init = params, data = data,
                                         variance = variance,
                                         effect_name = NULL, q_f = q_f,
                                         q_r = q_r,
                                         yID = yID, Ss = Ss, nStudy = nStudy,
                                         StudyID = studyID,
                                         X_design = X_design, Z = Z_list,
                                         D_blocks = D_blocks,
                                         estimation_method = estimation_method,
                                         structure = structure,
                                         X_full_int = X_full_int,
                                         model_formula_chunks = model_formula_chunks,
                                         all_metrics =  lasso_args[['all_lasso_metrics']],
                                         lambda_tolerance = lambda_tolerance)
        best_lasso_values <- cv_lasso_output[grep("best", names(cv_lasso_output))]
        lasso_names <- sub(".*_", "", names(best_lasso_values))

        lasso_optim_cv <- vector("list", length(best_lasso_values))
        warm_start <- params[['params']]
        for(ii in seq_along(best_lasso_values)) {
          fit <- optim(par = warm_start, q_f = q_f, q_r = q_r,
                       nStudy = nStudy, yID = yID,
                       effect_size = effect_size_split, Ss = Ss, StudyID = s_data[[studyID]],
                       X = X,
                       X_design = X_design, Z = Z_list, D_blocks = D_blocks,
                       estimation_method = estimation_method, structure = structure,
                       fn = loglikef_lasso_mixed,
                       gr = grad_loglikef_lasso_mixed,
                       lambda = best_lasso_values[[ii]],
                       lower = params[['lower']], upper = params[['upper']],
                       method = optim_method, control = optim_control,
                       hessian = FALSE,
                       ...)
          lasso_optim_cv[[ii]] <- fit
          warm_start <- fit[['par']]
        }
        lasso_est_values <- lapply(seq_along(lasso_optim_cv), function(ii)
          return_estimates(q_f = q_f, q_r = q_r,
                           estimated_pars = lasso_optim_cv[[ii]][['par']],
                           hessian = lasso_optim_cv[[ii]][['hessian']],
                           structure = structure, lasso = lasso))

        lasso_output <- lapply(seq_along(lasso_est_values), function(ii)
          c(mars_output(est_values = lasso_est_values[[ii]], Ss = Ss, nStudy = nStudy,
                        yID = yID, Z_list = Z_list, structure = structure,
                        invS = invS, X_design = X_design, data = s_data,
                        effect_name = effect_name,
                        X_full = X_full, X_full_int = X_full_int,
                        optim_values = lasso_optim_cv[[ii]],
                        estimation_method = estimation_method,
                        q = q, robustID = robustID, robust_args = robust_args, intercept = intercept,
                        lasso = TRUE,
                        studyID = studyID,
                        effectID = effectID,
                        variance = variance,
                        sample_size_name = N),
            'estimator' = "LASSO",
            'lambda' = best_lasso_values[[ii]],
            'cv_lasso_errors' = cv_lasso_output['cv_results'],
            'formula' = formula,
            'effect_size_name' = effect_name,
            'q_f' = q_f,
            'q_r' = q_r,
            list('orig_data' = data),
            list('dim_random' = dim_random),
            'missing_data' = list(method = missing, em = em_impute),
            list('QE' = QE)
          )
        )
        names(lasso_output) <- lasso_names
      } else {
        optim_values <- optim(par = params[['params']], nStudy = nStudy, yID = yID,
                              effect_size = effect_size_split, Ss = Ss, StudyID = data[[studyID]], X = X,
                              X_design = X_design,
                              estimation_method = estimation_method, structure = structure,
                              q_f = q_f, q_r = q_r, Z = Z_list,
                              D_blocks = D_blocks,
                              scale_design_study = scale_design_study,
                              fn = loglikef_mixed,
                              gr = grad_loglikef_mixed,
                              lower = params[['lower']], upper = params[['upper']],
                              method = optim_method, control = optim_control,
                              hessian = TRUE,
                              ...)
        # optim_values <- optim(par = params[['params']], #nStudy = nStudy, yID = yID,
        #                       effect_name = data[[effect_name]], Ss = Ss, StudyID = data[[studyID]], #X = X,
        #                       X_design = X_design,
        #                       estimation_method = estimation_method, #structure = structure,
        #                       q_f = q_f, q_r = q_r, Z = Z_list,
        #                       fn = loglike_mixed_fast,
        #                       gr = grad_loglikef_mixed,
        #                       lower = params[['lower']], upper = params[['upper']],
        #                       method = optim_method, control = optim_control,
        #                       hessian = TRUE,
        #                       ...)
        est_values <- return_estimates(q_f = q_f, q_r = q_r,
                                       estimated_pars = optim_values[['par']],
                                       hessian = optim_values[['hessian']],
                                       structure = structure,
                                       q_scale = q_scale,
                                       scale_model = !is.null(scale_formula),
                                       scale_design = if(!is.null(scale_design)) do.call("rbind", scale_design) else scale_design_study,
                                       component_names = random_names)

    # Function that has the output that is being in a single functional unit.
    # Returns a list of the output to pass to the estimation output.

    invPsi <- if(!is.null(scale_formula) && identical(structure, "multilevel")) {
      multilevel_scale_inverse_psi(
        Ss = Ss,
        Tau_by_study = est_values[['Tau_by_study']],
        D_blocks = D_blocks,
        inverse = TRUE
      )
    } else {
      inverse_psi(varcov = Ss, Tau_est = est_values[['Tau']],
                  num_studies = nStudy,
                  yID = yID,
                  Z_list = Z_list,
                  structure = structure,
                    scale_model = !is.null(scale_formula))
    }

    orig_output <- c(mars_output(est_values = est_values, Ss = Ss, nStudy = nStudy,
                               yID = yID, Z_list = Z_list, structure = structure,
                               invS = invS, X_design = X_design, data = data,
                               effect_name = effect_name,
                               X_full = X_full, X_full_int = X_full_int,
                               optim_values = optim_values,
                               estimation_method = estimation_method,
                               q = q, robustID = robustID, robust_args = robust_args, intercept = intercept,
                               scale_formula = scale_formula,
                               scale_design = if(!is.null(scale_design)) scale_design else scale_design_study,
                               D_blocks = D_blocks,
                               studyID = studyID,
                               effectID = effectID,
                               variance = variance,
                               sample_size_name = N),
                     'estimator' = estimation_method
    )
      }
    }
  } else {
    est_values <- NULL
    formula <- NULL
    beta_r <- NULL
    fe_design <- do.call("rbind",X_design)
    beta_fe <- b_fe(fe_design,invS,data[[effect_name]])
    varcov_beta <- covb_mix(fe_design, invS)
    varcov_beta_int <- NULL
    random_names <- NULL
    dim_random <- NULL
    random_data <- NULL
    QM <- NULL
    F_test = NULL
    I2_within = NULL
    I2_between = NULL
    I2_jackson = NULL
    fit_stats = NULL
    fitted_values <- predicted_values(beta_fe, fe_design)
    residuals <- residual_values(fitted_values, data[[effect_name]])
    robust = NULL
    structure = structure
    relative_weights <- diag(invS) / sum(diag(invS))
    orig_output <- list(varcov_beta=varcov_beta)
  }

  result <- if(lasso) {
    # list(
      # c(
      #   list(formula = formula,
      #        data = data,
      #        estimator = estimation_method,
      #        est_values = est_values,
      #        #beta_r = beta_r,
      #        beta_fe = beta_fe,
      #        #varcov_beta = varcov_beta,
      #        #varcov_beta_int = varcov_beta_int,
      #        random_names = random_names,
      #        dim_random = dim_random,
      #        random_data = random_data,
      #        QE = QE,
      #        QE_w = QE_w,
      #        #QM = QM,
      #        #F_test = F_test,
      #        #I2_within = I2_within,
      #        #I2_jackson = I2_jackson,
      #        #I2_between = I2_between,
      #        #fit_stats = fit_stats,
      lasso_output

  } else {
    c(
      list(formula = formula,
           scale_formula = scale_formula,
           data = data,
           estimator = estimation_method,
           est_values = est_values,
           #beta_r = beta_r,
           beta_fe = beta_fe,
           #varcov_beta_int = varcov_beta_int,
           random_names = random_names,
           dim_random = dim_random,
           random_data = random_data,
           QE = QE,
           QE_w = QE_w,
           #QM = QM,
           #F_test = F_test,
           #I2_within = I2_within,
           #I2_jackson = I2_jackson,
           #I2_between = I2_between,
           #fit_stats = fit_stats,
           effect_size = data[[effect_name]],
           effect_size_name = effect_name,
           #fitted = fitted_values,
           #residuals = residuals,
           #robust_se = robust,
           structure = structure,
           q_f = q_f,
           q_r = q_r,
           design_matrix =
             if(intercept) {
               X_full_int
             } else {
               do.call("rbind", X_design)
             },
           design_matrix_intercept = X_full_int,
           weight_matrix =
             if(estimation_method != 'FE') {
               invPsi
             } else {
               invS
             },
           #relative_weights = relative_weights,
           Ss = Ss,
           yID = yID,
           outcome_name = model_formula_chunks[['outcome']],
           study_id = studyID,
           effect_id = effectID,
           variance = variance,
           variance_name = variance,
           sample_size_name = N,
           fixed_tau2 = !is.null(user_tau2),
           tau2_input = tau2,
           missing_data = list(method = missing, em = em_impute),
           scale_design_matrix = if(!is.null(scale_design)) {
             do.call("rbind", scale_design)
           } else {
             scale_design_study
           }
      ),
      orig_output
    )
  }
  if(lasso) return(result)
  result$optim_control <- optim_control
  mars_check_convergence(result)
  mars_select_vcov(result, vcov_method)
}

detect_moderator_columns <- function(formula = NULL, scale_formula = NULL, multivariate_covs = NULL) {
  cols <- character(0)
  if(!is.null(formula)) {
    if(length(formula) == 2L) {
      cols <- c(cols, all.vars(formula))
    } else {
      formula_chunks <- parse_formula(formula)
      cols <- c(cols, all.vars(formula_chunks[["fixed"]]))
    }
  }
  if(!is.null(scale_formula)) {
    if(inherits(scale_formula, "formula")) {
      cols <- c(cols, all.vars(scale_formula))
    } else if(is.list(scale_formula)) {
      cols <- c(cols, unlist(lapply(scale_formula, all.vars), use.names = FALSE))
    }
  }
  if(!is.null(multivariate_covs)) {
    cols <- c(cols, all.vars(multivariate_covs))
  }
  unique(cols)
}

resolve_user_tau2 <- function(tau2, structure, q_r, random_names = NULL,
                              tol = 1e-8) {
  if(is.null(tau2)) {
    return(NULL)
  }

  if(identical(structure, "univariate")) {
    if(!is.numeric(tau2) || length(tau2) != 1L || !is.finite(tau2) || tau2 < 0) {
      stop("For univariate models, tau2 must be one non-negative numeric value.")
    }
    return(list(Tau = matrix(as.numeric(tau2), nrow = 1L, ncol = 1L), n_tau = 1L))
  }

  if(identical(structure, "multilevel")) {
    if(!is.numeric(tau2) || length(tau2) != q_r || any(!is.finite(tau2)) || any(tau2 < 0)) {
      stop("For multilevel models, tau2 must be a non-negative numeric vector with one value per random-effect component.")
    }
    if(!is.null(random_names) && !is.null(names(tau2))) {
      missing_names <- setdiff(random_names, names(tau2))
      if(length(missing_names) > 0L) {
        stop("Named multilevel tau2 values must include: ", paste(random_names, collapse = ", "))
      }
      tau2 <- tau2[random_names]
    }
    Tau <- diag(as.numeric(tau2), q_r)
    if(!is.null(random_names)) {
      colnames(Tau) <- rownames(Tau) <- random_names
    }
    return(list(Tau = Tau, n_tau = q_r))
  }

  if(identical(structure, "DIAG2")) {
    if(!is.numeric(tau2) || length(tau2) != 1L || !is.finite(tau2) || tau2 < 0) {
      stop("For DIAG2/common heterogeneity, tau2 must be one non-negative numeric value.")
    }
    return(list(Tau = diag(rep(as.numeric(tau2), q_r), q_r), n_tau = 1L))
  }

  if(identical(structure, "DIAG1")) {
    if(!is.numeric(tau2) || length(tau2) != q_r || any(!is.finite(tau2)) || any(tau2 < 0)) {
      stop("For DIAG1/flexible diagonal heterogeneity, tau2 must have one non-negative value per outcome.")
    }
    return(list(Tau = diag(as.numeric(tau2), q_r), n_tau = q_r))
  }

  if(identical(structure, "UN")) {
    Tau <- as.matrix(tau2)
    if(!is.numeric(Tau) || !identical(dim(Tau), c(q_r, q_r))) {
      stop("For UN multivariate models, tau2 must be a numeric q_r by q_r covariance matrix.")
    }
    if(any(!is.finite(Tau))) {
      stop("tau2 covariance matrix must contain only finite values.")
    }
    if(max(abs(Tau - t(Tau))) > tol) {
      stop("tau2 covariance matrix must be symmetric.")
    }
    eig <- eigen(Tau, symmetric = TRUE, only.values = TRUE)[['values']]
    if(any(eig < -tol)) {
      stop("tau2 covariance matrix must be positive semidefinite.")
    }
    return(list(Tau = Tau, n_tau = q_r * (q_r + 1L) / 2L))
  }

  stop("User-supplied tau2 is not yet supported for structure = ", structure, ".")
}

fixed_tau2_objective <- function(Tau, Ss, nStudy, yID, Z_list, structure,
                                 X_design, X, effect_size, beta,
                                 estimation_method = "MLE") {
  Psi <- inverse_psi(varcov = Ss, Tau_est = Tau,
                     num_studies = nStudy,
                     yID = yID,
                     Z_list = Z_list,
                     structure = structure,
                     inverse = FALSE)
  Psi <- as.matrix(Psi)
  X_mat <- do.call("rbind", X_design)
  y_vec <- unlist(effect_size, use.names = FALSE)
  resid <- as.matrix(y_vec - as.numeric(X_mat %*% beta))

  chol_info <- safe_chol_factor(Psi)
  if(!isTRUE(chol_info[['ok']])) {
    return(.Machine$double.xmax / 1000)
  }
  R <- chol_info[['R']]
  logdet <- 2 * sum(log(diag(R)))
  y <- forwardsolve(t(R), resid)
  out <- logdet + sum(y * y)

  if(identical(estimation_method, "REML")) {
    X_reml <- if(is.null(X)) X_design else X
    X_reml <- do.call("rbind", X_reml)
    A <- forwardsolve(t(R), X_reml)
    out <- out + safe_logdet_chol_quiet(crossprod(A))
  }

  as.numeric(out)
}

normalize_multilevel_scale_formulas <- function(scale_formula, random_names) {
  if(inherits(scale_formula, "formula")) {
    out <- rep(list(scale_formula), length(random_names))
    names(out) <- random_names
    return(out)
  }

  if(!is.list(scale_formula) || length(scale_formula) == 0L) {
    stop("For multilevel models, scale_formula must be a one-sided formula or a list of one-sided formulas.")
  }

  if(any(!vapply(scale_formula, inherits, logical(1L), "formula"))) {
    stop("All multilevel scale_formula entries must be one-sided formulas.")
  }

  sf_names <- names(scale_formula)
  if(!is.null(sf_names) && all(nzchar(sf_names))) {
    extra <- setdiff(sf_names, random_names)
    missing <- setdiff(random_names, sf_names)
    if(length(extra) > 0L || length(missing) > 0L) {
      stop(
        "Named multilevel scale_formula entries must match the random-effect components. ",
        "Missing: ", paste(missing, collapse = ", "),
        ". Extra: ", paste(extra, collapse = ", ")
      )
    }
    return(scale_formula[random_names])
  }

  if(length(scale_formula) != length(random_names)) {
    stop(
      "Unnamed multilevel scale_formula lists must have length ",
      length(random_names), "."
    )
  }

  names(scale_formula) <- random_names
  scale_formula
}

build_multilevel_scale_designs <- function(data, studyID, scale_formula, random_names) {
  formula_list <- normalize_multilevel_scale_formulas(scale_formula, random_names)
  lapply(formula_list, function(fml) {
    build_study_scale_design(data = data, studyID = studyID, scale_formula = fml)
  })
}

build_study_scale_design <- function(data, studyID, scale_formula, tol = 1e-10) {
  mm <- stats::model.matrix(scale_formula, data = data)
  split_rows <- split(seq_len(nrow(mm)), data[[studyID]])
  inconsistent <- vapply(split_rows, function(idx) {
    block <- mm[idx, , drop = FALSE]
    if(nrow(block) <= 1L) {
      return(FALSE)
    }
    ref <- matrix(block[1, ], nrow = nrow(block), ncol = ncol(block), byrow = TRUE)
    any(abs(block - ref) > tol)
  }, logical(1L))

  if(any(inconsistent)) {
    stop(
      "scale_formula must be study-level invariant for multilevel models. ",
      "These studies vary within cluster: ",
      paste(names(split_rows)[inconsistent], collapse = ", ")
    )
  }

  out <- do.call(rbind, lapply(split_rows, function(idx) mm[idx[1], , drop = FALSE]))
  rownames(out) <- names(split_rows)
  out
}

multilevel_scale_inverse_psi <- function(Ss, Tau_by_study, D_blocks, inverse = TRUE) {
  Psi_blocks <- lapply(seq_along(Ss), function(i) {
    cov_i <- Ss[[i]]
    for(j in seq_len(ncol(Tau_by_study))) {
      cov_i <- cov_i + Tau_by_study[i, j] * D_blocks[[i]][[j]]
    }
    cov_i
  })

  if(inverse) {
    chol2inv(chol(Matrix::bdiag(Psi_blocks)))
  } else {
    Matrix::bdiag(Psi_blocks)
  }
}

# Deterministic completion after observed-data maximum likelihood estimation.
# Shared preparation for ordinary MARS and MASMR. Complete source variables,
# never independently impute interaction/polynomial design columns. Provenance
# is in original input row order, before the fitting engine removes/sorts rows.
mars_prepare_em <- function(data, formula = NULL, scale_formula = NULL,
                            multivariate_covs = NULL, studyID = NULL,
                            exclude_columns = NULL) {
  columns <- setdiff(detect_moderator_columns(formula, scale_formula,
                                             multivariate_covs),
                     c(studyID, exclude_columns))
  columns <- intersect(columns, names(data))
  original <- data[, columns, drop = FALSE]
  result <- em_impute_moderators(data, moderator_columns = columns,
    studyID = studyID,
    categorical_columns = em_categorical_columns(formula, scale_formula,
                                                  multivariate_covs))
  result$info$original_predictors <- original
  result$info$missing_mask <- is.na(original)
  result$info$completed_predictors <- result$data[, columns, drop = FALSE]
  result$info$input_study_ids <- if(is.null(studyID)) NULL else data[[studyID]]
  result$info$row_order <- "original_input"
  result$info$completion_runs <- as.integer(isTRUE(result$info$applied))
  result$info$inference <- "conditional_single_completion"
  result$info$uncertainty_accounted <- FALSE
  result
}

em_impute_moderators <- function(data, moderator_columns, max_iter = 1000L,
                                 tol = 1e-8, studyID = NULL,
                                 categorical_columns = character()) {
  moderator_columns <- unique(moderator_columns[moderator_columns %in% names(data)])
  missing_cols <- moderator_columns[vapply(data[moderator_columns], anyNA, logical(1))]
  if(!length(missing_cols)) return(list(data = data, info = list(
    applied = FALSE, converged = TRUE, iterations = 0L, columns = character())))
  if(any(vapply(data[missing_cols], function(x) all(is.na(x)), logical(1))))
    stop("EM cannot identify an entirely missing moderator column.")
  continuous <- vapply(data[missing_cols], function(x)
    is.numeric(x) && !is.factor(x) && length(unique(x[!is.na(x)])) > 2L, logical(1))
  bad <- union(missing_cols[!continuous], intersect(missing_cols, categorical_columns))
  if(length(bad)) stop("EM completion supports continuous moderators only; use categorical imputation for: ",
                       paste(bad, collapse = ", "))
  if(any(vapply(data[moderator_columns], function(x)
      is.numeric(x) && any(!is.finite(x) & !is.na(x)), logical(1))))
    stop("EM moderators must not contain infinite values.")

  # A repeated study contributes once, not once per reported effect size.
  work <- data[moderator_columns]
  row_map <- seq_len(nrow(data)); unit <- "row"
  if(!is.null(studyID)) {
    if(!studyID %in% names(data) || anyNA(data[[studyID]]))
      stop("EM requires nonmissing study identifiers.")
    ids <- as.character(data[[studyID]])
    if(anyDuplicated(ids)) {
      groups <- split(seq_len(nrow(data)), factor(ids, levels = unique(ids)))
      varies <- vapply(work, function(x) any(vapply(groups, function(i)
        length(unique(x[i][!is.na(x[i])])) > 1L, logical(1))), logical(1))
      if(any(varies)) stop("EM with repeated studies currently requires study-level invariant moderators. ",
                            "Use multilevel multiple imputation for within-study varying moderators.")
      work <- work[vapply(groups, `[`, integer(1), 1L), , drop = FALSE]
      for(j in seq_along(moderator_columns)) for(g in seq_along(groups)) {
        values <- data[[moderator_columns[j]]][groups[[g]]]
        observed <- which(!is.na(values))
        if(length(observed)) work[[j]][g] <- values[observed[1L]]
      }
      row_map <- match(ids, unique(ids)); unit <- "study"
    }
  }
  # Complete categorical predictors can condition the continuous imputations.
  # Constant auxiliary columns add no information and are omitted.
  auxiliary <- setdiff(moderator_columns, missing_cols)
  auxiliary <- auxiliary[vapply(work[auxiliary], function(x) length(unique(x)) > 1L, logical(1))]
  model_cols <- c(missing_cols, auxiliary)
  X <- as.matrix(work[missing_cols]); storage.mode(X) <- "double"
  if(length(auxiliary)) {
    aux <- stats::model.matrix(~ ., data = droplevels(work[auxiliary]))
    X <- cbind(X, aux[, colnames(aux) != "(Intercept)", drop = FALSE])
  }
  fit <- em_impute_mvnorm(X, max_iter = max_iter, tol = tol)
  if(!isTRUE(fit$converged)) stop("EM did not converge; no completed data were used. ",
                                 "Inspect the imputation model or use multiple imputation.")
  for(j in seq_along(missing_cols)) {
    col <- missing_cols[j]; missing <- is.na(data[[col]])
    data[[col]][missing] <- fit$x[row_map[missing], j]
  }
  warning("EM uses deterministic single completion; downstream standard errors and tests ",
          "condition on completed moderators and do not account for imputation uncertainty. ",
          if(unit == "study") "Repeated rows were completed at the study level. " else "",
          "Use multiple imputation with pooling for missing-data-adjusted inference.", call. = FALSE)
  list(data = data, info = list(applied = TRUE, converged = TRUE,
       iterations = fit$iterations, columns = missing_cols, model_columns = model_cols,
       unit = unit, n_units = nrow(work), inference = "conditional_single_completion",
       uncertainty_accounted = FALSE, loglik = fit$loglik, loglik_trace = fit$loglik_trace,
       mean = fit$mean, covariance = fit$covariance))
}

# Identify categorical usage even if its source column is stored as numbers.
em_categorical_columns <- function(...) {
  out <- character()
  walk <- function(x) {
    if(inherits(x, "formula")) return(walk(x[[length(x)]]))
    if(is.list(x) && !is.call(x)) { lapply(x, walk); return(invisible(NULL)) }
    if(!is.call(x)) return(invisible(NULL))
    fun <- x[[1]]
    if(is.call(fun) && as.character(fun[[1]]) %in% c("::", ":::")) fun <- fun[[3]]
    if(as.character(fun)[1] %in% c("factor", "as.factor", "ordered"))
      out <<- union(out, all.vars(x[[2]]))
    for(a in as.list(x)[-1L]) walk(a)
    invisible(NULL)
  }
  lapply(list(...), walk)
  out
}

em_impute_mvnorm <- function(x, max_iter = 1000L, tol = 1e-8) {
  x <- as.matrix(x)
  if(!is.numeric(x) || !ncol(x) || nrow(x) < 2L ||
     any(!is.finite(x) & !is.na(x))) stop("EM requires a finite numeric matrix (NA allowed) with at least two rows.")
  if(length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1 || max_iter != as.integer(max_iter) ||
     length(tol) != 1L || !is.finite(tol) || tol <= 0) stop("Invalid EM iteration limit or tolerance.")
  miss <- is.na(x); p <- ncol(x); n <- nrow(x)
  if(any(colSums(!miss) < 2L)) stop("EM needs at least two observations in every model column.")
  center <- colMeans(x, na.rm = TRUE)
  scales <- apply(x, 2, stats::sd, na.rm = TRUE)
  if(any(!is.finite(scales) | scales <= 0)) stop("EM cannot fit constant or unidentified model columns.")
  z <- sweep(sweep(x, 2, center), 2, scales, "/")
  if(p > 1L && any(crossprod(!miss)[upper.tri(diag(p))] < 3L))
    stop("EM needs at least three jointly observed values per pair of model columns.")
  mu <- rep(0, p); S <- diag(p)
  check_cov <- function(S) {
    if(any(!is.finite(S)) || min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) <= 1e-12)
      stop("EM covariance is singular or numerically unidentified; simplify the imputation model.")
  }
  expectation <- function(mu, S) {
    E <- z; second <- matrix(0, p, p); ll <- 0
    for(i in seq_len(n)) {
      o <- which(!miss[i,]); m <- which(miss[i,]); C <- matrix(0, p, p)
      if(length(o)) {
        R <- chol(S[o, o, drop = FALSE]); inv <- chol2inv(R)
        d <- z[i, o] - mu[o]
        ll <- ll - .5*(length(o)*log(2*pi) + 2*sum(log(diag(R))) + sum(d*(inv%*%d)))
        if(length(m)) {
          B <- S[m,o,drop=FALSE] %*% inv
          E[i,m] <- mu[m] + B %*% d
          C[m,m] <- S[m,m,drop=FALSE] - B %*% S[o,m,drop=FALSE]
        }
      } else { E[i,] <- mu; C <- S }
      second <- second + tcrossprod(E[i,]) + C
    }
    list(E = E, second = second, ll = ll)
  }
  current <- expectation(mu, S); trace <- current$ll; converged <- FALSE
  for(iter in seq_len(max_iter)) {
    mn <- colMeans(current$E)
    Sn <- current$second/n - tcrossprod(mn); Sn <- (Sn+t(Sn))/2
    check_cov(Sn)
    next_step <- expectation(mn, Sn)
    if(next_step$ll < current$ll - 1e-9*(1+abs(current$ll)))
      stop("EM observed-data likelihood decreased; no completion returned.")
    delta <- max(abs(mn-mu), abs(Sn-S))
    ll_delta <- abs(next_step$ll-current$ll)/(1+abs(current$ll))
    mu <- mn; S <- Sn; current <- next_step; trace <- c(trace, current$ll)
    if(delta < tol && ll_delta < tol) { converged <- TRUE; break }
  }
  completed <- sweep(sweep(current$E, 2, scales, "*"), 2, center, "+")
  completed[!miss] <- x[!miss]
  # Jacobian restores observed-data likelihood to the original units.
  jacobian <- sum(colSums(!miss)*log(scales))
  list(x = completed, converged = converged, iterations = iter,
       mean = setNames(center + mu*scales, colnames(x)),
       covariance = S*outer(scales, scales), loglik = current$ll-jacobian,
       loglik_trace = trace-jacobian)
}

loglikef <- function(params, X, effect_name, q_f, q_r,
                     yID, Ss, nStudy, StudyID,
                     effect_size = NULL,
                     X_design, scale_design = NULL,
                     estimation_method = 'MLE',
                     structure = "UN") {

  use_scale_model <- identical(structure, "univariate") && !is.null(scale_design)
  if(structure == 'univariate' && !use_scale_model) {
    Tau <- params[(q_f+1):(q_f + q_r)]
    mu <- params[1:q_f]
  } else if(use_scale_model) {
    gamma <- params[(q_f + 1):length(params)]
    mu <- params[1:q_f]
  } else {
    Tau <- correlation_structures(params, q_r = q_r, q_f = q_f,
                                  structure = structure)
    mu <- params[1:q_f]
  }
  initial_matrix <- matrix(0, q_f, q_f)

  initial_value <- 0
  if (is.null(effect_size)) {
    effect_size <- split(effect_name, StudyID)
  }
  for(i in seq_len(nStudy)) {
    if(use_scale_model) {
      tau_i <- as.numeric(exp(scale_design[[i]] %*% as.matrix(gamma)))
      cov <- mars_sampling_block(Ss[[i]], yID[[i]]) + tau_i[yID[[i]]]
    } else if(structure == 'univariate') {
      cov <- mars_sampling_block(Ss[[i]], yID[[i]]) + Tau[yID[[i]]]
    } else {
      cov <- mars_sampling_block(Ss[[i]], yID[[i]]) + Tau[yID[[i]], yID[[i]]]
    }
    es_mean <- effect_size[[i]] - X_design[[i]] %*% as.matrix(mu)
    es_mean <- as.matrix(es_mean)
    R <- chol(as.matrix(cov))
    logdet <- 2 * sum(log(diag(R)))
    y <- forwardsolve(t(R), es_mean)
    temp <- logdet + sum(y * y)
    initial_value <- initial_value + temp

    if(estimation_method == 'REML') {
      if(length(yID[[i]]) == 1) {
        cov_s <- as.numeric(cov)
        initial_matrix <- initial_matrix + crossprod(X_design[[i]], (X_design[[i]] / cov_s))
      } else {
        A <- forwardsolve(t(R), X_design[[i]])
        initial_matrix <- initial_matrix + crossprod(A)
      }
    }
  }
  if(estimation_method == 'MLE') {
    as.numeric(initial_value)
  } else {
    initial_value_reml <- initial_value + safe_logdet_chol_quiet(initial_matrix)
    as.numeric(initial_value_reml)
  }

}

tau_derivative_mats <- function(params, q_f, q_r, structure = "UN",
                                eps = 1e-6) {
  p_tau <- length(params) - q_f
  if (p_tau <= 0) return(list())

  tau_idx <- (q_f + 1):(q_f + p_tau)
  theta <- params[tau_idx]

  switch(structure,
         univariate = {
           list(matrix(1, nrow = 1, ncol = 1))
         },
         DIAG1 = {
           lapply(seq_len(q_r), function(j) {
             D <- matrix(0, nrow = q_r, ncol = q_r)
             D[j, j] <- 1
             D
           })
         },
         DIAG2 = {
           list(diag(1, q_r))
         },
         CS = {
           sigma2 <- theta[1]
           rho <- theta[2]
           R <- matrix(rho, nrow = q_r, ncol = q_r)
           diag(R) <- 1
           D_rho <- matrix(1, nrow = q_r, ncol = q_r)
           diag(D_rho) <- 0
           list(R, sigma2 * D_rho)
         },
         HCS = {
           v <- theta[seq_len(q_r)]
           rho <- theta[q_r + 1]
           R <- matrix(rho, nrow = q_r, ncol = q_r)
           diag(R) <- 1
           s <- sqrt(2 * v)
           D <- diag(s, q_r)

           derivs <- lapply(seq_len(q_r + 1), function(j) {
             if (j <= q_r) {
               dD <- matrix(0, nrow = q_r, ncol = q_r)
               dD[j, j] <- 1 / s[j]
               dD %*% R %*% D + D %*% R %*% dD
             } else {
               dR <- matrix(1, nrow = q_r, ncol = q_r)
               diag(dR) <- 0
               D %*% dR %*% D
             }
           })
           derivs
         },
         AR1 = {
           sigma2 <- theta[1]
           rho <- theta[2]
           idx <- seq_len(q_r)
           expo <- abs(outer(idx, idx, `-`))
           R <- rho^expo
           dR <- matrix(0, nrow = q_r, ncol = q_r)
           off <- expo > 0
           dR[off] <- expo[off] * rho^(expo[off] - 1)
           list(R, sigma2 * dR)
         },
         UN = {
           derivs <- vector("list", p_tau)
           for (k in seq_len(p_tau)) {
             p_plus <- params
             p_minus <- params
             p_plus[tau_idx[k]] <- p_plus[tau_idx[k]] + eps
             p_minus[tau_idx[k]] <- p_minus[tau_idx[k]] - eps
             Tau_plus <- correlation_structures(p_plus, q_r = q_r, q_f = q_f,
                                                structure = structure)
             Tau_minus <- correlation_structures(p_minus, q_r = q_r, q_f = q_f,
                                                 structure = structure)
             derivs[[k]] <- (Tau_plus - Tau_minus) / (2 * eps)
           }
           derivs
         },
         {
           derivs <- vector("list", p_tau)
           for (k in seq_len(p_tau)) {
             p_plus <- params
             p_minus <- params
             p_plus[tau_idx[k]] <- p_plus[tau_idx[k]] + eps
             p_minus[tau_idx[k]] <- p_minus[tau_idx[k]] - eps
             Tau_plus <- correlation_structures(p_plus, q_r = q_r, q_f = q_f,
                                                structure = structure)
             Tau_minus <- correlation_structures(p_minus, q_r = q_r, q_f = q_f,
                                                 structure = structure)
             derivs[[k]] <- (Tau_plus - Tau_minus) / (2 * eps)
           }
           derivs
         })
}

grad_loglikef <- function(params, X, effect_name, q_f, q_r,
                          yID, Ss, nStudy, StudyID,
                          effect_size = NULL,
                          X_design, scale_design = NULL,
                          estimation_method = 'MLE',
                          structure = "UN") {

  use_scale_model <- identical(structure, "univariate") && !is.null(scale_design)
  if (structure == "univariate" && !use_scale_model) {
    Tau <- params[(q_f + 1):(q_f + q_r)]
  } else {
    Tau <- correlation_structures(params, q_r = q_r, q_f = q_f,
                                  structure = structure)
  }
  mu <- params[1:q_f]
  p_tau <- length(params) - q_f
  dTau <- if(use_scale_model) NULL else tau_derivative_mats(params = params, q_f = q_f, q_r = q_r,
                                                            structure = structure)

  if (is.null(effect_size)) {
    effect_size <- split(effect_name, StudyID)
  }

  grad_mu <- rep(0, q_f)
  grad_tau <- rep(0, p_tau)

  if (estimation_method == "REML") {
    XtVinvX <- matrix(0, q_f, q_f)
    XtVinvDjVinvX <- lapply(seq_len(p_tau), function(x)
      matrix(0, q_f, q_f))
  }

  for (i in seq_len(nStudy)) {
    idx <- yID[[i]]
    if(use_scale_model) {
      tau_i <- as.numeric(exp(scale_design[[i]] %*% params[(q_f + 1):length(params)]))
      cov <- mars_sampling_block(Ss[[i]], idx) + tau_i[idx]
      z_i <- as.matrix(scale_design[[i]][idx, , drop = FALSE])
    } else if (structure == "univariate") {
      cov <- mars_sampling_block(Ss[[i]], idx) + Tau[idx]
      cov <- as.numeric(cov)
    } else {
      cov <- mars_sampling_block(Ss[[i]], idx) + Tau[idx, idx]
    }

    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    if (length(idx) == 1) {
      inv_cov <- 1 / as.numeric(cov)
      u <- r * inv_cov
      grad_mu <- grad_mu - 2 * crossprod(X_design[[i]], u)

      if (estimation_method == "REML") {
        A <- X_design[[i]] * sqrt(inv_cov)
        XtVinvX <- XtVinvX + crossprod(A)
        VX <- X_design[[i]] * inv_cov
      }

      for (j in seq_len(p_tau)) {
        D_ij <- if (use_scale_model) {
          tau_i[idx] * z_i[, j]
        } else if (structure == "univariate") {
          as.numeric(dTau[[j]])
        } else {
          as.numeric(dTau[[j]][idx, idx])
        }
        trace_term <- inv_cov * D_ij
        quad_term <- as.numeric(crossprod(u, D_ij * u))
        grad_tau[j] <- grad_tau[j] + (trace_term - quad_term)

        if (estimation_method == "REML") {
          XtVinvDjVinvX[[j]] <- XtVinvDjVinvX[[j]] + crossprod(VX, D_ij * VX)
        }
      }
    } else {
      chol_info <- safe_chol_factor(as.matrix(cov))
      if (!isTRUE(chol_info$ok)) return(rep(0, q_f + p_tau))
      R <- chol_info$R

      y <- forwardsolve(t(R), r)
      u <- backsolve(R, y)
      grad_mu <- grad_mu - 2 * crossprod(X_design[[i]], u)

      if (estimation_method == "REML") {
        A <- forwardsolve(t(R), X_design[[i]])
        XtVinvX <- XtVinvX + crossprod(A)
        VX <- backsolve(R, A)
      }

      Vinv <- chol2inv(R)
      for (j in seq_len(p_tau)) {
        D_ij <- if(use_scale_model) {
          diag(tau_i[idx] * z_i[, j], nrow = length(idx))
        } else {
          dTau[[j]][idx, idx, drop = FALSE]
        }
        trace_term <- sum(Vinv * D_ij)
        quad_term <- as.numeric(crossprod(u, D_ij %*% u))
        grad_tau[j] <- grad_tau[j] + (trace_term - quad_term)

        if (estimation_method == "REML") {
          XtVinvDjVinvX[[j]] <- XtVinvDjVinvX[[j]] + crossprod(VX, D_ij %*% VX)
        }
      }
    }
  }

  if (estimation_method == "REML") {
    chol_info <- safe_chol_factor(XtVinvX)
    if (!isTRUE(chol_info$ok)) return(rep(0, q_f + p_tau))
    inv_XtVinvX <- chol2inv(chol_info$R)
    for (j in seq_len(p_tau)) {
      grad_tau[j] <- grad_tau[j] - sum(inv_XtVinvX * XtVinvDjVinvX[[j]])
    }
  }

  c(as.numeric(grad_mu), as.numeric(grad_tau))
}

loglikef_mixed_V <- function(params, X, Zbig, effect_size, Ss, nStudy,
                             X_design, q_f, q_r, yID,
                             estimation_method = "MLE") {

  mu <- params[1:q_f]
  tau <- params[(q_f + 1):(q_f + q_r)]  # scalars

  val <- 0
  XtVinvX <- matrix(0, q_f, q_f)

  for (i in 1:nStudy) {
    # Build V = S + sum_j tau_j * (Z Z')
    V <- Ss[[i]]
    for (j in 1:q_r) {
      Zij <- Zbig[[i]][[j]]
      V <- V + tau[j] * (Zij %*% Matrix::t(Zij))
    }

    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))
    chol_info <- safe_chol_factor(as.matrix(V))
    if (!isTRUE(chol_info$ok)) {
      return(.Machine$double.xmax / 1000)
    }
    R <- chol_info$R

    logdet <- 2 * sum(log(diag(R)))
    y <- forwardsolve(t(R), r)
    quad <- sum(y * y)
    val <- val + (logdet + quad)

    if (estimation_method == "REML") {
      # Use the actual fixed-effect design for all study sizes.
      A <- forwardsolve(t(R), X_design[[i]])
      XtVinvX <- XtVinvX + crossprod(A)
    }
  }

  if (estimation_method == "REML") {
    val <- val + safe_logdet_chol_quiet(XtVinvX)
  }

  as.numeric(val)
}

grad_loglikef_mixed_V <- function(params, X, Zbig, effect_size, Ss, nStudy,
                                  X_design, q_f, q_r, yID,
                                  estimation_method = "MLE") {

  mu <- params[1:q_f]
  tau <- params[(q_f + 1):(q_f + q_r)]  # scalars

  g_mu <- rep(0, q_f)
  g_tau <- rep(0, q_r)

  XtVinvX <- matrix(0, q_f, q_f)
  XtVinvDjVinvX <- vector("list", q_r)
  for (j in 1:q_r) XtVinvDjVinvX[[j]] <- matrix(0, q_f, q_f)

  for (i in 1:nStudy) {
    # Build V
    V <- Ss[[i]]
    ZZt_list <- vector("list", q_r)
    for (j in 1:q_r) {
      Zij <- Zbig[[i]][[j]]
      ZZt_list[[j]] <- Zij %*% Matrix::t(Zij)  # can cache per i,j if memory allows
      V <- V + tau[j] * ZZt_list[[j]]
    }

    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    chol_info <- safe_chol_factor(as.matrix(V))
    if (!isTRUE(chol_info$ok)) {
      return(rep(0, q_f + q_r))
    }
    R <- chol_info$R

    # u = V^{-1} r via solves
    y <- forwardsolve(t(R), r)
    u <- backsolve(R, y)

    # mu gradient: -2 X' V^{-1} r
    g_mu <- g_mu - 2 * crossprod(X_design[[i]], u)

    # For REML need V^{-1}X
    if (estimation_method == "REML") {
      A <- forwardsolve(t(R), X_design[[i]])  # R^{-T}X
      XtVinvX <- XtVinvX + crossprod(A)
      VinvX <- backsolve(R, A)                # V^{-1}X
    }

    for (j in 1:q_r) {
      Zij <- Zbig[[i]][[j]]

      # W = V^{-1} Z  (solves with multiple RHS, usually cheap because #cols(Z) is small)
      A_z <- forwardsolve(t(R), as.matrix(Zij))
      W   <- backsolve(R, A_z)

      # trace(V^{-1} Z Z') = trace(Z' V^{-1} Z) = sum(Z * W)
      trace_term <- sum(as.matrix(Zij) * W)

      # u' Z Z' u = || Z' u ||^2
      ztu <- crossprod(as.matrix(Zij), u)
      quad_term <- sum(ztu * ztu)

      # matches your objective scaling (no 0.5)
      g_tau[j] <- g_tau[j] + (trace_term - quad_term)

      if (estimation_method == "REML") {
        ZtVinvX <- crossprod(as.matrix(Zij), VinvX)
        XtVinvDjVinvX[[j]] <- XtVinvDjVinvX[[j]] + crossprod(ZtVinvX)
      }
    }
  }

  if (estimation_method == "REML") {
    chol_info <- safe_chol_factor(XtVinvX)
    if (!isTRUE(chol_info$ok)) {
      return(rep(0, q_f + q_r))
    }
    inv_XtVinvX <- chol2inv(chol_info$R)
    for (j in 1:q_r) {
      correction <- sum(inv_XtVinvX * XtVinvDjVinvX[[j]])
      g_tau[j] <- g_tau[j] - correction
    }
  }

  c(as.numeric(g_mu), as.numeric(g_tau))
}
loglikef_mixed <- function(params, X, Z, effect_size, Ss, nStudy,
                             StudyID, X_design, q_f, q_r, yID,
                             estimation_method = 'MLE',
                             structure, D_blocks = NULL,
                             scale_design_study = NULL) {

  mu <- params[1:q_f]
  use_scale_model <- identical(structure, "multilevel") && !is.null(scale_design_study)
  if(use_scale_model) {
    gamma_vec <- params[(q_f + 1):length(params)]
    component_dims <- vapply(scale_design_study, ncol, integer(1L))
    gamma_split <- split(
      gamma_vec,
      rep(seq_len(q_r), times = component_dims)
    )
    tau_by_study <- matrix(NA_real_, nrow = nStudy, ncol = q_r)
    for(j in seq_len(q_r)) {
      tau_by_study[, j] <- as.numeric(exp(scale_design_study[[j]] %*% gamma_split[[j]]))
    }
  } else {
    Tau_params <- params[(q_f+1):(q_f + q_r)]
  }
  initial_value <- 0
  initial_matrix <- matrix(0, q_f, q_f)
  # effect_size <- split(effect_name, StudyID)

  if (is.null(Z) && is.null(D_blocks)) {
    # to come...
  } else if (is.null(D_blocks)) {
    D_blocks <- precompute_D_blocks(Z)
  }

  for(i in seq_len(nStudy)) {
    cov <- Ss[[i]]
    D_i <- D_blocks[[i]]
    for (j in seq_len(q_r)) {
      tau_ij <- if(use_scale_model) tau_by_study[i, j] else Tau_params[j]
      cov <- cov + tau_ij * D_i[[j]]
    }
    es_mean <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    # Cholesky once
    chol_info <- safe_chol_factor(cov)
    if (!isTRUE(chol_info$ok)) {
      return(.Machine$double.xmax / 1000)
    }
    R <- chol_info$R

    # logdet from chol
    logdet <- 2 * sum(log(diag(R)))

    # quadratic form via triangular solve
    y <- forwardsolve(t(R), es_mean)
    quad <- sum(y * y)

    initial_value <- initial_value + (logdet + quad)

    if(estimation_method == 'REML') {
      # The REML information is X' V^-1 X, including one-row studies.
      A <- forwardsolve(t(R), X_design[[i]])
      initial_matrix <- initial_matrix + crossprod(A)
    }
  }
  if (estimation_method == "REML") {
    logdet_reml <- safe_logdet_chol_quiet(initial_matrix)
    initial_value_reml <- initial_value + logdet_reml
  }

  if(estimation_method == 'MLE') {
    as.numeric(initial_value)
  } else {
    as.numeric(initial_value_reml)
  }

}
grad_loglikef_mixed <- function(params, X, Z, effect_size, Ss, nStudy,
                                StudyID, X_design, q_f, q_r, yID,
                                estimation_method = 'MLE', structure, D_blocks = NULL,
                                scale_design_study = NULL) {

  mu <- params[1:q_f]
  use_scale_model <- identical(structure, "multilevel") && !is.null(scale_design_study)
  if(use_scale_model) {
    gamma_vec <- params[(q_f + 1):length(params)]
    component_dims <- vapply(scale_design_study, ncol, integer(1L))
    gamma_split <- split(
      gamma_vec,
      rep(seq_len(q_r), times = component_dims)
    )
    tau_by_study <- matrix(NA_real_, nrow = nStudy, ncol = q_r)
    for(j in seq_len(q_r)) {
      tau_by_study[, j] <- as.numeric(exp(scale_design_study[[j]] %*% gamma_split[[j]]))
    }
    n_tau_par <- sum(component_dims)
  } else {
    Tau_params <- params[(q_f + 1):(q_f + q_r)]
    n_tau_par <- q_r
  }

  grad_mu  <- rep(0, q_f)
  grad_Tau <- rep(0, n_tau_par)

  # effect_size <- split(effect_name, StudyID)

  if (is.null(Z) && is.null(D_blocks)) {
    stop("Gradient with null Z not yet implemented.")
  }

  if (is.null(D_blocks)) {
    D_blocks <- precompute_D_blocks(Z)
  }

  ## REML accumulators (match loglike approach: XtVinvX = sum (R^{-T}X)'(R^{-T}X)
  if (estimation_method == "REML") {
    XtVinvX <- matrix(0, q_f, q_f)
    XtVinvDjVinvX <- vector("list", n_tau_par)
    for (j in seq_len(n_tau_par)) XtVinvDjVinvX[[j]] <- matrix(0, q_f, q_f)
  }

  for (i in seq_len(nStudy)) {
    D_i <- D_blocks[[i]]
    V <- Ss[[i]]
    for (j in seq_len(q_r)) {
      tau_ij <- if(use_scale_model) tau_by_study[i, j] else Tau_params[j]
      V <- V + tau_ij * D_i[[j]]
    }
    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    ## Cholesky once (same as loglikef_mixed)
    chol_info <- safe_chol_factor(V)
    if (!isTRUE(chol_info$ok)) {
      return(rep(0, q_f + n_tau_par))
    }
    Rchol <- chol_info$R

    ## y = R^{-T} r ;  u = V^{-1} r = R^{-1} y
    y <- forwardsolve(t(Rchol), r)
    u <- backsolve(Rchol, y)

    ## grad wrt mu: d/dmu sum(r'V^{-1}r) = -2 X' V^{-1} r
    grad_mu <- grad_mu - 2 * crossprod(X_design[[i]], u)

    ## For REML: accumulate XtVinvX as crossprod(R^{-T}X)
    if (estimation_method == "REML") {
      A <- forwardsolve(t(Rchol), X_design[[i]])  # R^{-T} X
      XtVinvX <- XtVinvX + crossprod(A)
      VX <- backsolve(Rchol, A)  # V^{-1} X
    }

    ## Reuse V^{-1} across all tau components in this study.
    Vinv <- chol2inv(Rchol)

    ## grad wrt Tau components
    for (j in seq_len(q_r)) {
      D_base <- D_i[[j]]
      if(use_scale_model) {
        comp_offset <- if(j == 1L) 0L else sum(component_dims[seq_len(j - 1L)])
        z_j <- scale_design_study[[j]]
        for(k in seq_len(component_dims[j])) {
          par_idx <- comp_offset + k
          D_ij <- tau_by_study[i, j] * z_j[i, k] * D_base
          trace_term <- sum(Vinv * D_ij)
          quad_term <- as.numeric(crossprod(u, D_ij %*% u))
          grad_Tau[par_idx] <- grad_Tau[par_idx] + (trace_term - quad_term)
          if (estimation_method == "REML") {
            XtVinvDjVinvX[[par_idx]] <- XtVinvDjVinvX[[par_idx]] + crossprod(VX, D_ij %*% VX)
          }
        }
      } else {
        D_ij <- D_base
        trace_term <- sum(Vinv * D_ij)
        quad_term <- as.numeric(crossprod(u, D_ij %*% u))
        grad_Tau[j] <- grad_Tau[j] + (trace_term - quad_term)
        if (estimation_method == "REML") {
          XtVinvDjVinvX[[j]] <- XtVinvDjVinvX[[j]] + crossprod(VX, D_ij %*% VX)
        }
      }
    }
  }

  ## REML correction: + log|XtVinvX| contributes trace((XtVinvX)^{-1} d(XtVinvX))
  ## where d(XtVinvX) = - X' V^{-1} D V^{-1} X, so subtract that term here.
  if (estimation_method == "REML") {
    chol_info <- safe_chol_factor(XtVinvX)
    if (!isTRUE(chol_info$ok)) {
      return(rep(0, q_f + n_tau_par))
    }
    inv_XtVinvX <- chol2inv(chol_info$R)
    for (j in seq_len(n_tau_par)) {
      correction <- sum(inv_XtVinvX * XtVinvDjVinvX[[j]])
      ## IMPORTANT: matches your objective scaling (no 0.5)
      grad_Tau[j] <- grad_Tau[j] - correction
    }
  }

  c(as.numeric(grad_mu), as.numeric(grad_Tau))
}

return_estimates <- function(q_f = NULL, q_r = NULL,
                             estimated_pars, hessian, structure,
                             lasso = FALSE,
                             q_scale = 0L,
                             scale_model = FALSE,
                             scale_design = NULL,
                             component_names = NULL) {

  if(scale_model && identical(structure, "univariate")) {
    gamma_estimates <- estimated_pars[(q_f + 1):length(estimated_pars)]
    Tau_by_study <- NULL
    Tau_estimates <- as.numeric(exp(as.matrix(scale_design) %*% gamma_estimates))
  } else if(scale_model && identical(structure, "multilevel")) {
    component_dims <- vapply(scale_design, ncol, integer(1L))
    gamma_vec <- estimated_pars[(q_f + 1):length(estimated_pars)]
    component_labels <- component_names
    if(is.null(component_labels) || length(component_labels) != q_r) {
      component_labels <- paste0("component_", seq_len(q_r))
    }
    gamma_split <- split(
      gamma_vec,
      rep(seq_len(q_r), times = component_dims)
    )
    gamma_estimates <- setNames(vector("list", q_r), component_labels)
    Tau_by_study <- matrix(NA_real_, nrow = nrow(scale_design[[1]]), ncol = q_r)
    for(j in seq_len(q_r)) {
      names(gamma_split[[j]]) <- colnames(scale_design[[j]])
      gamma_estimates[[j]] <- gamma_split[[j]]
      Tau_by_study[, j] <- as.numeric(exp(scale_design[[j]] %*% gamma_split[[j]]))
    }
    colnames(Tau_by_study) <- component_labels
    Tau_estimates <- diag(apply(Tau_by_study, 2, stats::median), q_r)
    colnames(Tau_estimates) <- rownames(Tau_estimates) <- colnames(Tau_by_study)
  } else {
    gamma_estimates <- NULL
    Tau_by_study <- NULL
    Tau_estimates <- correlation_export(estimated_pars = estimated_pars,
                                        q_f = q_f,
                                        q_r = q_r,
                                        structure = structure)
  }
  mu_estimates <- estimated_pars[seq_len(q_f)]

  if(!lasso) {
    hess_info <- invert_hessian_robust(hessian, scale = 2)
    if (!isTRUE(hess_info[['ok']])) {
      warning("Hessian inversion failed: ", hess_info[['message']])
    } else if (!is.null(hess_info[['message']])) {
      warning("Hessian inversion fallback: ", hess_info[['message']])
    }
    hessian_estimates <- hess_info[['se']]
    hessian_total <- if(scale_model && identical(structure, "multilevel")) {
      q_f + q_scale
    } else if(scale_model) {
      q_f + q_scale
    } else {
      q_f + q_r
    }
    if(is.null(hessian_estimates) || length(hessian_estimates) < hessian_total) {
      hessian_est_beta <- rep(NA_real_, q_f)
      hessian_est_tau <- rep(NA_real_, if(scale_model) q_scale else q_r)
    } else {
      hessian_est_beta <- hessian_estimates[seq_len(q_f)]
      hessian_est_tau <- hessian_estimates[((q_f + 1): hessian_total)]
    }
  } else {
    hess_info <- list(
      vcov = NULL,
      se = NULL,
      ok = FALSE,
      method = "none",
      message = "hessian not computed for lasso fit"
    )
    hessian_est_beta <- NULL
    hessian_est_tau <- NULL
  }

  list(mu = mu_estimates,
       Tau = Tau_estimates,
       Tau_by_study = Tau_by_study,
       gamma = gamma_estimates,
       hessian_beta = hessian_est_beta,
       hessian_tau = hessian_est_tau,
       hessian_gamma = if(scale_model) hessian_est_tau else NULL,
       hessian_info = hess_info)
}

design_matrix <- function(data, effectID, studyID, intercept,
                          formula = NULL,
                          unlist = FALSE,
                          multivariate_covs = NULL) {

  study_rows <- split(seq_len(nrow(data)), data[[studyID]], drop = TRUE)

  full_spec <- attr(multivariate_covs, "mars_fixed_design", exact = TRUE)
  if(!is.null(full_spec)) {
    dm <- rs_design_matrix(full_spec, data)
  } else if(is.null(formula)) {
    if(intercept) {
      dm <- model.matrix(~ factor(data[[effectID]]))
    } else {
      dm <- model.matrix(~ factor(data[[effectID]]) - 1)
    }
  } else {
    spec <- attr(formula, "mars_resample_design", exact = TRUE)
    dm <- if(is.null(spec)) model.matrix(formula, data = data) else rs_design_matrix(spec, data)
    if(!is.null(spec) && (any(!is.finite(dm)) || qr(dm)$rank < ncol(dm)))
      stop("Original fixed-effect contrasts are not estimable in this resample.")
  }

  if(!is.null(multivariate_covs) && is.null(full_spec)) {
    spec <- attr(multivariate_covs, "mars_resample_design", exact = TRUE)
    dm2 <- if(is.null(spec)) model.matrix(as.formula(paste0('~', multivariate_covs, '-1')[2]), data = data) else
      rs_design_matrix(spec, data)
    dm <- cbind(dm, dm2)
  }

  fixed_names <- colnames(dm)

  dm_list <- lapply(study_rows, function(ii) dm[ii, , drop = FALSE])


  if(unlist) {
    # dm
    dm_df <- do.call('rbind', dm_list)
    names(dm_df) <- fixed_names
  } else {
    dm_df <- dm_list
    for(ii in seq_along(dm_df)) {
      names(dm_df[[ii]]) <- fixed_names
    }
  }

  dm_df
}

var_cov_fe <- function(q, nStudy, Ss, Tau, yID, X) {

  cov_matrix <- matrix(0, q, q)

  for(i in 1:nStudy){
    cov <- mars_sampling_block(Ss[[i]], yID[[i]]) + Tau[yID[[i]], yID[[i]] ]
    if(length(yID[[i]]) == 1){
      cov <- as.numeric(cov)
      cov_matrix <- cov_matrix + t(X[[i]]) %*% X[[i]] / cov
    }else{
      cov_matrix <- cov_matrix + t(X[[i]]) %*% chol2inv(chol(cov)) %*% X[[i]]
    }
  }
  mu.cov <- chol2inv(chol(cov_matrix))

  list(
    var_cov = mu.cov,
    SE = sqrt(diag(mu.cov))
  )

}

params_helper <- function(q_f = NULL,
                          q_r = NULL,
                          structure = 'UN',
                          q_scale = 0L,
                          scale_model = FALSE,
                          q_f_start = 0,
                          q_r_start = 1) {

  if(scale_model && identical(structure, "univariate")) {
    params <- c(rep(q_f_start, q_f), rep(0, q_scale))
    lower <- rep(-Inf, q_f + q_scale)
    upper <- rep(Inf, q_f + q_scale)
    return(list(
      params = params,
      lower = lower,
      upper = upper
    ))
  }
  if(scale_model && identical(structure, "multilevel")) {
    params <- c(rep(q_f_start, q_f), rep(0, q_scale))
    lower <- rep(-Inf, q_f + q_scale)
    upper <- rep(Inf, q_f + q_scale)
    return(list(
      params = params,
      lower = lower,
      upper = upper
    ))
  }

  switch(structure,
         UN = unstructured_param(q_f, q_r),
         DIAG1 = diag1_param(q_f, q_r),
         DIAG2 = diag2_param(q_f, q_r),
         CS = cs_param(q_f, q_r),
         HCS = hcs_param(q_f, q_r),
         AR1 = ar1_param(q_f, q_r),
         multilevel = multilevel_param(q_f, q_r, q_f_start = q_f_start, q_r_start = q_r_start),
         univariate = multilevel_param(q_f, q_r, q_f_start = q_f_start, q_r_start = q_r_start)
  )
}

unstructured_param <- function(q_f, q_r) {
  params <- rep(0, q_f + q_r*(q_r + 1)/2)
  lower <- rep(-Inf, q_f + q_r*(q_r + 1)/2)
  upper <- rep(Inf, q_f + q_r*(q_r + 1)/2)

  params[q_f + cumsum(1:q_r)] <- 1
  lower[q_f + cumsum(1:q_r)] <- 10^(-6)

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

# Unique variance across random dimensions
diag1_param <- function(q_f, q_r) {
  params <-  rep(0, q_f + q_r)
  lower <- rep(-Inf, q_f + q_r)
  upper <- rep(Inf, q_f + q_r)
  params[q_f + 1:q_r] <- 1
  lower[q_f + 1:q_r] <- 10^(-6)

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

# Pooled variance
diag2_param <- function(q_f, q_r) {
  params <-  rep(0, q_f + 1)
  lower <- rep(-Inf, q_f + 1)
  upper <- rep(Inf, q_f + 1)
  params[q_f + 1] <- 1
  lower[q_f + 1] <- 10^(-6)

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

cs_param <- function(q_f, q_r) {
  params <- rep(0, q_f + 2)
  lower <- rep(-Inf, q_f + 2)
  upper <- rep(Inf, q_f + 2)
  upper[q_f + 2] <- 1
  params[q_f + 1:2] <- 1
  lower[q_f + 1] <- 10^(-6)
  lower[q_f + 2] <- -1


  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

hcs_param <- function(q_f, q_r) {
  params <- rep(0, q_f + q_r + 1)
  lower <- rep(-Inf, q_f + q_r + 1)
  upper <- rep(Inf, q_f + q_r + 1)
  upper[q_f + q_r + 1] <- 1
  params[-1:-q_f] <- 1
  lower[(q_f+1):(q_f + q_r)] <- 10^(-6)
  lower[q_f + q_r + 1] <- -1

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

ar1_param <- function(q_f, q_r) {
  params <- rep(0, q_f + 2)
  lower <- rep(-Inf, q_f + 2)
  upper <- rep(Inf, q_f + 2)
  upper[q_f + 2] <- 1
  params[-1:-q_f] <- 1
  lower[q_f + 1 ] <- 10^(-6)
  lower[q_f + 2] <- -1

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}

multilevel_param <- function(q_f, q_r, q_f_start, q_r_start) {

  if(length(q_f_start) > 1) {
    stopifnot("q_f must equal q_f_start" = q_f == length(q_f_start))
    params <- q_f_start
  } else {
    params <- rep(q_f_start, q_f + q_r)
  }
  lower <- rep(-Inf, q_f + q_r)
  upper <- rep(Inf, q_f + q_r)
  params[(q_f + 1):(q_f + q_r)] <- q_r_start
  lower[(q_f + 1):(q_f + q_r)] <- 10^(-6)

  list(
    params = params,
    lower = lower,
    upper = upper
  )
}


fit_statistics <- function(loglik, estimation_method,
                           design_matrix, q, num_params) {

  if(estimation_method == 'REML') {
    part1 <-  -0.5 * (nrow(design_matrix) - ncol(design_matrix)) * log(2 * base::pi) + 0.5 * log(det(t(design_matrix) %*% design_matrix))
    part2 <-  .5 * loglik
    logLik <- part1 - part2
    Dev <- -2 * logLik
    AIC <- -2 * logLik + 2 *  num_params
    BIC <- -2 * logLik + num_params * log(nrow(design_matrix) - ncol(design_matrix))
    k <- ncol(design_matrix) + q + 2
    AICc <- AIC + (2 * k * (k + 1)) / (nrow(design_matrix) - k - 1)
    reml.fit <- as.data.frame(cbind(logLik, Dev, AIC, BIC, AICc))
    names(reml.fit) <- c("logLik", "Dev", "AIC", "BIC", "AICc")

    reml.fit
  } else {
    part1 <-  -0.5 * nrow(design_matrix)  * log(2 * base::pi)
    part2 <-   .5 * loglik
    logLik <- part1 - part2
    Dev <- -2 * logLik +  2 * (ncol(design_matrix) + q)
    AIC <- -2 * logLik + 2*   num_params
    BIC <- -2 * logLik + num_params  * log(nrow(design_matrix))
    k <- ncol(design_matrix) + q + 2
    AICc <- AIC + (2 * k * (k + 1)) / (nrow(design_matrix) - k - 1)
    mle.fit <- as.data.frame(cbind(logLik, Dev, AIC, BIC, AICc))
    names(mle.fit) <- c("logLik", "Dev", "AIC", "BIC", "AICc")

    mle.fit
  }

}

mars_output <- function(est_values, Ss, nStudy, yID, Z_list, structure,
                        invS, invPsi, X_design, data, effect_name,
                        X_full, X_full_int,
                        optim_values, estimation_method, q,
                        robustID, robust_args = list(), intercept, lasso = FALSE,
                        scale_formula = NULL, scale_design = NULL,
                        D_blocks = NULL, studyID = NULL,
                        effectID = NULL, variance = NULL,
                        sample_size_name = NULL) {
  use_mixed_scale_model <- identical(structure, "multilevel") &&
    !is.null(scale_formula) &&
    !is.null(est_values[['Tau_by_study']]) &&
    !is.null(D_blocks)

  Psi_blocks <- NULL
  if(use_mixed_scale_model) {
    Psi_blocks <- lapply(seq_len(nStudy), function(i) {
      cov_i <- Ss[[i]]
      for(j in seq_len(ncol(est_values[['Tau_by_study']]))) {
        cov_i <- cov_i + est_values[['Tau_by_study']][i, j] * D_blocks[[i]][[j]]
      }
      cov_i
    })
    invPsi <- chol2inv(chol(Matrix::bdiag(Psi_blocks)))
  } else {
    invPsi <- inverse_psi(varcov = Ss, Tau_est = est_values[['Tau']],
                          num_studies = nStudy,
                          yID = yID,
                          Z_list = Z_list,
                          structure = structure,
                    scale_model = !is.null(scale_formula))
  }

  relative_weights <- diag(invPsi) / sum(diag(invPsi))

  # beta_r <- est_values[['mu_estimates']]
  # varcov_beta <- est_values[['hessian_beta']]
  varcov_tau <- est_values[['hessian_tau']]

  beta_r <- b_mix(X = do.call("rbind", X_design), invPsi = invPsi,
                  Y = data[[effect_name]])
  varcov_beta <- covb_mix(do.call("rbind", X_design), invPsi)

  beta_r_int <- b_mix(X = X_full_int, invPsi = invPsi,
                      Y = data[[effect_name]])
  varcov_beta_int <- covb_mix(X_full_int, invPsi)

  QM <- QM(mu_est = beta_r_int,
           mu_cov = varcov_beta_int)

  F_test <- f_test(QMmix = QM,
                   QEmix = QE_mix(X = X_full_int,
                                  bmix = beta_r_int,
                                  Y = data[[effect_name]],
                                  invPsi = invPsi),
                   num_obs = nrow(data))

  if(!lasso) {
    # Typical sampling variance uses residual mean-model degrees of freedom.
    # Keep the total parameter count q for fitting and information criteria.
    I2_within <- I2_within(X = X_full_int, invS = invS,
                           Tau_est = est_values[['Tau']],
                           q = ncol(X_full_int))
    I2_jackson <- I2_jackson(X = do.call("rbind", X_design), invS = invS,
                             mu_cov = varcov_beta)
    I2_between <- I2_between(X = X_full_int, invS = invS,
                             Tau_est = est_values[['Tau']],
                             q = q)
  }


  fit_stats <- fit_statistics(loglik = optim_values[['value']], estimation_method = estimation_method,
                              design_matrix = X_full, q = q,
                              num_params = length(optim_values[['par']]))

  fitted_values <- predicted_values(beta_r, do.call("rbind", X_design))
  residuals <- residual_values(fitted_values, data[[effect_name]])
  if(!is.null(robustID)) {
    Psi <- if(use_mixed_scale_model) {
      Matrix::bdiag(Psi_blocks)
    } else {
      inverse_psi(varcov = Ss, Tau_est = est_values[['Tau']],
                  num_studies = nStudy,
                  yID = yID,
                  Z_list = Z_list,
                  structure = structure,
                  inverse = FALSE,
                    scale_model = !is.null(scale_formula))
    }

    robust <- robust_se(data = data,
                        clusterID = robustID,
                        Psi = Psi,
                        X = do.call("rbind", X_design),
                        cov_b = varcov_beta,
                        residuals = residuals,
                        robust_args = robust_args)
  } else {
    robust <- NULL
  }

  scale_coefficients <- NULL
  varcov_scale <- NULL
  if(!is.null(scale_formula) && !is.null(est_values[['gamma']])) {
    if(identical(structure, "multilevel") && is.list(est_values[['gamma']])) {
      scale_coefficients <- do.call(
        rbind,
        lapply(names(est_values[['gamma']]), function(comp) {
          gamma_comp <- est_values[['gamma']][[comp]]
          data.frame(
            attribute = names(gamma_comp),
            component = comp,
            estimate = as.numeric(gamma_comp),
            stringsAsFactors = FALSE
          )
        })
      )
    } else {
      scale_names <- colnames(do.call("rbind", scale_design))
      scale_coefficients <- data.frame(
        attribute = scale_names,
        estimate = as.numeric(est_values[['gamma']]),
        stringsAsFactors = FALSE
      )
    }
    if(!is.null(est_values[['hessian_info']][['vcov']])) {
      idx <- (ncol(do.call("rbind", X_design)) + 1):(ncol(do.call("rbind", X_design)) + length(est_values[['gamma']]))
      varcov_scale <- est_values[['hessian_info']][['vcov']][idx, idx, drop = FALSE]
    }
  }

  list(
    data = data,
    est_values = est_values,
    optim_values = optim_values,
    invPsi = invPsi,
    relative_weights = relative_weights,
    beta_r = beta_r,
    varcov_beta = varcov_beta,
    varcov_tau = varcov_tau,
    beta_r_int = beta_r_int,
    varcov_beta_int = varcov_beta_int,
    QM = QM,
    F_test = F_test,
    I2_within = I2_within,
    I2_jackson = I2_jackson,
    I2_between = I2_between,
    fit_stats = fit_stats,
    fitted_values = fitted_values,
    residuals = residuals,
    scale_coefficients = scale_coefficients,
    varcov_scale = varcov_scale,
    scale_formula = scale_formula,
    effect_size = data[[effect_name]],
    effect_size_name = effect_name,
    study_id = studyID,
    effect_id = effectID,
    variance = variance,
    variance_name = variance,
    sample_size_name = sample_size_name,
    #Psi = Psi,
    robust = robust,
    estimation_method = estimation_method,
    #estimator = 'LASSO',
    structure = structure,
    hessian_info = est_values[['hessian_info']],
    design_matrix =
      if(intercept) {
        X_full_int
      } else {
        do.call("rbind", X_design)
      }
  )
}

standardize_attributes <- function(x, center = TRUE, scale = TRUE) {
  scale(x, center = center, scale = scale)
}
#' @importFrom stats sd
#' @param x Numeric vector to summarize for standardization.
#' @param na.rm Logical; if `TRUE`, remove missing values before computing summary terms.
#' @noRd
compute_standardized_terms <- function(x, na.rm = TRUE) {
  list(mean = mean(x, na.rm = TRUE),
       sd = sd(x, na.rm = TRUE))
}

standardize_attributes_direct <- function(x, mean, sd) {
  (x - mean) / sd
}

unstandardize_coefficients <- function(coef, sdx, sdy = 1) {
  coef * (sdy / sdx)
}
