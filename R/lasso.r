loglikef_lasso <- function(params, effect_name, q_f, q_r,
                     yID, Ss, nStudy, StudyID,
                     X_design,
                     estimation_method = 'MLE',
                     structure = "UN",
                     lambda = 0) {  # <- Add lasso penalty parameter

  if(structure == 'univariate') {
    Tau <- params[(q_f+1):(q_f + q_r)]
    mu <- params[1:q_f]
  } else {
    Tau <- correlation_structures(params, q_r = q_r, q_f = q_f, structure = structure)
    mu <- params[1:q_f]
  }
  initial_matrix <- matrix(0, q_f, q_f)

  initial_value <- 0
  effect_size <- split(effect_name, StudyID)
  for(i in 1:nStudy) {
    if(structure == 'univariate') {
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

  # Apply L1 penalty to fixed effects mu
  l1_penalty <- lambda * sum(abs(mu))

  if(estimation_method == 'MLE') {
    return(as.numeric(initial_value + l1_penalty))
  } else {
    initial_value_reml <- initial_value + safe_logdet_chol_quiet(initial_matrix)
    return(as.numeric(initial_value_reml + l1_penalty))
  }
}
# Need to figure out how to handle if studies drop for validation fit.
loglikef_lasso_mixed <- function(params, X, Z, effect_size, Ss, nStudy,
                                 StudyID, X_design, q_f, q_r, yID,
                                 estimation_method = "MLE",
                                 structure, lambda = 0, D_blocks = NULL) {

  mu <- params[1:q_f]
  Tau_params <- params[(q_f + 1):(q_f + q_r)]

  initial_value  <- 0
  initial_matrix <- matrix(0, q_f, q_f)

  if (is.null(Z) && is.null(D_blocks)) {
    stop("loglikef_lasso_mixed: Z is NULL not yet implemented.")
  }

  ## Build Tau_list exactly like loglikef_mixed()
  if (is.null(D_blocks)) {
    D_blocks <- precompute_D_blocks(Z)
  }
  Tau_list <- lapply(seq_along(D_blocks), function(i)
    sum_list(lapply(seq_along(Tau_params), function(j)
      Tau_params[[j]] * D_blocks[[i]][[j]]
    ))
  )

  for (i in 1:nStudy) {
    V <- Ss[[i]] + Tau_list[[i]]
    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    ## Cholesky once
    R <- chol(V)

    ## log|V|
    logdet <- 2 * sum(log(diag(R)))

    ## quad = r' V^{-1} r via triangular solves
    y <- forwardsolve(t(R), r)  # y = R^{-T} r
    quad <- sum(y * y)

    initial_value <- initial_value + (logdet + quad)

    if (estimation_method == "REML") {
      ## XtVinvX = sum (R^{-T} X)'(R^{-T} X)
      if (length(yID[[i]]) == 1) {
        cov_s <- as.numeric(V)
        initial_matrix <- initial_matrix + as.numeric(tcrossprod(X[[i]])) / cov_s
      } else {
        A <- forwardsolve(t(R), X_design[[i]])
        initial_matrix <- initial_matrix + crossprod(A)
      }
    }
  }

  if (estimation_method == "REML") {
    logdet_reml <- safe_logdet_chol_quiet(initial_matrix)
    initial_value <- initial_value + logdet_reml
  }

  ## L1 penalty on fixed effects
  l1_penalty <- lambda * sum(abs(mu))

  as.numeric(initial_value + l1_penalty)
}


grad_loglikef_lasso_mixed <- function(params, X, Z, effect_size, Ss, nStudy,
                                      StudyID, X_design, q_f, q_r, yID,
                                      estimation_method = "MLE",
                                      structure, lambda = 0, D_blocks = NULL) {

  mu <- params[1:q_f]
  Tau_params <- params[(q_f + 1):(q_f + q_r)]

  grad_mu  <- rep(0, q_f)
  grad_Tau <- rep(0, q_r)

  if (is.null(Z) && is.null(D_blocks)) {
    stop("grad_loglikef_lasso_mixed: Z is NULL not yet implemented.")
  }

  ## Build Tau_list exactly like grad_loglikef_mixed()
  if (is.null(D_blocks)) {
    D_blocks <- precompute_D_blocks(Z)
  }
  Tau_list <- lapply(seq_along(D_blocks), function(i)
    sum_list(lapply(seq_along(Tau_params), function(j)
      Tau_params[[j]] * D_blocks[[i]][[j]]
    ))
  )

  ## REML accumulators
  XtVinvX <- matrix(0, q_f, q_f)
  XtVinvDjVinvX <- vector("list", q_r)
  for (j in 1:q_r) XtVinvDjVinvX[[j]] <- matrix(0, q_f, q_f)

  for (i in 1:nStudy) {
    V <- Ss[[i]] + Tau_list[[i]]
    r <- as.matrix(effect_size[[i]] - X_design[[i]] %*% as.matrix(mu))

    ## Cholesky once
    Rchol <- chol(V)

    ## y = R^{-T} r ; u = V^{-1} r
    y <- forwardsolve(t(Rchol), r)
    u <- backsolve(Rchol, y)

    ## grad wrt mu: -2 X' V^{-1} r
    grad_mu <- grad_mu - 2 * crossprod(X_design[[i]], u)

    if (estimation_method == "REML") {
      A <- forwardsolve(t(Rchol), X_design[[i]])  # R^{-T} X
      XtVinvX <- XtVinvX + crossprod(A)
      VX <- backsolve(Rchol, A) # V^{-1} X
    }

    for (j in 1:q_r) {
      ## dV/dtau_j
      D_ij <- D_blocks[[i]][[j]]

      ## trace(V^{-1} D)
      B <- backsolve(Rchol, forwardsolve(t(Rchol), D_ij))
      trace_term <- sum(diag(B))

      ## u' D u  (since u = V^{-1} r)
      quad_term <- as.numeric(crossprod(u, D_ij %*% u))

      ## Match your objective scaling (no 0.5)
      grad_Tau[j] <- grad_Tau[j] + (trace_term - quad_term)

      if (estimation_method == "REML") {
        XtVinvDjVinvX[[j]] <- XtVinvDjVinvX[[j]] + crossprod(VX, D_ij %*% VX)
      }
    }
  }

  if (estimation_method == "REML") {
    inv_XtVinvX <- chol2inv(chol(XtVinvX))
    for (j in 1:q_r) {
      correction <- sum(inv_XtVinvX * XtVinvDjVinvX[[j]])
      ## Match objective scaling (no 0.5)
      grad_Tau[j] <- grad_Tau[j] - correction
    }
  }

  ## L1 penalty subgradient on mu
  sign_mu <- ifelse(mu > 0, 1, ifelse(mu < 0, -1, 0))
  grad_mu <- grad_mu + lambda * sign_mu

  c(as.numeric(grad_mu), as.numeric(grad_Tau))
}


#' @importFrom future.apply future_lapply
select_lambda_with_tolerance <- function(metric_values, lambda_grid,
                                         tolerance = 0,
                                         maximize = FALSE) {
  if (!is.numeric(tolerance) || length(tolerance) != 1L ||
      is.na(tolerance) || tolerance < 0) {
    stop("`lambda_tolerance` must be a single non-negative numeric value.")
  }

  finite_metric <- is.finite(metric_values)
  if (!any(finite_metric)) {
    return(min(lambda_grid))
  }

  if (maximize) {
    metric_best <- max(metric_values[finite_metric])
    keep_idx <- which(metric_values >= (metric_best - tolerance))
  } else {
    metric_best <- min(metric_values[finite_metric])
    keep_idx <- which(metric_values <= (metric_best + tolerance))
  }

  min(lambda_grid[keep_idx])
}

cv_lasso_meta_parallel <- function(lambda_grid, K, params_init,
                                   data, variance,
                                   effect_name = NULL, q_f, q_r,
                                   yID, Ss, nStudy, StudyID, X_design = NULL,
                                   Z = NULL,
                                   D_blocks = NULL,
                                   estimation_method = 'MLE',
                                   structure = "UN", X_full_int = NULL,
                                   model_formula_chunks,
                                   all_metrics = FALSE,
                                   lambda_tolerance = 0,
                                   seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  # folds ONCE
  folds <- sample(rep(1:K, length.out = nStudy))

  # for multilevel folds: compute ONCE
  fold_id_by_cluster <- NULL
  random_names <- character(0)
  random_components <- NULL
  if (structure == "multilevel") {
    clust <- data[[StudyID]]
    fold_id_by_cluster <- make_cluster_folds(clust, K, seed = seed)
    random_components <- parse_randomeffect(model_formula_chunks[['randomeffect']])
    random_names <- parse_randomname(model_formula_chunks[['randomeffect']])
  }

  effect_name_new <- model_formula_chunks[['outcome']]
  exclude_cols <- c(variance, random_names)
  char_fact_columns <- vapply(
    data,
    function(x) is.factor(x) || is.character(x),
    logical(1L)
  ) | (names(data) %in% exclude_cols)

  prep_fold <- function(train_idx, valid_idx) {
    s_data <- data[train_idx, , drop = FALSE]
    transform_terms <- lapply(s_data[!char_fact_columns], compute_standardized_terms)
    s_data[!char_fact_columns] <- lapply(s_data[!char_fact_columns], standardize_attributes)

    v_data <- data[valid_idx, , drop = FALSE]
    trans_term_names <- names(transform_terms)
    v_data[trans_term_names] <- lapply(trans_term_names, function(nm) {
      tt <- transform_terms[[nm]]
      standardize_attributes_direct(
        x = v_data[[nm]],
        mean = tt[["mean"]],
        sd = tt[["sd"]]
      )
    })

    X_full_int_t <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                  unlist = TRUE, studyID = StudyID)
    X_design_t <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                unlist = FALSE, studyID = StudyID)
    Ss_t <- within_varcov(s_data, effect_name = effect_name_new, study = StudyID,
                          N = NULL, type = structure, variance = variance)

    X_full_int_v <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                  unlist = TRUE, studyID = StudyID)
    X_design_v <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                unlist = FALSE, studyID = StudyID)
    Ss_v <- within_varcov(v_data, effect_name = effect_name_new, study = StudyID,
                          N = NULL, type = structure, variance = variance)

    if (structure != "multilevel") {
      train <- list(
        effect = s_data[[effect_name_new]],
        q_f = q_f, q_r = q_r,
        yID = lapply(Ss_t, function(xx) !is.na(xx)),
        Ss = Ss_t,
        nStudy = length(unique(s_data[[StudyID]])),
        StudyID = s_data[[StudyID]],
        X_design = X_design_t,
        estimation_method = estimation_method,
        structure = structure,
        X_full_int = X_full_int_t
      )

      valid <- list(
        effect = v_data[[effect_name_new]],
        q_f = q_f, q_r = q_r,
        yID = lapply(Ss_v, function(xx) !is.na(xx)),
        Ss = Ss_v,
        nStudy = length(unique(v_data[[StudyID]])),
        StudyID = v_data[[StudyID]],
        X_design = X_design_v,
        estimation_method = estimation_method,
        structure = structure,
        X_full_int = X_full_int_v,
        Z = NULL
      )
    } else {
      X_t <- if (estimation_method == "REML") {
        design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                      unlist = FALSE, studyID = StudyID)
      } else {
        NULL
      }
      X_v <- if (estimation_method == "REML") {
        design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                      unlist = FALSE, studyID = StudyID)
      } else {
        NULL
      }

      Z_t <- Z_matrix_structured_general(random_components, data = s_data)
      Z_v <- Z_matrix_structured_general(random_components, data = v_data)
      D_t <- precompute_D_blocks(Z_t)
      D_v <- precompute_D_blocks(Z_v)

      train <- list(
        effect = split(s_data[[effect_name_new]], s_data[[StudyID]]),
        q_f = q_f, q_r = q_r,
        yID = lapply(Ss_t, seq_length_ncol),
        Ss = Ss_t,
        nStudy = length(unique(s_data[[StudyID]])),
        StudyID = s_data[[StudyID]],
        X_design = X_design_t,
        X = X_t,
        Z = Z_t,
        D_blocks = D_t,
        estimation_method = estimation_method,
        structure = structure,
        X_full_int = X_full_int_t
      )

      valid <- list(
        effect = split(v_data[[effect_name_new]], v_data[[StudyID]]),
        q_f = q_f, q_r = q_r,
        yID = lapply(Ss_v, seq_length_ncol),
        Ss = Ss_v,
        nStudy = length(unique(v_data[[StudyID]])),
        StudyID = v_data[[StudyID]],
        X_design = X_design_v,
        X = X_v,
        Z = Z_v,
        D_blocks = D_v,
        estimation_method = estimation_method,
        structure = structure,
        X_full_int = X_full_int_v
      )
    }

    list(train = train, valid = valid)
  }

  fold_cache <- vector("list", K)
  if (structure != "multilevel") {
    for (k in seq_len(K)) {
      fold_cache[[k]] <- prep_fold(which(folds != k), which(folds == k))
    }
  } else {
    clust <- data[[StudyID]]
    for (k in seq_len(K)) {
      train_idx <- clust %in% names(fold_id_by_cluster)[fold_id_by_cluster != k]
      valid_idx <- clust %in% names(fold_id_by_cluster)[fold_id_by_cluster == k]
      fold_cache[[k]] <- prep_fold(train_idx, valid_idx)
    }
  }

  one_lambda <- function(lambda) {

    fold_errors <- numeric(K)
    tau_est <- if (all_metrics) numeric(K) else NULL
    q_model <- if (all_metrics) numeric(K) else NULL

    for (k in 1:K) {

      fold_args <- fold_cache[[k]]
      train_args <- fold_args[['train']]
      valid_args <- fold_args[['valid']]

      if (structure != "multilevel") {
        fit <- tryCatch(
          optim(par = params_init[['params']], q_f = train_args[['q_f']], q_r = train_args[['q_r']],
                nStudy = train_args[['nStudy']], yID = train_args[['yID']],
                effect_name = train_args[['effect']], Ss = train_args[['Ss']],
                StudyID = train_args[['StudyID']],
                X_design = train_args[['X_design']],
                estimation_method = train_args[['estimation_method']],
                structure = train_args[['structure']],
                fn = loglikef_lasso, lambda = lambda,
                lower = params_init[['lower']], upper = params_init[['upper']],
                method = "L-BFGS-B", control = list(factr = 1e7, maxit = 200)),
          error = function(e) NULL
        )

        if (is.null(fit)) {
          fold_errors[k] <- Inf
          if (all_metrics) { tau_est[k] <- NA_real_; q_model[k] <- NA_real_ }
          next
        }

        fold_errors[k] <- loglikef_lasso(
          params = fit[['par']],
          q_f = valid_args[['q_f']],
          q_r = valid_args[['q_r']],
          nStudy = valid_args[['nStudy']],
          yID = valid_args[['yID']],
          effect_name = valid_args[['effect']],
          Ss = valid_args[['Ss']],
          StudyID = valid_args[['StudyID']],
          X_design = valid_args[['X_design']],
          estimation_method = valid_args[['estimation_method']],
          structure = valid_args[['structure']],
          lambda = 0
        )
        if(all_metrics) {
          valid_fit <- tryCatch(
            optim(par = fit[['par']], q_f = valid_args[['q_f']], q_r = valid_args[['q_r']],
                  nStudy = valid_args[['nStudy']], yID = valid_args[['yID']],
                  effect_name = valid_args[['effect']], Ss = valid_args[['Ss']],
                  StudyID = valid_args[['StudyID']],
                  X_design = valid_args[['X_design']],
                  estimation_method = valid_args[['estimation_method']],
                  structure = valid_args[['structure']],
                  fn = loglikef_lasso, lambda = lambda,
                  lower = params_init[['lower']], upper = params_init[['upper']],
                  method = "L-BFGS-B", control = list(factr = 1e7, maxit = 200)),
            error = function(e) NULL
          )
        }
      } else {
        fit <- tryCatch(
          optim(par = params_init[['params']], q_f = train_args[['q_f']], q_r = train_args[['q_r']],
                nStudy = train_args[['nStudy']], yID = train_args[['yID']],
                effect_size = train_args[['effect']], Ss = train_args[['Ss']],
                StudyID = train_args[['StudyID']],
                X_design = train_args[['X_design']],
                X = train_args[['X']],
                Z = train_args[['Z']],
                D_blocks = train_args[['D_blocks']],
                estimation_method = train_args[['estimation_method']],
                structure = train_args[['structure']],
                fn = loglikef_lasso_mixed,
                gr = grad_loglikef_lasso_mixed,
                lambda = lambda,
                lower = params_init[['lower']], upper = params_init[['upper']],
                method = "L-BFGS-B", control = list(factr = 1e7, maxit = 200)),
          error = function(e) NULL
        )

        if (is.null(fit)) {
          fold_errors[k] <- Inf
          if(all_metrics) {
            tau_est[k] <- NA
            q_model[k] <- NA
          }
          next
        }

        fold_errors[k] <- loglikef_lasso_mixed(
          params = fit[['par']],
          q_f = valid_args[['q_f']],
          q_r = valid_args[['q_r']],
          nStudy = valid_args[['nStudy']],
          yID = valid_args[['yID']],
          effect_size = valid_args[['effect']],
          Ss = valid_args[['Ss']],
          StudyID = valid_args[['StudyID']],
          X_design = valid_args[['X_design']],
          X = valid_args[['X']],
          Z = valid_args[['Z']],
          D_blocks = valid_args[['D_blocks']],
          estimation_method = valid_args[['estimation_method']],
          structure = valid_args[['structure']],
          lambda = 0
        )
        if(all_metrics) {
          valid_fit <- tryCatch(
            optim(par = fit[['par']], q_f = valid_args[['q_f']], q_r = valid_args[['q_r']],
                  nStudy = valid_args[['nStudy']], yID = valid_args[['yID']],
                  effect_size = valid_args[['effect']], Ss = valid_args[['Ss']],
                  StudyID = valid_args[['StudyID']],
                  X_design = valid_args[['X_design']],
                  X = valid_args[['X']],
                  Z = valid_args[['Z']],
                  D_blocks = valid_args[['D_blocks']],
                  estimation_method = valid_args[['estimation_method']],
                  structure = valid_args[['structure']],
                  fn = loglikef_lasso_mixed,
                  gr = grad_loglikef_lasso_mixed,
                  lambda = lambda,
                  lower = params_init[['lower']], upper = params_init[['upper']],
                  method = "L-BFGS-B", control = list(factr = 1e7, maxit = 200)),
            error = function(e) NULL
          )
        }
      }

      if(all_metrics) {
        est_values <- return_estimates(q_f = q_f, q_r = q_r,
                                       estimated_pars = valid_fit[['par']],
                                       structure = structure)
        tau_est[k] <- est_values[['Tau']]

        invPsi <- inverse_psi(varcov = valid_args[['Ss']],
                              Tau_est = est_values[['Tau']],
                              num_studies = valid_args[['nStudy']],
                              yID = valid_args[['yID']],
                              Z_list = valid_args[['Z']], # replace when multilevel working.
                              structure = structure)

        beta_r_int <- b_mix(X = valid_args[['X_full_int']], invPsi = invPsi,
                            Y = valid_args[['effect']])
        varcov_beta_int <- covb_mix(valid_args[['X_full_int']], invPsi) # check these for conformable arrays!!

        q_model[k] <- QM(mu_est = beta_r_int,
                         mu_cov = varcov_beta_int)[['value']]
      }
    }

    out <- list(
      cv_error = mean(fold_errors)
    )
    if (all_metrics) {
      out$tau_avg <- mean(tau_est)
      out$QM_avg  <- mean(q_model)
    }
    out
  }

  # run in parallel over lambdas
  res <- future.apply::future_lapply(lambda_grid, one_lambda, future.seed = TRUE)

  cv_errors <- vapply(res, `[[`, numeric(1), "cv_error")
  cv_results <- data.frame(
    lambda   = lambda_grid,
    cv_error = cv_errors
  )
  best_lambda_error <- select_lambda_with_tolerance(
    metric_values = cv_errors,
    lambda_grid = lambda_grid,
    tolerance = lambda_tolerance
  )

  if (all_metrics) {
    tau_est_avg <- vapply(res, `[[`, numeric(1), "tau_avg")
    QM_avg      <- vapply(res, `[[`, numeric(1), "QM_avg")
    return(list(
      best_lambda_error = best_lambda_error, cv_errors = cv_errors,
      best_lambda_tau = select_lambda_with_tolerance(
        metric_values = tau_est_avg,
        lambda_grid = lambda_grid,
        tolerance = lambda_tolerance
      ),
      tau_est_avg = tau_est_avg,
      best_lambda_QM = select_lambda_with_tolerance(
        metric_values = QM_avg,
        lambda_grid = lambda_grid,
        tolerance = lambda_tolerance,
        maximize = TRUE
      ),
      QM_avg = QM_avg
    ))
  }

  list(best_lambda_error = best_lambda_error, cv_results = cv_results)
}


#' @importFrom stats formula
cv_lasso_meta <- function(lambda_grid, K, params_init,
                          data, variance,
                          effect_name = NULL, q_f, q_r,
                          yID, Ss, nStudy, StudyID, X_design = NULL,
                          Z = NULL,
                          estimation_method = 'MLE',
                          structure = "UN", X_full_int = NULL,
                          model_formula_chunks,
                          all_metrics = FALSE,
                          lambda_tolerance = 0,
                          seed = NULL) {

  # set.seed(123)
  folds <- sample(rep(1:K, length.out = nStudy))

  # If you're in the "multilevel" branch, also compute cluster folds ONCE
  fold_id_by_cluster <- NULL
  if (structure == "multilevel") {
    clust <- data[[StudyID]]
    fold_id_by_cluster <- make_cluster_folds(clust, K, seed = seed)
    random_components <- parse_randomeffect(model_formula_chunks[['randomeffect']])
    random_names <- parse_randomname(model_formula_chunks[['randomeffect']])
  }

  cv_errors <- numeric(length(lambda_grid))
  tau_est_avg <- numeric(length(lambda_grid))
  QM_avg <- numeric(length(lambda_grid))

  for (l in seq_along(lambda_grid)) {
    lambda <- lambda_grid[l]
    fold_errors <- numeric(K)
    tau_est <- numeric(K)
    q_model <- numeric(K)

    for (k in 1:K) {


      if(structure != 'multilevel') {
        # Split into training and validation sets
        train_idx <- which(folds != k)
        valid_idx <- which(folds == k)

        exclude_cols <- c(variance, random_names)
        char_fact_columns <- vapply(
          data,
          function(x) is.factor(x) || is.character(x),
          logical(1L)
        ) | (names(data) %in% exclude_cols)
        s_data <- data[train_idx, , drop = FALSE]

        transform_terms <- lapply(s_data[!char_fact_columns], compute_standardized_terms)

        s_data[!char_fact_columns] <- lapply(s_data[!char_fact_columns], standardize_attributes)

        X_full <- X_full_int <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                              unlist = TRUE, studyID = StudyID)
        X_design <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                  unlist = FALSE, studyID = StudyID)
        effect_name_new <- model_formula_chunks[['outcome']]
        QE_w <- NULL

        Ss_t <- within_varcov(s_data, effect_name = effect_name_new, study = StudyID,
                              N = NULL,
                              type = structure,
                              variance = variance)
        yID_t <- lapply(Ss_t, function(xx) !is.na(xx))

        # Prepare training data
        train_args <- list(
          effect_name_t = s_data[[effect_name_new]],
          q_f = q_f,
          q_r = q_r,
          yID = yID_t,
          Ss = Ss_t,
          nStudy = length(unique(s_data[[StudyID]])),
          StudyID = s_data[[StudyID]],
          X_design = X_design,
          estimation_method = estimation_method,
          structure = structure,
          lambda = lambda,
          X_full_int = X_full_int
        )
        # Fit model on training data
        fit <- tryCatch(
          optim(par = params_init[['params']], q_f = train_args[['q_f']], q_r = train_args[['q_r']],
                nStudy = train_args[['nStudy']], yID = train_args[['yID']],
                effect_name = train_args[['effect_name_t']], Ss = train_args[['Ss']],
                StudyID = train_args[['StudyID']],
                X_design = train_args[['X_design']],
                estimation_method = train_args[['estimation_method']],
                structure = train_args[['structure']],
                fn = loglikef_lasso, lambda = train_args[['lambda']],
                lower = params_init[['lower']], upper = params_init[['upper']],
                method = "L-BFGS-B", control = list(factr = 1E-10)),
          error = function(e) NULL
        )

        v_data <- data[valid_idx, , drop = FALSE]

        trans_term_names <- names(transform_terms)

        v_data[trans_term_names] <- lapply(trans_term_names, function(nm) {
          tt <- transform_terms[[nm]]
          standardize_attributes_direct(
            x    = v_data[[nm]],
            mean = tt[["mean"]],
            sd   = tt[["sd"]]
          )
        })

        X_full <- X_full_int <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                              unlist = TRUE, studyID = StudyID)
        X_design <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                  unlist = FALSE, studyID = StudyID)
        effect_name_new <- model_formula_chunks[['outcome']]
        QE_w <- NULL

        Ss_v <- within_varcov(v_data, effect_name = effect_name_new, study = StudyID,
                              N = NULL,
                              type = structure,
                              variance = variance)
        yID_v <- lapply(Ss_v, function(xx) !is.na(xx))


        # Evaluate on validation data
        valid_args <- list(
          effect_name_v = v_data[[effect_name_new]],
          q_f = q_f,
          q_r = q_r,
          yID = yID_v,
          Ss = Ss_v,
          nStudy = length(unique(v_data[[StudyID]])),
          StudyID = v_data[[StudyID]],
          X_design = X_design,
          estimation_method = estimation_method,
          structure = structure,
          lambda = lambda,
          X_full_int = X_full_int
        )

        # Only compute validation loss for CV
        fold_errors[k] <- loglikef_lasso(
          params = fit[['par']],
          q_f = valid_args[['q_f']],
          q_r = valid_args[['q_r']],
          nStudy = valid_args[['nStudy']],
          yID = valid_args[['yID']],
          effect_name = valid_args[['effect_name_v']],
          Ss = valid_args[['Ss']],
          StudyID = valid_args[['StudyID']],
          X_design = valid_args[['X_design']],
          estimation_method = valid_args[['estimation_method']],
          structure = valid_args[['structure']],
          lambda = 0
        )
        if(all_metrics) {
          valid_fit <- tryCatch(
            optim(par = fit[['par']], q_f = valid_args[['q_f']], q_r = valid_args[['q_r']],
                  nStudy = valid_args[['nStudy']], yID = valid_args[['yID']],
                  effect_name = valid_args[['effect_name_v']], Ss = valid_args[['Ss']],
                  StudyID = valid_args[['StudyID']],
                  X_design = valid_args[['X_design']],
                  estimation_method = valid_args[['estimation_method']],
                  structure = valid_args[['structure']],
                  fn = loglikef_lasso, lambda = valid_args[['lambda']],
                  lower = params_init[['lower']], upper = params_init[['upper']],
                  method = "L-BFGS-B", control = list(factr = 1E-10)),
            error = function(e) NULL
          )
        }

      } else {
        #study_folds <- sample(rep(1:n_folds, length.out = n_studies))

        clust <- data[[StudyID]]
        # # u <- unique(clust)
        #
        # fold_id_by_cluster <- make_cluster_folds(clust, K, seed = seed)

        # inside CV loop:
        train_idx <- clust %in% names(fold_id_by_cluster)[fold_id_by_cluster != k]
        valid_idx <- clust %in% names(fold_id_by_cluster)[fold_id_by_cluster == k]


        # Split into training and validation sets
        # match_train_idx <- which(folds != k)
        # match_valid_idx <- which(folds == k)
        #
        # train_idx <- data[[StudyID]] %in% unique(data[[StudyID]])[match_train_idx]
        # valid_idx <- data[[StudyID]] %in% unique(data[[StudyID]])[match_valid_idx]
        #
        exclude_cols <- c(variance, random_names)
        char_fact_columns <- vapply(
          data,
          function(x) is.factor(x) || is.character(x),
          logical(1L)
        ) | (names(data) %in% exclude_cols)
        s_data <- data[train_idx, , drop = FALSE]

        transform_terms <- lapply(s_data[!char_fact_columns], compute_standardized_terms)

        s_data[!char_fact_columns] <- lapply(s_data[!char_fact_columns], standardize_attributes)

        X_full <- X_full_int <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                              unlist = TRUE, studyID = StudyID)
        X_design <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                                  unlist = FALSE, studyID = StudyID)
        effect_name_new <- model_formula_chunks[['outcome']]
        QE_w <- NULL

        if(estimation_method == "REML") {
          if(!is.null(formula)) {
            X <- design_matrix(data = s_data, formula = model_formula_chunks[['fixed']],
                               unlist = FALSE, studyID = StudyID)
          } else {
           # X <- design_matrix(s_data, effectID, StudyID, intercept = intercept)
          }
        } else {
          X <- NULL
        }

        # Keep exploring Z_t here for why it isn't creating the same structure.
        Z_t <- Z_matrix_structured_general(random_components, data = s_data)

        Ss_t <- within_varcov(s_data, effect_name = effect_name_new, study = StudyID,
                                     N = NULL,
                                     type = structure,
                                     variance = variance)

        yID_t <- lapply(Ss_t, seq_length_ncol)

        # Prepare training data
        train_args <- list(
          effect_name_t = s_data[[effect_name_new]],
          q_f = q_f,
          q_r = q_r,
          yID = yID_t,
          Ss = Ss_t,
          nStudy = length(unique(s_data[[StudyID]])),
          StudyID = s_data[[StudyID]],
          X_design = X_design,
          Z = Z_t,
          estimation_method = estimation_method,
          structure = structure,
          lambda = lambda,
          X_full_int = X_full_int,
          X = X
        )
        # Fit model on training data
        fit <- tryCatch(
          optim(par = params_init[['params']], q_f = train_args[['q_f']], q_r = train_args[['q_r']],
                nStudy = train_args[['nStudy']], yID = train_args[['yID']],
                effect_size = train_args[['effect_name_t']], Ss = train_args[['Ss']],
                StudyID = train_args[['StudyID']],
                X_design = train_args[['X_design']],
                X = train_args[['X']],
                estimation_method = train_args[['estimation_method']],
                Z = train_args[['Z']],
                structure = train_args[['structure']],
                fn = loglikef_lasso_mixed,
                gr = grad_loglikef_lasso_mixed,
                lambda = train_args[['lambda']],
                lower = params_init[['lower']], upper = params_init[['upper']],
                method = "L-BFGS-B", control = list(factr = 1E-10)),
          error = function(e) NULL
        )

        if (is.null(fit)) {
          fold_errors[k] <- Inf  # or NA
          if(all_metrics) {
            tau_est[k] <- NA
            q_model[k] <- NA
          }
          next
        }

        v_data <- data[valid_idx, , drop = FALSE]

        trans_term_names <- names(transform_terms)

        v_data[trans_term_names] <- lapply(trans_term_names, function(nm) {
          tt <- transform_terms[[nm]]
          standardize_attributes_direct(
            x    = v_data[[nm]],
            mean = tt[["mean"]],
            sd   = tt[["sd"]]
          )
        })

        X_full <- X_full_int <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                              unlist = TRUE, studyID = StudyID)
        X_design <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                                  unlist = FALSE, studyID = StudyID)
        effect_name_new <- model_formula_chunks[['outcome']]
        QE_w <- NULL

        if(estimation_method == "REML") {
          if(!is.null(formula)) {
            X <- design_matrix(data = v_data, formula = model_formula_chunks[['fixed']],
                               unlist = FALSE, studyID = StudyID)
          } else {
            #X <- design_matrix(v_data, effectID, StudyID, intercept = intercept)
          }
        } else {
          X <- NULL
        }

        Z_v <- Z_matrix_structured_general(random_components, data = v_data)

        Ss_v <- within_varcov(v_data, effect_name = effect_name_new, study = StudyID,
                              N = NULL,
                              type = structure,
                              variance = variance)

        yID_v <- lapply(Ss_v, seq_length_ncol)

        # Evaluate on validation data
        valid_args <- list(
          effect_name_v = v_data[[effect_name_new]],
          q_f = q_f,
          q_r = q_r,
          yID = yID_v,
          Ss = Ss_v,
          nStudy = length(unique(v_data[[StudyID]])),
          StudyID = v_data[[StudyID]],
          X_design = X_design,
          Z = Z_v,
          estimation_method = estimation_method,
          structure = structure,
          lambda = lambda,
          X_full_int = X_full_int,
          X = X
        )
        # Only compute validation loss for CV
        fold_errors[k] <- loglikef_lasso_mixed(
          params = fit[['par']],
          q_f = valid_args[['q_f']],
          q_r = valid_args[['q_r']],
          nStudy = valid_args[['nStudy']],
          yID = valid_args[['yID']],
          effect_size = valid_args[['effect_name_v']],
          Ss = valid_args[['Ss']],
          StudyID = valid_args[['StudyID']],
          X_design = valid_args[['X_design']],
          X = valid_args[['X']],
          Z = valid_args[['Z']],
          estimation_method = valid_args[['estimation_method']],
          structure = valid_args[['structure']],
          lambda = 0
        )
        if(all_metrics) {
          valid_fit <- tryCatch(
            optim(par = fit[['par']], q_f = valid_args[['q_f']], q_r = valid_args[['q_r']],
                  nStudy = valid_args[['nStudy']], yID = valid_args[['yID']],
                  effect_size = valid_args[['effect_name_v']], Ss = valid_args[['Ss']],
                  StudyID = valid_args[['StudyID']],
                  X_design = valid_args[['X_design']],
                  X = valid_args[['X']],
                  Z = valid_args[['Z']],
                  estimation_method = valid_args[['estimation_method']],
                  structure = valid_args[['structure']],
                  fn = loglikef_lasso_mixed,
                  gr = grad_loglikef_lasso_mixed,
                  lambda = valid_args[['lambda']],
                  lower = params_init[['lower']], upper = params_init[['upper']],
                  method = "L-BFGS-B", control = list(factr = 1E-10)),
            error = function(e) NULL
          )
        }
      }


      if(all_metrics) {
        est_values <- return_estimates(q_f = q_f, q_r = q_r,
                                       estimated_pars = valid_fit[['par']],
                                       structure = structure)
        tau_est[k] <- est_values[['Tau']]

        invPsi <- inverse_psi(varcov = valid_args[['Ss']],
                              Tau_est = est_values[['Tau']],
                              num_studies = valid_args[['nStudy']],
                              yID = valid_args[['yID']],
                              Z_list = valid_args[['Z']], # replace when multilevel working.
                              structure = structure)

        beta_r_int <- b_mix(X = valid_args[['X_full_int']], invPsi = invPsi,
                            Y = valid_args[['effect_name_v']])
        varcov_beta_int <- covb_mix(valid_args[['X_full_int']], invPsi) # check these for conformable arrays!!

        q_model[k] <- QM(mu_est = beta_r_int,
                         mu_cov = varcov_beta_int)[['value']]
      }
    }

    # Store average validation error for current lambda
    cv_errors[l] <- mean(fold_errors)
    if(all_metrics) {
      tau_est_avg[l] <- mean(tau_est)
      QM_avg[l] <- mean(q_model)
    }
  }

  # Return lambda with lowest CV error
  best_lambda_error <- select_lambda_with_tolerance(
    metric_values = cv_errors,
    lambda_grid = lambda_grid,
    tolerance = lambda_tolerance
  )
  if(all_metrics) {
    best_lambda_tau <- select_lambda_with_tolerance(
      metric_values = tau_est_avg,
      lambda_grid = lambda_grid,
      tolerance = lambda_tolerance
    )
    best_lambda_QM <- select_lambda_with_tolerance(
      metric_values = QM_avg,
      lambda_grid = lambda_grid,
      tolerance = lambda_tolerance,
      maximize = TRUE
    )
  }

  if(all_metrics) {
    list(best_lambda_error = best_lambda_error, cv_errors = cv_errors,
         best_lambda_tau = best_lambda_tau, tau_est_avg = tau_est_avg,
         best_lambda_QM = best_lambda_QM, QM_avg = QM_avg
    )
  } else {
    list(best_lambda_error = best_lambda_error, cv_errors = cv_errors
    )
  }

}
#
# lambda_grid <- 10^seq(-3, 1, length.out = 10)
# params_init <- rep(0.1, q_f + q_r)  # initial parameter values
#
# cv_result <- cv_lasso_meta(lambda_grid, K = 5, params_init = params_init,
#                            effect_name, q_f, q_r,
#                            yID, Ss, nStudy, StudyID = bcg_sub[['trial']],
#                            X_design,
#                            estimation_method = 'MLE',
#                            structure = "univariate",
#                            X_full_int)
#
# best_lambda <- cv_result$best_lambda
# plot(lambda_grid, cv_result$cv_errors, type = 'b', log = 'x',
#      xlab = expression(lambda), ylab = "CV Negative Log-Likelihood")

make_cluster_folds <- function(cluster_id, K, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  tab <- sort(table(cluster_id), decreasing = TRUE)
  cl <- names(tab)
  sz <- as.integer(tab)

  fold_sizes <- integer(K)
  fold_list <- vector("list", K)

  # optionally randomize ties a bit
  ord <- seq_along(cl)

  for (i in ord) {
    k <- which.min(fold_sizes)
    fold_list[[k]] <- c(fold_list[[k]], cl[i])
    fold_sizes[k] <- fold_sizes[k] + sz[i]
  }

  # return fold number per cluster
  fold_id <- integer(length(cl))
  names(fold_id) <- cl
  for (k in 1:K) fold_id[fold_list[[k]]] <- k
  fold_id
}

run_loso_cv <- function(lambda,
                        X, effect_name, q_f, q_r,
                        yID, Ss, nStudy, StudyID,
                        X_design,
                        estimation_method = 'MLE',
                        structure = "univariate",
                        init_params) {

  total_error <- 0

  for (i in 1:nStudy) {

    # Full training data: remove study i
    train_idx <- which(StudyID != i)
    effect_train <- effect_name[train_idx]
    StudyID_train <- StudyID[train_idx]
    X_train <- X[train_idx, , drop = FALSE]

    # Training list data: drop study i
    yID_train <- yID[-i]
    Ss_train <- Ss[-i]
    X_design_train <- X_design[-i]

    # Fit model on training data
    optim_result <- optim(par = init_params,
                          fn = loglikef_lasso,
                          X = X_train,
                          effect_name = effect_train,
                          q_f = q_f, q_r = q_r,
                          yID = yID_train,
                          Ss = Ss_train,
                          nStudy = nStudy - 1,
                          StudyID = StudyID_train,
                          X_design = X_design_train,
                          lambda = lambda,
                          estimation_method = estimation_method,
                          structure = structure,
                          method = "BFGS",
                          control = list(maxit = 1000))

    fitted_params <- optim_result[['par']]
    mu_hat <- fitted_params[1:q_f]
    tau_hat <- fitted_params[(q_f + 1):(q_f + q_r)]

    # Extract test data for held-out study i
    effect_test <- effect_name[StudyID == i]
    X_design_test <- X_design[[i]]
    Ss_test <- Ss[[i]]
    yID_test <- yID[[i]]

    cov_test <- Ss_test[yID_test] + tau_hat[yID_test]

    es_mean <- effect_test - X_design_test %*% as.matrix(mu_hat)
    es_mean <- as.matrix(es_mean)

    logdet <- sum(log(cov_test))  # For diagonal matrix
    error <- logdet + as.numeric(t(es_mean) %*% diag(1 / cov_test) %*% es_mean)

    total_error <- total_error + error
  }

  return(as.numeric(total_error))
}

# Covariances for other effect sizes
# Bootstrap / Jackknife / randomization test
# Incorporate multilevel into LASSO - need to modify cv_lasso function to handle Z matrix/multilevel.
# Add multivariate model formula, not R formula.
# Add output sentence under random components showing the random component meaning.
