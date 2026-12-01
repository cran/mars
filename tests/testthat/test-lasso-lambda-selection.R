test_that("cv_lasso_meta_parallel can select an interior lambda", {
  local_mocked_bindings(
    compute_standardized_terms = function(x) list(mean = 0, sd = 1),
    standardize_attributes = function(x) x,
    standardize_attributes_direct = function(x, mean, sd) x,
    design_matrix = function(data, formula, unlist, studyID) {
      if (isTRUE(unlist)) {
        matrix(1, nrow(data), 1)
      } else {
        split(matrix(1, nrow(data), 1), data[[studyID]])
      }
    },
    within_varcov = function(data, effect_name, study, N = NULL, type, variance) {
      split_vals <- split(data[[effect_name]], data[[study]])
      lapply(split_vals, function(v) matrix(1, length(v), length(v)))
    },
    optim = function(par, fn, lambda = 0, ...) {
      list(par = c(lambda, 0))
    },
    loglikef_lasso = function(params, ...) {
      (params[[1]] - 0.1)^2
    },
    .package = "mars"
  )

  dat <- data.frame(
    study = paste0("s", 1:9),
    yi = rnorm(9),
    vi = runif(9, 0.05, 0.20),
    stringsAsFactors = FALSE
  )

  lambda_grid <- c(1, 0.1, 0.01)
  out <- cv_lasso_meta_parallel(
    lambda_grid = lambda_grid,
    K = 3,
    params_init = list(params = c(0, 0), lower = c(-Inf, -Inf), upper = c(Inf, Inf)),
    data = dat,
    variance = "vi",
    effect_name = NULL,
    q_f = 1,
    q_r = 1,
    yID = NULL,
    Ss = NULL,
    nStudy = length(unique(dat$study)),
    StudyID = "study",
    X_design = NULL,
    Z = NULL,
    D_blocks = NULL,
    estimation_method = "MLE",
    structure = "univariate",
    X_full_int = NULL,
    model_formula_chunks = list(
      fixed = yi ~ 1,
      outcome = "yi",
      randomeffect = character(0)
    ),
    all_metrics = FALSE,
    seed = 123
  )

  expect_equal(out$best_lambda_error, 0.1)
  expect_equal(out$cv_results$lambda[which.min(out$cv_results$cv_error)], 0.1)
  expect_false(out$best_lambda_error %in% c(lambda_grid[[1]], lambda_grid[[length(lambda_grid)]]))
})
