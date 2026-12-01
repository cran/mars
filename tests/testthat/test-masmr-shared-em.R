shared_em_fixture <- function() {
  set.seed(1030)
  d <- data.frame(study = sample(seq_len(48)), M = rnorm(48))
  d$S <- .6 * d$M + rnorm(48, sd = .7)
  d$yi <- .2 + .15 * d$S - .08 * d$M + rnorm(48, sd = .2)
  d$vi <- seq(.02, .05, length.out = 48)
  d$M[c(3, 14, 29)] <- NA_real_
  d$S[c(7, 14, 36)] <- NA_real_
  d
}
shared_em_fit <- function(d, ...) {
  masmr(d, "M", "S", formula = yi ~ 1, studyID = "study", variance = "vi",
    varcov_type = "univariate", structure = "univariate", measure = "SMD",
    tau2 = .02, missing = "em", ...)
}

test_that("MASMR completes once and both fits share source values and diagnostics", {
  d <- shared_em_fixture(); calls <- 0L; warnings <- character()
  original <- em_impute_moderators
  testthat::local_mocked_bindings(em_impute_moderators = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "mars")
  f <- withCallingHandlers(shared_em_fit(d), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  expect_equal(calls, 1L)
  expect_length(warnings, 1L)
  expect_match(warnings, "single completion")
  expect_identical(f$joint$data, f$baseline$data)
  expect_identical(f$missing_data, f$joint$missing_data)
  expect_identical(f$missing_data, f$baseline$missing_data)
  expect_identical(summary(f, fit_measures = FALSE)$missing_data, f$missing_data)
  expect_identical(f$stage1, f$baseline)
  expect_identical(f$stage2, f$joint)
  info <- f$missing_data$em
  expect_true(info$shared_across_models)
  expect_equal(info$completion_runs, 1L)
  expect_false(info$uncertainty_accounted)
  expect_identical(info$row_order, "original_input")
  expect_identical(info$original_predictors, d[c("M", "S")])
  expect_identical(info$missing_mask, is.na(d[c("M", "S")]))
  observed <- !info$missing_mask
  expect_identical(as.matrix(info$completed_predictors)[observed],
                   as.matrix(info$original_predictors)[observed])
  expect_false(anyNA(f$analysis_data[c("M", "S")]))
})

test_that("ordinary MARS and MASMR use the same joint completion and direct fits", {
  d <- shared_em_fixture()
  f <- suppressWarnings(shared_em_fit(d))
  j <- suppressWarnings(mars(d, formula = yi ~ M + S, studyID = "study",
    variance = "vi", varcov_type = "univariate", structure = "univariate",
    tau2 = .02, missing = "em"))
  expect_identical(j$missing_data$em$completed_predictors,
                   f$missing_data$em$completed_predictors)
  expect_equal(coef(j), coef(f$joint), tolerance = 1e-10)
  expect_equal(vcov(j), vcov(f$joint), tolerance = 1e-10)
  completed <- d; completed[c("M", "S")] <- f$missing_data$em$completed_predictors
  b <- mars(completed, formula = yi ~ M, studyID = "study", variance = "vi",
    varcov_type = "univariate", structure = "univariate", tau2 = .02)
  expect_equal(coef(b), coef(f$baseline), tolerance = 1e-10)
})

test_that("source completion precedes transformations and interaction construction", {
  d <- shared_em_fixture()
  f <- suppressWarnings(masmr(d, c("M", "I(M^2)"), "S",
    interactions = "S:M", formula = yi ~ 1, studyID = "study", variance = "vi",
    varcov_type = "univariate", structure = "univariate", measure = "SMD",
    tau2 = .02, missing = "em"))
  expect_setequal(f$missing_data$em$columns, c("M", "S"))
  X <- f$joint$design_matrix
  expect_equal(unname(X[, "I(M^2)"]), f$analysis_data$M^2)
  expect_equal(unname(X[, "M:S"]), f$analysis_data$M * f$analysis_data$S)
})

test_that("shared EM preserves sampling covariance through removal and sorting", {
  d <- shared_em_fixture(); d$yi[9] <- NA_real_
  V <- diag(d$vi + seq(.001, .003, length.out = nrow(d)))
  f <- suppressWarnings(shared_em_fit(d, sampling_covariance = V))
  completed <- d; completed[c("M", "S")] <- f$missing_data$em$completed_predictors
  direct <- mars(completed, formula = yi ~ M + S, studyID = "study",
    variance = "vi", varcov_type = "univariate", structure = "univariate",
    weights = solve(V), tau2 = .02)
  expect_identical(f$joint$data, f$baseline$data)
  expect_equal(nrow(f$analysis_data), 47L)
  expect_equal(coef(f$joint), coef(direct), tolerance = 1e-10)
  expect_equal(f$joint$weight_matrix, direct$weight_matrix, tolerance = 1e-10)
  expect_identical(f$missing_data$em$input_study_ids, d$study)
  expect_equal(nrow(f$missing_data$em$missing_mask), 48L)
})

test_that("sensitivity refits reuse completion and label completed support", {
  d <- shared_em_fixture(); f <- suppressWarnings(shared_em_fit(d))
  testthat::local_mocked_bindings(em_impute_moderators = function(...) {
    stop("EM must not be rerun during sensitivity refits")
  }, .package = "mars")
  refit <- f$refit(f$joint$effect_size - .01 * f$joint$data$M * f$joint$data$S)
  expect_identical(refit$data[c("M", "S")], f$joint$data[c("M", "S")])
  expect_identical(refit$missing_data, f$missing_data)
  scenarios <- list(A = data.frame(S = 0), B = data.frame(S = 1))
  support <- masmr_support(f, scenarios, data.frame(M = 0))
  expect_identical(support$data_basis, "completed_predictors")
  expect_match(support$note, "not observed evidence")
  bounds <- masmr_bounds(c("S:M" = -.1), c("S:M" = .1),
    "Interaction", "SMD", "Constructed test", "Test", "stress_test",
    "standardized_mean_difference")
  grid <- matrix(c(-.1, 0, .1), ncol = 1, dimnames = list(NULL, "S:M"))
  s <- masmr_sensitivity(f, scenarios, data.frame(M = 0),
    masmr_departures(~ S:M), bounds, covariance = "refit", grid = grid)
  expect_equal(nrow(s$grid), 3L)
  expect_identical(s$result$inference_status, "conditional_single_completion")
  expect_identical(s$missing_data, f$missing_data)
  known <- masmr_sensitivity(f, scenarios, data.frame(M = 0),
    masmr_departures(~ S:M), bounds, covariance = "known",
    total_covariance = diag(nrow(f$analysis_data)) * .04)
  expect_identical(known$result$inference_status, "conditional_single_completion")
  contrast <- masmr_contrast(f, scenarios, data.frame(M = 0), warn_support = FALSE)
  expect_identical(contrast$result$predictor_inference, "conditional_single_completion")
})

test_that("complete data need no completion and existing non-EM behavior agrees", {
  d <- shared_em_fixture(); d <- d[complete.cases(d), ]
  f <- expect_silent(shared_em_fit(d))
  expect_false(f$missing_data$em$applied)
  expect_equal(f$missing_data$em$completion_runs, 0L)
  g <- masmr(d, "M", "S", formula = yi ~ 1, studyID = "study", variance = "vi",
    varcov_type = "univariate", structure = "univariate", measure = "SMD", tau2 = .02)
  expect_equal(coef(f$joint), coef(g$joint))
  expect_identical(masmr_support(g, list(A = data.frame(S = 0), B = data.frame(S = 1)),
    data.frame(M = 0))$data_basis, "observed_predictors")
})

test_that("EM safeguards are shared and scale source variables are included", {
  d <- shared_em_fixture()
  d$S <- factor(ifelse(is.na(d$S), NA, d$S > 0))
  expect_error(shared_em_fit(d), "continuous moderators")
  d <- shared_em_fixture(); d$S <- NA_real_
  expect_error(shared_em_fit(d), "entirely missing")
  d <- shared_em_fixture(); d$S <- as.integer(seq_len(nrow(d)) %% 4)
  d$S[3] <- NA_integer_
  expect_error(masmr(d, "M", "factor(S)", formula = yi ~ 1,
    studyID = "study", variance = "vi", varcov_type = "univariate",
    structure = "univariate", missing = "em"), "continuous moderators")
  d <- shared_em_fixture(); d$Z <- seq_len(nrow(d)) / 10; d$Z[4] <- NA_real_
  prep <- suppressWarnings(mars_prepare_em(d, formula = ~ M + S,
    scale_formula = ~ Z, studyID = "study"))
  expect_setequal(prep$info$columns, c("M", "S", "Z"))
  expect_false(anyNA(prep$data[c("M", "S", "Z")]))
})

test_that("repeated studies are completed once per study and varying predictors stop", {
  base <- shared_em_fixture()
  d <- base[rep(seq_len(nrow(base)), each = 2), ]; rownames(d) <- NULL
  f <- suppressWarnings(masmr(d, "M", "S", formula = yi ~ 1 + (1 | study),
    studyID = "study", variance = "vi", varcov_type = "multilevel",
    structure = "multilevel", measure = "SMD", tau2 = .02, missing = "em"))
  expect_identical(f$missing_data$em$unit, "study")
  expect_equal(f$missing_data$em$n_units, 48L)
  for (ix in split(seq_len(nrow(f$analysis_data)), f$analysis_data$study)) {
    expect_equal(length(unique(f$analysis_data$S[ix])), 1L)
    expect_equal(length(unique(f$analysis_data$M[ix])), 1L)
  }
  d$S[1:2] <- c(0, 1)
  expect_error(shared_em_fit(d), "study-level invariant")
})

test_that("nonconverged shared completion stops before either model fits", {
  d <- shared_em_fixture()
  testthat::local_mocked_bindings(em_impute_mvnorm = function(...) {
    list(converged = FALSE)
  }, .package = "mars")
  expect_error(shared_em_fit(d), "did not converge")
})


test_that("shared EM handles block sampling covariance and multivariate identifiers", {
  base <- shared_em_fixture()
  d <- base[rep(seq_len(nrow(base)), each = 2), ]; rownames(d) <- NULL
  d$endpoint <- factor(rep(c("a", "b"), nrow(base)))
  d$yi <- d$yi + rep(c(-.01, .01), nrow(base))
  V <- as.matrix(Matrix::bdiag(lapply(base$vi, function(v)
    matrix(c(v, .2 * v, .2 * v, v), 2))))
  f <- suppressWarnings(masmr(d, "M", "S", outcome = "endpoint",
    effectsize_name = "yi", studyID = "study", variance = "vi",
    varcov_type = "multilevel", structure = "UN",
    measure = c(a = "SMD", b = "SMD"), tau2 = diag(c(.02, .03)),
    sampling_covariance = V, missing = "em"))
  expect_identical(f$joint$data, f$baseline$data)
  expect_equal(f$missing_data$em$n_units, 48L)
  expect_setequal(names(f$missing_data$em$original_predictors), c("M", "S"))
  completed <- d; completed[c("M", "S")] <- f$missing_data$em$completed_predictors
  direct <- masmr(completed, "M", "S", outcome = "endpoint",
    effectsize_name = "yi", studyID = "study", variance = "vi",
    varcov_type = "multilevel", structure = "UN",
    measure = c(a = "SMD", b = "SMD"), tau2 = diag(c(.02, .03)),
    sampling_covariance = V)
  expect_equal(coef(f$joint), coef(direct$joint), tolerance = 1e-10)
  expect_equal(f$joint$weight_matrix, direct$joint$weight_matrix, tolerance = 1e-10)
})
