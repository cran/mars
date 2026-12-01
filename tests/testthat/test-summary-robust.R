test_that("summary extracts robust SEs from current mars fit field", {
  fit <- mars(
    formula = effect ~ 1,
    data = school,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    robustID = "district"
  )

  fit_summary <- summary(fit)

  expect_s3_class(fit_summary, "summary.mars")
  expect_false(is.null(fit[["robust"]]))
  expect_true("beta_robust" %in% names(fit_summary))
  expect_false(is.null(fit_summary[["beta_robust"]]))
  expect_true(all(c("attribute", "estimate", "SE", "z_test", "p_value", "lower", "upper") %in%
                    names(fit_summary[["beta_robust"]])))
})

test_that("robust summary preserves distinct SEs for multiple coefficients", {
  fit <- mars(
    formula = effect ~ 1 + year,
    data = school,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    robustID = "district"
  )

  fit_summary <- summary(fit)
  expected <- sqrt(diag(as.matrix(fit[["robust"]][["vcov"]])))

  expect_length(fit_summary[["beta_robust"]][["SE"]], length(expected))
  expect_equal(fit_summary[["beta_robust"]][["SE"]], expected)
  expect_gt(length(unique(signif(expected, 10))), 1L)
  expect_equal(fit_summary[["beta_robust"]][["df"]], fit$robust$df)
})

test_that("CR1S correction counts all fitted coefficients", {
  fit <- mars(
    formula = effect ~ 1 + year,
    data = school,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    robustID = "district"
  )

  robust <- fit[["robust"]]
  G <- length(unique(fit$data$district))
  N <- nrow(fit$design_matrix)
  p <- ncol(fit$design_matrix)
  expected_ratio <- (N - 1) / (N - p)

  expect_equal(robust$n_coefficients, p)
  expect_equal(robust$n_clusters, G)
  expect_equal(robust$residual_df, G - p)
  expect_equal(robust$vb_2, robust$vb_1 * expected_ratio, tolerance = 1e-10)
})
