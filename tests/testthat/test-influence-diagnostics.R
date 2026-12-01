test_that("influence_diagnostics returns case-level metrics for univariate fits", {
  fit <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  inf <- influence_diagnostics(fit)

  expect_s3_class(inf, "mars_influence_diagnostics")
  expect_true(is.data.frame(inf$influence))
  expect_equal(nrow(inf$influence), nrow(fit$data))
  expect_true(all(c("leverage", "cooks_distance", "studentized", "flagged") %in% names(inf$influence)))
  expect_true(is.data.frame(inf$thresholds))
  expect_true(is.data.frame(inf$top))
})

test_that("influence_diagnostics returns cluster summaries for multilevel fits", {
  fit <- mars(
    formula = effect ~ 1 + (1 | district/study),
    data = school,
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  inf <- influence_diagnostics(fit)

  expect_s3_class(inf, "mars_influence_diagnostics")
  expect_true(is.data.frame(inf$by_cluster))
  expect_true("district" %in% names(inf$by_cluster))
  expect_true(any(inf$influence$flagged %in% c(TRUE, FALSE)))
})

test_that("influence_diagnostics returns outcome summaries for multivariate fits", {
  fit <- becker_diagnostic_fit()

  inf <- influence_diagnostics(fit)

  expect_s3_class(inf, "mars_influence_diagnostics")
  expect_true(is.data.frame(inf$by_outcome))
  expect_true("numID" %in% names(inf$by_outcome))
})

test_that("influence diagnostics use full GLS weights for leverage", {
  X <- cbind(1, c(0, 1, 2))
  W <- matrix(c(
    3, 1, 0.5,
    1, 2, 0.7,
    0.5, 0.7, 1.5
  ), nrow = 3, byrow = TRUE)

  obj <- structure(list(
    residuals = c(0.2, -0.1, 0.3),
    fitted_values = c(0, 0, 0),
    design_matrix = X,
    weight_matrix = W,
    data = data.frame(id = 1:3)
  ), class = "mars")

  inf <- influence_diagnostics(obj)
  h_true <- diag(X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W)

  expect_equal(inf$influence$leverage, h_true, tolerance = 1e-8)
})

test_that("influence diagnostics avoid -Inf grouped summaries when metrics are unavailable", {
  obj <- structure(list(
    residuals = c(1, 2),
    fitted_values = c(0, 0),
    data = data.frame(outcome = c("a", "b"))
  ), class = "mars")

  inf <- influence_diagnostics(obj)

  expect_true(all(is.na(inf$influence$leverage)))
  expect_true(all(is.na(inf$influence$cooks_distance)))
  expect_true(all(is.na(inf$by_outcome$max_abs_studentized)))
  expect_true(all(is.na(inf$by_outcome$max_leverage)))
  expect_true(all(is.na(inf$by_outcome$cook_max)))
})
