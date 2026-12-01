robust_test_fit <- local({
  cache <- NULL
  function() {
    if(is.null(cache)) {
      cache <<- mars(
        formula = effect ~ 1 + year,
        data = school,
        studyID = "study",
        variance = "var",
        varcov_type = "univariate",
        structure = "univariate",
        estimation_method = "MLE",
        robustID = "district"
      )
    }
    cache
  }
})

test_that("robust engine defaults to CR2 with Satterthwaite inference", {
  fit <- robust_test_fit()
  robust <- fit$robust

  expect_s3_class(robust, "mars_robust")
  expect_equal(robust$type, "CR2")
  expect_equal(robust$inference, "Satterthwaite")
  expect_equal(length(robust$df), ncol(fit$design_matrix))
  expect_true(all(is.finite(robust$df) & robust$df > 0))
  expect_equal(dim(robust$vcov), rep(ncol(fit$design_matrix), 2))
})

test_that("robust scalar corrections match their definitions", {
  fit <- robust_test_fit()
  robust <- fit$robust
  G <- robust$n_clusters
  N <- nrow(fit$design_matrix)
  p <- ncol(fit$design_matrix)

  expect_equal(robust$vb_1, robust$vb_0 * G / (G - 1), tolerance = 1e-9)
  expect_equal(
    robust$vb_2,
    robust$vb_0 * (G / (G - 1)) * ((N - 1) / (N - p)),
    tolerance = 1e-9
  )
})

test_that("coef, vcov, and confint methods expose robust inference", {
  fit <- robust_test_fit()
  V <- vcov(fit, type = "robust")
  ci <- confint(fit, type = "robust")

  expect_equal(V, as.matrix(fit$robust$vcov))
  expect_equal(names(coef(fit)), colnames(fit$design_matrix))
  expect_equal(rownames(ci), names(coef(fit)))

  se <- sqrt(diag(V))
  critical <- stats::qt(0.975, df = fit$robust$df)
  expect_equal(ci[, 1], coef(fit) - critical * se)
  expect_equal(ci[, 2], coef(fit) + critical * se)
})

test_that("one-parameter HTZ test agrees with squared Satterthwaite t test", {
  fit <- robust_test_fit()
  out <- robust_wald(fit, constraints = 2)
  se <- sqrt(vcov(fit, type = "robust")[2, 2])
  t_stat <- coef(fit)[2] / se

  expect_equal(out$statistic, unname(t_stat^2), tolerance = 1e-8)
  expect_equal(out$df_denom, fit$robust$df[2], tolerance = 1e-8)
})

test_that("robust arguments select alternate covariance and inference", {
  fit <- mars(
    formula = effect ~ 1 + year,
    data = school,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    robustID = "district",
    robust_args = list(type = "CR1S", inference = "naive-t")
  )

  expect_equal(fit$robust$type, "CR1S")
  expect_equal(fit$robust$vcov, fit$robust$vb_2)
  expect_equal(fit$robust$df, rep(fit$robust$n_clusters - 1, 2))
})
