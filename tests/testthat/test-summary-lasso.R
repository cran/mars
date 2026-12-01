make_fake_lasso_fit <- function(lambda = 0.1) {
  list(
    formula = effect ~ 1 + x,
    structure = "univariate",
    random_names = NULL,
    est_values = list(
      Tau = matrix(0.05, nrow = 1, ncol = 1),
      mu = c(0.2, 0.1)
    ),
    beta_r = c(0.2, 0.1),
    varcov_beta = diag(c(0.04, 0.01)),
    fit_stats = data.frame(
      logLik = -10,
      Dev = 20,
      AIC = 24,
      BIC = 25,
      AICc = 26
    ),
    QE = list(value = 2, df = 1, p = 0.15),
    QE_w = NULL,
    QM = list(value = 3, df = 2, p = 0.22),
    I2_within = NULL,
    I2_jackson = NULL,
    I2_between = NULL,
    robust_se = NULL,
    design_matrix = structure(
      matrix(c(1, -1, 1, 0, 1, 1), ncol = 2),
      dimnames = list(NULL, c("(Intercept)", "x"))
    ),
    residuals = c(.05, -.1, .05),
    fitted_values = c(.05, .3, .25),
    effect_size_name = "effect",
    dim_random = NULL,
    estimator = "LASSO",
    lambda = lambda,
    orig_data = data.frame(effect = c(0.1, 0.2, 0.3), x = c(-1, 0, 1))
  )
}

test_that("summary for single LASSO fit reports point estimates and lambda", {
  fit <- structure(make_fake_lasso_fit(), class = "mars")

  expect_silent(fit_summary <- summary(fit))

  expect_s3_class(fit_summary, "summary.mars")
  expect_equal(fit_summary$estimator, "LASSO")
  expect_equal(fit_summary$lambda, 0.1)
  expect_true(all(c("attribute", "estimate") %in% names(fit_summary$beta)))
  expect_false(any(c("SE", "p_value", "z_test", "lower", "upper") %in% names(fit_summary$beta)))
})

test_that("summary handles collections of LASSO fits", {
  fit <- structure(
    list(
      min = make_fake_lasso_fit(lambda = 0.1),
      one_se = make_fake_lasso_fit(lambda = 0.2),
      sample_size = 100L
    ),
    class = "mars"
  )

  expect_silent(fit_summary <- summary(fit))

  expect_type(fit_summary, "list")
  expect_length(fit_summary, 2)
  expect_true(all(vapply(fit_summary, function(x)
    inherits(x$residual_diagnostics, "mars_residual_diagnostics"), logical(1))))
  expect_equal(vapply(fit_summary, function(x)
    x$residual_diagnostics$summary$mean_raw, numeric(1)), c(0, 0))
  expect_true(all(vapply(fit_summary, inherits, logical(1), "summary.mars")))
  expect_equal(vapply(fit_summary, `[[`, numeric(1), "lambda"), c(0.1, 0.2))
  expect_equal(vapply(fit_summary, `[[`, character(1), "lasso_name"), c("min", "one_se"))
})
