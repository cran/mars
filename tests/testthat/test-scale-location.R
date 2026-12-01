test_that("scale_formula fits univariate scale-location models", {
  dat <- school
  dat$year <- as.numeric(scale(dat$year))
  fit <- mars(
    data = dat,
    formula = effect ~ year,
    scale_formula = ~ year,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  expect_s3_class(fit, "mars")
  expect_false(is.null(fit$scale_formula))
  expect_true(all(c("scale_coefficients", "varcov_scale") %in% names(fit)))
  expect_equal(nrow(fit$scale_coefficients), 2)
  expect_length(fit$est_values$gamma, 2)
  expect_equal(length(fit$est_values$Tau), nrow(fit$data))
  expect_true(all(is.finite(fit$est_values$Tau)))
  expect_true(all(fit$est_values$Tau > 0))

  fit_summary <- summary(fit)
  expect_s3_class(fit_summary, "summary.mars")
  expect_true("scale_beta" %in% names(fit_summary))
  expect_equal(nrow(fit_summary$scale_beta), 2)
  expect_output(print(fit_summary), "I2 \\(General\\)")
})

test_that("scale_formula is rejected outside univariate models", {
  dat <- data.frame(
    study = rep(seq_len(8), each = 2),
    comparison_id = rep(1:2, 8),
    yi = rnorm(16, 0.2, 0.2),
    vi = runif(16, 0.02, 0.06),
    n = sample(30:80, 16, replace = TRUE)
  )

  expect_error(
    estimation(
      effect_name = "yi",
      data = dat,
      studyID = "study",
      effectID = "comparison_id",
      variance = "vi",
      varcov_type = "multilevel",
      structure = "DIAG1",
      scale_formula = ~ 1,
      estimation_method = "MLE",
      N = "n"
    ),
    "supported only for structure = \"univariate\" or \"multilevel\""
  )
})

test_that("scale_formula fits multilevel scale-location models", {
  fit <- mars(
    data = school,
    formula = effect ~ 1 + (1 | district/study),
    scale_formula = ~ 1,
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  expect_s3_class(fit, "mars")
  expect_true(all(c("scale_coefficients", "varcov_scale") %in% names(fit)))
  expect_equal(nrow(fit$scale_coefficients), 2)
  expect_identical(as.character(fit$scale_coefficients$component), c("district", "study"))
  expect_true(is.matrix(fit$est_values$Tau))
  expect_identical(colnames(fit$est_values$Tau), c("district", "study"))
  expect_identical(colnames(fit$est_values$Tau_by_study), c("district", "study"))
  expect_equal(dim(fit$est_values$Tau_by_study), c(length(unique(school$district)), 2))
  expect_true(all(is.finite(fit$est_values$Tau_by_study)))
  expect_true(all(fit$est_values$Tau_by_study > 0))

  fit_summary <- summary(fit)
  expect_s3_class(fit_summary, "summary.mars")
  expect_true("scale_beta" %in% names(fit_summary))
  expect_equal(nrow(fit_summary$scale_beta), 2)
  expect_identical(as.character(fit_summary$scale_beta$component), c("district", "study"))
})

test_that("multilevel scale_formula must be invariant within study cluster", {
  expect_error(
    mars(
      data = school,
      formula = effect ~ 1 + (1 | district/study),
      scale_formula = ~ year,
      studyID = "district",
      variance = "var",
      varcov_type = "multilevel",
      structure = "multilevel",
      estimation_method = "MLE"
    ),
    "study-level invariant"
  )
})

test_that("multilevel scale_formula accepts named per-component formulas", {
  dat <- school
  dat$district_year <- ave(dat$year, dat$district, FUN = min)

  fit <- suppressWarnings(mars(
    data = dat,
    formula = effect ~ 1 + (1 | district/study),
    scale_formula = list(district = ~ 1, study = ~ 1 + district_year),
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  ))

  expect_s3_class(fit, "mars")
  expect_identical(colnames(fit$est_values$Tau), c("district", "study"))
  expect_identical(colnames(fit$est_values$Tau_by_study), c("district", "study"))
  expect_equal(names(fit$est_values$gamma), c("district", "study"))
  expect_named(fit$est_values$gamma$district, "(Intercept)")
  expect_named(fit$est_values$gamma$study, c("(Intercept)", "district_year"))
  expect_equal(as.character(fit$scale_coefficients$component), c("district", "study", "study"))
  expect_equal(as.character(fit$scale_coefficients$attribute), c("(Intercept)", "(Intercept)", "district_year"))
})
