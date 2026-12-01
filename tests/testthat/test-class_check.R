test_that("mars() returns mars object and summary.mars output", {
  fit <- mars(
    formula = effect ~ 1 + (1 | district/study),
    data = school, studyID = "district",
    variance = "var", varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  expect_s3_class(fit, "mars")

  fit_summary <- summary(fit)
  expect_s3_class(fit_summary, "summary.mars")
  expect_true(all(c("fit_measures", "beta", "tau2_cor") %in% names(fit_summary)))

  expect_no_error(capture.output(print(fit_summary)))
})
