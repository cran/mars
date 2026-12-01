test_that("residuals.mars returns multiple residual types for univariate fits", {
  fit <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  raw <- residuals(fit, type = "raw")
  pearson <- residuals(fit, type = "pearson")
  studentized <- residuals(fit, type = "studentized")
  whitened <- residuals(fit, type = "whitened")

  expect_equal(length(raw), nrow(fit$data))
  expect_equal(length(pearson), length(raw))
  expect_equal(length(studentized), length(raw))
  expect_equal(length(whitened), length(raw))
  expect_true(any(is.finite(studentized)))
})

test_that("residual_diagnostics reports cluster summaries for multilevel fits", {
  fit <- mars(
    formula = effect ~ 1 + (1 | district/study),
    data = school,
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  rd <- residual_diagnostics(fit)

  expect_s3_class(rd, "mars_residual_diagnostics")
  expect_true(is.data.frame(rd$summary))
  expect_true(is.data.frame(rd$normality))
  expect_true(is.data.frame(rd$heteroscedasticity))
  expect_true(is.data.frame(rd$by_cluster))
  expect_true("district" %in% names(rd$by_cluster))

  s <- summary(fit)
  expect_true("residual_diagnostics" %in% names(s))
  expect_true(is.list(s$residual_diagnostics))
})

test_that("residual_diagnostics reports outcome summaries for multivariate fits", {
  fit <- becker_diagnostic_fit()

  rd <- residual_diagnostics(fit)

  expect_s3_class(rd, "mars_residual_diagnostics")
  expect_true(is.data.frame(rd$by_outcome))
  expect_true("numID" %in% names(rd$by_outcome))
})

test_that("residual diagnostics avoid -Inf summaries when studentized values are unavailable", {
  obj <- structure(list(
    residuals = c(1, 2),
    fitted_values = c(0, 0),
    data = data.frame(outcome = c("a", "b"))
  ), class = "mars")

  rd <- residual_diagnostics(obj)

  expect_true(is.na(rd$summary$mean_abs_studentized))
  expect_true(is.na(rd$summary$max_abs_studentized))
  expect_true(is.na(rd$summary$prop_abs_studentized_gt2))
  expect_true(is.na(rd$summary$prop_abs_studentized_gt3))
  expect_true(all(is.na(rd$by_outcome$mean_abs_studentized)))
})

test_that("plot_residual_panel supports optional fitted jitter", {
  fit <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  out_no_jitter <- plot_residual_panel(fit, fitted_jitter = 0)
  out_jitter <- plot_residual_panel(fit, fitted_jitter = 0.02)

  expect_true(is.data.frame(out_no_jitter))
  expect_equal(out_no_jitter$fitted, out_no_jitter$fitted_plot)
  expect_true(all(out_no_jitter$hist_breaks_used == "Sturges"))
  expect_true(is.data.frame(out_jitter))
  expect_equal(out_jitter$fitted, out_no_jitter$fitted)
  expect_false(isTRUE(all.equal(out_jitter$fitted, out_jitter$fitted_plot)))
})

test_that("plot_residual_panel validates fitted_jitter", {
  fit <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  expect_error(
    plot_residual_panel(fit, fitted_jitter = -0.1),
    "`fitted_jitter` must be a single non-negative finite number."
  )
  expect_error(
    plot_residual_panel(fit, hist_breaks = c("FD", "Sturges")),
    "`hist_breaks` must be 'auto', a hist\\(\\) break rule string, or a single finite number."
  )
  expect_error(
    plot_residual_panel(fit, hist_rug = NA),
    "`hist_rug` must be TRUE or FALSE."
  )
})

test_that("plot_residual_panel allows histogram override", {
  fit <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  out <- plot_residual_panel(fit, hist_breaks = 8, hist_rug = FALSE)

  expect_true(all(out$hist_breaks_used == "8"))
})

test_that("intercept-only diagnostic output omits unavailable trends and stays compact", {
  fit <- mars(school, formula=effect~1+(1|district/study), studyID="district",
    variance="var",varcov_type="multilevel",structure="multilevel",estimation_method="MLE")
  rd <- residual_diagnostics(fit)
  expect_equal(rd$heteroscedasticity$n,56)
  expect_identical(rd$heteroscedasticity$status,"unavailable")
  expect_match(rd$heteroscedasticity$reason,"Fitted values are constant")
  expect_true(is.na(rd$heteroscedasticity$slope))
  expect_identical(rd$normality$status,"available")
  expect_equal(rd$normality$p_value,stats::shapiro.test(residuals(fit,type="whitened"))$p.value)
  output <- capture.output(print(summary(fit)))
  expect_true("Residual Diagnostics:" %in% output)
  expect_true("Normality screen (Shapiro-Wilk, whitened residuals):" %in% output)
  expect_false(any(grepl("Heteroscedasticity screen",output,fixed=TRUE)))
  expect_false(any(grepl("Not available: Fitted values are constant",output,fixed=TRUE)))
  expect_false(any(grepl("corr_abs_raw_fitted",output,fixed=TRUE)))
})

test_that("diagnostics retain estimable trends and explain degenerate inputs", {
  make_object <- function(raw, fitted) structure(list(residuals=raw,fitted_values=fitted,
    weight_matrix=diag(length(raw)),design_matrix=matrix(1,length(raw),1)),class="mars")
  obj <- make_object(c(-.2,.3,-.5,.9,-1.2,1.5),1:6)
  rd <- residual_diagnostics(obj)
  reference <- summary(lm(abs(obj$residuals)~obj$fitted_values))$coefficients
  expect_identical(rd$heteroscedasticity$status,"available")
  expect_equal(rd$heteroscedasticity$slope,unname(reference[2,"Estimate"]))
  expect_equal(rd$heteroscedasticity$p_value,unname(reference[2,"Pr(>|t|)"]))
  constant <- residual_diagnostics(make_object(rep(1,4),1:4))
  expect_identical(constant$normality$status,"unavailable")
  expect_match(constant$normality$reason,"constant")
  constant_output <- capture.output(print_mars_residual_diagnostics(constant))
  expect_false(any(grepl("Normality screen|Heteroscedasticity screen",constant_output)))
  available_output <- capture.output(print_mars_residual_diagnostics(rd))
  expect_true(any(grepl("Heteroscedasticity screen",available_output,fixed=TRUE)))
  expect_match(constant$heteroscedasticity$reason,"Absolute residuals are constant")
  small <- residual_diagnostics(make_object(c(1,2),c(0,1)))
  expect_match(small$normality$reason,"Fewer than three")
  expect_match(small$heteroscedasticity$reason,"Fewer than three")
  missing_fit <- make_object(c(1,2,3),numeric())
  expect_identical(residual_diagnostics(missing_fit)$heteroscedasticity$status,"unavailable")
})
