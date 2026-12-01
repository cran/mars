test_that("publication_bias fits beta selection model for univariate mars objects", {
  out <- bcg_publication_bias_fit()

  expect_s3_class(out, "pub_bias")
  expect_equal(out$method, "beta_selection")
  expect_true(all(c("alpha", "beta", "tau2") %in% names(out$selection)))
  expect_true(all(is.finite(unname(out$selection))))
  expect_true(all(unname(out$selection) > 0))
  expect_true(is.finite(out$objective))
  expect_true("standard_error_note" %in% names(out))
  expect_true("opg_info" %in% names(out))
  expect_true(is.matrix(out$vcov))
  expect_equal(sqrt(diag(out$vcov))[seq_len(nrow(out$coefficients))], out$coefficients$std_error)
  expect_true(is.data.frame(out$adjusted_vs_unadjusted))
  expect_true(nrow(out$adjusted_vs_unadjusted) == nrow(out$coefficients))
  expect_true(all(c(
    "term", "unadjusted_estimate", "estimate", "estimate_diff",
    "percent_change", "direction_changed", "ci_overlap"
  ) %in% names(out$adjusted_vs_unadjusted)))
  expect_true(is.list(out$egger_test))
  expect_true(isTRUE(out$egger_test$ok))
  expect_true(is.finite(out$egger_test$p_value))

  s <- summary(out)
  expect_s3_class(s, "summary.pub_bias")
  expect_true("egger_test" %in% names(s))
  expect_true("adjusted_vs_unadjusted" %in% names(s))
  expect_no_error(capture.output(print(s)))
})

test_that("publication-bias extraction uses model metadata rather than bundled-data column names", {
  dat <- school
  names(dat)[names(dat) == "district"] <- "cluster_id"
  names(dat)[names(dat) == "study"] <- "paper_id"
  names(dat)[names(dat) == "effect"] <- "estimate_value"
  names(dat)[names(dat) == "var"] <- "sampling_variance"

  fit <- mars(
    formula = estimate_value ~ 1 + (1 | cluster_id / paper_id),
    data = dat,
    studyID = "cluster_id",
    variance = "sampling_variance",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  extracted <- pb_extract_model_inputs(fit)
  expect_equal(extracted$n_studies, length(unique(dat$cluster_id)))
  expect_equal(extracted$vi, dat$sampling_variance)
  expect_false("study" %in% names(fit$data))
  expect_false("var" %in% names(fit$data))
})

test_that("publication_bias beta-selection returns a plotted weight profile", {
  out <- bcg_publication_bias_fit()

  expect_true(is.data.frame(out$selection_weights))
  expect_true(all(c("model", "p_value", "weight") %in% names(out$selection_weights)))
  expect_equal(unique(out$selection_weights$model), "beta_selection")
  expect_true(nrow(out$selection_weights) >= 5)
  expect_true(all(is.finite(out$selection_weights$weight)))
  expect_true(all(out$selection_weights$weight > 0))
})

test_that("publication_bias beta-selection uses unnormalized beta kernel weights", {
  out <- bcg_publication_bias_fit()

  alpha <- unname(out$selection[["alpha"]])
  beta_shape <- unname(out$selection[["beta"]])
  expected <- with(out$selection_weights, p_value^(alpha - 1) * (1 - p_value)^(beta_shape - 1))

  expect_equal(out$p_value_min, 1e-5)
  expect_equal(out$selection_weights$weight, expected / max(expected), tolerance = 1e-10)
})

test_that("publication_bias stores intercept/reference center for moderator fits", {
  fit <- mars(
    formula = yi ~ year,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )

  out <- publication_bias(
    fit,
    method = "beta_selection",
    maxit = 300,
    integration_control=list(rel_tol=1e-10)
  )

  intercept_idx <- which(out$coefficients$term == "(Intercept)")
  expect_equal(length(intercept_idx), 1L)
  expect_true(is.finite(out$adjusted_center))
  expect_equal(out$adjusted_center, out$coefficients$estimate[intercept_idx])

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(funnel_plot(out, center = "adjusted"))
})

test_that("publication_bias rejects correlated multilevel fits before optimization", {
  fit <- mars(
    formula = effect ~ 1 + (1 | district/study),
    data = school,
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  for(method in c("beta_selection", "beta_binomial", "logistic_selection")) {
    expect_error(publication_bias(fit, method = method),
                 "Correlated outcome blocks with connected components larger than two", fixed = TRUE)
  }
})

test_that("publication_bias rejects correlated multivariate fits before optimization", {
  fit <- becker_diagnostic_fit()

  for(method in c("beta_selection", "beta_binomial", "logistic_selection")) {
    expect_error(publication_bias(fit, method = method),
                 "Correlated outcome blocks with connected components larger than two", fixed = TRUE)
  }
})

test_that("publication_bias respects custom p_value_min for supported scalar fits", {
  p_value_min <- 0.02

  fit_uni <- mars(
    formula = yi ~ 1,
    data = bcg,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE"
  )
  out_uni <- publication_bias(
    fit_uni,
    method = "beta_selection",
    p_value_tail = "right",
    p_value_min = p_value_min,
    maxit = 300,
    integration_control=list(rel_tol=1e-10)
  )

  for(out in list(out_uni)) {
    expect_equal(out$p_value_min, p_value_min)
    expect_true(all(out$model_data$p_value >= p_value_min - 1e-12))
    expect_true(all(out$model_data$p_value <= 1 - p_value_min + 1e-12))
  }
})

test_that("publication_bias fits beta-binomial model and returns bin weights", {
  out <- bcg_publication_bias_fit("beta_binomial")

  expect_s3_class(out, "pub_bias")
  expect_equal(out$method, "beta_binomial")
  expect_true("n_bins" %in% names(out$selection))
  expect_equal(as.integer(out$selection[["n_bins"]]), 8L)
  expect_true(is.data.frame(out$selection_weights))
  expect_equal(nrow(out$selection_weights), 8)
  expect_true(all(out$selection_weights$weight > 0))
  expect_true(abs(sum(out$selection_weights$weight) - 1) < 1e-6)
})

test_that("publication_bias uses the specified covariance without a maximum-SE heuristic", {
  out_sel <- bcg_publication_bias_fit()
  out_bin <- bcg_publication_bias_fit("beta_binomial")

  expect_true(is.list(out_sel$opg_info))
  expect_true(isTRUE(out_sel$opg_info$ok))
  expect_true(is.list(out_bin$opg_info))
  expect_true(isTRUE(out_bin$opg_info$ok))

  expect_equal(out_sel$coefficients$std_error[1],out_sel$hessian_info$se[1])
  expect_equal(out_bin$coefficients$std_error[1],out_bin$hessian_info$se[1])
  expect_match(out_sel$standard_error_note,"inverse observed Hessian")
  expect_match(out_bin$standard_error_note,"inverse observed Hessian")
})

test_that("funnel_plot works for pub_bias objects and publication_bias shortcut", {
  fit <- bcg_publication_bias_parent()
  out <- bcg_publication_bias_fit()

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(funnel_plot(out))
  expect_no_error(selection_plot(out))
  expect_no_error(plot(out, type = "selection"))
  expect_no_error(publication_bias(
    fit,
    method = "beta_binomial",
    n_bins = 3,
    starts = 1,
    funnel_plot = TRUE,
    funnel_args = list(main = "Funnel Test"),
    maxit = 200,
    integration_control=list(rel_tol=1e-10)
  ))
})

test_that("selection_plot works for beta-binomial and logistic publication-bias fits", {
  out_bb <- bcg_publication_bias_fit("beta_binomial")
  out_logit <- bcg_publication_bias_fit("logistic_selection")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(selection_plot(out_bb))
  expect_no_error(selection_plot(out_logit))
  expect_no_error(plot(out_bb, type = "selection"))
  expect_no_error(plot(out_logit, type = "selection"))
})

test_that("publication_bias rejects unsupported dots and points users to control", {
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
    publication_bias(
      fit,
      method = "beta_selection",
      maxit = 100,
      integration_control=list(rel_tol=1e-10),
      reltol = 1e-8
    ),
    "use control for optim controls",
    fixed = TRUE
  )
})
