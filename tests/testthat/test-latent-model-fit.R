test_that("model_fit handles lavaan-style latent measurement models", {
  R <- matrix(c(
    1.00, 0.56, 0.72,
    0.56, 1.00, 0.63,
    0.72, 0.63, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("y1", "y2", "y3")

  model <- "F =~ y1 + y2 + y3"
  out <- model_fit(model_input = model, R = R, N = 500)

  expect_true(is.list(out$path_coefficients))
  expect_equal(as.numeric(out$Model[["df"]]), 0)
  expect_equal(out$C_mat, R, tolerance = 1e-3)
  expect_true(any(grepl("F -> y", names(out$path_coefficients[[1]]))))
})

test_that("path_model returns summary output for latent syntax", {
  R <- matrix(c(
    1.00, 0.56, 0.72,
    0.56, 1.00, 0.63,
    0.72, 0.63, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("y1", "y2", "y3")

  model <- "F =~ y1 + y2 + y3"
  beta_vec <- c(0.56, 0.72, 0.63)

  mars_object <- list(
    beta_r = beta_vec,
    varcov_beta = diag(length(beta_vec)) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 500
  )

  out <- path_model(mars_object = mars_object, model = model)
  out_summary <- summary(out, fit_measures = FALSE)

  expect_s3_class(out, "path")
  expect_s3_class(out_summary, "summary.path")
  expect_true("standard_errors" %in% names(out_summary$fixed_coef))
  expect_true(any(out_summary$fixed_coef$predictor == "F"))
  expect_equal(out_summary$fixed_coef$outcome, c("y1", "y2", "y3"))
})

test_that("path models print with the mars method", {
  R <- matrix(c(
    1.00, 0.56, 0.72,
    0.56, 1.00, 0.63,
    0.72, 0.63, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("y1", "y2", "y3")

  mars_object <- list(
    beta_r = c(0.56, 0.72, 0.63),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 500
  )

  out <- path_model(mars_object = mars_object, model = "F =~ y1 + y2 + y3")

  expect_s3_class(out, "mars_path")
  expect_output(print(out), "Results generated with MARS")
  printed <- NULL
  capture.output(printed <- print(out))
  expect_identical(printed, out)
})

test_that("path_model supports average/weighted correlation synthesis options", {
  model <- "F =~ y1 + y2 + y3"

  dat <- data.frame(
    study = rep(c("s1", "s2"), each = 3),
    numID = rep(1:3, times = 2),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45),
    N = c(40, 40, 40,
          200, 200, 200)
  )

  beta_vec <- c(0.45, 0.60, 0.475)
  mars_object <- list(
    beta_r = beta_vec,
    varcov_beta = diag(length(beta_vec)) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 240,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N"
  )

  out_avg <- path_model(
    mars_object = mars_object,
    model = model,
    synthesis_method = "average",
    synthesis_transform = "none",
    pd_adjust = "eigen_clip"
  )
  out_w <- path_model(
    mars_object = mars_object,
    model = model,
    synthesis_method = "weighted",
    synthesis_transform = "fisher_z",
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(out_avg, "path")
  expect_s3_class(out_w, "path")
  expect_equal(unname(diag(out_avg$beta_matrix)), rep(1, 3))
  expect_equal(unname(diag(out_w$beta_matrix)), rep(1, 3))
  expect_true(isTRUE(all.equal(out_avg$beta_matrix, t(out_avg$beta_matrix))))
  expect_true(isTRUE(all.equal(out_w$beta_matrix, t(out_w$beta_matrix))))
  expect_true(out_avg$synthesis$method == "average")
  expect_true(out_w$synthesis$method == "weighted")
  expect_true(out_w$synthesis$transform == "fisher_z")
  expect_true(any(abs(out_avg$beta_matrix - out_w$beta_matrix) > 1e-6))
})

test_that("model_fit reports bounded fit indices and raw counterparts", {
  R <- matrix(c(
    1.00, 0.95, 0.95,
    0.95, 1.00, 0.95,
    0.95, 0.95, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("x1", "x2", "x3")

  model <- "x1 ~ x2 + x3"
  out <- model_fit(model_input = model, R = R, N = 200)

  expect_true(is.finite(out$CFI) || is.na(out$CFI))
  expect_true(is.finite(out$TLI) || is.na(out$TLI))
  if(is.finite(out$CFI)) expect_true(out$CFI >= 0 && out$CFI <= 1)
  if(is.finite(out$TLI)) expect_true(out$TLI >= 0 && out$TLI <= 1)
  expect_true(!is.null(out$fit_index_raw))
  expect_true(!is.null(out$fit_index_flags))
})

test_that("latent delta summaries suppress conditional-only SEs and label them clearly", {
  R <- matrix(c(
    1.00, 0.56, 0.72,
    0.56, 1.00, 0.63,
    0.72, 0.63, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("y1", "y2", "y3")

  mars_object <- structure(list(
    beta_r = c(0.56, 0.72, 0.63),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 500
  ), class = "mars")

  out <- path_model(mars_object = mars_object, model = "F =~ y1 + y2 + y3", fit_method="descriptive")
  out_summary <- summary(out, fit_measures = FALSE)

  expect_true(all(is.na(out_summary$fixed_coef$standard_errors)))
  expect_match(out_summary$se_note, "not reported")
  expect_true(!is.null(out$conditional_var))
})

test_that("latent simulation SEs respond to MARS correlation uncertainty", {
  skip_unless_extended()
  R <- matrix(c(
    1.00, 0.56, 0.72,
    0.56, 1.00, 0.63,
    0.72, 0.63, 1.00
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("y1", "y2", "y3")

  make_summary <- function(scale) {
    mars_object <- structure(list(
      beta_r = c(0.56, 0.72, 0.63),
      varcov_beta = diag(3) * scale,
      est_values = list(Tau = diag(3)),
      variable_names = c("y2_y1", "y3_y1", "y3_y2"),
      sample_size = 500
    ), class = "mars")

    summary(path_model(
      mars_object = mars_object,
      model = "F =~ y1 + y2 + y3",
      se_method = "simulation",
      se_draws = 200,
      se_seed = 1
    ), fit_measures = FALSE)
  }

  small <- make_summary(1e-6)
  large <- make_summary(1e-4)

  expect_true(any(abs(small$fixed_coef$standard_errors - large$fixed_coef$standard_errors) > 1e-6, na.rm = TRUE))
  expect_null(small$se_note)
})
