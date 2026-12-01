test_that("efa_from_synthesis fits EFA from synthesized correlations", {
  dat <- data.frame(
    study = rep(c("s1", "s2"), each = 3),
    numID = rep(1:3, times = 2),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45),
    N = c(40, 40, 40,
          200, 200, 200)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 240,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N"
  ), class = "mars")

  out <- efa_from_synthesis(
    mars_object = mars_object,
    n_factors = 1,
    synthesis_method = "weighted",
    synthesis_transform = "fisher_z",
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(out, "efa_mars")
  expect_true(is.list(out$fit))
  expect_true(is.matrix(out$beta_matrix))
  expect_equal(unname(diag(out$beta_matrix)), rep(1, 3))
  expect_true(out$synthesis$method == "weighted")
  expect_no_error(capture.output(print(out)))
  expect_s3_class(summary(out), "factanal")
})

test_that("cfa_from_synthesis delegates to path_model and preserves synthesis settings", {
  dat <- data.frame(
    study = rep(c("s1", "s2"), each = 3),
    numID = rep(1:3, times = 2),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45),
    N = c(40, 40, 40,
          200, 200, 200)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3)),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 240,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N"
  ), class = "mars")

  out <- cfa_from_synthesis(
    mars_object = mars_object,
    model = "F =~ y1 + y2 + y3",
    synthesis_method = "average",
    synthesis_transform = "none",
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(out, "path")
  expect_s3_class(out, "cfa_mars")
  expect_true(out$synthesis$method == "average")
  expect_true(is.matrix(out$beta_matrix))
  expect_equal(unname(diag(out$beta_matrix)), rep(1, 3))
})
