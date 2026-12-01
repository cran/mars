test_that("invert_hessian_robust handles SPD Hessians", {
  H <- diag(c(4, 9))
  out <- mars:::invert_hessian_robust(H)

  expect_true(isTRUE(out$ok))
  expect_identical(out$method, "chol2inv")
  expect_equal(out$se, c(0.5, 1 / 3), tolerance = 1e-8)
  expect_equal(out$scale, 1)
})

test_that("invert_hessian_robust can scale objective Hessian covariance", {
  H <- diag(c(4, 9))
  out <- mars:::invert_hessian_robust(H, scale = 2)

  expect_true(isTRUE(out$ok))
  expect_equal(out$vcov, diag(c(0.5, 2 / 9)), tolerance = 1e-8)
  expect_equal(out$se, sqrt(2) * c(0.5, 1 / 3), tolerance = 1e-8)
  expect_equal(out$scale, 2)
})

test_that("invert_hessian_robust rejects singular curvature", {
  H <- matrix(c(1, 1, 1, 1), nrow = 2)
  out <- mars:::invert_hessian_robust(H)

  expect_false(out$ok)
  expect_identical(out$method,"none")
  expect_true(all(is.na(out$se)))
})

test_that("invert_hessian_robust reports invalid Hessians cleanly", {
  out_bad <- mars:::invert_hessian_robust(matrix(c(1, NA, 0, 1), nrow = 2))
  expect_false(out_bad$ok)
  expect_match(out_bad$message, "finite square matrix")

  out_null <- mars:::invert_hessian_robust(NULL)
  expect_false(out_null$ok)
  expect_match(out_null$message, "NULL")
})

test_that("return_estimates stores hessian diagnostics", {
  expect_warning(
    est <- return_estimates(
      q_f = 1,
      q_r = 1,
      estimated_pars = c(0.1, 0.2),
      hessian = matrix(c(1, 1, 1, 1), nrow = 2),
      structure = "univariate",
      lasso = FALSE
    ),
    "Hessian inversion failed"
  )

  expect_named(est, c("mu", "Tau", "Tau_by_study", "gamma", "hessian_beta", "hessian_tau", "hessian_gamma", "hessian_info"))
  expect_true(is.list(est$hessian_info))
  expect_true(est$hessian_info$method %in% c("chol2inv", "none"))
  expect_equal(est$hessian_info$scale, 2)
})
