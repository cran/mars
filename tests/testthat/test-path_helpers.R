test_that("path_regression_coef and path_multiple_r2 compute expected values", {
  R <- matrix(c(
    1.0, 0.2, 0.3,
    0.2, 1.0, 0.4,
    0.3, 0.4, 1.0
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("A", "B", "C")

  coef <- path_regression_coef("C ~ A + B", R)[[1]]
  expect_named(coef, c("A -> C", "B -> C"))
  expect_equal(unname(coef), c(0.2291667, 0.3541667), tolerance = 1e-6)

  r2 <- path_multiple_r2("C ~ A + B", R)
  expect_named(r2, "C")
  expect_equal(as.numeric(r2), 0.2104167, tolerance = 1e-6)
})

test_that("path_regression_coef and path_multiple_r2 fail for unknown variable names", {
  R <- matrix(c(
    1.0, 0.2, 0.3,
    0.2, 1.0, 0.4,
    0.3, 0.4, 1.0
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("A", "B", "C")

  expect_error(path_regression_coef("C ~ A + D", R), "does not match")
  expect_error(path_multiple_r2("C ~ A + D", R), "does not match")
})

test_that("path_implied_matrices reconstructs observed correlation matrix for recursive model", {
  R <- matrix(c(
    1.0, 0.2, 0.3,
    0.2, 1.0, 0.4,
    0.3, 0.4, 1.0
  ), nrow = 3, byrow = TRUE)
  colnames(R) <- rownames(R) <- c("A", "B", "C")

  model <- "C ~ A + B"
  out <- path_implied_matrices(model, R)

  expect_equal(out$C_mat, R, tolerance = 1e-8)
  expect_equal(out$df, 0)
  expect_equal(out$num_freePar, 6)
  expect_equal(out$Mul_R2[["C"]], path_multiple_r2(model, R)[["C"]], tolerance = 1e-10)
})
