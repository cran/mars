test_that("lambda tolerance prefers smaller lambda within error tolerance", {
  lambda_grid <- c(1, 0.5, 0.1, 0.05)
  cv_errors <- c(1.3, 1.1, 1.0, 1.0005)

  expect_equal(
    select_lambda_with_tolerance(
      metric_values = cv_errors,
      lambda_grid = lambda_grid,
      tolerance = 0
    ),
    0.1
  )

  expect_equal(
    select_lambda_with_tolerance(
      metric_values = cv_errors,
      lambda_grid = lambda_grid,
      tolerance = 0.001
    ),
    0.05
  )
})

test_that("lambda tolerance works for maximize metrics", {
  lambda_grid <- c(1, 0.5, 0.1, 0.05)
  qm_values <- c(0.2, 0.4, 0.6, 0.5996)

  expect_equal(
    select_lambda_with_tolerance(
      metric_values = qm_values,
      lambda_grid = lambda_grid,
      tolerance = 0.001,
      maximize = TRUE
    ),
    0.05
  )
})

test_that("lambda tolerance validation rejects invalid values", {
  expect_error(
    select_lambda_with_tolerance(
      metric_values = c(1, 2),
      lambda_grid = c(1, 0.5),
      tolerance = -1
    ),
    "single non-negative numeric"
  )
})
