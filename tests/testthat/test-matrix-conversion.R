test_that("matrix_to_lower_vector uses column-major lower-triangle order", {
  x <- matrix(
    c(1, 2, 3,
      2, 4, 5,
      3, 5, 6),
    nrow = 3
  )

  expect_identical(mars:::matrix_to_lower_vector(x), c(2, 3, 5))
  expect_identical(
    mars:::matrix_to_lower_vector(x, diag = TRUE),
    c(1, 2, 3, 4, 5, 6)
  )
})

test_that("lower_vector_to_symmetric constructs the expected matrix", {
  expected <- matrix(
    c(NA, 2, 3,
      2, NA, 5,
      3, 5, NA),
    nrow = 3
  )

  expect_identical(
    mars:::lower_vector_to_symmetric(c(2, 3, 5)),
    expected
  )

  expected_with_diagonal <- matrix(
    c(1, 2, 3,
      2, 4, 5,
      3, 5, 6),
    nrow = 3
  )
  expect_identical(
    mars:::lower_vector_to_symmetric(c(1, 2, 3, 4, 5, 6), diag = TRUE),
    expected_with_diagonal
  )
})

test_that("matrix conversion helpers preserve missing values and round trip", {
  x <- matrix(
    c(1, NA_real_, 0.3,
      NA_real_, 1, -0.2,
      0.3, -0.2, 1),
    nrow = 3
  )

  vector <- mars:::matrix_to_lower_vector(x)
  reconstructed <- mars:::lower_vector_to_symmetric(vector)
  diag(reconstructed) <- diag(x)

  expect_identical(reconstructed, x)
})

test_that("lower_vector_to_symmetric supports reordered elements", {
  expected <- matrix(
    c(NA, 20, 30,
      20, NA, 10,
      30, 10, NA),
    nrow = 3
  )

  expect_identical(
    mars:::lower_vector_to_symmetric(
      c(10, 20, 30),
      order = c(3, 1, 2)
    ),
    expected
  )
})

test_that("matrix conversion helpers validate their inputs", {
  expect_error(
    mars:::matrix_to_lower_vector(matrix(1:6, nrow = 2)),
    "square matrix-like object",
    fixed = TRUE
  )
  expect_error(
    mars:::matrix_to_lower_vector(diag(2), diag = NA),
    "must be TRUE or FALSE",
    fixed = TRUE
  )
  expect_error(
    mars:::lower_vector_to_symmetric(1:2),
    "incompatible with a symmetric matrix",
    fixed = TRUE
  )
  expect_error(
    mars:::lower_vector_to_symmetric(1:3, order = c(1, 1, 3)),
    "must be a permutation",
    fixed = TRUE
  )
  expect_error(
    mars:::lower_vector_to_symmetric(1:3, order = c(1, 2, 2.5)),
    "must be a permutation",
    fixed = TRUE
  )
})
