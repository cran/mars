test_that("df_to_corr converts rows into named symmetric correlation matrices", {
  data <- data.frame(
    B_C = c(0.2, 0.1),
    A_C = c(0.3, 0.2),
    A_B = c(0.4, 0.5),
    study = c("s1", "s2"),
    stringsAsFactors = FALSE
  )

  out <- df_to_corr(data, variables = c("B_C", "A_C", "A_B"), ID = "study")

  expect_length(out, 2)
  expect_named(out, c("s1", "s2"))

  for (i in seq_along(out)) {
    expect_equal(unname(diag(out[[i]])), rep(1, 3))
    expect_true(isSymmetric(unname(out[[i]])))
    expect_setequal(rownames(out[[i]]), c("A", "B", "C"))
  }

  expect_equal(out[[1]]["A", "B"], 0.4)
  expect_equal(out[[1]]["A", "C"], 0.3)
  expect_equal(out[[1]]["B", "C"], 0.2)

  expect_equal(out[[2]]["A", "B"], 0.5)
  expect_equal(out[[2]]["A", "C"], 0.2)
  expect_equal(out[[2]]["B", "C"], 0.1)
})
