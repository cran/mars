local_nma_example_data <- function() {
  data.frame(
    study = c("s1", "s1", "s2", "s3", "s4", "s4", "s5", "s6"),
    trt1 = c("A", "A", "A", "A", "B", "A", "B", "A"),
    trt2 = c("B", "C", "B", "C", "C", "B", "C", "C"),
    yi = c(0.20, 0.42, 0.12, 0.48, 0.26, 0.15, 0.31, 0.44),
    vi = c(0.04, 0.05, 0.03, 0.06, 0.05, 0.04, 0.05, 0.04),
    stringsAsFactors = FALSE
  )
}

test_that("network_contribution_heatmap returns the contribution matrix invisibly", {
  dat <- local_nma_example_data()

  fit <- network_meta(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "multilevel",
    heterogeneity = "common", assume_independent=TRUE,
    estimation_method = "MLE"
  )

  file <- tempfile(fileext = ".png")
  grDevices::png(file, width = 900, height = 700)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  expect_silent({
    out <- network_contribution_heatmap(fit, show_values = FALSE)
  })
  expect_equal(out, fit$contribution_matrix)
})

test_that("network_contribution_heatmap supports unlabeled and titled legends", {
  dat <- local_nma_example_data()

  fit <- network_meta(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "multilevel",
    heterogeneity = "common", assume_independent=TRUE,
    estimation_method = "MLE"
  )

  file <- tempfile(fileext = ".png")
  grDevices::png(file, width = 900, height = 700)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  expect_silent(network_contribution_heatmap(fit, legend_title = NULL))
  expect_silent(network_contribution_heatmap(fit, legend_title = "Association strength"))
})

test_that("reference contributions preserve study shares and the full fitted matrix", {
  dat <- local_nma_example_data()
  fit <- network_meta_coherent(dat,"study","trt1","trt2","yi","vi",
    reference="B",heterogeneity="none",assume_independent=TRUE,diagnostics=FALSE)
  original <- fit$contribution_matrix
  file <- tempfile(fileext=".png")
  grDevices::png(file,width=1000,height=700)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  selected <- network_contribution_heatmap(fit,comparisons="reference")
  keep <- fit$effects$treatment_1=="B" | fit$effects$treatment_2=="B"
  expect_equal(selected,original[keep,,drop=FALSE])
  expect_equal(as.numeric(rowSums(selected)),rep(100,2),tolerance=1e-8)
  expect_identical(fit$contribution_matrix,original)
  expect_equal(network_contribution_heatmap(fit),original)
})
