rob_example_data <- function() {
  data.frame(
    study = rep(c("S1", "S2", "S3"), each = 3),
    component = rep(c("Randomization", "Blinding", "Attrition"), times = 3),
    decision = c(
      "Low", "High", "Unclear",
      "low", "uncler", "high",
      "Low risk", "Some concerns", "High risk"
    ),
    stringsAsFactors = FALSE
  )
}

rob_run_with_png <- function(code) {
  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 600)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)
  force(code)
}

test_that("risk_of_bias_plot returns matrix, counts, and percentages", {
  dat <- rob_example_data()

  out <- rob_run_with_png(risk_of_bias_plot(
    data = dat,
    study = "study",
    component = "component",
    decision = "decision"
  ))

  expect_true(is.list(out))
  expect_true(all(c("decision_matrix", "counts", "percentages") %in% names(out)))
  expect_equal(dim(out$decision_matrix), c(3, 3))
  expect_equal(dim(out$counts), c(3, 3))
  expect_equal(dim(out$percentages), c(3, 3))
  expect_true(all(abs(rowSums(out$percentages) - 100) < 1e-8))
})

test_that("risk_of_bias_plot validates complete study-component grid", {
  dat <- rob_example_data()
  dat <- dat[-1, ]

  rob_run_with_png(expect_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision"
    ),
    "Input must include one decision for every study-component pair"
  ))
})

test_that("risk_of_bias_plot rejects unknown decisions", {
  dat <- rob_example_data()
  dat$decision[1] <- "medium"

  rob_run_with_png(expect_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision"
    ),
    "Unknown decision value"
  ))
})

test_that("risk_of_bias_plot plots without error on device", {
  dat <- rob_example_data()

  expect_no_error(
    rob_run_with_png(risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision"
    ))
  )
})

test_that("risk_of_bias_plot handles small devices with margin fallback", {
  dat <- rob_example_data()
  img <- tempfile(fileext = ".png")

  grDevices::png(filename = img, width = 420, height = 260)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision"
    )
  )
})

test_that("risk_of_bias_plot supports separate and horizontal aggregate panels", {
  dat <- rob_example_data()
  img <- tempfile(fileext = ".png")

  grDevices::png(filename = img, width = 900, height = 600)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision",
      plot = "both",
      separate_plots = TRUE,
      aggregate_horizontal = TRUE
    )
  )
  expect_no_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision",
      plot = "aggregate",
      aggregate_horizontal = TRUE
    )
  )
})

test_that("risk_of_bias_plot handles horizontal aggregate plots with top legends", {
  dat <- rob_example_data()
  img <- tempfile(fileext = ".png")

  grDevices::png(filename = img, width = 900, height = 600)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(
    risk_of_bias_plot(
      data = dat,
      study = "study",
      component = "component",
      decision = "decision",
      plot = "aggregate",
      aggregate_horizontal = TRUE,
      aggregate_legend_position = "top"
    )
  )
})
