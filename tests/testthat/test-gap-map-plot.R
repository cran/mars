gap_map_long_data <- function() {
  data.frame(
    study = c("S1", "S1", "S2", "S3", "S3", "S4", "S5"),
    effect = c("E1", "E2", "E3", "E4", "E5", "E6", "E7"),
    intervention = c("Tutoring", "Tutoring", "Tutoring", "Coaching", "Coaching", "App", "App"),
    outcome = c("Math", "Math", "Reading", "Math", "Reading", "Reading", "Math"),
    stringsAsFactors = FALSE
  )
}

test_that("gap_map_plot aggregates long-format counts correctly", {
  dat <- gap_map_long_data()

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  out <- gap_map_plot(
    data = dat,
    intervention = "intervention",
    outcome = "outcome",
    study_id = "study",
    effect_id = "effect"
  )

  expect_true(is.list(out))
  expect_true(all(c("data", "x_levels", "y_levels") %in% names(out)))
  expect_true(all(c("intervention", "outcome", "n_studies", "n_effects") %in% names(out$data)))

  cell <- out$data[out$data$intervention == "Tutoring" & out$data$outcome == "Math", ]
  expect_equal(cell$n_studies, 1)
  expect_equal(cell$n_effects, 2)
})

test_that("gap_map_plot supports pre-aggregated counts and switched axes", {
  dat <- data.frame(
    intervention = c("Tutoring", "Tutoring", "Coaching"),
    outcome = c("Math", "Reading", "Math"),
    studies = c(4, 2, 3),
    effects = c(6, 3, 5),
    stringsAsFactors = FALSE
  )

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  out <- gap_map_plot(
    data = dat,
    intervention = "intervention",
    outcome = "outcome",
    n_studies = "studies",
    n_effects = "effects",
    switch_axes = TRUE
  )

  expect_true(all(out$x_levels %in% unique(dat$outcome)))
  expect_true(all(out$y_levels %in% unique(dat$intervention)))
})

test_that("gap_map_plot handles small devices without margin errors", {
  dat <- gap_map_long_data()

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 420, height = 260)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(
    gap_map_plot(
      data = dat,
      intervention = "intervention",
      outcome = "outcome",
      study_id = "study",
      effect_id = "effect"
    )
  )
})

test_that("gap_map_plot leaves room for long labels and an outside legend", {
  dat <- data.frame(
    study = paste0("S", seq_len(8)),
    effect = paste0("E", seq_len(8)),
    intervention = c(
      "Intensive after-school tutoring program",
      "Intensive after-school tutoring program",
      "Digital reading application with coaching",
      "Digital reading application with coaching",
      "Mentoring and family support",
      "Mentoring and family support",
      "Summer bridge instruction",
      "Summer bridge instruction"
    ),
    outcome = c(
      "Standardized mathematics achievement",
      "Reading comprehension and fluency",
      "Standardized mathematics achievement",
      "School attendance and persistence",
      "Reading comprehension and fluency",
      "School attendance and persistence",
      "Standardized mathematics achievement",
      "Reading comprehension and fluency"
    ),
    stringsAsFactors = FALSE
  )

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 630)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(
    gap_map_plot(
      data = dat,
      intervention = "intervention",
      outcome = "outcome",
      study_id = "study",
      effect_id = "effect",
      size_legend_values = c(1, 2, 4),
      main = "Evidence Gap Map with Longer Category Labels"
    )
  )
})

test_that("gap_map_plot spaces large bubble legend keys vertically", {
  expect_equal(gap_legend_y_intersp(c(1, 2)), 1)
  expect_gt(gap_legend_y_intersp(c(1.5, 7)), 3)
  expect_equal(gap_legend_y_intersp(numeric()), 1)
})
