prisma_new_counts <- function() {
  c(
    records_identified = 1240,
    records_removed = 210,
    records_screened = 1030,
    records_excluded = 860,
    reports_sought = 170,
    reports_not_retrieved = 14,
    reports_assessed = 156,
    reports_excluded = 120,
    studies_included = 36
  )
}

prisma_updated_counts <- function() {
  c(
    records_identified = 420,
    records_removed = 60,
    records_screened = 360,
    records_excluded = 290,
    reports_sought = 70,
    reports_not_retrieved = 6,
    reports_assessed = 64,
    reports_excluded = 50,
    studies_included = 14,
    previous_reports = 80,
    previous_studies = 22
  )
}

prisma_run_with_png <- function(code) {
  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 1000, height = 750)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)
  force(code)
}

test_that("prisma_diagram returns expected structure for new reviews", {
  out <- prisma_run_with_png(prisma_diagram(prisma_new_counts()))

  expect_true(is.list(out))
  expect_true(all(c("counts", "labels", "review_type") %in% names(out)))
  expect_equal(out$review_type, "new")
  expect_true("studies_included" %in% names(out$counts))
})

test_that("prisma_diagram computes total studies for updated reviews", {
  out <- prisma_run_with_png(
    prisma_diagram(
      prisma_updated_counts(),
      review_type = "updated"
    )
  )

  expect_equal(out$review_type, "updated")
  expect_true("total_studies" %in% names(out$counts))
  expect_equal(out$counts[["total_studies"]], 36)
})

test_that("prisma_diagram accepts one-row data frame and custom labels", {
  dat <- as.data.frame(as.list(prisma_new_counts()), stringsAsFactors = FALSE)

  out <- prisma_run_with_png(
    prisma_diagram(
      counts = dat,
      labels = c(studies_included = "Included studies (final)")
    )
  )

  expect_equal(out$labels[["studies_included"]], "Included studies (final)")
})

test_that("prisma_diagram can hide exclusion boxes without exclusion counts", {
  counts <- c(
    records_identified = 1000,
    records_removed = 150,
    records_screened = 850,
    reports_sought = 120,
    reports_assessed = 100,
    studies_included = 24
  )

  expect_no_error(
    prisma_run_with_png(
      prisma_diagram(
        counts = counts,
        show_exclusion_boxes = FALSE
      )
    )
  )
})

test_that("prisma_diagram validates required updated-review entries", {
  bad <- prisma_updated_counts()
  bad <- bad[names(bad) != "previous_studies"]

  expect_error(
    prisma_run_with_png(prisma_diagram(bad, review_type = "updated")),
    "counts is missing required entries"
  )
})

test_that("prisma_diagram handles long labels with fitted text and styled arrows", {
  long_labels <- c(
    records_identified = "Records identified from databases and registers with supplementary manual searching",
    records_removed = "Records removed before screening due to duplicate and automation-based exclusion checks",
    reports_assessed = "Full-text reports assessed for eligibility using detailed inclusion and exclusion criteria"
  )

  expect_no_error(
    prisma_run_with_png(
      prisma_diagram(
        counts = prisma_new_counts(),
        labels = long_labels,
        box_width = 0.33,
        side_box_width = 0.22,
        wrap_labels = TRUE,
        arrow_length = 0.05,
        font_family = "sans"
      )
    )
  )
})
