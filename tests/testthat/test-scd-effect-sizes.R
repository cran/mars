scd_continuous <- data.frame(
  study = rep("S1", 12),
  case = rep(c("A", "B"), each = 6),
  phase = rep(rep(c("baseline", "intervention"), each = 3), 2),
  time = rep(1:6, 2),
  outcome = c(1, 2, 2, 4, 5, 5, 2, 2, 3, 5, 5, 6)
)

test_that("BC-SMD returns a corrected estimate and variance for replicated AB data", {
  out <- bc_smd_computation(scd_continuous, "study", "case", "outcome", "phase")
  expect_equal(nrow(out), 1)
  expect_equal(out$metric, "BC-SMD")
  expect_true(is.finite(out$yi))
  expect_true(is.finite(out$vi))
  expect_gt(out$yi, 0)
})

test_that("BC-SMD requires replicated cases", {
  one_case <- scd_continuous[scd_continuous$case == "A", ]
  expect_error(
    bc_smd_computation(one_case, "study", "case", "outcome", "phase"),
    "at least two cases"
  )
})

test_that("LRR uses the log ratio of phase means and delta variance", {
  dat <- data.frame(
    study = "S1", case = "A", phase = rep(c("A", "B"), each = 3),
    outcome = c(2, 3, 4, 4, 6, 8)
  )
  out <- log_response_ratio_computation(dat, "study", "case", "outcome", "phase")
  expect_equal(out$yi, log(mean(c(4, 6, 8)) / mean(c(2, 3, 4))))
  expect_true(is.finite(out$vi))
  expect_error(
    log_response_ratio_computation(transform(dat, outcome = c(0, 3, 4, 4, 6, 8)),
                                   "study", "case", "outcome", "phase"),
    "positive"
  )
})

test_that("NAP handles ties and returns a tie-corrected variance", {
  dat <- data.frame(
    study = "S1", case = "A", phase = rep(c("A", "B"), each = 2),
    outcome = c(1, 2, 2, 3)
  )
  out <- nap_computation(dat, "study", "case", "outcome", "phase")
  expect_equal(out$yi, 0.875)
  expect_true(is.finite(out$vi))
  out_decrease <- nap_computation(dat, "study", "case", "outcome", "phase",
                                 improvement = "decrease")
  expect_equal(out_decrease$yi, 0.125)
})

test_that("IRD uses binary risk-difference variance and validates coding", {
  dat <- data.frame(
    study = "S1", case = "A", phase = rep(c("A", "B"), each = 4),
    outcome = c(0, 0, 1, 0, 1, 1, 1, 1)
  )
  out <- ird_computation(dat, "study", "case", "outcome", "phase")
  expect_equal(out$yi, 0.75)
  expect_equal(out$vi, 0.25 * 0.75 / 4)
  expect_error(
    ird_computation(transform(dat, outcome = outcome + 1), "study", "case", "outcome", "phase"),
    "coded 0/1"
  )
})

test_that("level/slope effects return two model-based estimates", {
  dat <- data.frame(
    study = "S1", case = "A", time = 1:10,
    phase = rep(c("A", "B"), each = 5),
    outcome = c(1, 2, 3, 4, 5, 8, 10, 12, 14, 16)
  )
  out <- level_slope_computation(dat, "study", "case", "outcome", "phase", "time")
  expect_equal(out$effect_id, c("level_change", "slope_change"))
  expect_true(all(is.finite(out$yi)))
  expect_true(all(is.finite(out$vi)))
  expect_true(is.finite(out$cov_level_slope[1]))

  out_ar1 <- level_slope_computation(dat, "study", "case", "outcome", "phase", "time",
                                     correlation = "ar1")
  expect_equal(out_ar1$correlation, c("ar1", "ar1"))
  expect_true(all(is.finite(out_ar1$vi)))
})

test_that("level/slope requires an ordered AB transition", {
  dat <- data.frame(
    study = "S1", case = "A", time = 1:8,
    phase = c("A", "A", "B", "B", "A", "B", "B", "B"),
    outcome = 1:8
  )
  expect_error(
    level_slope_computation(dat, "study", "case", "outcome", "phase", "time"),
    "baseline times"
  )
})
