test_that("tau_u_computation ignores missing values in unused columns", {
  d <- data.frame(
    study = "S1",
    id = rep(c("a", "b"), each = 8),
    y = rep(c(3, 1, 4, 2, 6, 4, 7, 5), 2),
    phase = rep(rep(c("A", "B"), each = 4), 2)
  )
  variants <- list(
    transform(d, other_outcome = c(NA_real_, rep(1, 15))),
    transform(d, notes = ifelse(id == "b", NA_character_, "ok")),
    transform(d, notes = ifelse(phase == "B", NA_character_, "ok")),
    transform(d, other_outcome = NA_real_)
  )

  for (correction in c("none", "small_sample", "autocorrelation", "both")) {
    expected <- tau_u_computation(
      d, "study", "id", "y", "phase", variance_correction = correction
    )
    for (with_unused in variants) {
      actual <- tau_u_computation(
        with_unused, "study", "id", "y", "phase",
        variance_correction = correction
      )
      expect_equal(actual, expected)
    }
  }
})

test_that("tau_u_computation drops required-column missingness in original order", {
  d <- data.frame(
    study = "S1",
    id = "a",
    y = c(3, 1, 4, 2, 6, 4, 7, 5),
    phase = rep(c("A", "B"), each = 4)
  )
  expected <- tau_u_computation(
    d[-2, ], "study", "id", "y", "phase", variance_correction = "both"
  )
  for (column in names(d)) {
    with_missing <- d
    with_missing[[column]][2] <- NA
    actual <- tau_u_computation(
      with_missing, "study", "id", "y", "phase",
      variance_correction = "both"
    )
    expect_equal(actual, expected)
  }
})

test_that("tau_u_computation is stable to row order when phases are labeled", {
  d1 <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("A", "A", "A", "B", "B", "B")
  )
  d2 <- data.frame(
    study = 1,
    id = "a",
    y = c(4, 5, 6, 1, 2, 3),
    phase = c("B", "B", "B", "A", "A", "A")
  )

  out1 <- tau_u_computation(d1, "study", "id", "y", "phase")
  out2 <- tau_u_computation(d2, "study", "id", "y", "phase")

  expect_equal(out1$Tau_U, out2$Tau_U)
  expect_equal(out1$Tau_U, 2 / 3)
})

test_that("tau_u_computation respects explicit phase_order", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("baseline", "baseline", "baseline", "treatment", "treatment", "treatment")
  )

  out <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    phase_order = c("baseline", "treatment")
  )

  expect_equal(out$Tau_U, 2 / 3)
})

test_that("tau_u_computation errors when a subject is missing a phase", {
  d <- data.frame(
    study = c(1, 1, 1, 1, 2, 2, 2, 2),
    id = c("a", "a", "a", "a", "b", "b", "b", "b"),
    y = c(1, 2, 3, 4, 1, 2, 3, 4),
    phase = c("A", "A", "B", "B", "A", "A", "A", "A")
  )

  expect_error(
    tau_u_computation(d, "study", "id", "y", "phase"),
    "must contain both phases"
  )
})

test_that("tau_u_computation uses NA for empirical variance when baseline is too short", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3),
    phase = c("A", "B", "B")
  )

  out <- tau_u_computation(d, "study", "id", "y", "phase")

  expect_true(is.na(out$v1))
  expect_true(is.finite(out$v2))
  expect_true(is.finite(out$v3))
})

test_that("the two theoretical variance columns remain distinct", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("A", "A", "A", "B", "B", "B")
  )

  out <- tau_u_computation(d, "study", "id", "y", "phase")

  expect_equal(out$v2, mars:::theoretical_tau_u_variance(3, 3))
  expect_false(isTRUE(all.equal(out$v2, out$v3)))
})

test_that("tau_u_computation lets users select original or revised denominator", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("A", "A", "A", "B", "B", "B")
  )

  revised <- tau_u_computation(d, "study", "id", "y", "phase", version = "revised")
  original <- tau_u_computation(d, "study", "id", "y", "phase", version = "original")

  expect_equal(revised$Tau_U, 2 / 3)
  expect_equal(original$Tau_U, 1 / 2)
  expect_false(isTRUE(all.equal(revised$v2, original$v2)))
  expect_false(isTRUE(all.equal(revised$v3, original$v3)))
})

test_that("tau_u_computation lets users turn off baseline trend adjustment", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("A", "A", "A", "B", "B", "B")
  )

  revised <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    version = "revised",
    baseline_trend_adjust = FALSE
  )
  original <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    version = "original",
    baseline_trend_adjust = FALSE
  )

  expect_equal(revised$Tau_U, 1)
  expect_equal(original$Tau_U, 1)
  expect_equal(revised$v2, revised$v3)
  expect_equal(original$v2, original$v3)
  expect_equal(revised$Tau_U, original$Tau_U)
})

test_that("tau_u_computation reports lag-1 autocorrelation", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 3, 4, 5, 6),
    phase = c("A", "A", "A", "B", "B", "B")
  )

  out <- tau_u_computation(d, "study", "id", "y", "phase")

  expect_true("autocorrelation" %in% names(out))
  expect_equal(out$autocorrelation, 1)
  expect_equal(out$variance_correction, "none")
  expect_equal(out$variance_multiplier, 1)
})

test_that("tau_u_computation applies optional variance corrections", {
  d <- data.frame(
    study = 1,
    id = "a",
    y = c(1, 2, 1, 2, 3, 2),
    phase = c("A", "A", "A", "B", "B", "B")
  )

  base <- tau_u_computation(d, "study", "id", "y", "phase")
  small <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    variance_correction = "small_sample"
  )
  auto <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    variance_correction = "autocorrelation"
  )
  both <- tau_u_computation(
    d,
    "study",
    "id",
    "y",
    "phase",
    variance_correction = "both"
  )

  expect_equal(small$variance_multiplier, 6 / 5)
  expect_equal(small$v2, base$v2 * small$variance_multiplier)
  expect_equal(auto$v3, base$v3 * auto$variance_multiplier)
  expect_equal(both$variance_multiplier, small$variance_multiplier * auto$variance_multiplier)
  expect_equal(both$v1, base$v1 * both$variance_multiplier)
})
