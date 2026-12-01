test_that("hsmd returns expected structure for bundled example data", {
  out <- hsmd(
    data = hsmd_example_1,
    mT = mT, sdT = sdT, nT = nT,
    mC = mC, sdC = sdC, nC = nC,
    study = Study
  )

  expect_s3_class(out, "hsmd")
  expect_equal(out$summary$method, c("SMD", "HSMD_25", "HSMD_50", "HSMD_75"))
  expect_equal(nrow(out$summary), 4)
  expect_equal(nrow(out$effect_sizes), nrow(hsmd_example_1))
  expect_equal(
    names(out$effect_sizes),
    c("d", "vd", "g", "vg", "d25", "vd25", "g25", "vg25",
      "d50", "vd50", "g50", "vg50", "d75", "vd75", "g75", "vg75")
  )
  expect_true(all(is.finite(out$summary$est)))
  expect_true(all(is.finite(out$summary$se)))
  expect_true(all(is.finite(out$summary$tau2)))
  expect_true(all(out$summary$I2 >= 0))
  expect_true(all(c("cv_treatment", "cv_control") %in% names(out$data)))
})

test_that("hsmd works for second bundled example and preserves quantile labels", {
  expect_warning(out <- hsmd(
    data = hsmd_example_2,
    mT = mT, sdT = sdT, nT = nT,
    mC = mC, sdC = sdC, nC = nC,
    study = Study
  ), "Negative means: verify a meaningful ratio-scale origin")

  expect_equal(unname(out$quantiles), c(0.25, 0.50, 0.75))
  expect_equal(names(out$quantiles), c("25", "50", "75"))
  expect_true(out$summary$est[[1]] > 0)
  expect_equal(length(out$models), 4)
  expect_true(all(vapply(out$models, inherits, logical(1), what = "mars")))
})

test_that("hsmd fits multivariate SMD-style models", {
  dat <- hsmd_example_1[rep(seq_len(nrow(hsmd_example_1)), each = 2), ]
  dat$Study <- rep(seq_len(nrow(hsmd_example_1)), each = 2)
  dat$effect <- rep(1:2, nrow(hsmd_example_1))
  dat$N <- dat$nT + dat$nC
  dat$mT <- dat$mT + ifelse(dat$effect == 2, 0.5, 0)

  out <- hsmd(
    data = dat,
    mT = mT, sdT = sdT, nT = nT,
    mC = mC, sdC = sdC, nC = nC,
    study = Study,
    structure = "DIAG1",
    effectID = effect,
    sample_size = N,
    varcov_type = "multilevel",
    estimation_method = "MLE"
  )

  expect_s3_class(out, "hsmd")
  expect_equal(out$structure, "DIAG1")
  expect_true(nrow(out$summary) > length(out$models))
  expect_true(all(vapply(out$models, inherits, logical(1), what = "mars")))
})

test_that("hsmd can compute CV benchmarks within groups", {
  dat <- hsmd_example_1
  dat$outcome <- rep(c("a", "b"), length.out = nrow(dat))

  out <- hsmd_effect_sizes(
    data = dat,
    mT = mT, sdT = sdT, nT = nT,
    mC = mC, sdC = sdC, nC = nC,
    cv_by = outcome
  )

  expect_equal(nrow(out$cv_benchmarks$treatment), 2)
  expect_true(all(c("d25", "vd50", "g75") %in% names(out$effect_sizes)))
})
