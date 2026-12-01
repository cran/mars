test_that("missing = 'em' imputes univariate moderator values", {
  set.seed(1)
  dat <- data.frame(
    study = seq_len(40),
    effect = rnorm(40, 0.2, 0.4),
    var = runif(40, 0.01, 0.05),
    mod = rnorm(40)
  )
  dat$mod[c(3, 7, 20)] <- NA_real_

  fit_remove <- mars(
    data = dat,
    formula = effect ~ mod,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    missing = "remove"
  )
  expect_warning(fit_em <- mars(
    data = dat,
    formula = effect ~ mod,
    studyID = "study",
    variance = "var",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    missing = "em"
  ),
    "EM uses deterministic single completion")

  expect_gt(nrow(fit_em$data), nrow(fit_remove$data))
  expect_false(anyNA(fit_em$data$mod))
  expect_true(isTRUE(fit_em$missing_data$em$applied))
})

test_that("missing = 'em' imputes multilevel moderator values", {
  dat <- school
  dat$year_mod <- ave(dat$year, dat$district, FUN = mean)
  dat$year_mod[c(1, 5, 10)] <- NA_real_

  expect_warning(fit_em <- mars(
    data = dat,
    formula = effect ~ year_mod + (1 | district/study),
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE",
    missing = "em"
  ),
    "EM uses deterministic single completion")

  expect_false(anyNA(fit_em$data$year_mod))
  expect_true(isTRUE(fit_em$missing_data$em$applied))
})

test_that("missing = 'em' imputes multivariate moderator values in estimation()", {
  set.seed(2)
  dat <- data.frame(
    study = rep(seq_len(8), each = 2),
    comparison_id = rep(1:2, 8),
    yi = rnorm(16, 0.2, 0.2),
    vi = runif(16, 0.02, 0.06),
    n = sample(30:80, 16, replace = TRUE),
    mod = rep(seq(0.1, 0.8, length.out = 8), each = 2)
  )
  dat$mod[c(2, 9, 14)] <- NA_real_

  fit_remove <- suppressWarnings(estimation(
    effect_name = "yi",
    data = dat,
    studyID = "study",
    effectID = "comparison_id",
    variance = "vi",
    varcov_type = "multilevel",
    structure = "DIAG1",
    multivariate_covs = ~ mod,
    estimation_method = "MLE",
    N = "n",
    missing = "remove"
  ))
  fit_em <- suppressWarnings(estimation(
    effect_name = "yi",
    data = dat,
    studyID = "study",
    effectID = "comparison_id",
    variance = "vi",
    varcov_type = "multilevel",
    structure = "DIAG1",
    multivariate_covs = ~ mod,
    estimation_method = "MLE",
    N = "n",
    missing = "em"
  ))

  expect_gt(nrow(fit_em$data), nrow(fit_remove$data))
  expect_false(anyNA(fit_em$data$mod))
  expect_true(isTRUE(fit_em$missing_data$em$applied))
})

test_that("missing = 'em' stays conformable when non-moderator rows are dropped later", {
  dat <- school
  dat$year_mod <- ave(dat$year, dat$district, FUN = mean)
  dat$year_mod[c(1, 5, 10)] <- NA_real_
  dat$effect[2] <- NA_real_

  expect_warning(fit_em <- mars(
    data = dat,
    formula = effect ~ year_mod + (1 | district/study),
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE",
    missing = "em"
  ),
    "EM uses deterministic single completion")

  expect_s3_class(fit_em, "mars")
  expect_false(anyNA(fit_em$data$year_mod))
  expect_false(anyNA(fit_em$data$effect))
  expect_equal(length(fit_em$Ss), length(unique(fit_em$data$district)))
})

test_that("missing = 'em' uses complete moderators in the imputation model", {
  dat1 <- data.frame(
    mod1 = c(1, 2.3, NA, 3.7, 5.2, NA),
    mod2 = c(10, 20, 30, 40, 50, 60)
  )
  dat2 <- dat1
  dat2$mod2 <- c(10, 20, 35, 40, 50, 65)

  expect_warning(res1 <- em_impute_moderators(dat1, c("mod1", "mod2")),
    "EM uses deterministic single completion")
  expect_warning(res2 <- em_impute_moderators(dat2, c("mod1", "mod2")),
    "EM uses deterministic single completion")

  expect_false(identical(res1$data$mod1, res2$data$mod1))
  expect_true(all(c("mod1", "mod2") %in% res1$info$model_columns))
})
