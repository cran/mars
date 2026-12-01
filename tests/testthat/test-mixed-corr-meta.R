test_that("mixed_corr_meta returns expected structure", {
  dat <- data.frame(
    yi = c(0.03, 0.12, -0.14, 1.18, 0.26, -0.06, -0.02, -0.32, 0.27, 0.80),
    vi = c(0.0156, 0.0216, 0.0279, 0.1391, 0.1362, 0.0106, 0.0106, 0.0484, 0.0269, 0.0630),
    year = c(1974, 1968, 1971, 1972, 1972, 1969, 1971, 1969, 1969, 1970),
    weeks = c(2, 21, 19, 0, 0, 3, 17, 24, 0, 1),
    setting = c("group", "group", "group", "group", "group", "group", "group", "group", "group", "indiv"),
    tester = c("aware", "aware", "aware", "aware", "blind", "aware", "blind", "aware", "aware", "blind")
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("year", "weeks", "setting", "tester"),
    bootstrap = 100,
    seed = 42
  )

  expect_s3_class(out, "mars_corr")
  expect_equal(nrow(out$corr_matrix), 5)
  expect_equal(ncol(out$corr_matrix), 5)
  expect_true(all(diag(out$corr_matrix) == 1))
  expect_true(isTRUE(all.equal(out$corr_matrix, t(out$corr_matrix))))
  expect_equal(nrow(out$pair_details), 10)
  expect_equal(ncol(out$varcov_matrix), 10)
  expect_equal(nrow(out$varcov_matrix), 10)
  expect_true(is.list(out$mars_object))
  expect_equal(length(out$mars_object$beta_fe), 10)
})

test_that("mixed_corr_meta output can be used directly in path_model", {
  dat <- data.frame(
    yi = c(0.03, 0.12, -0.14, 1.18, 0.26, -0.06, -0.02, -0.32, 0.27, 0.80, 0.54, 0.18),
    vi = c(0.0156, 0.0216, 0.0279, 0.1391, 0.1362, 0.0106, 0.0106, 0.0484, 0.0269, 0.0630, 0.0912, 0.0497),
    year = c(1974, 1968, 1971, 1972, 1972, 1969, 1971, 1969, 1969, 1970, 1970, 1966),
    weeks = c(2, 21, 19, 0, 0, 3, 17, 24, 0, 1, 0, 0),
    setting = c("group", "group", "group", "group", "group", "group", "group", "group", "group", "indiv", "group", "group"),
    tester = c("aware", "aware", "aware", "aware", "blind", "aware", "blind", "aware", "aware", "blind", "blind", "blind")
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("year", "weeks", "setting", "tester"),
    bootstrap = 80,
    seed = 123
  )

  model <- "yi ~ year + weeks + setting + tester"
  fit <- path_model(out, model = model, adjust_se = TRUE)

  expect_s3_class(fit, "path")
  expect_true(is.matrix(fit$beta_matrix))
  expect_true(all(c("yi", "year", "weeks", "setting", "tester") %in% colnames(fit$beta_matrix)))
})

test_that("path_model diagnoses unreliable simulation while retaining usable bootstrap SEs", {
  dat <- data.frame(
    yi = c(0.03, 0.12, -0.14, 1.18, 0.26, -0.06, -0.02, -0.32, 0.27, 0.80, 0.54, 0.18),
    vi = c(0.0156, 0.0216, 0.0279, 0.1391, 0.1362, 0.0106, 0.0106, 0.0484, 0.0269, 0.0630, 0.0912, 0.0497),
    year = c(1974, 1968, 1971, 1972, 1972, 1969, 1971, 1969, 1969, 1970, 1970, 1966),
    weeks = c(2, 21, 19, 0, 0, 3, 17, 24, 0, 1, 0, 0),
    setting = c("group", "group", "group", "group", "group", "group", "group", "group", "group", "indiv", "group", "group"),
    tester = c("aware", "aware", "aware", "aware", "blind", "aware", "blind", "aware", "aware", "blind", "blind", "blind")
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("year", "weeks", "setting", "tester"),
    bootstrap = 120,
    seed = 11
  )

  model <- "yi ~ year + weeks + setting + tester"
  fit_boot <- path_model(out, model = model, adjust_se = TRUE, se_method = "bootstrap", se_draws = 60, se_seed = 1)
  fit_sim <- path_model(out, model = model, adjust_se = TRUE, se_method = "simulation", se_draws = 60, se_seed = 1)

  expect_s3_class(fit_boot, "path")
  expect_s3_class(fit_sim, "path")
  expect_null(fit_boot$computed_var)
  expect_null(fit_sim$computed_var)
  expect_false(out$bootstrap_diagnostics$sufficient)
  expect_match(fit_boot$se_note, "unavailable")
})

test_that("bootstrap correlation draws remain on the raw correlation scale", {
  dat <- data.frame(
    yi = c(0.03, 0.12, -0.14, 1.18, 0.26, -0.06, -0.02, -0.32, 0.27, 0.80, 0.54, 0.18),
    vi = c(0.0156, 0.0216, 0.0279, 0.1391, 0.1362, 0.0106, 0.0106, 0.0484, 0.0269, 0.0630, 0.0912, 0.0497),
    year = c(1974, 1968, 1971, 1972, 1972, 1969, 1971, 1969, 1969, 1970, 1970, 1966),
    weeks = c(2, 21, 19, 0, 0, 3, 17, 24, 0, 1, 0, 0),
    setting = c("group", "group", "group", "group", "group", "group", "group", "group", "group", "indiv", "group", "group"),
    tester = c("aware", "aware", "aware", "aware", "blind", "aware", "blind", "aware", "aware", "blind", "blind", "blind")
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("year", "weeks", "setting", "tester"),
    bootstrap = 120,
    seed = 11,
    use_fisher_z = TRUE
  )

  expect_true(all(abs(out$mars_object$bootstrap_corr_draws) <= 1, na.rm = TRUE))
})

test_that("outcome-ordinal pairs are labeled as weighted fallback methods", {
  set.seed(1)
  dat <- data.frame(
    yi = rnorm(40),
    vi = runif(40, 0.01, 0.1),
    ord = ordered(sample(1:5, 40, TRUE)),
    cont = rnorm(40)
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("ord", "cont"),
    bootstrap = 40,
    seed = 1
  )

  expect_equal(out$method_matrix["yi", "ord"], "weighted_pearson_scores")
  expect_equal(
    out$pair_details$method[out$pair_details$var1 == "yi" & out$pair_details$var2 == "ord"],
    "weighted_pearson_scores"
  )
})

test_that("mixed-correlation path models require explicit num_obs for fit statistics", {
  dat <- data.frame(
    yi = c(0.03, 0.12, -0.14, 1.18, 0.26, -0.06, -0.02, -0.32, 0.27, 0.80, 0.54, 0.18),
    vi = c(0.0156, 0.0216, 0.0279, 0.1391, 0.1362, 0.0106, 0.0106, 0.0484, 0.0269, 0.0630, 0.0912, 0.0497),
    year = c(1974, 1968, 1971, 1972, 1972, 1969, 1971, 1969, 1969, 1970, 1970, 1966),
    weeks = c(2, 21, 19, 0, 0, 3, 17, 24, 0, 1, 0, 0),
    setting = c("group", "group", "group", "group", "group", "group", "group", "group", "group", "indiv", "group", "group"),
    tester = c("aware", "aware", "aware", "aware", "blind", "aware", "blind", "aware", "aware", "blind", "blind", "blind")
  )

  out <- mixed_corr_meta(
    data = dat,
    outcome = "yi",
    variance = "vi",
    moderators = c("year", "weeks", "setting", "tester"),
    bootstrap = 80,
    seed = 123
  )

  fit_default <- path_model(out, model = "yi ~ year + weeks + setting + tester", adjust_se = TRUE)
  sum_default <- summary(fit_default)
  fit_with_n <- path_model(out, model = "yi ~ year + weeks + setting + tester", adjust_se = TRUE, num_obs = 200)

  expect_match(sum_default$fit_note, "Descriptive")
  expect_true(all(is.na(unname(fit_default$fit_measures$fit_index_raw[c("CFI","TLI","RMSEA")]))))
  expect_true(is.na(fit_default$fit_measures$CFI))
  expect_true(is.finite(fit_with_n$fit_measures$SRMR) || is.na(fit_with_n$fit_measures$SRMR))
})
