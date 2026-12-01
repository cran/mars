test_that("bootstrap summary reports non-missing fixed effect intervals", {
  set.seed(1)
  boot <- replicate_bootstrap(
    number_bootstraps = 3,
    data = school,
    formula = effect ~ 1 + (1 | district/study),
    studyID = "district",
    effectID = NULL,
    sample_size = NULL,
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE"
  )

  s <- compute_alt_stats(boot, type = "bootstrap")

  expect_true("(Intercept)" %in% rownames(s$quantiles))
  expect_false(any(is.na(s$quantiles["(Intercept)", c("2.5%", "50.0%", "97.5%")])))
})

make_alt_replicate <- function(est) {
  list(
    structure = "univariate",
    beta_r = est,
    est_values = list(Tau = est^2),
    QE = est + 1,
    QE_w = est + 2,
    QM = est + 3,
    I2_within = est + 4,
    I2_jackson = est + 5,
    I2_between = est + 6,
    fit_stats = c(AIC = est + 7),
    F_test = est + 8,
    design_matrix = matrix(1, nrow = 2, ncol = 1, dimnames = list(NULL, "(Intercept)"))
  )
}

make_alt_replicate_multi <- function(est_1, est_2) {
  list(
    structure = "univariate",
    beta_r = c(est_1, est_2),
    est_values = list(Tau = est_1^2),
    QE = est_1 + 1,
    QE_w = est_1 + 2,
    QM = est_1 + 3,
    I2_within = est_1 + 4,
    I2_jackson = est_1 + 5,
    I2_between = est_1 + 6,
    fit_stats = c(AIC = est_1 + 7),
    F_test = est_1 + 8,
    design_matrix = matrix(
      c(1, 0, 1, 1),
      nrow = 2,
      ncol = 2,
      dimnames = list(NULL, c("(Intercept)", "x"))
    )
  )
}

make_pub_bias_replicate <- function(est, alpha = 1.2, objective = 10) {
  structure(
    list(
      method = "beta_selection",
      structure = "univariate",
      mars_object = structure(
        list(
          estimator = "MLE",
          formula = stats::as.formula(yi ~ 1)
        ),
        class = "mars"
      ),
      n_effects = 5,
      n_studies = 5,
      coefficients = data.frame(
        term = "(Intercept)",
        estimate = est,
        std_error = 0.1,
        z_value = est / 0.1,
        p_value = 0.05,
        stringsAsFactors = FALSE
      ),
      selection = c(alpha = alpha, beta = 2, tau2 = 0.1),
      objective = objective,
      adjusted_center = est
    ),
    class = "pub_bias"
  )
}

test_that("bootstrap summaries include point estimate and 95% CI", {
  local_mocked_bindings(
    summary_extract = function(...) {
      list(
        object = list(
          structure = "univariate",
          estimation_method = "REML",
          formula = stats::as.formula(effect ~ 1),
          fit_stats = c(AIC = 1)
        ),
        dimensions = list(number_effectsize = 1, number_fixed = 1, number_random = 1),
        correlations = data.frame(term = "intercept", stringsAsFactors = FALSE),
        beta = data.frame(attribute = "(Intercept)", stringsAsFactors = FALSE)
      )
    },
    .package = "mars"
  )

  estimates <- c(0.1, 0.2, 0.3, 0.4)
  reps <- lapply(estimates, make_alt_replicate)
  expected <- as.numeric(stats::quantile(estimates, probs = c(0.5, 0.025, 0.975)))

  boot <- compute_alt_stats(reps, type = "bootstrap")

  expect_true(all(c("point_estimate", "ci_lower", "ci_upper", "bootstrap_se") %in% colnames(boot$summary)))
  expect_equal(boot$summary["(Intercept)", "bootstrap_se"], sd(estimates))
  expect_equal(unname(unlist(boot$summary["(Intercept)", c("point_estimate", "ci_lower", "ci_upper")])), expected)
})

test_that("jackknife summary reports descriptive omission sensitivity", {
  estimates <- c(0.5, 0.6, 0.7, 0.8)
  reps <- lapply(estimates, make_alt_replicate)
  expected <- as.numeric(stats::quantile(estimates, probs = c(0.5, 0.025, 0.975)))

  jack <- compute_alt_stats(reps, type = "jackknife")

  expect_true(all(c("point_estimate", "max_abs_change", "omission_min", "omission_max") %in% colnames(jack$summary)))
  expect_false(any(c("ci_lower", "ci_upper", "jackknife_se") %in% names(jack$summary)))
  expect_true(is.na(jack$summary["(Intercept)", "point_estimate"]))
  expect_equal(unname(unlist(jack$summary["(Intercept)", c("omission_median", "sensitivity_lower", "sensitivity_upper")])), expected)
})

test_that("jackknife uncertainty comparisons retain robust t inference and failed rows", {
  original <- make_alt_replicate(.5)
  original$varcov_beta <- matrix(.01)
  original$robust <- list(vcov = matrix(.04), df = 5, type = "CR2",
    inference = "Satterthwaite")
  omitted <- original
  omitted$beta_r <- .6
  omitted$robust$vcov <- matrix(.09)
  omitted$robust$df <- 4
  error <- structure(list(message = "failed"), class = "mars_resample_error")
  s <- compute_alt_stats(list(study_a = omitted, study_b = error), type = "jackknife",
    original_fit = original, level = .9)
  d <- s$jackknife_comparisons
  robust <- d[d$se_source == "cluster_robust", ]
  expect_equal(robust$ci_lower[1], .6 - qt(.95, 4)*.3)
  expect_equal(robust$original_ci_lower, rep(.5 - qt(.95, 5)*.2, 2))
  expect_equal(robust$se_change[1], .1)
  expect_true(is.na(robust$se[2]))
  expect_equal(robust$original_df, c(5, 5))
  model <- d[d$se_source == "model_based", ]
  expect_equal(model$ci_lower[1], .6 - qnorm(.95)*.1)
  expect_false(any(s$jackknife_uncertainty$complete))
  expect_output(summary(s), "SE and confidence interval comparisons")
  failed <- compute_alt_stats(list(error, error), type = "jackknife", original_fit = original)
  expect_true(all(is.na(failed$jackknife_comparisons$se)))
  expect_true(all(failed$jackknife_uncertainty$n_valid == 0))
  no_original <- compute_alt_stats(list(omitted), type = "jackknife")
  expect_true(all(is.na(no_original$jackknife_comparisons$se_change)))
  expect_equal(no_original$jackknife_comparisons$se, c(.1, .3))
})

test_that("summary works for jackknife and reports jackknife method", {
  local_mocked_bindings(
    summary_extract = function(...) {
      list(
        object = list(
          structure = "univariate",
          estimation_method = "REML",
          formula = stats::as.formula(effect ~ 1),
          fit_stats = c(AIC = 1)
        ),
        dimensions = list(number_effectsize = 1, number_fixed = 1, number_random = 1),
        correlations = data.frame(term = "intercept", stringsAsFactors = FALSE),
        beta = data.frame(attribute = "(Intercept)", stringsAsFactors = FALSE)
      )
    },
    .package = "mars"
  )

  estimates <- c(0.5, 0.6, 0.7, 0.8)
  reps <- lapply(estimates, make_alt_replicate)
  jack <- compute_alt_stats(reps, type = "jackknife")

  expect_s3_class(jack, "mars_boot")
  out <- capture.output(summary(jack))
  expect_true(any(grepl(
    paste0("v ", as.character(utils::packageVersion("mars"))),
    out,
    fixed = TRUE
  )))
  expect_true(any(grepl("Robust Method:", out, fixed = TRUE)))
  expect_true(any(grepl("Jackknife", out, fixed = TRUE)))
})

test_that("plot.mars_boot returns panelled histogram inputs for all coefficients", {
  local_mocked_bindings(
    summary_extract = function(...) {
      list(
        object = list(
          structure = "univariate",
          estimation_method = "REML",
          formula = stats::as.formula(effect ~ x),
          fit_stats = c(AIC = 1)
        ),
        dimensions = list(number_effectsize = 1, number_fixed = 2, number_random = 1),
        correlations = data.frame(term = "intercept", stringsAsFactors = FALSE),
        beta = data.frame(attribute = c("(Intercept)", "x"), stringsAsFactors = FALSE)
      )
    },
    .package = "mars"
  )

  reps <- list(
    make_alt_replicate_multi(0.1, 0.4),
    make_alt_replicate_multi(0.2, 0.5),
    make_alt_replicate_multi(0.3, 0.6),
    make_alt_replicate_multi(0.4, 0.7)
  )
  boot <- compute_alt_stats(reps, type = "bootstrap")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  plotted <- plot(boot)

  expect_true(is.matrix(plotted))
  expect_equal(nrow(plotted), length(reps))
  expect_equal(colnames(plotted), c("(Intercept)", "x"))
})

test_that("alternative-estimation summaries support publication-bias replicates", {
  reps <- list(
    make_pub_bias_replicate(0.2, alpha = 1.1, objective = 9),
    make_pub_bias_replicate(0.3, alpha = 1.3, objective = 10),
    make_pub_bias_replicate(0.4, alpha = 1.5, objective = 11),
    make_pub_bias_replicate(0.5, alpha = 1.7, objective = 12)
  )

  jack <- compute_alt_stats(reps, type = "jackknife")

  expect_s3_class(jack, "mars_boot")
  expect_true("(Intercept)" %in% rownames(jack$summary))
  expect_true("statistic.selection_alpha" %in% rownames(jack$quantiles))
  expect_true("statistic.objective" %in% rownames(jack$quantiles))

  out <- capture.output(summary(jack))
  expect_true(any(grepl("publication_bias\\(beta_selection\\)", out)))
})
