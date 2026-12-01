nma_resample_example_data <- function() {
  data.frame(
    study = c("s1", "s1", "s2", "s3", "s4", "s4", "s5", "s6"),
    trt1 = c("A", "A", "A", "A", "B", "A", "B", "A"),
    trt2 = c("B", "C", "B", "C", "C", "B", "C", "C"),
    yi = c(0.20, 0.42, 0.12, 0.48, 0.26, 0.15, 0.31, 0.44),
    vi = c(0.04, 0.05, 0.03, 0.06, 0.05, 0.04, 0.05, 0.04),
    stringsAsFactors = FALSE
  )
}

nma_resample_args <- function(dat) {
  list(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE
  )
}

test_that("network bootstrap resamples whole studies and relabels copied blocks", {
  dat <- nma_resample_example_data()
  set.seed(1)
  fit <- bootstrap_network_meta(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE
  )

  expect_s3_class(fit, "nma_mars")
  expect_true(all(grepl("__boot", fit$fit$data$study_id, fixed = TRUE)))
  expect_equal(length(unique(fit$fit$data$study_id)), length(unique(dat$study)))
})

test_that("network jackknife omits whole studies and names replications", {
  dat <- nma_resample_example_data()

  one <- jackknife_network_meta(
    leave_out = "s1",
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE
  )
  expect_s3_class(one, "nma_mars")
  expect_false("s1" %in% one$fit$data$study_id)

  reps <- replicate_network_jackknife(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE,
    future_seed = TRUE
  )
  expect_equal(names(reps), unique(dat$study))
  expect_true(all(vapply(reps, inherits, logical(1), what = "nma_mars")))
})

test_that("network permutation inference rejects unrestricted shuffling", {
  expect_error(network_alt_estimation("permutation"),
               "unsupported")
})

test_that("network resampling summaries align NMA estimates", {
  dat <- nma_resample_example_data()
  set.seed(2)
  boot <- replicate_network_bootstrap(
    number_bootstraps = 3,
    future_seed = TRUE,
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE
  )
  stats <- compute_network_alt_stats(boot)

  expect_s3_class(boot, "nma_resamples")
  expect_s3_class(stats, "nma_boot")
  expect_equal(stats$number_success, 3)
  expect_equal(nrow(stats$moderator_summary), 0)
  expect_true("bootstrap_se" %in% names(stats$summary))
  expect_true("basic_effects.B" %in% rownames(stats$summary))
  expect_true("total.A_vs_C" %in% rownames(stats$summary))
  expect_true(all(c("effect_type", "treatment_1", "treatment_2") %in% names(stats$effects_summary)))
  expect_true(any(stats$effects_summary$effect_type == "total" &
                    stats$effects_summary$treatment_1 == "A" &
                    stats$effects_summary$treatment_2 == "C"))
  expect_true(all(c("2.5%", "50.0%", "97.5%") %in% colnames(stats$quantiles)))

  out <- capture.output(summary(stats))
  expect_true(any(grepl("Network meta-analysis alternative estimation", out, fixed = TRUE)))

  direct_summary <- summary(boot)
  expect_s3_class(direct_summary, "nma_boot")
  expect_equal(direct_summary$robust_type, "bootstrap")
})

test_that("network jackknife summary exposes pairwise sensitivity changes", {
  dat <- nma_resample_example_data()
  jack <- replicate_network_jackknife(
    data = dat,
    study_id = "study",
    treatment_1 = "trt1",
    treatment_2 = "trt2",
    effect = "yi",
    variance = "vi",
    reference = "A",
    model_type = "wls", assume_independent=TRUE,
    future_seed = TRUE
  )
  stats <- summary(jack)
  total <- stats$effects_summary[stats$effects_summary$effect_type == "total", , drop = FALSE]

  expect_s3_class(stats, "nma_boot")
  expect_equal(stats$robust_type, "jackknife")
  expect_true(all(c("treatment_1", "treatment_2", "max_abs_change", "complete") %in% names(total)))
  expect_true(any(total$treatment_1 == "A" & total$treatment_2 == "B"))
  expect_false(any(grepl("^basic_effects\\.", rownames(total))))
})

test_that("network_alt_estimation rejects unsupported permutation inference", {
  expect_error(do.call(network_alt_estimation,
    c(list(type = "permutation", number_permutations = 2),
      nma_resample_args(nma_resample_example_data()))), "unsupported")
})
