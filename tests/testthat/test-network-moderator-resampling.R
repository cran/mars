network_moderator_args <- function() list(
  data = data.frame(study = 1:6, a = "A", b = "B", x = 1:6,
    y = c(.1, .3, .2, .6, .5, .9), v = .1),
  study_id = "study", treatment_1 = "a", treatment_2 = "b", effect = "y",
  variance = "v", moderators = ~x, diagnostics = FALSE)

test_that("network moderator bootstrap distributions match independent weighted fits", {
  args <- network_moderator_args()
  reps <- do.call(replicate_network_bootstrap,
    c(args, list(number_bootstraps = 4, future_seed = 4L)))
  s <- compute_network_alt_stats(reps)
  beta <- vapply(reps, function(fit) unname(coef(stats::lm(y ~ x,
    data = fit$refit_args$data, weights = 1/v))[2]), numeric(1))
  point <- unname(coef(stats::lm(y ~ x, data = args$data, weights = 1/v))[2])
  expect_equal(s$moderator_summary$point_estimate, point)
  expect_equal(s$moderator_summary$bootstrap_se, sd(beta))
  expect_equal(s$moderator_summary$ci_lower, unname(quantile(beta, .025)))
  expect_equal(s$moderator_summary$ci_upper, unname(quantile(beta, .975)))
  id <- rownames(s$moderator_summary)
  expect_equal(s$boot_repl[[id]], beta)
  expect_equal(unname(s$quantiles[id, ]), unname(quantile(beta, c(.025, .5, .975))))
  expect_equal(s$summary["fit_stats.logLik", "bootstrap_se"], sd(s$boot_repl[["fit_stats.logLik"]]))
  expect_true(id %in% s$model_information$beta$attribute)
  expect_output(print(s), "Moderator coefficients")
  failed <- reps; failed[[1]] <- structure(list(message = "failed"), class = "nma_resample_error")
  incomplete <- compute_network_alt_stats(failed)$moderator_summary
  expect_equal(incomplete$n_valid, 3)
  expect_false(incomplete$sufficient)
  expect_true(is.na(incomplete$bootstrap_se))
  expect_true(is.na(incomplete$ci_lower))
})

test_that("network jackknife compares leave-out sensitivity and fitted uncertainty", {
  args <- network_moderator_args()
  reps <- do.call(replicate_network_jackknife, args)
  s <- compute_network_alt_stats(reps)
  point <- unname(coef(stats::lm(y ~ x, data = args$data))[2])
  beta <- vapply(seq_len(nrow(args$data)), function(i)
    unname(coef(stats::lm(y ~ x, data = args$data[-i, ]))[2]), numeric(1))
  expect_equal(s$moderator_summary$point_estimate, point)
  expect_equal(s$jack_repl[[rownames(s$moderator_summary)]], beta)
  expect_equal(s$omission_changes[[rownames(s$moderator_summary)]], beta - point)
  expect_identical(rownames(s$omission_changes), as.character(1:6))
  expect_equal(s$moderator_summary$max_abs_change, max(abs(beta - point)))
  expect_equal(s$moderator_summary$omission_min, min(beta))
  expect_equal(s$moderator_summary$omission_max, max(beta))
  expect_true(s$moderator_summary$complete)
  expect_false(any(c("bootstrap_se", "jackknife_se", "ci_lower", "ci_upper") %in% names(s$moderator_summary)))
  expect_output(print(s), "ranges are descriptive")
  comparison <- s$jackknife_comparisons
  comparison <- comparison[comparison$parameter == rownames(s$moderator_summary), ]
  expected_se <- vapply(1:6, function(i) {
    X <- model.matrix(~x, args$data[-i, ])
    sqrt(solve(crossprod(X)/.1)[2, 2])
  }, numeric(1))
  expect_equal(comparison$se, expected_se)
  expect_equal(comparison$ci_lower, beta - qnorm(.975)*expected_se)
  expect_equal(comparison$ci_lower_change, comparison$ci_lower - comparison$original_ci_lower)
  expect_equal(comparison$ci_upper, beta + qnorm(.975)*expected_se)
  expect_identical(comparison$omitted_unit, as.character(1:6))
  failed <- reps; failed[["2"]] <- structure(list(message = "failed"), class = "nma_resample_error")
  incomplete <- compute_network_alt_stats(failed)
  expect_equal(incomplete$moderator_summary$n_valid, 5)
  expect_false(incomplete$moderator_summary$complete)
  expect_equal(incomplete$moderator_summary$max_abs_change, max(abs(beta[-2] - point)))
  expect_true(all(is.na(incomplete$omission_changes["2", ])))
  failed_rows <- incomplete$jackknife_comparisons[incomplete$jackknife_comparisons$omitted_unit == "2", ]
  expect_true(all(is.na(failed_rows$se)))
  expect_true(all(is.na(failed_rows$ci_lower)))
  uncertainty <- incomplete$jackknife_uncertainty
  moderator <- uncertainty[uncertainty$parameter == rownames(s$moderator_summary), ]
  expect_equal(moderator$n_valid, 5)
  expect_false(moderator$complete)
  expect_equal(moderator$max_abs_se_change,
    max(abs(comparison$se_change[-2])))
  # Reuse a fitted object to check CR1 t critical values without another refit.
  cr1 <- reps[[1]]
  cr1$inference <- "CR1"; cr1$df <- 4
  cr1$fit_coefficients$df <- 4
  cr1$effects$total_df <- 4
  cr1_rows <- mars:::nma_resample_inference(cr1, .9)
  cr1_moderator <- cr1_rows[cr1_rows$parameter == rownames(s$moderator_summary), ]
  expect_equal(cr1_moderator$ci_lower,
    cr1_moderator$estimate - qt(.95, 4)*cr1_moderator$se)
  expect_identical(cr1_moderator$se_source, "cluster_robust_CR1")
})

test_that("factor moderator identities retain outcome and time coordinates", {
  d <- expand.grid(study = 1:6, outcome = c("pain", "function"), time = 1:2)
  d$a <- "A:reference"; d$b <- "B_vs_C"
  d$group <- factor(ifelse(d$study <= 3, "low", "high"), levels = c("low", "high"))
  d$y <- .1*d$study + .2*(d$group == "high") + .1*(d$outcome == "pain") + .05*d$time
  d$v <- .1
  args <- list(data = d, study_id = "study", treatment_1 = "a", treatment_2 = "b",
    effect = "y", variance = "v", moderators = ~group, outcome = "outcome", time = "time",
    treatment_effects = "by_outcome_time", assume_independent = TRUE, diagnostics = FALSE)
  reps <- do.call(replicate_network_bootstrap,
    c(args, list(number_bootstraps = 2, future_seed = 3L, on_error = "stop")))
  s <- compute_network_alt_stats(reps)
  m <- s$moderator_summary
  expect_equal(nrow(m), 4)
  expect_false(anyDuplicated(rownames(m)) > 0)
  expect_identical(unique(m$moderator), "grouphigh")
  expect_identical(unique(m$treatment_2), "B_vs_C")
  expect_setequal(m$outcome, c("pain", "function"))
  expect_setequal(m$time, c("1", "2"))
  partial_args <- args; partial_args$data <- d[d$outcome == "pain", ]
  partial <- do.call(network_meta, partial_args)
  original <- attr(reps, "original_fit")
  aligned <- compute_network_alt_stats(list(original, partial), type = "bootstrap", original_fit = original)
  expect_equal(aligned$moderator_summary$n_valid[aligned$moderator_summary$outcome == "pain"], c(2, 2))
  expect_equal(aligned$moderator_summary$n_valid[aligned$moderator_summary$outcome == "function"], c(1, 1))
  expect_true(all(is.na(aligned$moderator_summary$bootstrap_se[aligned$moderator_summary$outcome == "function"])))
})
