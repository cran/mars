threshold_counts <- function() {
  data.frame(study_id = "s01", threshold = c(1, 2),
             TP = c(40, 30), FN = c(10, 20), FP = c(30, 10), TN = c(70, 90))
}

threshold_pooling_fixture <- function() {
  i <- seq_len(24)
  data <- do.call(rbind, lapply(0:2, function(cutoff) {
    TP <- round(200 * plogis(1.6 - .9 * cutoff + .65 * sin(i) + .15 * cutoff * cos(2 * i)))
    FP <- round(200 * plogis(.2 - 1.05 * cutoff + .55 * cos(i) + .15 * cutoff * sin(2 * i)))
    data.frame(study_id = sprintf("s%02d", i), threshold = cutoff,
               TP = TP, FN = 200 - TP, FP = FP, TN = 200 - FP)
  }))
  subset(data, !(study_id %in% c("s03", "s06") & threshold == 1))
}

test_that("nested cutoff covariance agrees with the hand calculation", {
  d <- threshold_counts()
  out <- dta_threshold_effects(d[2:1, ])
  expect_equal(out$score_bins$diseased, c(10, 10, 30))
  expect_equal(out$score_bins$non_diseased, c(70, 20, 10))
  expect_equal(out$effects$threshold, c(1, 1, 2, 2))
  events <- c(40, 70, 30, 90)
  failures <- c(10, 30, 20, 10)
  expect_equal(out$effects$events, events)
  expect_equal(out$effects$yi, log(events / failures))
  V <- out$sampling_covariance[["s01"]]
  expected <- diag(1 / events + 1 / failures)
  # For nested indicator events, the joint proportion is the smaller margin.
  expected[1, 3] <- expected[3, 1] <- (.6 - .8 * .6) / (50 * .8 * .2 * .6 * .4)
  expected[2, 4] <- expected[4, 2] <- (.7 - .7 * .9) / (100 * .7 * .3 * .9 * .1)
  expect_equal(unname(V), expected)
  expect_identical(dimnames(V), rep(list(out$effects$effect_id), 2L))
  expect_equal(out$effects$vi, unname(diag(V)))

  d$threshold <- -d$threshold
  rev <- dta_threshold_effects(d, positive = "lower")
  expect_equal(rev$score_bins$diseased, c(30, 10, 10))
  expect_equal(rev$score_bins$non_diseased, c(10, 20, 70))
  expect_equal(rev$effects$yi, out$effects$yi[c(3, 4, 1, 2)])
  expect_equal(unname(rev$sampling_covariance[[1L]]), unname(V[c(3, 4, 1, 2), c(3, 4, 1, 2)]))
})

test_that("correction uses one common reconstructed table for every cutoff", {
  d <- threshold_counts()
  d$TP[2] <- 0
  d$FN[2] <- 50
  expect_error(dta_threshold_effects(d), "Zero marginal count.*s01")
  out <- dta_threshold_effects(d, zero_cell = "add_half")
  expect_equal(out$score_bins$diseased, c(10, 40, 0))
  expect_equal(out$score_bins$diseased_added, rep(.5, 3))
  expect_equal(out$effects$corrected, c(TRUE, FALSE, TRUE, FALSE))
  expect_equal(out$effects$yi[c(1, 3)], log(c(41 / 10.5, .5 / 51)))
  expect_equal(out$effects$vi[c(1, 3)], c(1 / 41 + 1 / 10.5, 1 / .5 + 1 / 51))
  expect_equal(out$sampling_covariance[[1]][1, 3], 51.5 / (41 * 51))

  d <- threshold_counts()
  d[2, c("TP", "FN")] <- d[1, c("TP", "FN")]
  equal <- dta_threshold_effects(d, zero_cell = "add_half")
  expect_false(any(equal$effects$corrected))
  V <- equal$sampling_covariance[[1]]
  expect_equal(unname(V[1, ]), unname(V[3, ]))
  expect_error(mars_dta_thresholds(rbind(d, transform(threshold_counts(), study_id = "s02"))),
               "positive definite.*s01")
})

test_that("threshold input validation enforces common participants and nested counts", {
  d <- threshold_counts()
  expect_error(dta_threshold_effects(transform(d, threshold = 1)), "only once")
  expect_error(dta_threshold_effects(transform(d, threshold = NA_real_)), "finite numeric")
  expect_error(dta_threshold_effects(transform(d, TP = c(40, 31))), "constant")
  expect_error(dta_threshold_effects(transform(d, TP = TP + .5)), "nonnegative integers")
  expect_error(dta_threshold_effects(d, positive = "lower"), "nested")
  expect_error(dta_threshold_effects(transform(d, FP = 0, TN = 0)), "positive finite")
  expect_error(dta_threshold_effects(transform(d, study_id = NA_character_)), "nonmissing")
  expect_error(mars_dta_thresholds(d[1, ]), "two distinct thresholds")
  expect_error(mars_dta_thresholds(rbind(d, transform(d[1, ], study_id = "s02"))),
               "at least two studies")
  unpaired <- rbind(d[c(1, 1, 2, 2), ])
  unpaired$study_id <- 1:4
  expect_error(mars_dta_thresholds(unpaired, structure = "UN"), "every pair")
})

test_that("threshold-specific REML matches a multivariate reference with missing cutoffs", {
  d <- threshold_pooling_fixture()
  f <- mars_dta_thresholds(d)
  expect_s3_class(f, "mars_dta_thresholds")
  expect_s3_class(f$fit, "mars")
  expect_identical(f$fit$structure, "DIAG1")
  expect_equal(f$fit$optim_values$convergence, 0L)
  # Reference from metafor::rma.mv with the same full within-study covariance.
  reference <- c(1.56192906, -.17712955, .66893305, .84647452, -.20950900, 1.86010095)
  expect_equal(unname(coef(f$fit)), reference, tolerance = 1e-6)
  expect_equal(unname(diag(f$tau)),
               c(.13514779, .07967165, .16498368, .05859988, .19342336, .07503419),
               tolerance = 4e-5)
  expect_equal(unname(diag(vcov(f$fit))),
               c(.00721131, .00418918, .00857220, .00377351, .00895981, .00505602),
               tolerance = 4e-5)

  shuffled <- mars_dta_thresholds(d[nrow(d):1, ])
  expect_equal(coef(shuffled$fit), coef(f$fit), tolerance = 1e-6)
  expect_equal(f$fit$yID[[3]], c(1, 2, 5, 6))
  expect_equal(unname(f$fit$Ss[[3]]), unname(f$sampling_covariance[["s03"]]), ignore_attr = TRUE)
  expect_true(f$fit$Ss[[3]][1, 3] > 0)

  pooled <- summary(f, level = .9)$pooled
  expect_equal(pooled$studies, c(24, 24, 22, 22, 24, 24))
  expect_equal(pooled$estimate, plogis(unname(coef(f$fit))))
  expect_equal(pooled$upper, plogis(unname(coef(f$fit)) + qnorm(.95) * sqrt(diag(vcov(f$fit)))))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  points <- plot(f, labels = FALSE, xlab = "FPR")
  expect_equal(points$threshold, 0:2)
  expect_equal(points$fpr, 1 - pooled$estimate[c(2, 4, 6)])
  expect_equal(points$sensitivity, pooled$estimate[c(1, 3, 5)])
})

test_that("threshold pooling can estimate a full heterogeneity covariance by ML", {
  d <- subset(threshold_pooling_fixture(), threshold != 1)
  f <- mars_dta_thresholds(d, structure = "UN", estimation_method = "MLE")
  expect_identical(f$fit$estimation_method, "MLE")
  expect_equal(f$fit$optim_values$convergence, 0L)
  expect_true(f$tau[1, 3] > 0)
})
