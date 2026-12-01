threshold_loglik_fixture <- function() {
  counts <- data.frame(
    study_id = c("A", "A", "B"), threshold = c(1, 2, 2),
    TP = c(2, 2, 1), FN = c(1, 1, 2),
    FP = c(2, 1, 2), TN = c(2, 3, 1)
  )
  list(
    bins = dta_threshold_effects(counts)$score_bins,
    cdf = data.frame(study_id = rep(c("A", "B"), each = 2), threshold = rep(1:2, 2),
                     diseased = c(.25, .25, .25, .5),
                     non_diseased = c(.5, .75, .25, .75))
  )
}

test_that("threshold log likelihood includes coefficients and uses reported bins", {
  fixture <- threshold_loglik_fixture()
  bins <- fixture$bins
  cdf <- fixture$cdf[4:1, ]
  result <- dta_threshold_loglik(bins, cdf)

  # A has counts (1, 0, 2) and (2, 1, 1) across three bins.
  # B has counts (2, 1) and (1, 2) across two bins, with the lower bins merged.
  diseased <- log(c(3 * .25 * .75^2, 3 * .5^2 * .5))
  non_diseased <- log(c(12 * .5^2 * .25 * .25, 3 * .75 * .25^2))
  expect_equal(result$by_study, data.frame(study_id = c("A", "B"), diseased,
                                          non_diseased, log_likelihood = diseased + non_diseased))
  expect_equal(result$log_likelihood, sum(diseased + non_diseased))

  reported_only <- subset(cdf, study_id != "B" | threshold != 1)
  expect_equal(dta_threshold_loglik(bins, reported_only), result)
  shuffled <- dta_threshold_loglik(bins[nrow(bins):1, ], reported_only)
  expect_equal(shuffled$by_study, result$by_study[2:1, ], ignore_attr = TRUE)

  # An empty bin can also have positive probability.
  cdf$diseased[cdf$study_id == "A" & cdf$threshold == 2] <- .5
  expect_equal(dta_threshold_loglik(bins, cdf)$by_study$diseased[1], log(3 * .25 * .5^2))
  cdf$diseased[cdf$study_id == "A" & cdf$threshold == 2] <- 1
  expect_equal(dta_threshold_loglik(bins, cdf)$log_likelihood, -Inf)
})

test_that("threshold log likelihood uses raw counts even after a Gaussian correction", {
  counts <- data.frame(study_id = "s01", threshold = c(1, 2),
                       TP = c(2, 0), FN = c(1, 3), FP = c(2, 1), TN = c(2, 3))
  bins <- dta_threshold_effects(counts, zero_cell = "add_half")$score_bins
  expect_equal(bins$diseased_added, rep(.5, 3))
  cdf <- data.frame(study_id = "s01", threshold = c(1, 2),
                    diseased = c(.25, 1), non_diseased = c(.5, .75))
  result <- dta_threshold_loglik(bins, cdf)
  expect_equal(result$by_study$diseased, log(3 * .25 * .75^2))
  expect_equal(result$by_study$non_diseased, log(12 * .5^2 * .25^2))
})

test_that("threshold log likelihood validates partitions and cumulative probabilities", {
  fixture <- threshold_loglik_fixture()
  bins <- fixture$bins
  cdf <- fixture$cdf
  expect_error(dta_threshold_loglik(bins[-2, ], cdf), "contiguous partition.*A")
  expect_error(dta_threshold_loglik(transform(bins, diseased = 0), cdf), "positive finite total")
  expect_error(dta_threshold_loglik(transform(bins, diseased = diseased + .5), cdf),
               "nonnegative integers")
  expect_error(dta_threshold_loglik(bins, cdf[-2, ]), "Missing cumulative.*A")
  expect_error(dta_threshold_loglik(bins, rbind(cdf, cdf[1, ])), "Duplicate.*A")
  expect_error(dta_threshold_loglik(bins, transform(cdf, study_id = "unknown")), "absent")
  expect_error(dta_threshold_loglik(bins, transform(cdf, diseased = NA_real_)), "between zero and one")
  cdf$non_diseased[2] <- .1
  expect_error(dta_threshold_loglik(bins, cdf), "nondecreasing.*A.*non_diseased")
})

test_that("likelihood accepts whole counts larger than the R integer limit", {
  bins <- data.frame(study_id = "s01", lower = c(-Inf, 1), upper = c(1, Inf),
                     diseased = c(3e9, 1), non_diseased = c(2, 3))
  cdf <- data.frame(study_id = "s01", threshold = 1, diseased = .99, non_diseased = .4)
  out <- dta_threshold_loglik(bins, cdf)
  expect_equal(out$by_study$diseased, dbinom(3e9, 3e9 + 1, .99, log = TRUE))
  expect_equal(out$by_study$non_diseased, log(10 * .4^2 * .6^3))
})
