test_that("the integrated likelihood reduces to binomial sampling at one cutoff", {
  counts <- list(c(2, 5), c(9, 1))
  cutoff <- .7
  study <- lapply(counts, function(x)
    list(lower = c(-Inf, cutoff), upper = c(cutoff, Inf), counts = x))
  location <- c(1, -.5)
  scale <- c(.8, 1.2)
  L <- matrix(c(.5, .3, 0, .4), 2)
  grid <- dta_normal_grid(15)
  fit <- dta_threshold_multinomial_study(location, scale, L, study, grid)
  reference <- dta_binomial_study((cutoff - location) / scale,
                                  c(2, 9), c(5, 1), -L / scale, grid)
  expect_equal(fit, reference, tolerance = 1e-10)
})

test_that("multinomial interval masses agree with the standalone likelihood", {
  bins <- data.frame(study_id = "s", lower = c(-Inf, 0, 1), upper = c(0, 1, Inf),
                     diseased = c(2, 0, 5), non_diseased = c(3, 4, 2))
  counts <- list(bins$diseased, bins$non_diseased)
  study <- lapply(counts, function(x) {
    occupied <- x > 0
    list(lower = bins$lower[occupied], upper = bins$upper[occupied], counts = x[occupied])
  })
  location <- c(1, -.5)
  scale <- c(.8, 1.2)
  grid <- dta_normal_grid(11)
  fixed <- dta_threshold_multinomial_study(location, scale, matrix(0, 2, 2), study, grid)
  cdf <- data.frame(study_id = "s", threshold = 0:1,
                    diseased = plogis((0:1 - location[1]) / scale[1]),
                    non_diseased = plogis((0:1 - location[2]) / scale[2]))
  constant <- sum(vapply(counts, function(x) lgamma(sum(x) + 1) - sum(lgamma(x + 1)), numeric(1)))
  expect_equal(fixed + constant, dta_threshold_loglik(bins, cdf)$log_likelihood)

  tail_bin <- list(lower = 40, upper = 41, counts = 1)
  tail <- dta_threshold_multinomial_study(c(0, 0), c(1, 1), matrix(0, 2, 2),
                                          list(tail_bin, tail_bin), grid)
  expect_equal(tail, 2 * (-40 + log1p(-exp(-1))), tolerance = 1e-12)
})

threshold_multinomial_fixture <- function() {
  n <- 31L
  z <- qnorm(ppoints(n))
  do.call(rbind, lapply(seq_len(n), function(i) {
    cutoff <- if(i %% 4 == 0) c(-1, 1, 3) else -1:3
    tp <- round(160 * plogis((1.1 + .5 * z[i] - cutoff) / .75))
    fp <- round(160 * plogis((-.25 + .35 * (.4 * z[i] + sqrt(.84) *
      z[1L + ((i - 1L) * 11L) %% n]) - cutoff) / .9))
    data.frame(study_id = i, threshold = cutoff, TP = tp, FN = 160 - tp,
               FP = fp, TN = 160 - fp)
  }))
}

test_that("multinomial pooling recovers score parameters and predicts monotone accuracy", {
  d <- threshold_multinomial_fixture()
  # The highest cutoff has no false positives in this study.
  at <- d$study_id == 1 & d$threshold == 3
  d[at, c("FP", "TN")] <- c(0, 160)
  f <- mars_dta_thresholds(d, family = "multinomial")
  expect_s3_class(f, "mars_dta_thresholds")
  expect_identical(f$fit$estimation_method, "MLE")
  expect_equal(f$fit$optim_values$convergence, 0L)
  expect_true(is.finite(f$fit$log_likelihood))
  expect_true(all(f$score_bins$non_diseased_added == 0))
  expect_equal(f$score_bins$non_diseased[f$score_bins$study_id == "1" & is.infinite(f$score_bins$upper)], 0)
  expect_true(all(abs(f$parameters$location - c(1.1, -.25)) < .08))
  expect_true(all(abs(f$parameters$scale - c(.75, .9)) < .08))
  expect_true(all(abs(diag(f$tau) - c(.5^2, .35^2)) < .07))
  expect_true(f$tau[1, 2] > 0)

  cutoffs <- c(-2, 0, .5, 2, 4)
  pred <- predict(f, thresholds = cutoffs)
  expect_equal(pred$extrapolated, rep(c(TRUE, FALSE, FALSE, FALSE, TRUE), each = 2))
  expect_true(all(diff(pred$estimate[pred$endpoint == "sensitivity"]) < 0))
  expect_true(all(diff(pred$estimate[pred$endpoint == "specificity"]) > 0))
  expect_equal(pred$estimate[1:2], plogis(c((f$parameters$location[1] + 2) / f$parameters$scale[1],
                                           (-2 - f$parameters$location[2]) / f$parameters$scale[2])))
  expect_true(all(pred$lower < pred$estimate & pred$upper > pred$estimate))
  expect_equal(summary(f)$pooled$studies, rep(c(31, 24, 31, 24, 31), each = 2))
  lower <- f
  lower$positive <- "lower"
  expect_equal(predict(lower, cutoffs)$estimate, 1 - pred$estimate)
  expect_error(predict(f, NA_real_), "finite cutoffs")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  points <- plot(f, labels = FALSE)
  expect_gt(nrow(points), 100)
  expect_equal(range(points$threshold), c(-1, 3))
  expect_true(all(diff(points$fpr) < 0 & diff(points$sensitivity) < 0))
})

test_that("threshold likelihood settings are validated independently of Gaussian fits", {
  d <- threshold_multinomial_fixture()
  expect_error(mars_dta_thresholds(d, family = "multinomial", zero_cell = "add_half"), "require.*none")
  expect_error(mars_dta_thresholds(d, family = "multinomial", estimation_method = "REML"), "require.*MLE")
  expect_error(mars_dta_thresholds(d, family = "multinomial", quadrature = 2), "integer from 3 to 35")
  expect_error(mars_dta_thresholds(d, quadrature = 9), "only to multinomial")
  expect_error(mars_dta_thresholds(subset(d, threshold == 1), family = "multinomial"), "two distinct")
  expect_error(mars_dta_thresholds(transform(d, TP = 0, FN = 160), family = "multinomial"),
               "both sides")
})
