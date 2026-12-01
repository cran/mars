dta_fixture <- function() {
  d <- data.frame(
    study = sprintf("s%02d", 1:16),
    TP = c(44, 50, 56, 59, 64, 68, 69, 71, 52, 58, 61, 65, 70, 74, 75, 77),
    TN = c(52, 42, 62, 74, 53, 65, 59, 72, 52, 76, 59, 47, 69, 80, 65, 62),
    threshold = rep(c(-1, 1), each = 8),
    setting = rep(c("clinic", "community"), 8)
  )
  d$FN <- 80L - d$TP
  d$FP <- 90L - d$TN
  d
}

test_that("diagnostic logits and covariance share the same stratum counts", {
  d <- dta_fixture()
  d[1, c("TP", "FN", "TN", "FP")] <- c(0, 20, 30, 10)
  names(d)[names(d) == "TP"] <- "positives"
  f <- mars_dta(d, "study", tp = "positives")
  expect_s3_class(f, "mars_dta")
  expect_s3_class(f$fit, "mars")
  e <- f$effects[1:2, ]
  expect_equal(as.character(e$endpoint), c("sensitivity", "specificity"))
  expect_equal(e$events, c(0, 30))
  expect_equal(e$failures, c(20, 10))
  expect_equal(e$corrected, c(TRUE, FALSE))
  expect_equal(e$yi, log(c(.5 / 20.5, 30 / 10)))
  expect_equal(e$vi, c(1 / .5 + 1 / 20.5, 1 / 30 + 1 / 10))
  expect_equal(unname(f$fit$Ss[[1]]), diag(e$vi), ignore_attr = TRUE)
  expect_error(mars_dta(d, "study", tp = "positives", zero_cell = "none"), "s01")
})

test_that("Gaussian REML matches the reference bivariate fit", {
  d <- dta_fixture()
  f <- mars_dta(d, "study")
  # Reference from metafor::rma.mv(yi, V = vi, mods = ~ 0 + endpoint,
  #   random = ~ endpoint | study_id, struct = "UN", data = f$effects).
  expect_equal(unname(coef(f$fit)), c(1.431978, .822755), tolerance = 1e-5)
  expect_equal(unname(f$tau), matrix(c(.492082, .207130, .207130, .283958), 2),
               tolerance = 1e-5)
  expect_equal(unname(vcov(f$fit)),
               matrix(c(.03703167, .01296468, .01296468, .02136651), 2),
               tolerance = 1e-5)
  expect_identical(f$fit$optim_values$convergence, 0L)
  expect_false(f$boundary)
  shuffled <- mars_dta(d[16:1, ], "study")
  expect_equal(coef(shuffled$fit), coef(f$fit))
  expect_equal(shuffled$tau, f$tau)

  diagonal <- mars_dta(d, "study", structure = "DIAG1", estimation_method = "MLE")
  expect_identical(diagonal$fit$estimation_method, "MLE")
  expect_equal(diagonal$tau[1, 2], 0)
})

test_that("moderator profiles use separate endpoint slopes and support prediction", {
  d <- dta_fixture()
  f <- mars_dta(d, "study", moderators = ~ threshold + setting)
  expect_length(coef(f$fit), 6L)
  expect_null(summary(f)$pooled)
  expect_error(predict(f), "Supply newdata")
  profiles <- data.frame(threshold = c(-1, 1), setting = "clinic")
  ci <- predict(f, profiles)
  pi <- predict(f, profiles, interval = "prediction")
  expect_equal(ci$endpoint, rep(c("sensitivity", "specificity"), 2L))
  expect_equal(ci$profile, c(1, 1, 2, 2))
  expect_equal(ci$estimate, plogis(ci$logit))
  expect_equal(ci$logit[3:4] - ci$logit[1:2],
               2 * unname(coef(f$fit)[grep(":threshold$", names(coef(f$fit)))]))
  expect_equal(ci$estimate, pi$estimate)
  expect_true(all(pi$lower <= ci$lower & pi$upper >= ci$upper))
  expect_equal(summary(f, profiles)$pooled, ci)
  expect_error(predict(f, transform(profiles, setting = "unknown")), "new level")
  expect_error(predict(f, transform(profiles, threshold = NA_real_)), "nonfinite")
  expect_error(summary(f, level = 1), "level")
  expect_output(print(summary(f)), "Logit-scale coefficients")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_error(plot(f, profiles), "exactly one")
  roc <- plot(f, profiles[1, ])
  expect_equal(roc$point$fpr, 1 - ci$estimate[2])
  expect_equal(roc$point$sensitivity, ci$estimate[1])
  expect_equal(nrow(roc$prediction), 101L)
  expect_true(all(unlist(roc$prediction) >= 0 & unlist(roc$prediction) <= 1))
})

test_that("diagnostic validation protects the one-table-per-study design", {
  d <- dta_fixture()
  expect_error(mars_dta(rbind(d, d[1, ]), "study"), "one table per study")
  expect_error(mars_dta(transform(d, study = NA_character_), "study"), "nonmissing")
  expect_error(mars_dta(d, "study", tp = "FN"), "distinct column names")
  expect_error(mars_dta(transform(d, TP = TP + .2), "study"), "nonnegative integers")
  expect_error(mars_dta(transform(d, TP = Inf), "study"), "nonnegative integers")
  expect_error(mars_dta(transform(d, TP = 0, FN = 0), "study"), "positive finite totals")
  expect_error(mars_dta(d[1, ], "study"), "At least two")
  expect_error(mars_dta(d, "study", moderators = ~ absent), "columns in data")
  expect_error(mars_dta(d, "study", moderators = ~ offset(threshold)), "offsets")
  expect_error(mars_dta(d, "study", moderators = ~ threshold + I(threshold * 2)), "full rank")

  d$FN[1] <- NA
  d$threshold[2] <- NA
  expect_error(mars_dta(d, "study", moderators = ~ threshold), "s01, s02")
  f <- mars_dta(d, "study", moderators = ~ threshold, missing = "omit")
  expect_equal(f$omitted_studies, c("s01", "s02"))
  expect_equal(f$effects$study_id, rep(d$study[-(1:2)], each = 2))
  expect_equal(nrow(f$counts), 14L)
})

test_that("a singular heterogeneity estimate is visible in diagnostic summaries", {
  d <- dta_fixture()
  d$TP <- 60L
  d$FN <- 20L
  d$TN <- 65L
  d$FP <- 25L
  f <- suppressWarnings(mars_dta(d, "study"))
  expect_true(f$boundary)
  expect_true(summary(f)$boundary)
  expect_output(print(f), "near a boundary")
})

test_that("binomial likelihood integrates the observed counts at covariance boundaries", {
  mu <- c(-.3, 1.2)
  events <- c(0, 12)
  failures <- c(8, 0)
  grid <- dta_normal_grid(19L)
  constant <- sum(lchoose(events + failures, events))
  independent <- dta_binomial_study(mu, events, failures, matrix(0, 2, 2), grid)
  expect_equal(independent + constant,
               sum(dbinom(events, events + failures, plogis(mu), log = TRUE)))

  L <- matrix(c(.8, -.6, 0, 0), 2)
  reference <- integrate(function(z) {
    dnorm(z) * dbinom(0, 8, plogis(mu[1] + .8 * z)) *
      dbinom(12, 12, plogis(mu[2] - .6 * z))
  }, -Inf, Inf, rel.tol = 1e-11)$value
  expect_equal(dta_binomial_study(mu, events, failures, L, grid) + constant,
               log(reference), tolerance = 1e-8)
})

test_that("binomial DTA uses raw zero cells and retains the Gaussian default", {
  d <- dta_fixture()
  d[1, c("TP", "FN")] <- c(0, 20)
  f <- mars_dta(d, "study", family = "binomial")
  expect_identical(f$family, "binomial")
  expect_identical(f$fit$estimation_method, "MLE")
  expect_identical(f$zero_cell, "none")
  expect_false(any(f$effects$corrected))
  expect_equal(f$effects$events[1], 0)
  expect_equal(f$effects$total[1], 20)
  expect_false(any(c("yi", "vi") %in% names(f$effects)))
  expect_equal(f$fit$optim_values$convergence, 0)
  expect_true(summary(f)$intervals_available)
  expect_output(print(f), "binomial MLE")
  # Reference MLE and observed information from nested stats::integrate()
  # of the two binomial probability masses against standard normal densities.
  expect_equal(unname(coef(f)), c(1.36400097, .83585057), tolerance = 1e-5)
  expect_equal(unname(f$tau), matrix(c(1.31361824, .28057316, .28057316, .27551665), 2),
               tolerance = 1e-5)
  expect_equal(unname(vcov(f)), matrix(c(.08984418, .01753327, .01753327, .02080444), 2),
               tolerance = 1e-5)
  expect_equal(f$fit$log_likelihood, -121.16702450, tolerance = 3e-8)

  g <- mars_dta(d, "study")
  expect_identical(g$family, "gaussian")
  expect_identical(g$fit$estimation_method, "REML")
  expect_true(g$effects$corrected[1])
  expect_equal(coef(g), coef(g$fit))
  expect_equal(vcov(g), vcov(g$fit))

  refined <- mars_dta(d[16:1, ], "study", family = "binomial", quadrature = 21L)
  expect_equal(coef(refined), coef(f), tolerance = 2e-5)
  expect_equal(refined$tau, f$tau, tolerance = 2e-5)
  expect_equal(refined$fit$log_likelihood, f$fit$log_likelihood, tolerance = 3e-8)
})

test_that("binomial moderators and prediction use the original design scale", {
  d <- dta_fixture()
  d$threshold <- 10000 * d$threshold
  d[1, c("TN", "FP")] <- c(20, 0)
  f <- mars_dta(d, "study", family = "binomial", structure = "DIAG1",
                estimation_method = "MLE", zero_cell = "none",
                moderators = ~ threshold + setting)
  expect_equal(f$tau[1, 2], 0)
  expect_false(f$effects$corrected[2])
  expect_equal(f$effects$failures[2], 0)
  profiles <- data.frame(threshold = c(-10000, 10000), setting = "clinic")
  ci <- predict(f, profiles)
  pi <- predict(f, profiles, interval = "prediction")
  slopes <- coef(f)[grep(":threshold$", names(coef(f)))]
  expect_equal(ci$logit[3:4] - ci$logit[1:2], 20000 * unname(slopes))
  expect_true(all(is.finite(ci$lower) & pi$lower <= ci$lower & pi$upper >= ci$upper))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  roc <- plot(f, profiles[1, ])
  expect_equal(roc$point$fpr, 1 - ci$estimate[2])
  expect_equal(roc$point$sensitivity, ci$estimate[1])
  expect_equal(nrow(roc$prediction), 101L)
})

test_that("binomial DTA validates likelihood and quadrature settings", {
  d <- dta_fixture()
  expect_error(mars_dta(d, "study", family = "binomial", estimation_method = "REML"), "require.*MLE")
  expect_error(mars_dta(d, "study", family = "binomial", zero_cell = "add_half"), "require.*none")
  expect_error(mars_dta(d, "study", family = "binomial", quadrature = 4.5), "integer from 3 to 35")
  expect_error(mars_dta(d, "study", quadrature = 5), "only to binomial")
  expect_error(mars_dta(transform(d, TP = 0, FN = 0), "study", family = "binomial"),
               "positive finite totals")
  expect_error(mars_dta(transform(d, FP = 0), "study", family = "binomial"),
               "both successes and failures")
})

test_that("both model families give an increasing SROC through the operating point", {
  d <- dta_fixture()
  d[1, c("TP", "FN")] <- c(0, 20)
  for(family in c("gaussian", "binomial")) {
    fit <- mars_dta(d, "study", family = family)
    operating_point <- predict(fit)$estimate
    fpr <- c(0, .15, 1 - operating_point[2L], .65, 1)
    curve <- dta_sroc(fit, fpr = fpr)

    expect_equal(curve$profile, rep(1L, length(fpr)))
    expect_equal(curve$fpr, fpr)
    expect_equal(curve$sensitivity[c(1, 3, 5)], c(0, operating_point[1L], 1))
    expect_true(all(diff(curve$sensitivity) > 0))
    expected_slope <- sqrt(fit$tau[1, 1] / fit$tau[2, 2])
    expect_equal(diff(qlogis(curve$sensitivity[2:4])) / diff(qlogis(fpr[2:4])),
                 rep(expected_slope, 2L))
  }
})

test_that("SROC moderator profiles change the operating point and share a slope", {
  d <- dta_fixture()
  fpr <- c(.4, .2)
  profiles <- data.frame(setting = c("community", "clinic"), threshold = c(1, -1))
  for(family in c("gaussian", "binomial")) {
    fit <- mars_dta(d, "study", family = family, moderators = ~ setting + threshold)
    curve <- dta_sroc(fit, profiles, fpr)
    estimates <- matrix(predict(fit, profiles)$logit, nrow = 2L)
    slope <- sqrt(fit$tau[1, 1] / fit$tau[2, 2])
    expect_equal(curve$profile, c(1L, 1L, 2L, 2L))
    expect_equal(curve$fpr, rep(fpr, 2L))
    expect_equal(curve$sensitivity,
                 plogis(rep(estimates[1, ], each = 2L) +
                   slope * (qlogis(curve$fpr) + rep(estimates[2, ], each = 2L))))
    expect_false(isTRUE(all.equal(curve$sensitivity[1:2], curve$sensitivity[3:4])))
    expect_error(dta_sroc(fit), "Supply newdata")
    expect_error(dta_sroc(fit, transform(profiles, setting = "unknown")), "new level")
  }
})

test_that("SROC depends on the marginal variances and validates curve inputs", {
  fit <- mars_dta(dta_fixture(), "study", structure = "DIAG1")
  curve <- dta_sroc(fit)
  expect_equal(nrow(curve), 101L)
  fit$tau[1, 2] <- fit$tau[2, 1] <- sqrt(prod(diag(fit$tau)))
  expect_equal(dta_sroc(fit), curve) # Rank one still has positive marginal variances.
  for(fpr in list(numeric(), NA_real_, -1, 1.01, Inf, "0.5", matrix(.5)))
    expect_error(dta_sroc(fit, fpr = fpr), "nonempty numeric vector")
  fit$tau[1, 1] <- 1e-10
  expect_error(dta_sroc(fit), "variances to be away from zero")
  expect_error(dta_sroc(list()), "fitted mars_dta")
})

test_that("ROC plots can overlay the matching curve for a single profile", {
  fit <- mars_dta(dta_fixture(), "study", family = "binomial", moderators = ~ setting)
  profile <- data.frame(setting = "clinic")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_null(plot(fit, profile)$sroc)
  expect_equal(plot(fit, profile, sroc = TRUE)$sroc, dta_sroc(fit, profile))
  expect_error(plot(fit, rbind(profile, profile), sroc = TRUE), "exactly one")
  expect_error(plot(fit, profile, sroc = NA), "TRUE or FALSE")

  fit$fit$vcov[,] <- NA_real_
  coordinates <- plot(fit, profile, sroc = TRUE)
  expect_equal(coordinates$sroc, dta_sroc(fit, profile))
  expect_null(coordinates$confidence)
  expect_null(coordinates$prediction)
})
