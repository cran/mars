paired_pooling_fixture <- function() {
  i <- seq_len(24)
  make_stratum <- function(stratum, p, q) {
    both <- .7 * p * q + .3 * pmin(p, q)
    pp <- round(200 * both)
    pn <- round(200 * (p - both))
    np <- round(200 * (q - both))
    data.frame(study_id = sprintf("s%02d", i), stratum, pp, pn, np,
               nn = 200 - pp - pn - np)
  }
  rbind(
    make_stratum("diseased", plogis(1 + .8 * sin(i)),
                 plogis(1.4 + .5 * sin(i) + .7 * cos(2 * i))),
    make_stratum("non_diseased", plogis(-1.1 + .65 * cos(i)),
                 plogis(-.8 + .45 * cos(i) + .65 * sin(2 * i)))
  )
}

test_that("paired Gaussian pooling agrees with an independent multivariate REML fit", {
  d <- paired_pooling_fixture()
  f <- mars_dta_paired(d, tests = c("A", "B"))
  expect_s3_class(f, "mars_dta_paired")
  expect_s3_class(f$fit, "mars")
  expect_identical(f$fit$estimation_method, "REML")
  expect_equal(f$fit$optim_values$convergence, 0L)
  expect_equal(f$sampling_covariance, dta_paired_effects(d, tests = c("A", "B"))$sampling_covariance)

  # Reference from metafor::rma.mv with V = bdiag(sampling_covariance),
  # mods = ~ 0 + effect_id, random = ~ effect_id | study_id, and struct = "UN".
  expect_equal(unname(coef(f$fit)), c(.9842652, 1.1151611, 1.3484791, .8094647),
               tolerance = 1e-6)
  expect_equal(unname(f$tau), matrix(c(
    .3044672, .0005570, .2092243, -.0038499,
    .0005570, .1765454, .0160479, .1379854,
    .2092243, .0160479, .3462773, .0071277,
    -.0038499, .1379854, .0071277, .3025792), 4L), tolerance = 4e-5)
  expect_equal(unname(vcov(f$fit)), matrix(c(
    .01384485, .00002322, .00901540, -.00016044,
    .00002322, .00854664, .00066888, .00602132,
    .00901540, .00066888, .01585413, .00029705,
    -.00016044, .00602132, .00029705, .01367781), 4L), tolerance = 4e-5)

  shuffled <- mars_dta_paired(d[nrow(d):1L, ], tests = c("A", "B"))
  expect_equal(coef(shuffled$fit), coef(f$fit), tolerance = 1e-6)
  expect_equal(shuffled$tau, f$tau, tolerance = 1e-5)
  expect_equal(unname(shuffled$fit$Ss[[1L]]),
               unname(shuffled$sampling_covariance[["s01"]]), ignore_attr = TRUE)
})

test_that("paired summary uses cross-test covariance for each endpoint contrast", {
  f <- mars_dta_paired(paired_pooling_fixture(), tests = c("A", "B"))
  s <- summary(f, level = .9)
  expect_output(print(s), "Paired contrasts")
  expect_error(summary(f, level = 1), "level")
  expect_identical(s$contrasts$test, c("B", "B"))
  expect_identical(s$contrasts$reference, c("A", "A"))
  expect_equal(s$pooled$estimate, unname(plogis(coef(f$fit))))
  V <- vcov(f$fit)
  for(i in 1:2) {
    j <- i + 2L
    p <- s$pooled$estimate[i]
    q <- s$pooled$estimate[j]
    log_se <- sqrt(V[i, i] + V[j, j] - 2 * V[i, j])
    abs_se <- sqrt((p * (1 - p))^2 * V[i, i] + (q * (1 - q))^2 * V[j, j] -
                     2 * p * (1 - p) * q * (1 - q) * V[i, j])
    expect_equal(s$contrasts$difference[i], q - p)
    expect_equal(s$contrasts$odds_ratio[i], (q / (1 - q)) / (p / (1 - p)))
    expect_equal(s$contrasts$difference_lower[i], q - p - qnorm(.95) * abs_se)
    expect_equal(log(s$contrasts$odds_ratio_upper[i] / s$contrasts$odds_ratio[i]),
                 qnorm(.95) * log_se)
  }
})

test_that("swapping the test order reverses paired contrasts under diagonal heterogeneity", {
  d <- paired_pooling_fixture()
  f <- mars_dta_paired(d, tests = c("A", "B"), structure = "DIAG1", estimation_method = "MLE")
  g <- mars_dta_paired(d, pn = "np", np = "pn", tests = c("B", "A"),
                       structure = "DIAG1", estimation_method = "MLE")
  expect_identical(f$fit$estimation_method, "MLE")
  expect_equal(unname(f$tau), diag(diag(f$tau)))
  expect_gt(f$fit$Ss[[1L]][1L, 3L], 0)
  a <- summary(f)$contrasts
  b <- summary(g)$contrasts
  expect_equal(b$difference, -a$difference, tolerance = 1e-6)
  expect_equal(b$odds_ratio, 1 / a$odds_ratio, tolerance = 1e-6)
  expect_equal(b$difference_upper, -a$difference_lower, tolerance = 1e-6)
  expect_equal(b$odds_ratio_lower, 1 / a$odds_ratio_upper, tolerance = 1e-6)
})

test_that("paired pooling identifies singular sampling blocks and accepts explicit correction", {
  d <- paired_pooling_fixture()
  expect_error(mars_dta_paired(d[d$study_id == "s01", ]), "At least two")
  d[1, c("pp", "pn", "np", "nn")] <- c(80, 0, 0, 120)
  expect_error(mars_dta_paired(d), "positive definite.*s01")
  d[1, c("pp", "pn", "np", "nn")] <- c(0, 0, 80, 120)
  expect_error(mars_dta_paired(d), "Zero marginal count.*s01")
  corrected <- mars_dta_paired(d, zero_cell = "add_half")
  expect_equal(sum(corrected$effects$corrected), 2)
  expect_equal(corrected$fit$optim_values$convergence, 0L)
})
