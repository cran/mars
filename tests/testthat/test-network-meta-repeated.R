test_that("network_meta_repeated derives multi-arm covariance and common effects", {
  dat <- data.frame(
    study = rep(c("S1", "S2", "S3"), each = 3),
    trt = rep(c("A", "B", "C"), 3),
    mean = c(10, 12, 13, 9, 11, 12, 11, 14, 15), sd = 2, n = 30
  )
  fit <- network_meta_repeated(dat, "study", "trt", "mean", "sd", "n")
  expect_s3_class(fit, "nma_repeated_mars")
  expect_equal(nrow(fit$contrast_data), 6)
  expect_true(all(vapply(fit$sampling_covariance, function(x) all(eigen(x, symmetric = TRUE)$values > -1e-8), logical(1))))
  expect_true(all(is.finite(fit$coefficients$estimate)))
})

test_that("network_meta_repeated accepts outcome and time dependence", {
  dat <- expand.grid(study = c("S1", "S2", "S3"), trt = c("A", "B"),
                     outcome = c("pain", "function"), time = c(1, 2),
                     stringsAsFactors = FALSE)
  dat$mean <- with(dat, 10 + 2 * (trt == "B") + (outcome == "function") + time)
  dat$sd <- 2
  dat$n <- 25
  fit <- network_meta_repeated(
    dat, "study", "trt", "mean", "sd", "n", outcome = "outcome", time = "time",
    treatment_effects = "by_outcome_time", outcome_correlation = "exchangeable",
    time_correlation = "ar1", rho_outcome = .5, rho_time = .7
  )
  expect_equal(nrow(fit$coefficients), 4)
  expect_equal(fit$assumptions$time_correlation, "ar1")
  expect_true(any(fit$sampling_covariance[[1]][upper.tri(fit$sampling_covariance[[1]])] > 0))
})
