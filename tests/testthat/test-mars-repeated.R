test_that("mars_repeated models outcome, group, and time dependence", {
  d <- expand.grid(study = c("S1", "S2", "S3"), group = c("g1", "g2"),
                   outcome = c("pain", "function"), time = c(1, 2), stringsAsFactors = FALSE)
  d$control <- "control"
  d$yi <- with(d, .2 + .1 * (group == "g2") + .05 * (outcome == "function") + .02 * time)
  d$vi <- .04
  fit <- mars_repeated(d, "study", "yi", "vi", outcome_id = "outcome", group_id = "group",
                       control_id = "control", time_id = "time", mean_structure = "by_outcome_group_time",
                       outcome_correlation = "exchangeable", time_correlation = "ar1",
                       rho_outcome = .5, rho_time = .7, rho_shared_control = .4)
  expect_s3_class(fit, "mars_repeated")
  expect_equal(nrow(fit$coefficients), 8)
  expect_true(all(vapply(fit$sampling_covariance, function(S) all(eigen(S, symmetric = TRUE)$values > -1e-8), logical(1))))
})

test_that("mars_repeated matches inverse-variance pooling in arbitrary study order", {
  d <- data.frame(study = c("S1", "S1", "S2", "S2", "S3"),
                  yi = c(.1, .4, .7, 1.2, -.2), vi = c(.01, .04, .09, .16, .03),
                  group = seq_len(5))
  expected <- weighted.mean(d$yi, 1 / d$vi)
  for (ii in list(seq_len(5), c(1, 3, 5, 2, 4), 5:1)) {
    fit <- mars_repeated(d[ii, ], "study", "yi", "vi", group_id = "group")
    expect_equal(fit$coefficients$estimate, expected, tolerance = 1e-10)
    expect_equal(fit$varcov, matrix(1 / sum(1 / d$vi)), tolerance = 1e-10,
                 ignore_attr = TRUE)
    expect_equal(fit$data$yi, d$yi[ii])
    expect_equal(fit$residuals, d$yi[ii] - expected, tolerance = 1e-10)
  }
})

test_that("mars_repeated aligns dependent GLS and ML/REML fits with input rows", {
  d <- data.frame(study = rep(c("S1", "S2", "S3", "S4"), each = 2),
                  outcome = rep(c("a", "b"), 4),
                  yi = c(-.4, .2, .7, 1.5, -.2, .9, 1.1, -.3),
                  vi = c(.02, .05, .03, .08, .06, .04, .09, .07))
  X <- model.matrix(~ 0 + outcome, d)
  S <- diag(d$vi)
  for (i in seq(1, 8, 2)) S[i, i + 1] <- S[i + 1, i] <- .4 * sqrt(d$vi[i] * d$vi[i + 1])
  gls <- function(tau2, method) {
    V <- S + diag(tau2, nrow(d))
    info <- crossprod(X, solve(V, X))
    vc <- solve(info)
    beta <- drop(vc %*% crossprod(X, solve(V, d$yi)))
    residual <- d$yi - drop(X %*% beta)
    objective <- as.numeric(determinant(V, logarithm = TRUE)$modulus +
                             crossprod(residual, solve(V, residual)))
    if (method == "REML") objective <- objective + as.numeric(determinant(info, logarithm = TRUE)$modulus)
    list(beta = beta, vc = vc, objective = objective)
  }
  for (heterogeneity in c("none", "common")) for (method in c("ML", "REML")) {
    tau <- if (heterogeneity == "none") 0 else
      optimize(function(tau) gls(tau, method)$objective, c(0, 5), tol = 1e-10)$minimum
    expected <- gls(tau, method)
    baseline <- NULL
    for (ii in list(seq_len(8), c(1, 3, 5, 7, 2, 4, 6, 8), 8:1)) {
      fit <- mars_repeated(d[ii, ], "study", "yi", "vi", outcome_id = "outcome",
                           mean_structure = "by_outcome", outcome_correlation = "exchangeable",
                           rho_outcome = .4, heterogeneity = heterogeneity, estimation_method = method)
      expect_equal(fit$tau2, tau, tolerance = 1e-4)
      expect_equal(fit$coefficients$estimate, unname(expected$beta), tolerance = 1e-4)
      expect_equal(unname(fit$varcov), unname(expected$vc), tolerance = 1e-4)
      expect_equal(fit$data$yi, d$yi[ii])
      expect_equal(fit$fitted_values, as.numeric(X[ii, ] %*% fit$coefficients$estimate), tolerance = 1e-10)
      expect_equal(fit$residuals, d$yi[ii] - fit$fitted_values, tolerance = 1e-10)
      if (is.null(baseline)) baseline <- fit else {
        expect_equal(fit$coefficients, baseline$coefficients, tolerance = 1e-8)
        expect_equal(fit$varcov, baseline$varcov, tolerance = 1e-8)
        expect_equal(fit$tau2, baseline$tau2, tolerance = 1e-8)
      }
    }
  }
})
