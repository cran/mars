test_that("BCG I2 uses mean-model degrees of freedom", {
  for (method in c("MLE", "REML")) {
    fit <- mars(data = bcg, formula = yi ~ 1, studyID = "trial",
                variance = "vi", varcov_type = "univariate",
                structure = "univariate", estimation_method = method)
    tau2 <- as.numeric(fit$est_values$Tau)
    w <- 1 / bcg$vi
    typical_v <- (nrow(bcg) - 1) / (sum(w) - sum(w^2) / sum(w))
    expect_equal(as.numeric(fit$I2_within), 100 * tau2 / (tau2 + typical_v),
                 tolerance = 1e-7, info = method)
  }
})

test_that("moderator I2 counts all mean coefficients and excludes tau2", {
  dat <- bcg
  dat$centered_year <- dat$year - mean(dat$year)
  for (tau2 in c(0, 0.2)) {
    fit <- mars(data = dat, formula = yi ~ centered_year, studyID = "trial",
                variance = "vi", varcov_type = "univariate",
                structure = "univariate", estimation_method = "MLE", tau2 = tau2)
    X <- model.matrix(~centered_year, dat)
    W <- diag(1/dat$vi)
    P <- W-W %*% X %*% solve(crossprod(X,W %*% X),t(X) %*% W)
    typical_v <- (nrow(dat)-ncol(X))/sum(diag(P))
    expect_equal(as.numeric(fit$I2_within),100*tau2/(tau2+typical_v),tolerance=1e-7)
    expect_equal(as.numeric(fit$est_values$Tau), tau2)
  }
})

test_that("component I2 does not subtract random variance components", {
  fit <- mars(data = school, formula = effect ~ 1 + (1 | district/study),
              studyID = "district", variance = "var", varcov_type = "multilevel",
              structure = "multilevel", estimation_method = "MLE",
              tau2 = c(district = 0.03, study = 0.01))
  w <- 1 / school$var
  typical_v <- (nrow(school) - 1) / (sum(w) - sum(w^2) / sum(w))
  tau2 <- diag(fit$est_values$Tau)
  expected <- 100 * tau2 / (tau2 + typical_v)
  expect_equal(as.numeric(fit$I2_within), as.numeric(expected), tolerance = 1e-7)
})
