fixed_tau2_nma_data <- function() {
  data.frame(
    study = c("s1", "s1", "s2", "s3", "s4", "s4", "s5", "s6"),
    trt1 = c("A", "A", "A", "A", "B", "A", "B", "A"),
    trt2 = c("B", "C", "B", "C", "C", "B", "C", "C"),
    yi = c(0.20, 0.42, 0.12, 0.48, 0.26, 0.15, 0.31, 0.44),
    vi = c(0.04, 0.05, 0.03, 0.06, 0.05, 0.04, 0.05, 0.04),
    stringsAsFactors = FALSE
  )
}

test_that("univariate models accept fixed tau2", {
  fit <- mars(
    data = teacher_expectancy,
    studyID = "study",
    effectID = NULL,
    sample_size = NULL,
    formula = yi ~ 1,
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    tau2 = 0.04
  )

  expect_true(isTRUE(fit$fixed_tau2))
  expect_equal(as.numeric(fit$est_values$Tau), 0.04)
  expect_equal(fit$hessian_info$method, "fixed_tau2")
  expect_true(isTRUE(summary(fit)$fixed_tau2))
})

test_that("multilevel models accept one fixed tau2 per random component", {
  fit <- mars(
    data = school,
    formula = effect ~ 1 + (1 | district/study),
    studyID = "district",
    effectID = NULL,
    sample_size = NULL,
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    estimation_method = "MLE",
    tau2 = c(district = 0.03, study = 0.01)
  )

  expect_true(isTRUE(fit$fixed_tau2))
  expect_equal(unname(diag(fit$est_values$Tau)), c(0.03, 0.01))
  expect_equal(rownames(fit$est_values$Tau), c("district", "study"))

  expect_error(
    mars(
      data = school,
      formula = effect ~ 1 + (1 | district/study),
      studyID = "district",
      effectID = NULL,
      sample_size = NULL,
      variance = "var",
      varcov_type = "multilevel",
      structure = "multilevel",
      estimation_method = "MLE",
      tau2 = 0.03
    ),
    "one value per random-effect component",
    fixed = TRUE
  )
})

test_that("multivariate models accept fixed diagonal and full tau2 structures", {
  vars <- c(
    "Cognitive_Performance",
    "Somatic_Performance",
    "Selfconfidence_Performance",
    "Somatic_Cognitive",
    "Selfconfidence_Cognitive",
    "Selfconfidence_Somatic"
  )

  fit_diag2 <- mars(
    data = becker09,
    studyID = "ID",
    effectID = "numID",
    sample_size = "N",
    effectsize_type = "cor",
    varcov_type = "weighted",
    variable_names = vars,
    structure = "DIAG2",
    estimation_method = "MLE",
    tau2 = 0.02
  )
  expect_true(isTRUE(fit_diag2$fixed_tau2))
  expect_equal(diag(fit_diag2$est_values$Tau), rep(0.02, 6))

  fit_diag1 <- mars(
    data = becker09,
    studyID = "ID",
    effectID = "numID",
    sample_size = "N",
    effectsize_type = "cor",
    varcov_type = "weighted",
    variable_names = vars,
    structure = "DIAG1",
    estimation_method = "MLE",
    tau2 = rep(0.01, 6)
  )
  expect_equal(diag(fit_diag1$est_values$Tau), rep(0.01, 6))

  Tau_user <- diag(0.03, 6)
  Tau_user[lower.tri(Tau_user)] <- 0.005
  Tau_user[upper.tri(Tau_user)] <- 0.005
  fit_un <- mars(
    data = becker09,
    studyID = "ID",
    effectID = "numID",
    sample_size = "N",
    effectsize_type = "cor",
    varcov_type = "weighted",
    variable_names = vars,
    structure = "UN",
    estimation_method = "MLE",
    tau2 = Tau_user
  )
  expect_equal(fit_un$est_values$Tau, Tau_user)

  bad_tau <- Tau_user
  bad_tau[1, 2] <- 1
  expect_error(
    mars(
      data = becker09,
      studyID = "ID",
      effectID = "numID",
      sample_size = "N",
      effectsize_type = "cor",
      varcov_type = "weighted",
      variable_names = vars,
      structure = "UN",
      estimation_method = "MLE",
      tau2 = bad_tau
    ),
    "symmetric",
    fixed = TRUE
  )
})

test_that("invalid fixed tau2 values are rejected", {
  expect_error(
    mars(
      data = teacher_expectancy,
      studyID = "study",
      effectID = NULL,
      sample_size = NULL,
      formula = yi ~ 1,
      variance = "vi",
      varcov_type = "univariate",
      structure = "univariate",
      tau2 = -0.01
    ),
    "non-negative",
    fixed = TRUE
  )

  expect_error(
    mars(
      data = teacher_expectancy,
      studyID = "study",
      effectID = NULL,
      sample_size = NULL,
      formula = yi ~ 1,
      scale_formula = ~ weeks,
      variance = "vi",
      varcov_type = "univariate",
      structure = "univariate",
      tau2 = 0.01
    ),
    "scale_formula",
    fixed = TRUE
  )
})

test_that("network interfaces accept fixed coherent variance and covariance", {
  d<-fixed_tau2_nma_data()
  f<-network_meta(d,"study","trt1","trt2","yi","vi",model_type="multivariate",
    heterogeneity="common",tau2=.02,assume_independent=TRUE)
  expect_true(f$fit$fixed_covariance)
  expect_equal(unname(f$fit$variances),.02)
  O<-matrix(c(.03,.01,.01,.04),2,dimnames=list(c("d_B","d_C"),c("d_B","d_C")))
  u<-network_meta(d,"study","trt1","trt2","yi","vi",model_type="multivariate",tau2=O,assume_independent=TRUE)
  expect_equal(u$fit$Omega,O)
  d$site<-seq_len(nrow(d))
  m<-network_meta(d,"study","trt1","trt2","yi","vi",model_type="multilevel",random_levels="site",
    tau2=c(site=.01,study=.03),assume_independent=TRUE)
  expect_equal(m$fit$variances,c(study=.03,site=.01))
})
