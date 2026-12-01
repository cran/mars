robust_corr_fit <- local({
  cache <- NULL
  function() {
    if(is.null(cache)) {
      cache <<- mars(
        data = becker09,
        studyID = "ID",
        effectID = "numID",
        sample_size = "N",
        effectsize_type = "cor",
        varcov_type = "weighted",
        variable_names = c(
          "Cognitive_Performance",
          "Somatic_Performance",
          "Selfconfidence_Performance",
          "Somatic_Cognitive",
          "Selfconfidence_Cognitive",
          "Selfconfidence_Somatic"
        ),
        robustID = "study",
        estimation_method = "MLE"
      )
    }
    cache
  }
})

test_that("path_model can propagate robust pooled-correlation covariance", {
  fit <- robust_corr_fit()
  model <- "Performance ~ Cognitive + Somatic + Selfconfidence"
  path_robust <- path_model(fit, model, vcov_source = "robust")
  path_model_based <- path_model(fit, model, vcov_source = "model")

  expect_equal(path_robust$vcov_source, "robust")
  expect_equal(path_robust$synthesis$vcov_source, "robust")
  expect_false(isTRUE(all.equal(path_robust$computed_var,
                                path_model_based$computed_var)))
})

test_that("publication-bias comparisons can use robust unadjusted covariance", {
  fit <- robust_corr_fit()
  terms <- colnames(fit$design_matrix)
  robust_tab <- mars:::pb_unadjusted_coefficients(
    fit, terms = terms, vcov_source = "robust"
  )

  expect_equal(robust_tab$unadjusted_se,
               sqrt(diag(as.matrix(fit$robust$vcov))))
})

test_that("publication_bias exposes robust comparison covariance", {
  data <- transform(bcg, cluster = rep(1:5, length.out = nrow(bcg)))
  fit <- mars(
    formula = yi ~ 1,
    data = data,
    studyID = "trial",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "MLE",
    robustID = "cluster"
  )
  out <- publication_bias(
    fit,
    method = "beta_binomial",
    n_bins = 3,
    starts = 1,
    comparison_vcov = "robust",
    integration_control=list(rel_tol=1e-10),
    maxit = 100
  )

  expect_equal(out$comparison_vcov, "robust")
  expect_equal(out$adjusted_vs_unadjusted$unadjusted_se,
               sqrt(diag(as.matrix(fit$robust$vcov))))
  expect_false(isTRUE(all.equal(out$adjusted_vs_unadjusted$unadjusted_se,
                               sqrt(diag(fit$varcov_beta)))))
})

test_that("Egger test uses the shared robust engine", {
  yi <- c(0.2, 0.1, 0.3, 0.25, 0.15, 0.4)
  vi <- rep(c(0.04, 0.05), 3)
  cluster <- paste0("s", seq_along(yi))
  out <- mars:::pb_egger_test(
    yi, vi, cluster,
    robust_args = list(type = "CR2", inference = "Satterthwaite")
  )

  expect_true(out$ok)
  expect_s3_class(out$robust, "mars_robust")
  expect_equal(out$robust$type, "CR2")
  expect_equal(out$df, out$robust$df[1])
})
