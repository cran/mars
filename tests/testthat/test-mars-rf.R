test_that("dense block-diagonal assembly matches Matrix", {
  parts <- list(
    matrix(c(2, 0.5, 0.5, 3), nrow = 2),
    matrix(4, nrow = 1),
    matrix(c(5, 1, 0, 1, 6, 2, 0, 2, 7), nrow = 3)
  )

  expect_equal(
    mars_rf_dense_bdiag(parts),
    as.matrix(Matrix::bdiag(parts))
  )
})

test_that("mars_rf fits univariate models and predicts", {
  fit <- mars_rf_univariate(
    data = teacher_expectancy,
    formula = yi ~ year + weeks + factor(setting) + factor(tester),
    studyID = "study",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    num_trees = 25,
    seed = 123
  )

  expect_s3_class(fit, "mars_rf")
  expect_equal(length(predict(fit)), nrow(teacher_expectancy))
  expect_true(any(grepl("^factor\\.setting\\.", fit$candidate_predictors)))
  expect_true(is.data.frame(rf_importance(fit)))
  expect_true(length(fit$forest) == 25)

  new_pred <- predict(fit, newdata = teacher_expectancy[1:3, , drop = FALSE])
  expect_equal(length(new_pred), 3)
})

test_that("mars_rf fits multilevel models with random-effects preprocessing", {
  fit <- mars_rf_multilevel(
    data = school,
    formula = effect ~ year + (1 | district/study),
    studyID = "district",
    variance = "var",
    varcov_type = "multilevel",
    structure = "multilevel",
    num_trees = 20,
    seed = 99
  )

  expect_s3_class(fit, "mars_rf")
  expect_equal(fit$structure, "multilevel")
  expect_true(all(c("district", "study") %in% fit$random_names))
  expect_equal(length(fit$random_tau), 2)
  expect_true(all(is.finite(fit$random_tau)))
  expect_equal(length(predict(fit)), nrow(school))

  newdata <- school[1:2, , drop = FALSE]
  newdata$district <- c("new_district_1", "new_district_2")
  newdata$study <- c("new_study_1", "new_study_2")
  new_pred <- predict(fit, newdata = newdata)
  expect_equal(length(new_pred), 2)
  expect_true(all(is.finite(new_pred)))
})

test_that("mars_rf fits multivariate correlation models", {
  fit <- mars_rf_multivariate(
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
    multivariate_covs = ~ Team,
    num_trees = 20,
    seed = 321
  )

  expect_s3_class(fit, "mars_rf")
  expect_equal(fit$structure, "multivariate")
  expect_true("effect_id" %in% fit$candidate_predictors)
  expect_true("Team" %in% fit$candidate_predictors)
  expect_equal(length(predict(fit)), nrow(fit$data))
  expect_s3_class(summary(fit), "summary.mars_rf")

  tree_has_linear_model <- function(node) {
    if(isTRUE(node$is_leaf)) {
      return(!is.null(node$linear_model))
    }
    tree_has_linear_model(node$left) || tree_has_linear_model(node$right)
  }
  expect_true(any(vapply(fit$forest, function(tree_obj)
    tree_has_linear_model(tree_obj$fit$tree), logical(1))))

  new_pred <- predict(fit, newdata = fit$data[1:6, , drop = FALSE])
  expect_equal(length(new_pred), 6)
  expect_true(length(unique(round(new_pred, 6))) > 1)
})
