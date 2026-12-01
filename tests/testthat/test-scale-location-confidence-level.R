test_that("location-scale summaries apply the confidence level to both tables", {
  specs <- list(
    univariate = list(formula = effect ~ year, studyID = "study"),
    multilevel = list(formula = effect ~ year + (1 | district/study),
                      studyID = "district")
  )
  for (structure in names(specs)) {
    spec <- specs[[structure]]
    fit <- mars(
      data = school, formula = spec$formula, scale_formula = ~ 1,
      studyID = spec$studyID, variance = "var", varcov_type = structure,
      structure = structure, estimation_method = "MLE"
    )
    before <- unserialize(serialize(fit, NULL))
    default <- summary(fit)
    expect_equal(summary(fit, level = .95), default)
    levels <- c(.90, .95, .99)
    summaries <- lapply(levels, function(level) summary(fit, level = level))

    for (field in c("beta", "scale_beta")) {
      reference <- default[[field]]
      expect_true(all(is.finite(reference$SE) & reference$SE > 0))
      # Preserve the historical 95% Wald bounds.
      expect_equal(reference$lower, reference$estimate + qnorm(.025) * reference$SE)
      expect_equal(reference$upper, reference$estimate + qnorm(.975) * reference$SE)
      invariant <- c("estimate", "SE", "z_test", "p_value")
      for (i in seq_along(levels)) {
        tab <- summaries[[i]][[field]]
        critical <- qnorm((1 + levels[i]) / 2)
        expect_equal(tab$lower, tab$estimate - critical * tab$SE)
        expect_equal(tab$upper, tab$estimate + critical * tab$SE)
        expect_equal(tab[, invariant], reference[, invariant])
      }
      widths <- do.call(cbind, lapply(summaries, function(s) {
        s[[field]]$upper - s[[field]]$lower
      }))
      expect_true(all(widths[, 1] < widths[, 2]))
      expect_true(all(widths[, 2] < widths[, 3]))
    }
    for (i in seq_along(levels)) {
      expect_equal(
        unname(as.matrix(summaries[[i]]$beta[, c("lower", "upper")])),
        unname(confint(fit, level = levels[i]))
      )
    }
    expect_true(isTRUE(all.equal(fit, before, check.environment = FALSE)))
  }
})
