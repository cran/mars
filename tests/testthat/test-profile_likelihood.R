school_fit_for_profile <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      fit <<- mars(
        formula = effect ~ 1 + (1 | district/study),
        data = school, studyID = "district",
        variance = "var", varcov_type = "multilevel",
        structure = "multilevel",
        estimation_method = "MLE"
      )
    }
    fit
  }
})

bcg_fit_for_profile <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      dat <- bcg
      dat$year <- dat$year - mean(dat$year)
      fit <<- mars(
        formula = yi ~ year,
        data = dat,
        studyID = "trial",
        variance = "vi",
        varcov_type = "univariate",
        structure = "univariate",
        estimation_method = "MLE"
      )
    }
    fit
  }
})

bcg_pub_bias_for_profile <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      profile_data <- bcg
      # Centering preserves fitted values while avoiding an ill-scaled intercept/year pair.
      profile_data$year <- profile_data$year - mean(profile_data$year)
      mars_fit <- mars(
        formula = yi ~ year,
        data = profile_data,
        studyID = "trial",
        variance = "vi",
        varcov_type = "univariate",
        structure = "univariate",
        estimation_method = "MLE"
      )
      fit <<- publication_bias(
        mars_fit,
        method = "beta_selection",
        p_value_tail = "right",
        maxit = 300,
        integration_control=list(rel_tol=1e-10)
      )
    }
    fit
  }
})

profile_test_result <- local({
  profiles <- list()
  function(kind) {
    if (is.null(profiles[[kind]])) {
      profiles[[kind]] <<- switch(kind,
        coefficients = profile_likelihood(
          bcg_fit_for_profile(), parameters = c("year", "tau1"),
          n_points = 5, span = 4
        ),
        surface = profile_likelihood(
          bcg_fit_for_profile(), parameters = c("year", "tau1"),
          parameter_pairs = list(c("year", "tau1")),
          grid = list(year = seq(-.1, .1, length.out = 5),
                      tau1 = c(.05, .1, .3, .6, 1.5)),
          # Let L-BFGS-B stop when the intercept gradient is near zero.
          control = list(maxit = 2000, pgtol = 1e-6)
        ),
        random = profile_random_effects(
          school_fit_for_profile(), tau_indices = 1, n_points = 5, span = 4
        )
      )
    }
    profiles[[kind]]
  }
})

test_that("profile_likelihood profiles named fixed and random parameters", {
  pr <- profile_test_result("coefficients")

  expect_named(pr, c("level", "cutoff", "summary", "profiles", "surfaces"))
  expect_true(is.data.frame(pr$summary))
  expect_equal(pr$summary$parameter, c("year", "tau1"))
  expect_true(all(c("year", "tau1") %in% names(pr$profiles)))

  curve_year <- pr$profiles$year
  expect_true(is.data.frame(curve_year))
  expect_true(all(c("parameter", "parameter_index", "parameter_value", "objective", "converged") %in% names(curve_year)))
  expect_true(all(curve_year$parameter == "year"))

  curve_tau <- pr$profiles$tau1
  expect_true(all(curve_tau$parameter == "tau1"))
  expect_true(all(curve_tau$parameter_value > 0))
})

test_that("profile_likelihood accepts numeric optimizer indices and named grids", {
  fit <- bcg_fit_for_profile()
  custom_grid <- list(year = c(-0.01, 0, 0.01), tau1 = c(0.1, 0.2, 0.3))

  expect_warning(expect_warning(pr <- profile_likelihood(
    fit,
    parameters = c(2, 3),
    grid = custom_grid
  ), "Profile interval for year is not bracketed"),
    "Profile interval for tau1 is not bracketed")

  expect_equal(pr$summary$parameter, c("year", "tau1"))
  expect_equal(pr$profiles$year$parameter_value, custom_grid$year)
  expect_equal(pr$profiles$tau1$parameter_value, custom_grid$tau1)
})

test_that("profile_likelihood profiles publication-bias parameters", {
  skip_unless_extended()
  fit <- bcg_pub_bias_for_profile()

  expect_warning(expect_warning(expect_warning(pr <- profile_likelihood(
    fit,
    parameters = c("year", "alpha", "beta", "tau2"),
    n_points = 5,
    span = 2,
    # Match the unconstrained BFGS optimizer used by the selection-model fit.
    optim_method = "BFGS", control = list(maxit = 1000, reltol = 1e-8)
  ), "Profile interval for year is not bracketed"),
    "Profile interval for alpha is not bracketed"),
    "Profile interval for tau2 is not bracketed")

  expect_named(pr, c("level", "cutoff", "summary", "profiles", "surfaces"))
  expect_equal(pr$summary$parameter, c("year", "alpha", "beta", "tau2"))
  expect_true(all(c("year", "alpha", "beta", "tau2") %in% names(pr$profiles)))
  expect_true(all(pr$profiles$alpha$parameter_value > 0))
  expect_true(all(pr$profiles$beta$parameter_value > 0))
  expect_true(all(pr$profiles$tau2$parameter_value > 0))
})

test_that("profile_likelihood profiles selection shapes on a compact grid", {
  fit <- bcg_publication_bias_fit("beta_binomial")
  grid <- list(alpha = unname(fit$selection["alpha"]) * c(.8, 1, 1.2),
               beta = unname(fit$selection["beta"]) * c(.8, 1, 1.2))
  expect_warning(expect_warning(
    result <- profile_likelihood(fit, parameters = names(grid), grid = grid,
      optim_method = "BFGS", control = list(maxit = 50)),
    "Profile interval for alpha is not bracketed"),
    "Profile interval for beta is not bracketed")

  expect_equal(result$summary$parameter, names(grid))
  for (parameter in names(grid)) {
    expect_equal(result$profiles[[parameter]]$parameter_value, grid[[parameter]])
    expect_true(all(is.finite(result$profiles[[parameter]]$objective)))
  }
})

test_that("profile_likelihood computes 2D surfaces for selected parameter pairs", {
  pr <- profile_test_result("surface")

  expect_true(is.list(pr$surfaces))
  expect_true("year__tau1" %in% names(pr$surfaces))
  surf <- pr$surfaces$year__tau1
  expect_equal(surf$parameters, c("year", "tau1"))
  expect_true(is.matrix(surf$objective))
  expect_equal(dim(surf$objective), c(length(surf$x), length(surf$y)))
  expect_true(is.matrix(surf$converged))
  expect_true(all(surf$converged))
})

test_that("plot.profile_likelihood draws a selected parameter profile", {
  pr <- profile_test_result("coefficients")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  dat <- plot(pr, parameter = "year")
  expect_true(is.data.frame(dat))
  expect_true(all(c("parameter", "parameter_index", "parameter_value", "objective", "converged") %in% names(dat)))
  expect_true(all(dat$parameter == "year"))
})

test_that("plot.profile_likelihood works for publication-bias profiles", {
  pr <- structure(list(
    summary = data.frame(parameter = "alpha", mle = 1, cutoff = 4),
    profiles = list(alpha = data.frame(
      parameter = "alpha", parameter_index = 2L,
      parameter_value = c(.5, 1, 1.5), objective = c(3, 1, 2), converged = TRUE
    ))
  ), class = "profile_likelihood")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  dat <- plot(pr, parameter = "alpha")
  expect_true(is.data.frame(dat))
  expect_true(all(dat$parameter == "alpha"))
  expect_true(all(dat$parameter_value > 0))
  expect_equal(dat, pr$profiles$alpha)
})

test_that("plot.profile_likelihood draws contour plots for 2D surfaces", {
  pr <- profile_test_result("surface")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  surf <- plot(pr, parameter = c("year", "tau1"), type = "contour")
  expect_true(is.list(surf))
  expect_equal(surf$parameters, c("year", "tau1"))
})

test_that("profile_random_effects returns expected structure", {
  pr <- profile_test_result("random")

  expect_named(pr, c("level", "cutoff", "summary", "profiles"))
  expect_true(is.data.frame(pr$summary))
  expect_equal(nrow(pr$summary), 1)
  expect_true("tau1" %in% names(pr$profiles))

  curve <- pr$profiles$tau1
  expect_true(is.data.frame(curve))
  expect_true(all(c("tau_index", "tau_value", "objective", "converged") %in% names(curve)))
  expect_true(nrow(curve) >= 3)
  expect_true(all(curve$tau_value > 0))
  expect_true(any(is.finite(curve$objective)))
})

test_that("plot.profile_likelihood supports profile_random_effects output", {
  pr <- profile_test_result("random")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  dat <- plot(pr)
  expect_true(is.data.frame(dat))
  expect_true(all(c("tau_index", "tau_value", "objective", "converged") %in% names(dat)))
  expect_equal(dat$tau_index, rep(1L, nrow(dat)))
})

test_that("profile_random_effects honors custom grids", {
  fit <- school_fit_for_profile()
  g <- c(0.1, 0.2, 0.3)

  expect_warning(pr <- profile_random_effects(
    fit,
    tau_indices = 1,
    grid = list(g)
  ), "Profile interval for tau1 is not bracketed")

  expect_equal(pr$profiles$tau1$tau_value, sort(unique(g)))
})

test_that("profile_random_effects validates inputs", {
  fake_lasso <- list(est_values = list(), optim_values = list(), estimator = "LASSO")
  expect_error(profile_random_effects(fake_lasso), "does not currently support LASSO")

  fit <- school_fit_for_profile()
  expect_error(
    profile_random_effects(fit, tau_indices = fit$q_r + 1),
    "between 1 and q_r"
  )
  expect_error(
    profile_random_effects(fit, tau_indices = 1, grid = list(0.2)),
    "at least two finite values"
  )
})

test_that("profile_likelihood validates parameter specifications", {
  fit <- bcg_fit_for_profile()

  expect_error(
    profile_likelihood(fit, parameters = "nope"),
    "unknown parameters"
  )
  expect_error(
    profile_likelihood(fit, parameters = 99),
    "valid optimizer parameters"
  )
})
