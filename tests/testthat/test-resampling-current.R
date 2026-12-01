resampling_current_args <- function(data, formula = yi ~ 1) list(
  data = data, studyID = "study", formula = formula, variance = "vi", tau2 = 0)

test_that("resampling never changes a missing factor reference", {
  d <- data.frame(study = 1:6, yi = c(0, 10, 11, 20, 21, 22), vi = .1,
                  group = c("A", "B", "B", "C", "C", "C"))
  for(factor_input in c(FALSE, TRUE)) {
    if(factor_input) d$group <- factor(d$group)
    args <- resampling_current_args(d, yi ~ group)
    j <- do.call(replicate_jackknife, c(args, list(on_error = "keep")))
    expect_s3_class(j[[1]], "mars_resample_error")
    s <- compute_alt_stats(j)
    expect_equal(s$summary["groupC", "point_estimate"], 21, tolerance = 1e-8)
    expect_false(s$summary["groupC", "complete"])
    expect_equal(s$summary["groupC", "n_valid"], 5)
    expect_equal(s$number_failed, 1)
    expect_error(do.call(sample_jackknife, c(args, list(leave_out = 1))), "not estimable")
    b <- do.call(replicate_bootstrap, c(args, list(number_bootstraps = 8,
      future_seed = 19L, on_error = "keep")))
    for(fit in b) if(inherits(fit, "mars"))
      expect_identical(colnames(fit$design_matrix), c("(Intercept)", "groupB", "groupC"))
  }
})

test_that("network moderator references and transformed coordinates stay fixed", {
  d <- data.frame(study = 1:6, yi = c(0, 10, 11, 20, 21, 22), vi = .1,
                  group = c("A", "B", "B", "C", "C", "C"), a = "A", b = "B")
  for(factor_input in c(FALSE, TRUE)) {
    if(factor_input) d$group <- factor(d$group)
    j <- replicate_network_jackknife(d, "study", treatment_1 = "a", treatment_2 = "b",
      effect = "yi", variance = "vi", moderators = ~ group, diagnostics = FALSE, on_error = "keep")
    expect_s3_class(j[[1]], "nma_resample_error")
    s <- compute_network_alt_stats(j)
    expect_equal(s$summary["total.A_vs_B", "point_estimate"], 0, tolerance = 1e-8)
    expect_false(s$summary["total.A_vs_B", "complete"])
  }
  d$x <- 1:6
  j <- replicate_network_jackknife(d, "study", treatment_1 = "a", treatment_2 = "b",
    effect = "yi", variance = "vi", moderators = ~ poly(x, 2), diagnostics = FALSE)
  X <- attr(j, "original_fit")$fit$design_matrix
  expect_equal(unname(j[[1]]$fit$design_matrix), unname(X[-1, ]))
})

test_that("transformed formulas use the original basis in actual resampled fits", {
  d <- data.frame(study = 1:8, yi = c(0, .2, .3, 1, 1.2, 1.5, 2, 3), vi = .1, x = 1:8)
  for(formula in list(yi ~ poly(x, 2), yi ~ scale(x), yi ~ splines::ns(x, df = 3))) {
    args <- resampling_current_args(d, formula)
    j <- do.call(replicate_jackknife, args)
    X <- attr(j, "original_fit")$design_matrix
    manual <- t(vapply(seq_len(nrow(d)), function(i)
      stats::lm.fit(X[-i, , drop = FALSE], d$yi[-i])$coefficients, numeric(ncol(X))))
    actual <- t(vapply(j, function(fit) as.numeric(fit$beta_r), numeric(ncol(X))))
    expect_equal(unname(actual), unname(manual), tolerance = 1e-7)
    expected <- apply(abs(sweep(manual, 2, as.numeric(attr(j, "original_fit")$beta_r), "-")), 2, max)
    expect_equal(compute_alt_stats(j)$summary[colnames(X), "max_abs_change"], unname(expected), tolerance = 1e-7)
    set.seed(7); rows <- sample.int(8, 8, TRUE)
    set.seed(7); b <- do.call(bootstrap_mars, args)
    expect_equal(as.numeric(b$beta_r), unname(stats::lm.fit(X[rows, ], d$yi[rows])$coefficients), tolerance = 1e-7)
  }
})

test_that("custom contrasts and EM refits retain the original coordinate system", {
  d <- data.frame(study = 1:9, yi = seq(.1, .9, .1), vi = .1,
    group = factor(rep(c("A", "B", "C"), 3)), x = 1:9)
  contrasts(d$group) <- stats::contr.sum(3)
  j <- do.call(replicate_jackknife, resampling_current_args(d, yi ~ group))
  X <- attr(j, "original_fit")$design_matrix
  expect_equal(j[[1]]$design_matrix, X[-1, , drop = FALSE], ignore_attr = TRUE)
  d$x[7] <- NA_real_
  args <- c(resampling_current_args(d, yi ~ scale(x)), list(missing = "em"))
  j <- suppressWarnings(do.call(replicate_jackknife, args))
  expect_true(all(vapply(j, function(z) inherits(z, "mars"), logical(1))))
  spec <- attr(j[[1]]$formula, "mars_resample_design")
  manual <- mars:::rs_design_matrix(spec, j[[1]]$data)
  expect_equal(j[[1]]$design_matrix, manual, ignore_attr = TRUE)
  expect_true(all(is.finite(compute_alt_stats(j)$summary["scale(x)", "max_abs_change"])))
})

test_that("wide correlation moderators use the fitted long-data transformation", {
  d <- data.frame(study = 1:6, N = 60, b_a = seq(.1, .2, .02),
    c_a = seq(.2, .3, .02), c_b = seq(.15, .25, .02), x = 1:6)
  args <- list(data = d, studyID = "study", effectID = NULL, sample_size = "N",
    effectsize_type = "cor", variable_names = c("b_a", "c_a", "c_b"),
    multivariate_covs = ~ scale(x), varcov_type = "weighted", structure = "DIAG1",
    tau2 = rep(.01, 3))
  original <- do.call(mars, args)
  set.seed(7); units <- sample.int(6, 6, TRUE)
  rows <- unlist(lapply(units, function(i) (3*i-2):(3*i)))
  set.seed(7); fit <- do.call(bootstrap_mars, args)
  expect_equal(unname(fit$design_matrix), unname(original$design_matrix[rows, ]), tolerance = 1e-10)
})

test_that("LASSO resampling uses the current numerical defaults and descriptive summaries", {
  d <- data.frame(study = 1:8, x = 1:8, z = cos(1:8),
                  yi = sin(1:8) + .2*(1:8), vi = .1)
  controls <- list(selection = "fixed", lambda = .01, heterogeneity = "none")
  args <- list(data = d, studyID = "study", formula = yi ~ x + z, variance = "vi",
               lasso = TRUE, lasso_args = controls)
  set.seed(19); rows <- sample.int(8, 8, TRUE)
  copied <- d[rows, ]; copied$study <- seq_len(nrow(copied))
  direct <- mars_lasso(copied, "study", yi ~ x + z, "vi", selection = "fixed",
    lambda = .01, heterogeneity = "none")
  set.seed(19); fit <- do.call(bootstrap_mars, args)
  expect_equal(coef(fit), coef(direct), tolerance = 1e-6)
  expect_identical(fit$refit_args$tol, formals(mars_lasso)$tol)
  expect_lt(fit$path_diagnostics$mean_kkt, 1e-4)
  reps <- do.call(replicate_bootstrap, c(args, list(number_bootstraps = 3, future_seed = 7L)))
  s <- compute_alt_stats(reps)
  expect_identical(s$model_information$analysis_type, "lasso")
  expect_false(any(c("ci_lower", "ci_upper", "jackknife_se") %in% names(s$summary)))
  expect_equal(s$summary[names(coef(attr(reps, "original_fit"))), "point_estimate"],
    unname(coef(attr(reps, "original_fit"))))
  expect_true(is.na(s$summary["(Intercept)", "selection_frequency"]))
  expect_true(all(s$summary$selection_frequency[2:3] %in% seq(0, 1, length.out = 4)))
  args$lasso_args$tol <- 1e-6
  j <- do.call(sample_jackknife, c(args, list(leave_out = 2)))
  expect_identical(j$refit_args$tol, 1e-6)
  expect_false("jackknife_se" %in% names(compute_alt_stats(list(j), type = "jackknife",
    original_fit = attr(reps, "original_fit"))$summary))
  args$lasso_args$K <- 3
  expect_error(do.call(bootstrap_mars, args), "current mars_lasso controls")
})

test_that("permutation tails use statistic metadata rather than coefficient names", {
  d <- data.frame(study = 1:5, yi = c(.1, .3, -.2, .5, .4), vi = .1, .omnibus = 1:5)
  for(alternative in c("less", "greater", "two.sided")) {
    reps <- do.call(replicate_permutation, c(resampling_current_args(d, yi ~ .omnibus),
      list(number_permutations = 9, future_seed = 1L, assume_exchangeable = TRUE,
           alternative = alternative)))
    meta <- attr(reps, "permutation")
    s <- compute_alt_stats(reps)
    expect_identical(meta$statistic_kind, c("coefficient", "omnibus"))
    expect_false(anyDuplicated(colnames(meta$statistics)) > 0)
    x <- meta$statistics[,1]; target <- meta$observed[1]
    extreme <- switch(alternative, less = x <= target + 1e-8,
      greater = x >= target - 1e-8, two.sided = abs(x) >= abs(target) - 1e-8)
    expect_equal(s$summary$p_value[1], mean(extreme))
    expect_equal(s$summary$p_value[2], mean(meta$statistics[,2] >= meta$observed[2] - 1e-8))
    if(alternative == "less") expect_equal(s$summary[".omnibus", "p_value"], .9)
  }
})

test_that("multivariate summaries retain variances and covariances by outcome identity", {
  pairs <- c("Cognitive_Performance", "Somatic_Performance", "Selfconfidence_Performance",
    "Somatic_Cognitive", "Selfconfidence_Cognitive", "Selfconfidence_Somatic")
  args <- list(data = becker09, studyID = "ID", effectID = "numID", sample_size = "N",
    effectsize_type = "cor", varcov_type = "weighted", variable_names = pairs,
    structure = "DIAG1", tau2 = seq(.01, .06, .01))
  b <- do.call(replicate_bootstrap, c(args, list(number_bootstraps = 2, future_seed = 1L)))
  s <- compute_alt_stats(b)
  variances <- grepl("Tau_variance\\.", rownames(s$summary))
  covariances <- grepl("Tau_covariance\\.", rownames(s$summary))
  expect_equal(sum(variances), 6)
  expect_equal(sum(covariances), 15)
  expect_equal(s$summary$point_estimate[variances], seq(.01, .06, .01))
  expect_equal(s$summary$point_estimate[covariances], rep(0, 15))
  expect_true(all(s$summary$ci_lower[variances] > 0))
  expected_labels <- vapply(pairs, mars:::nma_resample_clean_label, character(1))
  expect_true(all(vapply(expected_labels, function(label)
    any(endsWith(rownames(s$summary)[variances], label)), logical(1))))
  args$structure <- "UN"
  args$tau2 <- matrix(.005, 6, 6); diag(args$tau2) <- seq(.01, .06, .01)
  f <- do.call(mars, args)
  full <- compute_alt_stats(list(f, f), type = "bootstrap", original_fit = f)
  expect_equal(full$summary$point_estimate[covariances], rep(.005, 15))
})

test_that("outcome loss cannot rebase a long multivariate model", {
  d <- data.frame(study = c(1, rep(2:5, each = 2)),
    outcome = c("a", rep(c("b", "c"), 4)), yi = seq(.1, .9, .1), vi = .1)
  args <- list(data = d, studyID = "study", effectID = "outcome", sample_size = NULL,
    effectsize_type = "smd", effectsize_name = "yi", variance = "vi",
    varcov_type = "multilevel", structure = "DIAG1", tau2 = rep(.01, 3), intercept = TRUE)
  j <- do.call(replicate_jackknife, c(args, list(on_error = "keep")))
  expect_s3_class(j[["1"]], "mars_resample_error")
  expect_match(j[["1"]]$message, "lost original outcomes")
  expect_true(all(!compute_alt_stats(j)$summary$complete))
})

test_that("resampling requires explicit methods for manually assembled lists", {
  expect_error(compute_alt_stats(list()), "Supply type")
  expect_error(compute_network_alt_stats(list()), "Supply type")
  expect_false("num_bootstraps" %in% names(formals(bootstrap_mars)))
  d <- data.frame(study = 1:4, yi = 1:4, vi = .1)
  expect_error(do.call(bootstrap_mars, c(resampling_current_args(d), list(num_bootstraps = 2))), "number_bootstraps")
})
