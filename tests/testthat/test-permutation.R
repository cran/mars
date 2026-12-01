permutation_args <- function(data, formula = yi ~ 1) list(
  data = data, studyID = "study", effectID = NULL, sample_size = NULL,
  formula = formula, variance = "vi", varcov_type = "univariate",
  structure = "univariate", tau2 = 0)

test_that("sign tests enumerate the null and preserve effects", {
  d <- data.frame(study = 1:5, yi = c(.1, .3, -.2, .5, .4), vi = c(.1, .2, .1, .3, .2))
  reps <- do.call(replicate_permutation, c(list(exact = TRUE), permutation_args(d)))
  s <- compute_alt_stats(reps)
  expect_length(reps, 32)
  expect_equal(s$summary$monte_carlo_se, 0)
  expect_false(any(c("ci_lower", "ci_upper") %in% names(s$summary)))
  expect_true(s$exact)
  expect_output(summary(s), "Permutation")
  one <- do.call(permutation_mars, permutation_args(d))
  expect_equal(abs(one$data$yi), abs(d$yi))
})

test_that("moderator global-null permutations preserve response values", {
  d <- data.frame(study = 1:5, yi = c(.1, .3, -.2, .5, .4), vi = .1, x = 1:5)
  args <- permutation_args(d, yi ~ x)
  expect_error(do.call(replicate_permutation, args), "assume_exchangeable")
  reps <- do.call(replicate_permutation, c(list(exact = TRUE, assume_exchangeable = TRUE), args))
  s <- compute_alt_stats(reps)
  expect_true(any(vapply(reps, function(z) !identical(z$data$x, d$x), logical(1))))
  expect_true(all(vapply(reps, function(z) identical(z$data$yi, d$yi), logical(1))))
})

test_that("random tests include identity, preserve RNG streams and never return zero", {
  d <- data.frame(study = 1:8, yi = 1:8, vi = .1)
  args <- permutation_args(d)
  a <- do.call(replicate_permutation, c(list(number_permutations = 19, future_seed = 42L), args))
  expect_warning(
    b <- do.call(conduct_permutation, c(list(number_permutations = 19, future_seed = 42L), args)),
    "replicate_permutation", class = "deprecatedWarning"
  )
  expect_equal(attr(a, "permutation")$statistics, attr(b, "permutation")$statistics)
  expect_length(a, 20)
  expect_identical(a[[1]]$data$yi, d$yi)
  s <- compute_alt_stats(a)
  expect_gte(s$summary$p_value, 1/20)
  meta <- attr(a, "permutation"); meta$statistics[2,1] <- NA_real_
  attr(a, "permutation") <- meta
  expect_true(is.na(compute_alt_stats(a)$summary$p_value))
})

test_that("unsupported permutation contracts fail explicitly", {
  d <- data.frame(study = 1:5, yi = 1:5, vi = .1)
  args <- permutation_args(d)
  args$structure <- "multilevel"; args$formula <- yi ~ 1 + (1 | study)
  expect_error(do.call(replicate_permutation, args), "supports independent")
  args <- permutation_args(d); args$data$study <- 1L
  expect_error(do.call(replicate_permutation, args), "one independent")
  args <- permutation_args(d); args$formula <- log(yi) ~ 1
  expect_error(do.call(replicate_permutation, args), "untransformed")
  expect_error(do.call(replicate_permutation, c(list(exact = TRUE, max_exact = 10), permutation_args(d))), "max_exact")
  expect_error(compute_alt_stats(list(), type = "permutation"), "observed/null")
})
