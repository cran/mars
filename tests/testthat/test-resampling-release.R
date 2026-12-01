release_rep <- function(beta, terms = "(Intercept)") list(
  structure = "univariate", beta_r = beta, est_values = list(Tau = 0),
  design_matrix = matrix(1, 2, length(beta), dimnames = list(NULL, terms)))

release_args <- function(data) list(data = data, studyID = "study", effectID = NULL,
  sample_size = NULL, formula = yi ~ 1, variance = "vi",
  varcov_type = "univariate", structure = "univariate", tau2 = 0)

test_that("bootstrap and jackknife match manual weighted refits on identical draws", {
  d <- data.frame(study = 1:8, yi = c(.1, .4, -.1, .5, .3, .8, .7, .2), vi = seq(.05, .4, length.out = 8))
  set.seed(10); i <- sample.int(8, 8, replace = TRUE)
  set.seed(10); b <- do.call(bootstrap_mars, release_args(d))
  expect_equal(as.numeric(b$beta_r), weighted.mean(d$yi[i], 1/d$vi[i]), tolerance = 1e-8)
  j <- do.call(replicate_jackknife, release_args(d))
  manual <- vapply(1:8, function(i) weighted.mean(d$yi[-i], 1/d$vi[-i]), numeric(1))
  expect_equal(vapply(j, function(z) as.numeric(z$beta_r), numeric(1)), stats::setNames(manual, as.character(1:8)), tolerance = 1e-8)
  s <- compute_alt_stats(j)
  changes <- manual - weighted.mean(d$yi, 1/d$vi)
  expect_equal(s$summary["(Intercept)", "max_abs_change"], max(abs(changes)), tolerance = 1e-8)
  expect_equal(s$summary["(Intercept)", "point_estimate"], weighted.mean(d$yi, 1/d$vi), tolerance = 1e-8)
  expect_equal(s$omission_changes[["(Intercept)"]], changes, tolerance = 1e-8)
  comparison <- s$jackknife_comparisons
  expected_se <- vapply(1:8, function(i) sqrt(1/sum(1/d$vi[-i])), numeric(1))
  original_se <- sqrt(1/sum(1/d$vi))
  expect_equal(comparison$se, expected_se, tolerance = 1e-8)
  expect_equal(comparison$se_change, expected_se - original_se, tolerance = 1e-8)
  expect_equal(comparison$ci_lower, manual - qnorm(.975)*expected_se, tolerance = 1e-8)
  expect_equal(comparison$ci_upper_change,
    changes + qnorm(.975)*(expected_se-original_se), tolerance = 1e-8)
  expect_identical(comparison$omitted_unit, as.character(1:8))
  expect_true(s$jackknife_uncertainty$complete)
  expect_equal(s$jackknife_uncertainty$max_abs_se_change, max(abs(expected_se-original_se)))
  s90 <- compute_alt_stats(j, level = .9)
  expect_equal(s90$jackknife_comparisons$ci_lower, manual - qnorm(.95)*expected_se, tolerance = 1e-8)
})

test_that("multilevel bootstrap keeps blocks independent at every grouping level", {
  local_mocked_bindings(mars = function(data, weights = NULL, ...) list(data = data, weights = weights), .package = "mars")
  d <- data.frame(study = paste0("s", 1:6), district = rep(c("a", "b", "c"), each = 2),
                  row_id = 1:6, yi = 1:6, vi = .1)
  args <- list(data = d, studyID = "district", effectID = NULL, sample_size = NULL,
    formula = yi ~ 1 + (1 | district/study), variance = "vi",
    varcov_type = "multilevel", structure = "multilevel")
  W <- diag(6); W[1,2] <- W[2,1] <- .2; W[3,4] <- W[4,3] <- .3
  set.seed(1); selected <- sample.int(3, 3, replace = TRUE)
  set.seed(1); b <- do.call(bootstrap_mars, c(args, list(weights = W)))
  expect_equal(length(unique(b$data$district)), 3)
  expect_equal(length(unique(b$data$study)), 6)
  expect_equal(b$data$row_id, unlist(lapply(selected, function(i) (2*i-1):(2*i))))
  manual <- as.matrix(Matrix::bdiag(lapply(selected, function(i) W[(2*i-1):(2*i),(2*i-1):(2*i)])))
  expect_equal(b$weights, manual)
  j <- do.call(sample_jackknife, c(list(leave_out = "b"), args, list(weights = W)))
  expect_equal(j$weights, W[c(1,2,5,6),c(1,2,5,6)])
  args$data$district <- 7L
  expect_error(do.call(bootstrap_mars, args), "at least two")
})

test_that("supplied inverse sampling weights affect actual fits and their resamples", {
  d <- data.frame(study=c("z","a","q","b","p"),yi=c(.1,.4,-.1,.5,.3),vi=1)
  w <- c(1,4,2,8,3);args<-release_args(d);args$weights<-diag(w)
  f <- do.call(mars,args)
  expect_equal(as.numeric(f$beta_r),weighted.mean(d$yi,w),tolerance=1e-8)
  set.seed(31);i<-sample.int(5,5,TRUE)
  set.seed(31);b<-do.call(bootstrap_mars,args)
  expect_equal(as.numeric(b$beta_r),weighted.mean(d$yi[i],w[i]),tolerance=1e-8)
  j<-do.call(sample_jackknife,c(list(leave_out=2),args))
  expect_equal(as.numeric(j$beta_r),weighted.mean(d$yi[-2],w[-2]),tolerance=1e-8)
  d$x<-c(1,NA,2,3,4);args$data<-d;args$formula<-yi~x
  fit<-do.call(mars,args)
  keep<-!is.na(d$x);X<-model.matrix(~x,d[keep,]);W<-diag(w[keep])
  expect_equal(as.numeric(fit$beta_r),as.numeric(solve(crossprod(X,W%*%X),crossprod(X,W%*%d$yi[keep]))),tolerance=1e-8)
})

test_that("long multivariate and robust bootstrap units stay intact", {
  local_mocked_bindings(mars = function(data, ...) list(data = data), .package = "mars")
  d <- data.frame(study = rep(c("s1", "s2", "s3"), each = 2), outcome = rep(c("a", "b"), 3), yi = 1:6)
  b <- bootstrap_mars(data = d, studyID = "study", effectID = "outcome", sample_size = NULL,
                       effectsize_type = "smd", effectsize_name = "yi", varcov_type = "smd_outcome")
  expect_true(all(table(b$data$study) == 2))
  expect_true(all(vapply(split(b$data$outcome, b$data$study), function(x) setequal(x, c("a", "b")), logical(1))))
  d$lab <- c("l1", "l1", "l1", "l1", "l2", "l2")
  b <- bootstrap_mars(data = d, studyID = "study", effectID = "outcome", sample_size = NULL,
    effectsize_type = "smd", effectsize_name = "yi", varcov_type = "smd_outcome", robustID = "lab")
  expect_equal(length(unique(b$data$lab)), 2)
  expect_true(all(table(b$data$lab) %in% c(2,4)))
  j <- replicate_jackknife(data = d, studyID = "study", effectID = "outcome", sample_size = NULL,
    effectsize_type = "smd", effectsize_name = "yi", varcov_type = "smd_outcome", robustID = "lab")
  expect_identical(names(j), c("l1", "l2"))
})

test_that("incomplete jackknife terms retain valid sensitivity results and preserve names", {
  original <- release_rep(c(3, 5), c("x", "x.df"))
  reps <- list(release_rep(c(1, 2), c("x", "x.df")),
               release_rep(c(NA_real_, 4), c("x", "x.df")),
               release_rep(c(NA_real_, 6), c("x", "x.df")))
  s <- compute_alt_stats(reps, "jackknife", original_fit = original)
  expect_true(all(c("x", "x.df") %in% rownames(s$summary)))
  expect_false(s$summary["x", "complete"])
  expect_equal(s$summary["x", "max_abs_change"], 2)
  expect_true(s$summary["x.df", "complete"])
  expect_equal(s$summary["x", "point_estimate"], 3)
  failed <- list(reps[[1]], structure(list(message = "failed"), class = "mars_resample_error"))
  f <- compute_alt_stats(failed, "jackknife", original_fit = original)
  expect_true(all(!f$summary$complete))
  expect_equal(f$number_failed, 1)
  named <- compute_alt_stats(list(release_rep(c(1,2),c("sd","Tau")),
                                   release_rep(c(3,4),c("sd","Tau"))), type = "bootstrap")
  expect_true(all(c("sd","Tau") %in% rownames(named$summary)))
  expect_true(any(grepl("^statistic\\.",rownames(named$summary))))
})

test_that("controls and custom quantiles are validated and printed consistently", {
  args <- release_args(data.frame(study = 1:5, yi = 1:5, vi = .1))
  expect_error(do.call(replicate_bootstrap, c(list(number_bootstraps = 2.9), args)), "integer")
  expect_error(do.call(replicate_bootstrap, c(list(number_bootstraps = 0), args)), "integer")
  expect_error(mars_alt_estimation(type = "invalid"), "arg")
  expect_error(do.call(sample_jackknife, c(list(leave_out = 10), args)), "existing")
  reps <- lapply(1:4, release_rep)
  s <- compute_alt_stats(reps, type = "bootstrap", quantiles = .5, level = .9)
  expect_equal(ncol(s$quantiles), 1L)
  expect_equal(s$summary["(Intercept)", "ci_lower"], as.numeric(quantile(1:4, .05)))
  expect_output(summary(s), "percentile bootstrap")
  expect_error(compute_alt_stats(reps, type = "bootstrap", quantiles = c(.5, .5)), "distinct")
  expect_error(compute_alt_stats(reps, type = "bootstrap", level = 1), "strictly")
})

release_network <- function() data.frame(
  study = rep(c("s1", "s2", "s3"), each = 2), id = letters[1:6],
  a = "A", b = rep(c("B", "C"),3), y = c(.1,.3,.2,.4,.3,.5), v = .1)

test_that("network resampling rebuilds covariance from all supported channels", {
  d <- release_network()
  S <- diag(.1,6); for(i in c(1,3,5)) S[i,i+1] <- S[i+1,i] <- .03
  dimnames(S) <- list(d$id,d$id)
  args <- list(data = d, study_id = "study", treatment_1 = "a", treatment_2 = "b",
               effect = "y", variance = "v", observation_id = "id", diagnostics = FALSE)
  set.seed(1); dense <- do.call(bootstrap_network_meta, c(args, list(sampling_covariance = S)))
  expect_equal(length(unique(dense$fit$data$study_id)), 3L)
  expect_false(anyDuplicated(dense$fit$data$.observation_id) > 0)
  expect_equal(sort(dense$fit$sampling_covariance[dense$fit$sampling_covariance != 0]),
               sort(S[S != 0]))
  attr(args$data, "sampling_covariance") <- S
  set.seed(1); via_attr <- do.call(bootstrap_network_meta, args)
  expect_equal(dense$basic_effects, via_attr$basic_effects)
  expect_equal(dense$fit$sampling_covariance, via_attr$fit$sampling_covariance)
  args$data <- d
  blocks <- lapply(split(seq_len(6), d$study), function(i) S[i,i,drop=FALSE])
  set.seed(1); via_blocks <- do.call(bootstrap_network_meta, c(args, list(sampling_covariance = blocks)))
  expect_equal(dense$basic_effects, via_blocks$basic_effects)
  j <- do.call(jackknife_network_meta, c(list(leave_out = "s2"), args, list(sampling_covariance = S)))
  expect_equal(nrow(j$fit$data), 4L)
  manual_args <- args; manual_args$data <- d[-c(3,4),]
  manual_args$sampling_covariance <- S[-c(3,4),-c(3,4)]
  manual <- do.call(network_meta, manual_args)
  expect_equal(j$basic_effects, manual$basic_effects)
  expect_equal(j$basic_effects_covariance, manual$basic_effects_covariance)
})

test_that("network losses retain original estimands and flag incomplete sensitivities", {
  d <- data.frame(study = c("s1","s2","s3"), a = c("A","B","B"),
                  b = c("B","C","C"), y = c(.2,.3,.4), v = .1)
  j <- replicate_network_jackknife(d, "study", treatment_1 = "a", treatment_2 = "b",
    effect = "y", variance = "v", assume_independent = TRUE, diagnostics = FALSE, on_error = "keep")
  expect_s3_class(j[[1]], "nma_resample_error")
  s <- summary(j)
  expect_equal(s$number_failed, 1)
  expect_true(all(!s$summary$complete))
  expect_equal(s$summary["basic_effects.C", "point_estimate"], .55, tolerance = 1e-8)
})

test_that("network outcome and treatment labels retain structured identities", {
  d <- expand.grid(study = c("s1","s2","s3"), outcome = c("pain","function"), stringsAsFactors = FALSE)
  d$a <- "A_vs_B"; d$b <- "C D"; d$v <- .1; d$y <- c(.1,.2,.3,1.1,1.2,1.3)
  fit <- network_meta(d,"study","a","b","y","v",outcome="outcome",
                      treatment_effects="by_outcome",assume_independent=TRUE,diagnostics=FALSE)
  s <- compute_network_alt_stats(list(fit,fit), type = "bootstrap", original_fit = fit)
  z <- s$effects_summary[s$effects_summary$effect_type == "total",]
  expect_equal(nrow(z),2)
  expect_setequal(z$outcome,c("pain","function"))
  expect_true(all(z$treatment_1 == "A_vs_B"))
  expect_true(all(z$treatment_2 == "C D"))
  expect_equal(sort(z$point_estimate),c(.2,1.2),tolerance=1e-8)
})

test_that("RNG streams match across sequential and multisession backends", {
  skip_if_not_installed("future")
  old <- future::plan(); on.exit(future::plan(old))
  future::plan(future::sequential)
  a <- mars:::apply_replicates(1:5,function(i) runif(3),future_seed=42L)
  b <- mars:::apply_replicates(1:5,function(i) runif(3),future_seed=42L)
  expect_identical(a,b)
  expect_false(identical(a[[1]],a[[2]]))
  # I(1L) forces a separate R session without requiring multiple CPU cores.
  future::plan(future::multisession,workers=I(1L))
  expect_identical(a,mars:::apply_replicates(1:5,function(i) runif(3),future_seed=42L))
})

test_that("RF validation holds out outer groups in nested models", {
  d <- data.frame(district = rep(1:6,each=4), study = rep(1:12,each=2),
                  x = rep(1:6,each=4), v = .1)
  d$y <- d$x + rep(c(-.1,.1),12)
  fit <- mars_rf_multilevel(d,y~x+(1|district/study),"district","v",
                            num_trees=2,minsplit=1000,seed=1)
  v <- mars_rf_validate(fit,folds=3,seed=2,permutation_repeats=2)
  expect_equal(length(v$assignments),6)
  expect_equal(v$coverage,1)
  expect_true(all(v$folds$status == "ok"))
  expect_true(all(vapply(split(v$predictions$fold,v$predictions$group),function(z) length(unique(z))==1,logical(1))))
})
