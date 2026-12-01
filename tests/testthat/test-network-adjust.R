adjust_fit <- function(d=consistent_fixture(), ...) {
  network_meta(d,"s","a","b","g","v", observation_id="id",
    diagnostics=FALSE,assume_independent=TRUE,...)
}

test_that("treatment multiplicity uses the full pair family without changing fit", {
  raw <- adjust_fit()
  expect_identical(raw$adjustment$method,"none")
  expect_equal(raw$effects$total_p_value,raw$effects$total_p_adjusted)
  for(model in c("coherent","multivariate","multilevel","wls")) {
    for(method in c("holm","bonferroni")) {
      f <- adjust_fit(model_type=model,heterogeneity="none",adjust=method)
      expect_equal(f$fit$beta,raw$fit$beta)
      expect_equal(f$fit$vcov,raw$fit$vcov)
      expect_equal(f$effects$total_ci_lower,raw$effects$total_ci_lower)
      p <- 2*pnorm(abs(f$effects$total/f$effects$total_se),lower.tail=FALSE)
      expect_equal(f$effects$total_p_value,p)
      expect_equal(f$effects$total_p_adjusted,p.adjust(p,method))
      expect_equal(f$adjustment$size,3L)
      expect_identical(f$adjustment$interval_type,"pointwise")
    }
  }
  expect_error(adjust_fit(adjust="BH"),"arg")
})

test_that("adjustment is invariant to reference and uses CR1 degrees of freedom", {
  a <- adjust_fit(adjust="holm",inference="CR1",reference="A")
  b <- adjust_fit(adjust="holm",inference="CR1",reference="B")
  expect_equal(a$effects$total_p_adjusted,b$effects$total_p_adjusted)
  p <- 2*pt(abs(a$effects$total/a$effects$total_se),df=5,lower.tail=FALSE)
  expect_equal(a$effects$total_p_value,p)
  expect_equal(a$effects$total_p_adjusted,p.adjust(p,"holm"))
})

test_that("outcome-specific pairs are adjusted together across strata", {
  d <- consistent_fixture(); dd <- d
  d$o <- "one"; dd$o <- "two"; dd$id <- paste0(dd$id,"b"); dd$g <- dd$g+.3
  f <- adjust_fit(rbind(d,dd),outcome="o",treatment_effects="by_outcome",
    adjust="bonferroni")
  expect_equal(f$adjustment$size,6L)
  expect_equal(f$effects$total_p_adjusted,pmin(1,6*f$effects$total_p_value))
})
