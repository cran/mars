test_that('multi-arm splitting preserves whole-study allocation and unavailable routes', {
  arms <- data.frame(s=c(rep('multi',3),rep('ab1',2),rep('ab2',2),rep('ac1',2),rep('ac2',2)),
    t=c('A','B','C','A','B','A','B','A','C','A','C'),
    m=c(0,.2,.7,0,.4,0,.3,0,.5,0,.6),sd=1,n=50)
  b <- network_arm_data(arms,'s','t',mean='m',sd='sd',n='n')
  m <- network_meta(b$data,'study_id','treatment_1','treatment_2','effect','variance',
    sampling_covariance=b$sampling_covariance,observation_id='observation_id',
    heterogeneity='common',tau2=.05,diagnostics=FALSE)
  split <- network_nodesplit(m)
  expect_equal(sum(split$estimable),1L)
  expect_match(split$reason[!split$estimable][1],'No independent indirect')
})

test_that('known-covariance sparse prediction remains available in mars', {
  d <- network_comparison_triangle()[1:3,]
  m <- network_meta(d,'s','a','b','g','v',heterogeneity='common',tau2=.05,diagnostics=FALSE)
  expect_true(all(is.finite(network_prediction_intervals(m)$lower)))
})

test_that('simulated joint SUCRA targets original Gaussian contrast probabilities', {
  skip_unless_extended()
  f <- senn2013_models()$random;expected <- network_comparison_gaussian_sucra(f)
  nsim <- 20000L
  r <- network_rankings(f,benefit_direction='lower',nsim=nsim,seed=101)
  observed <- stats::setNames(r$rankings$sucra,r$rankings$treatment)[names(expected)]
  mcse <- network_comparison_rank_mcse(r,nsim)[names(expected)]
  # Six Monte Carlo standard errors, not equality of random samples.
  expect_true(all(abs(observed-expected)<6*mcse+.01))
  expect_equal(rowSums(r$rank_probability),rep(1,length(expected)),ignore_attr=TRUE)
  expect_equal(sum(r$rankings$sucra),50*length(expected),tolerance=1e-8)
  expect_equal(expected['Acarbose'],c(Acarbose=51.8616165568108),tolerance=1e-7)
})

test_that('Senn2013 monotherapy components reproduce the source model without additivity df', {
  f <- senn2013_models()$random
  c <- network_component_meta(f,inactive='Placebo')
  basic <- setdiff(f$treatments,'Placebo');rows <- match(basic,c$component_effects$component)
  expect_equal(c$component_effects$estimate[rows],as.numeric(f$basic_effects[basic]),tolerance=1e-8)
  expect_equal(c$component_effects$std_error[rows],sqrt(diag(f$basic_effects_covariance)),ignore_attr=TRUE)
  expect_equal(c$fit_stats$df,0L)
  expect_true(is.na(c$fit_stats$p_value))
})
