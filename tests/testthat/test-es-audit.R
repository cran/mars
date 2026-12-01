test_that("standardized delta variances and covariance survive extreme unit changes", {
  base <- data.frame(outcome=c("x","y"),m1=c(4,5),m2=c(2,3),sd1=c(2,3),sd2=c(1,2),n1=60,n2=50)
  dep <- data.frame(study_id="s",arm_id=c("A","C"),outcome1="x",outcome2="y",time1="post",time2="post",correlation=c(.6,.4))
  run <- function(dat,metric) {
    x <- compute_es(dat,measure=metric,design="independent_groups",input="means_sd",
      m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,reference_group=2,variance_method="JOINT_DELTA")
    compute_es_covariance(x,"s","A","C",outcome,"post",TRUE,TRUE,dependence=dep,same_participants=TRUE)
  }
  for(metric in c("SMD","GLASS")) {
    expected <- run(base,metric)
    for(scale in c(1e-160,1e-81,1e80,1e160)) {
      dat <- base
      dat[1,c("m1","m2","sd1","sd2")] <- dat[1,c("m1","m2","sd1","sd2")]*scale
      actual <- run(dat,metric)
      expect_equal(actual$data$yi,expected$data$yi)
      expect_equal(actual$data$vi,expected$data$vi)
      expect_equal(actual$sampling_covariance,expected$sampling_covariance)
      p <- actual$covariance_provenance
      expect_equal(p$jacobian %*% p$primitive_covariance %*% t(p$jacobian),actual$sampling_covariance)
    }
  }
})

test_that("registry provides route-specific formulas, defaults and optional controls", {
  registry <- es_methods()
  expect_equal(nrow(registry),34L)
  expect_false(anyDuplicated(registry$route_id)>0)
  expect_true(all(c("optional","default_correction","default_variance_method","analysis_scale","variance_formula","effect_direction") %in% names(registry)))
  expect_false(any(grepl("ci_tolerance",registry$required,fixed=TRUE)))
  expect_true(all(grepl("ci_tolerance",registry$optional[registry$input=="means_ci"],fixed=TRUE)))
  expect_match(registry$estimate_formula[registry$measure=="ZPCOR" & registry$input=="regression_t"],"yi=atanh(r)",fixed=TRUE)
  expect_equal(registry$default_variance_method[registry$measure=="GLASS"],rep("HET",3))
  expect_false(any(grepl("pending",registry$source_locator)))
})

test_that("aggregated subgroups retain effect-level inputs for joint covariance", {
  dat <- data.frame(study="s",arm=rep(c("T","C"),each=2),sub=rep(c("a","b"),2),
    outcome="x",m=c(12,13,10,11),sd=3,n=20)
  other <- dat; other$outcome <- "y"; other$m <- other$m*2; other$sd <- other$sd*2
  dat <- rbind(dat,other)
  fit <- aggregate_es_subgroups(dat,study,arm,sub,m,sd,n,"T","C",TRUE,
    outcome_id=outcome,variance_method="JOINT_DELTA")
  expect_identical(fit$original_data,dat)
  expect_equal(nrow(fit$effect_data),2)
  dep <- data.frame(study_id="s",arm_id=c("T","C"),outcome1="x",outcome2="y",
    time1="overall",time2="overall",correlation=.5)
  joint <- compute_es_covariance(fit,study_id=study_id,arm1="T",arm2="C",
    outcome_id=outcome_id,time_id=time_id,independent_arms=TRUE,independent_studies=TRUE,
    dependence=dep,same_participants=TRUE)
  expect_equal(unname(diag(joint$sampling_covariance)),fit$data$vi)
  expect_gt(joint$sampling_covariance[1,2],0)
  expect_identical(joint$original_data,dat)
  bad <- fit; bad$effect_data <- bad$effect_data[2:1,]
  expect_error(compute_es_covariance(bad,"s","T","C",outcome_id,time_id,TRUE,TRUE,
    dependence=dep,same_participants=TRUE),"aligned")
  # The original marginal convention is never silently replaced.
  ls <- fit; ls$data$variance_method <- "LS"
  expect_error(compute_es_covariance(ls,"s","T","C",outcome_id,time_id,TRUE,TRUE,
    dependence=dep,same_participants=TRUE),"JOINT_DELTA")
})
