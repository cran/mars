reconstruct_fixture <- function() {
  d <- data.frame(m1=c(12,7),m2=c(10,9),sd1=c(3,4),sd2=c(2,3),n1=c(20,35),n2=c(30,18))
  d$se1<-d$sd1/sqrt(d$n1);d$se2<-d$sd2/sqrt(d$n2)
  d$level1<-c(.9,.95);d$level2<-c(.99,.9)
  d$lo1<-d$m1-qt((1+d$level1)/2,d$n1-1)*d$se1
  d$hi1<-d$m1+qt((1+d$level1)/2,d$n1-1)*d$se1
  d$lo2<-d$m2-qt((1+d$level2)/2,d$n2-1)*d$se2
  d$hi2<-d$m2+qt((1+d$level2)/2,d$n2-1)*d$se2
  N<-d$n1+d$n2
  d$total<-sqrt(((d$n1-1)*d$sd1^2+(d$n2-1)*d$sd2^2+d$n1*d$n2/N*(d$m1-d$m2)^2)/(N-1))
  d
}
reconstruct_fit <- function(d,route,...) compute_es(d,design="independent_groups",input=route,
  m1=m1,m2=m2,n1=n1,n2=n2,sd1=sd1,sd2=sd2,se1=se1,se2=se2,
  lower1=lo1,upper1=hi1,lower2=lo2,upper2=hi2,ci_level1=level1,ci_level2=level2,
  sd_total=total,...)

test_that("reconstructed summary routes agree with direct SD input", {
  d <- reconstruct_fixture();expected<-reconstruct_fit(d,"means_sd")
  for(route in c("means_se","means_ci","means_total_sd")) {
    f<-reconstruct_fit(d,route,se_type="unadjusted_mean",ci_method="student_t",total_sd_scope="two_groups")
    expect_equal(f$data$yi,expected$data$yi,tolerance=1e-10)
    expect_equal(f$data$vi,expected$data$vi,tolerance=1e-10)
    expect_equal(f$reconstruction$sd_pooled,expected$reconstruction$sd_pooled,tolerance=1e-10)
    expect_equal(f$original_data,d)
    if(route!="means_total_sd") expect_equal(f$reconstruction$sd1_used,d$sd1,tolerance=1e-10)
  }
  mixed <- reconstruct_fit(d,c("means_se","means_ci"),se_type="unadjusted_mean",ci_method="student_t")
  expect_equal(mixed$data$yi,expected$data$yi,tolerance=1e-10)
})

test_that("reconstruction requires explicit eligible definitions", {
  d<-reconstruct_fixture()
  expect_equal(reconstruct_fit(d,"means_se")$data$status,rep("missing_input",2))
  expect_equal(reconstruct_fit(d,"means_se",se_type="contrast")$data$status,rep("incompatible_design",2))
  expect_equal(reconstruct_fit(d,"means_ci",ci_method="bootstrap")$data$status,rep("incompatible_design",2))
  expect_equal(reconstruct_fit(d,"means_total_sd",total_sd_scope="three_groups")$data$status,rep("incompatible_design",2))
  d$level1[1]<-NA
  expect_equal(reconstruct_fit(d,"means_ci",ci_method="student_t")$data$status,c("missing_input","ok"))
})

test_that("CI rounding is explicit and never replaces reported means", {
  d<-reconstruct_fixture();d$m1[1]<-d$m1[1]+.001
  strict<-reconstruct_fit(d,"means_ci",ci_method="student_t")
  expect_equal(strict$data$status[1],"incompatible_design")
  relaxed<-reconstruct_fit(d,"means_ci",ci_method="student_t",ci_tolerance=.01)
  expect_equal(relaxed$data$status,rep("ok",2))
  expect_equal(relaxed$data$yi,reconstruct_fit(d,"means_sd")$data$yi,tolerance=1e-10)
  expect_gt(relaxed$reconstruction$ci_error1[1],0)
  expect_match(relaxed$reconstruction$note[1],"reported means retained")
  expect_equal(relaxed$inputs$ci_tolerance,c(.01,.01))
  d$hi1[1]<-d$lo1[1]
  expect_equal(reconstruct_fit(d,"means_ci",ci_method="student_t")$data$status[1],"invalid_input")
})

test_that("total-SD contradictions and unresolved cancellation are diagnosed", {
  d<-reconstruct_fixture();d$total[1]<-.01
  f<-reconstruct_fit(d,"means_total_sd",total_sd_scope="two_groups")
  expect_equal(f$data$status[1],"invalid_input")
  d<-reconstruct_fixture();N<-d$n1+d$n2
  d$total<-sqrt(d$n1*d$n2/N*(d$m1-d$m2)^2/(N-1))
  expect_true(all(reconstruct_fit(d,"means_total_sd",total_sd_scope="two_groups")$data$status=="numerical_failure"))
})

test_that("reconstruction respects measurement units", {
  d<-reconstruct_fixture()
  for(route in c("means_ci","means_se","means_total_sd")) {
    expected<-reconstruct_fit(d,route,se_type="unadjusted_mean",ci_method="student_t",total_sd_scope="two_groups")
    for(k in c(1e-80,1e80)) {
      dd<-d; fields<-c("m1","m2","sd1","sd2","se1","se2","lo1","hi1","lo2","hi2","total")
      dd[fields]<-dd[fields]*k
      actual<-reconstruct_fit(dd,route,se_type="unadjusted_mean",ci_method="student_t",total_sd_scope="two_groups")
      expect_equal(actual$data$yi,expected$data$yi,tolerance=1e-9)
      expect_equal(actual$data$vi,expected$data$vi,tolerance=1e-9)
    }
  }
})

subgroup_fixture <- function() data.frame(study="s",arm=c("T","T","C","C"),subgroup=c("a","b","a","b"),
  mu=c(1,6,3,5),s=c(1,2,1,2),nn=c(3,3,3,3),id=letters[1:4])
subgroup_fit <- function(d,...) aggregate_es_subgroups(d,study,arm,subgroup,mu,s,nn,
  group1="T",group2="C",source_id=id,...)

test_that("subgroup aggregation matches raw recombination and preserves provenance", {
  d<-subgroup_fixture()
  # These raw groups have the reported sample means and sample SDs.
  raw<-lapply(1:4,function(i) d$mu[i]+c(-d$s[i],0,d$s[i]))
  f<-subgroup_fit(d,disjoint=TRUE)
  aa<-f$aggregation$arms
  expect_equal(aa$mean,c(mean(unlist(raw[1:2])),mean(unlist(raw[3:4]))))
  expect_equal(aa$sd,c(sd(unlist(raw[1:2])),sd(unlist(raw[3:4]))))
  expect_equal(aa$n,c(6,6))
  expect_setequal(f$aggregation$source_map$source_id,d$id)
  expect_true(all(f$aggregation$source_map$effect_id %in% f$data$effect_id))
  expect_true(all(f$aggregation$source_map$arm_key %in% aa$arm_key))
  expect_equal(f$original_data,d)
  expect_null(f$sampling_covariance)
  expect_equal(subgroup_fit(d[4:1,],disjoint=TRUE)$data,f$data)
  contrast<-f$aggregation$contrasts
  direct<-compute_es(contrast,design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2)
  expect_equal(f$data$yi,direct$data$yi)
})

test_that("subgroups enforce design, IDs and outcome/time strata", {
  d<-subgroup_fixture()
  expect_error(subgroup_fit(d),"disjoint")
  expect_error(subgroup_fit(d,disjoint=FALSE),"disjoint")
  dd<-d;dd$subgroup[2]<-"a"
  expect_error(subgroup_fit(dd,disjoint=TRUE),"Duplicate")
  expect_error(subgroup_fit(d[1:2,],disjoint=TRUE),"both selected arms")
  dd<-rbind(d,d);dd$id<-letters[1:8];dd$time<-rep(c("pre","post"),each=4)
  f<-subgroup_fit(dd,disjoint=TRUE,time_id=time)
  expect_equal(nrow(f$data),2)
  expect_setequal(f$data$time_id,c("pre","post"))
  expect_null(f$sampling_covariance)
  dd<-rbind(d,data.frame(study="s",arm="unused",subgroup="x",mu=NA,s=NA,nn=NA,id="unused"))
  f<-subgroup_fit(dd,disjoint=TRUE)
  expect_equal(f$aggregation$excluded_source_ids,"unused")
})

test_that("combined sample SD reproduces an independent raw-data calculation", {
  x <- c(-2, 1, 4, 6, 11)
  y <- c(0, 1, 2, 3, 4, 8, 9)
  d <- data.frame(m1=mean(x), m2=mean(y), n1=length(x), n2=length(y), total=sd(c(x,y)))
  f <- compute_es(d, design="independent_groups", input="means_total_sd",
    m1=m1, m2=m2, n1=n1, n2=n2, sd_total=total, total_sd_scope="two_groups", correction="none")
  pooled <- sqrt(sum(c(x-mean(x), y-mean(y))^2)/(length(x)+length(y)-2))
  expect_equal(f$reconstruction$sd_pooled, pooled)
  expect_equal(f$data$yi, (mean(x)-mean(y))/pooled)
})

test_that("subgroup contrasts respect arm order, units and quoted column names", {
  d <- subgroup_fixture()
  original <- subgroup_fit(d, disjoint=TRUE)
  optional <- NULL
  reversed <- aggregate_es_subgroups(d, "study", "arm", "subgroup", "mu", "s", "nn",
    group1="C", group2="T", disjoint=TRUE, source_id="id", time_id=optional)
  expect_equal(reversed$data$yi, -original$data$yi)
  expect_equal(reversed$data$vi, original$data$vi)
  for(k in c(1e-80, 1e80)) {
    scaled <- d
    scaled$mu <- scaled$mu*k
    scaled$s <- scaled$s*k
    actual <- subgroup_fit(scaled, disjoint=TRUE)
    expect_equal(actual$data$yi, original$data$yi)
    expect_equal(actual$data$vi, original$data$vi)
  }
  d$id[2] <- d$id[1]
  expect_error(subgroup_fit(d, disjoint=TRUE), "Source IDs")
})
