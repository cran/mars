continuous_fit <- function(d, measure, ...) compute_es(d,measure=measure,design="independent_groups",
  input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,...)
continuous_fixture <- function() data.frame(m1=c(12,-3),m2=c(10,2),sd1=c(3,7),sd2=c(2,4),n1=c(20,11),n2=c(30,8))

test_that("MD matches independent formulas and retains raw units", {
  d <- continuous_fixture(); f <- continuous_fit(d,"MD")
  expect_equal(f$data$yi,d$m1-d$m2)
  expect_equal(f$data$vi,d$sd1^2/d$n1+d$sd2^2/d$n2)
  expect_equal(f$data$correction,rep("none",2))
  expect_true(all(is.na(f$data$d)))
  dd <- d; dd[c("m1","m2","sd1","sd2")] <- dd[c("m1","m2","sd1","sd2")]*100
  scaled <- continuous_fit(dd,"MD")
  expect_equal(scaled$data$yi,100*f$data$yi)
  expect_equal(scaled$data$vi,1e4*f$data$vi)
  expect_true(all(continuous_fit(d,"MD",correction="hedges_exact")$data$status=="incompatible_design"))
})

test_that("Glass uses reference-specific correction and variance", {
  d <- continuous_fixture()
  for(ref in 1:2) for(corr in c("none","hedges_exact","hedges_approx")) {
    f <- continuous_fit(d,"GLASS",reference_group=ref,correction=corr)
    sr <- d[[paste0("sd",ref)]]; nr <- d[[paste0("n",ref)]]
    so <- d[[paste0("sd",3-ref)]]; no <- d[[paste0("n",3-ref)]]
    J <- switch(corr,none=1,hedges_exact=gamma((nr-1)/2)/(sqrt((nr-1)/2)*gamma((nr-2)/2)),hedges_approx=1-3/(4*(nr-1)-1))
    expected <- J*(d$m1-d$m2)/sr
    expect_equal(f$data$yi,expected)
    expect_equal(f$data$vi,(so/sr)^2/(no-1)+1/(nr-1)+expected^2/(2*(nr-1)))
    expect_equal(f$data$df,nr-1)
  }
  expect_true(all(continuous_fit(d,"GLASS")$data$status=="missing_input"))
  expect_true(all(continuous_fit(d,"GLASS",reference_group=3)$data$status=="invalid_input"))
  dd <- d; dd$sd2 <- 0
  expect_true(all(continuous_fit(dd,"GLASS",reference_group=2)$data$status=="invalid_input"))
  dd <- d; dd$n2 <- c(2,3)
  f <- continuous_fit(dd,"GLASS",reference_group=2)
  expect_equal(f$data$status,c("correction_unavailable","variance_unavailable"))
  expect_true(all(is.na(f$data$vi)))
  expect_true(is.na(f$data$yi[1]))
  expect_true(is.finite(f$data$yi[2]))
})

test_that("mixed measures preserve route provenance and reconstruction", {
  d <- continuous_fixture()
  d <- d[c(1,1,2),]; d$metric <- c("MD","SMD","GLASS")
  d$se1 <- d$sd1/sqrt(d$n1); d$se2 <- d$sd2/sqrt(d$n2)
  f <- compute_es(d,measure=metric,design="independent_groups",input="means_se",m1=m1,m2=m2,n1=n1,n2=n2,
    se1=se1,se2=se2,se_type="unadjusted_mean",reference_group=2)
  expect_equal(f$data$status,rep("ok",3))
  expect_equal(f$provenance$route_id,c("md.means_se.v1","smd.means_se.v1","glass.means_se.v1"))
  expect_equal(f$data$correction,c("none","hedges_exact","hedges_exact"))
  expect_equal(f$data$variance_method,c("LS","LS","HET"))
  for(i in 1:3) expect_equal(f$data$yi[i],continuous_fit(d[i,],d$metric[i],reference_group=2)$data$yi)
})

test_that("arm reversal preserves the same physical Glass reference", {
  d <- continuous_fixture(); swapped <- d
  swapped[c("m1","m2","sd1","sd2","n1","n2")] <- d[c("m2","m1","sd2","sd1","n2","n1")]
  for(metric in c("MD","GLASS")) {
    a <- continuous_fit(d,metric,reference_group=2)
    b <- continuous_fit(swapped,metric,reference_group=1)
    expect_equal(a$data$yi,-b$data$yi); expect_equal(a$data$vi,b$data$vi)
  }
})

test_that("CI reconstruction supports MD and Glass with unit and eligibility checks", {
  d <- continuous_fixture()
  d$lo1 <- d$m1-qt(.975,d$n1-1)*d$sd1/sqrt(d$n1)
  d$hi1 <- 2*d$m1-d$lo1
  d$lo2 <- d$m2-qt(.975,d$n2-1)*d$sd2/sqrt(d$n2)
  d$hi2 <- 2*d$m2-d$lo2
  for(metric in c("MD","GLASS")) {
    a <- continuous_fit(d,metric,reference_group=2)
    b <- compute_es(d,measure=metric,design="independent_groups",input="means_ci",m1=m1,m2=m2,n1=n1,n2=n2,
      lower1=lo1,upper1=hi1,lower2=lo2,upper2=hi2,ci_level1=.95,ci_level2=.95,ci_method="student_t",reference_group=2)
    expect_equal(a$data$yi,b$data$yi); expect_equal(a$data$vi,b$data$vi)
    for(k in c(1e-80,1e80)) {
      dd <- d; dd[c("m1","m2","sd1","sd2")] <- dd[c("m1","m2","sd1","sd2")]*k
      scaled <- continuous_fit(dd,metric,reference_group=2)
      expect_equal(scaled$data$yi/(if(metric=="MD") k else 1),a$data$yi)
      expect_equal(scaled$data$vi/(if(metric=="MD") k^2 else 1),a$data$vi)
    }
    f <- compute_es(d,measure=metric,design="independent_groups",input="student_t")
    expect_true(all(f$data$status=="unsupported"))
  }
})
