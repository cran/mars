es_test_means <- function(d, ...) compute_es(d, design="independent_groups",input="means_sd",
  m1=m1,sd1=sd1,n1=n1,m2=m2,sd2=sd2,n2=n2,...)
es_test_data <- function() data.frame(m1=c(12,8,-1,10),sd1=c(3,4,2,1),n1=c(30,12,4,3),
                                      m2=c(10,11,-1,9),sd2=c(3,2,3,1),n2=c(30,20,8,3))

test_that("means route matches independent formulas", {
  d <- es_test_data(); f <- es_test_means(d)
  nu <- d$n1+d$n2-2
  expected_d <- (d$m1-d$m2)/sqrt(((d$n1-1)*d$sd1^2+(d$n2-1)*d$sd2^2)/nu)
  J <- gamma(nu/2)/(sqrt(nu/2)*gamma((nu-1)/2))
  expect_equal(f$data$yi,expected_d*J,tolerance=1e-12)
  expect_equal(f$data$vi,1/d$n1+1/d$n2+f$data$yi^2/(2*(d$n1+d$n2)))
  expect_equal(f$data$sei^2,f$data$vi)
  expect_equal(f$data$ci_lb,f$data$yi-qnorm(.975)*f$data$sei)
  expect_equal(f$original_data,d)
  expect_null(f$sampling_covariance)
  expect_equal(nrow(f$diagnostics),0)
  expect_equal(as.data.frame(f),f$data)
})

test_that("eligible statistic routes agree for mixed reporting", {
  d <- es_test_data()
  baseline <- es_test_means(d,correction="none")$data$d
  d$tt <- baseline/sqrt(1/d$n1+1/d$n2)
  d$ff <- d$tt^2; d$dd <- d$n1+d$n2-2
  d$pp <- 2*pt(abs(d$tt),df=d$dd,lower.tail=FALSE)
  d$sgn <- ifelse(d$tt<0,-1,1)
  d$route <- c("means_sd","student_t","anova_f","p_value")
  expected <- es_test_means(d)$data
  f <- compute_es(d,design="independent_groups",input=route,m1=m1,m2=m2,sd1=sd1,sd2=sd2,
    n1=n1,n2=n2,t=tt,f=ff,df=dd,df1=1,p=pp,effect_sign=sgn)
  expect_equal(f$data$yi,expected$yi,tolerance=1e-10)
  expect_equal(f$data$vi,expected$vi,tolerance=1e-10)
  expect_equal(f$provenance$route_id,es_methods()$route_id[1:4])
  # Irrelevant supplied statistics cannot override the chosen route.
  d$tt <- Inf
  expect_equal(es_test_means(d)$data$yi,expected$yi)
})

test_that("correction and variance conventions are explicit and reproducible", {
  d <- es_test_data()
  raw <- es_test_means(d,correction="none")
  approx <- es_test_means(d,correction="hedges_approx",variance_method="J2_LS")
  J <- 1-3/(4*(d$n1+d$n2-2)-1)
  expect_equal(approx$data$yi,J*raw$data$yi)
  expect_equal(approx$data$vi,J^2*raw$data$vi)
  expect_equal(approx$provenance$variance_method,rep("J2_LS",nrow(d)))
  expect_equal(raw$data$metric,rep("cohen_d",nrow(d)))
  expect_equal(es_hedges_J(2),1/sqrt(pi))
  expect_equal(es_hedges_J(1e12),1,tolerance=1e-9)
})

test_that("units, group reversal and row ordering preserve the expected effect", {
  d <- es_test_data(); expected <- es_test_means(d)$data
  for(k in c(1e-100,1e100)) {
    dd <- d;dd[c("m1","m2","sd1","sd2")] <- dd[c("m1","m2","sd1","sd2")]*k
    expect_equal(es_test_means(dd)$data$yi,expected$yi,tolerance=1e-10)
  }
  flipped <- d; flipped[c("m1","sd1","n1","m2","sd2","n2")] <- d[c("m2","sd2","n2","m1","sd1","n1")]
  f <- es_test_means(flipped)$data
  expect_equal(f$yi,-expected$yi)
  expect_equal(f$vi,expected$vi)
  expect_equal(es_test_means(d[4:1,])$data$yi,rev(expected$yi))
})

test_that("invalid and unsupported rows are retained with diagnostics", {
  d <- es_test_data();d$m1[1]<-NA;d$sd1[2]<--2;d$n2[3]<-3.5;d$sd1[4]<-d$sd2[4]<-0
  f <- es_test_means(d)
  expect_equal(nrow(f$data),4)
  expect_true(all(is.na(f$data$yi)))
  expect_equal(f$data$status,c("missing_input",rep("invalid_input",3)))
  expect_equal(nrow(f$diagnostics),4)
  expect_error(es_test_means(d,errors="stop"),"Required")
  d <- es_test_data();d$sd1<-factor(d$sd1)
  expect_true(all(es_test_means(d)$data$status=="invalid_input"))
  d <- data.frame(n1=c(10,10,10),n2=10,df=c(17,18,18),route=c("student_t","welch_t","p_value"))
  g <- compute_es(d,design="independent_groups",input=route,n1=n1,n2=n2,df=df,t=2,p="<.05",effect_sign=1)
  expect_equal(g$data$status,c("incompatible_design","unsupported","invalid_input"))
  expect_true(all(is.na(g$data$vi)))
  g <- compute_es(d,design="paired",input="student_t",n1=n1,n2=n2,df=df,t=2)
  expect_true(all(g$data$status=="unsupported"))
})

test_that("unsigned statistics require direction and eligible degrees of freedom", {
  d <- data.frame(n=10)
  call_f <- function(...) compute_es(d,design="independent_groups",input="anova_f",n1=n,n2=n,df=18,f=4,...)
  expect_equal(call_f(df1=1)$data$status,"missing_input")
  expect_equal(call_f(df1=2,effect_sign=1)$data$status,"incompatible_design")
  expect_equal(call_f(df1=1,effect_sign=0)$data$status,"invalid_input")
  expect_equal(call_f(df1=1,effect_sign=-1)$data$d,-2*sqrt(.2))
  p0 <- compute_es(d,design="independent_groups",input="p_value",n1=n,n2=n,df=18,p=0,effect_sign=1)
  expect_equal(p0$data$status,"invalid_input")
  p1 <- compute_es(d,design="independent_groups",input="p_value",n1=n,n2=n,df=18,p=1,effect_sign=-1)
  expect_equal(p1$data$yi,0)
})

test_that("input mapping, IDs and empty results have a stable contract", {
  d <- es_test_data();d$id<-letters[1:4];d$study<-c("one","one","two","three")
  a <- es_test_means(d,effect_id=id,study_id=study)
  b <- compute_es(d,design="independent_groups",input="means_sd",m1="m1",m2="m2",sd1="sd1",sd2="sd2",n1="n1",n2="n2",effect_id="id",study_id="study")
  expect_equal(a$data,b$data)
  expect_equal(a$data$effect_id,d$id)
  expect_null(a$sampling_covariance)
  expect_error(es_test_means(d,effect_id=rep("x",4)),"unique")
  expect_error(compute_es(d,design="independent_groups",input="student_t",n1=c(10,20),n2=10,t=1,df=18),"length")
  expect_equal(nrow(es_test_means(d[FALSE,])$data),0)
  expect_error(compute_es(d,input="means_sd"),"Specify design")
  expect_error(es_test_means(d,conf_level=1),"conf_level")
  expect_output(print(a),"4 of 4")
})

test_that("point-only results do not claim finite variance with two residual df", {
  f <- compute_es(data.frame(x=1),design="independent_groups",input="means_sd",
    m1=2,m2=1,sd1=1,sd2=1,n1=2,n2=2)
  expect_equal(f$data$yi,1/sqrt(pi))
  expect_true(is.na(f$data$vi))
  expect_equal(f$data$status,"variance_unavailable")
  expect_true(f$provenance$applied)
})

test_that("normal sampling simulation supports the correction and LS approximation", {
  skip_unless_extended()
  set.seed(912)
  count <- 40000; delta <- .5; n1 <- 40; n2 <- 40; nu <- n1+n2-2
  # Under the assumed normal model, mean contrast and pooled variance are independent.
  d <- (delta+rnorm(count,sd=sqrt(1/n1+1/n2)))/sqrt(rchisq(count,nu)/nu)
  fit <- compute_es(data.frame(tt=d/sqrt(1/n1+1/n2)), design="independent_groups",
    input="student_t",t=tt,n1=n1,n2=n2,df=nu)
  expect_lt(abs(mean(fit$data$yi)-delta),.005)
  exact_var <- es_hedges_J(nu)^2*nu/(nu-2)*(1/n1+1/n2+delta^2)-delta^2
  expect_lt(abs(var(fit$data$yi)-exact_var)/exact_var,.04)
  # LS is an approximation, not the exact finite-sample variance.
  expect_lt(abs(mean(fit$data$vi)-var(fit$data$yi))/var(fit$data$yi),.05)
})
