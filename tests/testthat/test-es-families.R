family_fit <- function(measure, input, design, ...) {
  compute_es(data.frame(row=1),measure=measure,input=input,design=design,...)
}

test_that("Pearson and regression correlations match independent formulas", {
  for(m in c("COR","ZCOR")) {
    f <- family_fit(m,"correlation","independent_observations",r=.4,n_total=100)
    expect_equal(f$data$yi,if(m=="COR") .4 else atanh(.4))
    expect_equal(f$data$vi,if(m=="COR") (1-.4^2)^2/99 else 1/97)
    expect_equal(f$display$estimate,.4)
  }
  for(m in c("PCOR","ZPCOR","SPCOR","ZSPCOR")) {
    f <- family_fit(m,"regression_t","ordinary_regression",t=-3,df=95,n_total=100,predictors=4,r_squared=.5)
    rr <- if(m %in% c("PCOR","ZPCOR")) -3/sqrt(104) else -3*sqrt(.5/95)
    rawv <- if(m %in% c("PCOR","ZPCOR")) (1-rr^2)^2/96 else (.5^2+(.5-rr^2)*(1-(.5-rr^2)))/100
    vv <- switch(m,PCOR=rawv,ZPCOR=1/94,SPCOR=rawv,ZSPCOR=rawv/(1-rr^2)^2)
    expect_equal(f$data$yi,if(startsWith(m,"Z")) atanh(rr) else rr)
    expect_equal(f$data$vi,vv)
    direct <- family_fit(m,"correlation","ordinary_regression",r=rr,n_total=100,predictors=4,r_squared=.5)
    expect_equal(f$data$yi,direct$data$yi); expect_equal(f$data$vi,direct$data$vi)
    expect_equal(f$display$estimate,rr)
  }
})

test_that("zero cells have explicit, auditable policies", {
  args <- list(events1=0,non_events1=20,events2=4,non_events2=16)
  f <- do.call(family_fit,c(list("OR","binary_counts","independent_groups",zero_cell="none"),args))
  expect_equal(f$data$status,"boundary_unavailable")
  f <- do.call(family_fit,c(list("OR","binary_counts","independent_groups",zero_cell="add_half"),args))
  expect_equal(f$data$yi,log(.5)-log(20.5)-log(4.5)+log(16.5))
  expect_equal(f$data$vi,sum(1/c(.5,20.5,4.5,16.5)))
  expect_match(f$reconstruction$note,"all four")
  expect_equal(f$inputs$events1,0)
  f <- family_fit("RR","binary_counts","independent_groups",events1=0,non_events1=20,events2=0,non_events2=16,zero_cell="add_half")
  expect_equal(f$data$status,"uninformative")
  f <- family_fit("PR","proportion_counts","single_group",events=0,n_total=20,zero_cell="none")
  expect_equal(f$data$yi,0); expect_equal(f$data$status,"variance_unavailable")
  f <- family_fit("PLO","proportion_counts","single_group",events=0,n_total=20,zero_cell="add_half")
  expect_equal(f$data$yi,log(.5/20.5)); expect_equal(f$data$vi,1/.5+1/20.5)
  expect_equal(f$display$estimate,.5/21)
  f <- family_fit("RD","binary_counts","independent_groups",events1=0,non_events1=20,events2=4,non_events2=16,zero_cell="none")
  expect_equal(f$data$yi,-.2); expect_equal(f$data$vi,.2*.8/20)
  f <- family_fit("IRR","incidence_counts","independent_groups",events1=0,events2=4,person_time1=100,person_time2=80,zero_cell="add_half")
  expect_equal(f$data$yi,log(.5/100)-log(4.5/80)); expect_match(f$reconstruction$note,"exposure unchanged")
})

test_that("correlation and design boundaries are diagnosed", {
  expect_equal(family_fit("ZCOR","correlation","independent_observations",r=1,n_total=30)$data$status,"variance_unavailable")
  expect_equal(family_fit("COR","correlation","independent_observations",r=1.1,n_total=30)$data$status,"invalid_input")
  expect_equal(family_fit("ZCOR","correlation","independent_observations",r=.2,n_total=3)$data$status,"variance_unavailable")
  expect_equal(family_fit("ZPCOR","correlation","ordinary_regression",r=.2,n_total=5,predictors=3)$data$status,"variance_unavailable")
  expect_equal(family_fit("PCOR","regression_t","ordinary_regression",t=2,df=90,n_total=100,predictors=3)$data$status,"incompatible_design")
  expect_equal(family_fit("SPCOR","correlation","ordinary_regression",r=.8,n_total=100,predictors=3,r_squared=.4)$data$status,"invalid_input")
  expect_equal(family_fit("SPCOR","correlation","ordinary_regression",r=.3,n_total=100,predictors=1,r_squared=.4)$data$status,"invalid_input")
  expect_equal(family_fit("SPCOR","correlation","ordinary_regression",r=.3,n_total=100,predictors=3)$data$status,"missing_input")
  expect_equal(family_fit("OR","binary_counts","paired")$data$status,"incompatible_design")
  expect_equal(family_fit("PR","proportion_counts","single_group",events=21,n_total=20,zero_cell="none")$data$status,"invalid_input")
  expect_equal(family_fit("PR","proportion_counts","single_group",events=2.5,n_total=20,zero_cell="none")$data$status,"invalid_input")
  expect_equal(family_fit("ROM","means_sd","independent_groups",m1=0,m2=9,sd1=3,sd2=4,n1=30,n2=25)$data$status,"invalid_input")
  expect_equal(family_fit("COR","correlation","independent_observations",r=.2,n_total=30,correction="hedges_exact")$data$status,"incompatible_design")
})

test_that("log hazard estimates preserve adjustment and uncertainty", {
  f <- family_fit("HR","reported_log_se","survival",estimate=log(.7),estimate_se=.15,adjustment="adjusted")
  expect_equal(f$data$yi,log(.7)); expect_equal(f$data$vi,.15^2)
  expect_equal(f$display$estimate,.7)
  expect_equal(f$display$ci_lb,exp(log(.7)-qnorm(.975)*.15))
  expect_equal(f$inputs$adjustment,"adjusted")
  expect_equal(family_fit("HR","reported_log_se","survival",estimate=log(.7),estimate_se=.15)$data$status,"missing_input")
  expect_null(f$sampling_covariance)
})

test_that("family direction and unit invariants hold", {
  for(m in c("OR","RR","RD")) {
    a <- family_fit(m,"binary_counts","independent_groups",events1=12,non_events1=38,events2=5,non_events2=45,zero_cell="none")
    b <- family_fit(m,"binary_counts","independent_groups",events1=5,non_events1=45,events2=12,non_events2=38,zero_cell="none")
    expect_equal(a$data$yi,-b$data$yi); expect_equal(a$data$vi,b$data$vi)
  }
  a <- family_fit("ROM","means_sd","independent_groups",m1=12,m2=9,sd1=3,sd2=4,n1=30,n2=25)
  b <- family_fit("ROM","means_sd","independent_groups",m1=12000,m2=9000,sd1=3000,sd2=4000,n1=30,n2=25)
  expect_equal(a$data$yi,b$data$yi); expect_equal(a$data$vi,b$data$vi)
})

test_that("OLS t routes reproduce correlations computed from raw residuals", {
  set.seed(314)
  z <- rnorm(180); x <- .5*z+rnorm(180); y <- .4*x+.6*z+rnorm(180)
  model <- lm(y~x+z)
  tt <- coef(summary(model))["x","t value"]
  pc <- cor(resid(lm(x~z)),resid(lm(y~z)))
  sp <- cor(resid(lm(x~z)),y)
  for(m in c("PCOR","SPCOR")) {
    f <- family_fit(m,"regression_t","ordinary_regression",t=tt,df=177,n_total=180,predictors=2,r_squared=summary(model)$r.squared)
    expect_equal(f$data$yi,if(m=="PCOR") pc else sp)
  }
})

test_that("mixed families preserve provenance, policies and default corrections", {
  d <- data.frame(target=c("ZCOR","OR","PR","HR"),
    route=c("correlation","binary_counts","proportion_counts","reported_log_se"),
    design=c("independent_observations","independent_groups","single_group","survival"))
  f <- compute_es(d,measure=target,input=route,design=design,r=.2,n_total=50,
    events1=5,non_events1=20,events2=2,non_events2=23,events=5,zero_cell="none",
    estimate=log(.8),estimate_se=.1,adjustment="unadjusted")
  expect_equal(f$data$status,rep("ok",4))
  expect_equal(f$data$correction,rep("none",4))
  expect_equal(f$original_data,d)
  expect_equal(f$provenance$route_id,c("zcor.correlation.v1","or.binary_counts.v1","pr.proportion_counts.v1","hr.reported_log_se.v1"))
  expect_equal(f$data$scale,c("fisher_z","log_odds_ratio","proportion","log_hazard_ratio"))
  expect_error(compute_es(data.frame(x=1),measure="PR",design="single_group",input="proportion_counts",events=0,n_total=20,zero_cell="none",errors="stop"),"variance")
  empty <- compute_es(d[FALSE,],measure=target,input=route,design=design)
  expect_equal(nrow(empty$display),0)
})

test_that("ROM reconstruction agrees across eligible reporting forms", {
  direct <- family_fit("ROM","means_sd","independent_groups",m1=12,m2=9,sd1=3,sd2=4,n1=30,n2=25)
  se <- family_fit("ROM","means_se","independent_groups",m1=12,m2=9,se1=3/sqrt(30),se2=4/5,n1=30,n2=25,se_type="unadjusted_mean")
  ci <- family_fit("ROM","means_ci","independent_groups",m1=12,m2=9,n1=30,n2=25,
    lower1=12-qt(.975,29)*3/sqrt(30),upper1=12+qt(.975,29)*3/sqrt(30),
    lower2=9-qt(.95,24)*4/5,upper2=9+qt(.95,24)*4/5,ci_level1=.95,ci_level2=.9,ci_method="student_t")
  expect_equal(direct$data$yi,se$data$yi); expect_equal(direct$data$vi,se$data$vi)
  expect_equal(direct$data$yi,ci$data$yi); expect_equal(direct$data$vi,ci$data$vi)
})
