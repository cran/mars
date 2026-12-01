shared_fixture <- function() data.frame(study=rep(c("s1","s2","s3"),each=2),
  active=rep(c("A","B"),3),control="C",outcome="score",time="post",
  m1=c(12,13,11,12,13,14),m2=10,sd1=3,sd2=2,n1=30,n2=25)
shared_fit <- function(d=shared_fixture(),metric="MD") compute_es(d,measure=metric,design="independent_groups",
  input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,study_id=study)
shared_cov <- function(x,...) compute_es_covariance(x,study_id=study,arm1=active,arm2=control,
  outcome_id=outcome,time_id=time,independent_arms=TRUE,independent_studies=TRUE,...)

test_that("MD and ROM shared-arm blocks preserve marginal results", {
  for(metric in c("MD","ROM")) {
    original <- shared_fit(metric=metric); x <- shared_cov(original)
    expected <- if(metric=="MD") 4/25 else 4/(25*100)
    expect_equal(x$sampling_covariance[1,2],expected)
    expect_equal(x$sampling_covariance[1,3],0)
    expect_equal(unname(diag(x$sampling_covariance)),x$data$vi)
    expect_equal(x$data,original$data)
    expect_equal(x$original_data,original$original_data)
    expect_setequal(names(x$covariance_blocks),c("s1","s2","s3"))
    expect_equal(x$covariance_provenance$rank,6L)
    if(metric=="ROM") {
      z<-transform_es(x,"exp")
      expect_equal(z$sampling_covariance[1,2],exp(sum(x$data$yi[1:2]))*expected)
    }
  }
})

test_that("binomial and Poisson shared contributions match independent formulas", {
  for(metric in c("OR","RR","RD")) {
    d <- data.frame(study="s",active=c("A","B"),control="C",outcome="event",time="post",
      e1=c(12,15),b1=c(38,35),e2=5,b2=45)
    x <- compute_es(d,measure=metric,design="independent_groups",input="binary_counts",
      events1=e1,non_events1=b1,events2=e2,non_events2=b2,zero_cell="none")
    x <- shared_cov(x)
    expected <- switch(metric,OR=1/5+1/45,RR=1/5-1/50,RD=.1*.9/50)
    expect_equal(x$sampling_covariance[1,2],expected)
    expect_equal(unname(diag(x$sampling_covariance)),x$data$vi)
  }
  d <- data.frame(study="s",active=c("A","B"),control="C",outcome="event",time="post",e1=c(12,15),e2=5,t1=100,t2=80)
  x <- compute_es(d,measure="IRR",design="independent_groups",input="incidence_counts",
    events1=e1,events2=e2,person_time1=t1,person_time2=t2,zero_cell="none")
  expect_equal(shared_cov(x)$sampling_covariance[1,2],1/5)
})

test_that("arm signs, row permutations and redundant contrasts are handled", {
  d <- shared_fixture()[1:2,]
  d$active[2]<-"C";d$control[2]<-"B"
  d$m1[2]<-10;d$m2[2]<-13;d$sd1[2]<-2;d$sd2[2]<-3;d$n1[2]<-25;d$n2[2]<-30
  x <- shared_cov(shared_fit(d))
  expect_equal(x$sampling_covariance[1,2],-4/25)
  d <- shared_fixture(); d$id <- paste0("id",1:6)
  run <- function(d) {
    x<-compute_es(d,measure="MD",design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,effect_id=id)
    shared_cov(x)$sampling_covariance
  }
  a <- run(d); b<-run(d[6:1,])
  expect_equal(a,b[rownames(a),colnames(a)])
  d <- shared_fixture()[c(1,1),]
  x <- shared_cov(shared_fit(d))
  expect_equal(x$covariance_provenance$rank,1L)
  expect_equal(x$sampling_covariance[1,2],x$data$vi[1])
})

test_that("incompatible assumptions and summaries are rejected", {
  x<-shared_fit()
  expect_error(compute_es_covariance(x,"s","A","C","out","time"),"declarations")
  expect_error(compute_es_covariance(x,"s","A","C",independent_arms=TRUE,independent_studies=TRUE),"explicitly")
  d<-shared_fixture();d$m2[2]<-10.1
  expect_error(shared_cov(shared_fit(d)),"original summaries")
  d<-shared_fixture();d$outcome[2]<-"different"
  expect_error(shared_cov(shared_fit(d)),"Multiple outcomes")
  d<-shared_fixture();d$active[1]<-"C"
  expect_error(shared_cov(shared_fit(d)),"itself")
  expect_error(shared_cov(shared_fit(metric="SMD")),"JOINT_DELTA")
  x$data$vi[1]<-x$data$vi[1]*2
  expect_error(shared_cov(x),"diagonal")
})

test_that("shared zero-cell policies must represent one consistent arm", {
  d <- data.frame(study="s",active=c("A","B"),control="C",outcome="event",time="post",
    e1=c(0,5),b1=c(20,15),e2=4,b2=16)
  run <- function(d) compute_es(d,measure="OR",design="independent_groups",input="binary_counts",
    events1=e1,non_events1=b1,events2=e2,non_events2=b2,zero_cell="add_half")
  expect_error(shared_cov(run(d)),"zero-cell corrections")
  d$e1[2]<-0;d$b1[2]<-20
  x<-shared_cov(run(d))
  expect_equal(x$sampling_covariance[1,2],1/4.5+1/16.5)
  expect_equal(x$inputs$events2,c(4,4))
})

test_that("existing network fitting consumes the constructed covariance unchanged", {
  x<-shared_cov(shared_fit())
  dat<-x$data;dat$study<-x$covariance_provenance$identities$study_id
  # network_meta_coherent uses treatment_2 minus treatment_1.
  dat$first<-x$covariance_provenance$identities$arm2;dat$second<-x$covariance_provenance$identities$arm1
  fit<-network_meta_coherent(dat,study_id="study",treatment_1="first",treatment_2="second",
    effect="yi",variance="vi",reference="C",sampling_covariance=x$sampling_covariance,
    observation_id="effect_id",heterogeneity="none",diagnostics=FALSE)
  expect_equal(as.vector(fit$fit$sampling_covariance),as.vector(x$sampling_covariance))
  expect_equal(dimnames(fit$fit$sampling_covariance),dimnames(x$sampling_covariance))
  X<-cbind(A=as.numeric(dat$second=="A"),B=as.numeric(dat$second=="B"))
  W<-solve(x$sampling_covariance)
  expected<-solve(t(X)%*%W%*%X,t(X)%*%W%*%dat$yi)
  expect_equal(as.numeric(fit$fit$beta),as.numeric(expected))
})

test_that("existing covariance and study provenance cannot be silently changed", {
  x<-shared_cov(shared_fit()); V<-x$sampling_covariance
  x$sampling_covariance<-V[6:1,6:1]
  expect_equal(shared_cov(x)$sampling_covariance,V)
  x$sampling_covariance<-V; x$sampling_covariance[1,2]<-x$sampling_covariance[2,1]<-.05
  expect_error(shared_cov(x),"existing sampling covariance")
  x<-shared_fit();x$data$yi[1]<-99
  expect_error(shared_cov(x),"effect estimates")
  x<-shared_fit();x$data$study_id[1]<-"different"
  expect_error(shared_cov(x),"Study identifiers")
})
