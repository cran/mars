joint_pair <- function(arms=c("A","C"),column="joint_events",values=c(14,8)) {
  out <- data.frame(study_id="s",arm_id=arms,outcome1="x",time1="post",outcome2="y",time2="post")
  out[[column]] <- values; out
}
joint_binary <- function(metric="OR",single=FALSE) {
  dat <- data.frame(outcome=c("x","y"),a=c(25,30),b=c(75,70),c=c(20,25),d=c(80,75))
  if(single) compute_es(dat,measure=metric,design="single_group",input="proportion_counts",events=a,n_total=100,zero_cell="none") else
    compute_es(dat,measure=metric,design="independent_groups",input="binary_counts",events1=a,non_events1=b,events2=c,non_events2=d,zero_cell="none")
}
joint_attach <- function(x,dep, single=FALSE,...) {
  if(single) compute_es_covariance(x,study_id="s",arm1="A",outcome_id=outcome,time_id="post",
    independent_arms=TRUE,independent_studies=TRUE,dependence=dep,same_participants=TRUE,...) else
    compute_es_covariance(x,study_id="s",arm1="A",arm2="C",outcome_id=outcome,time_id="post",
      independent_arms=TRUE,independent_studies=TRUE,dependence=dep,same_participants=TRUE,...)
}
joint_continuous <- function(metric="SMD",correction="hedges_exact",ref=2) {
  dat <- data.frame(outcome=c("x","y"),m1=c(4,5),m2=c(2,3),sd1=c(2,3),sd2=c(1,2),n1=60,n2=50)
  compute_es(dat,measure=metric,design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,
    correction=if(metric %in% c("MD","ROM")) "none" else correction,
    variance_method=if(metric %in% c("MD","ROM")) "LS" else "JOINT_DELTA",reference_group=ref)
}

test_that("repeated binary covariance matches bivariate Bernoulli algebra", {
  for(metric in c("OR","RR","RD","PR","PLO","PLN")) {
    single <- metric %in% c("PR","PLO","PLN")
    x <- joint_binary(metric,single)
    dep <- if(single) joint_pair("A",values=14) else joint_pair()
    y <- joint_attach(x,dep,single)
    p1 <- c(.25,.30); p2 <- c(.20,.25)
    deriv <- function(p) if(metric %in% c("OR","PLO")) 1/(p*(1-p)) else if(metric %in% c("RR","PLN")) 1/p else c(1,1)
    expected <- (.14-prod(p1))/100*prod(deriv(p1))
    if(!single) expected <- expected+(.08-prod(p2))/100*prod(deriv(p2))
    expect_equal(y$sampling_covariance[1,2],expected)
    expect_equal(unname(diag(y$sampling_covariance)),x$data$vi)
    expect_identical(y$data,x$data)
    expect_identical(y$inputs,x$inputs)
    expect_equal(y$sampling_covariance,y$covariance_provenance$jacobian %*%
      y$covariance_provenance$primitive_covariance %*% t(y$covariance_provenance$jacobian))
  }
})

test_that("binomial joint tables enforce feasibility, completeness and sample identity", {
  x<-joint_binary(); dep<-joint_pair()
  bad<-dep;bad$joint_events[1]<-26
  expect_error(joint_attach(x,bad),"bounds")
  bad$joint_events[1]<-1.5
  expect_error(joint_attach(x,bad),"bounds")
  expect_error(joint_attach(x,dep[1,,drop=FALSE]),"every within-arm")
  expect_error(joint_attach(x,rbind(dep,dep[1,])),"Duplicate")
  bad<-dep;bad$outcome2[1]<-"unknown"
  expect_error(joint_attach(x,bad),"Unknown")
  bad<-dep;bad$assumed_r<-.5
  expect_error(joint_attach(x,bad),"Unknown dependence columns")
  expect_error(compute_es_covariance(x,"s","A","C",outcome,"post",TRUE,TRUE,dependence=dep),"same_participants")
  dat<-x$original_data;dat$b[2]<-76
  x2<-compute_es(dat,measure="OR",design="independent_groups",input="binary_counts",events1=a,non_events1=b,events2=c,non_events2=d,zero_cell="none")
  expect_error(joint_attach(x2,dep),"equal sample sizes")
  # Mutually exclusive outcomes can have a legitimate negative covariance.
  dep$joint_events<-0
  expect_lt(joint_attach(x,dep)$sampling_covariance[1,2],0)
})

test_that("single-group duplicate measurements and independent arms are explicit", {
  dat<-data.frame(a=c(20,20,30),arm=c("A","A","B"))
  for(metric in c("PR","PLO","PLN")) {
    x<-compute_es(dat,measure=metric,design="single_group",input="proportion_counts",events=a,n_total=100,zero_cell="none")
    y<-compute_es_covariance(x,"s",arm1=arm,outcome_id="x",time_id="post",independent_arms=TRUE,independent_studies=TRUE)
    expect_equal(y$sampling_covariance[1,2],x$data$vi[1])
    expect_equal(y$sampling_covariance[1,3],0)
    expect_equal(y$covariance_provenance$rank,2L)
  }
  dat$a[1:2]<-0
  x<-compute_es(dat,measure="PLO",design="single_group",input="proportion_counts",events=a,n_total=100,zero_cell="add_half")
  y<-compute_es_covariance(x,"s",arm1=arm,outcome_id="x",time_id="post",independent_arms=TRUE,independent_studies=TRUE)
  expect_equal(y$sampling_covariance[1,2],x$data$vi[1])
  x<-compute_es(data.frame(outcome=c("x","y"),a=c(0,20)),measure="PLO",design="single_group",input="proportion_counts",events=a,n_total=100,zero_cell="add_half")
  expect_error(joint_attach(x,joint_pair("A",values=0),TRUE),"zero-cell corrections")
})

test_that("Poisson count covariance propagates to log incidence contrasts", {
  dat<-data.frame(outcome=c("x","y"),a=c(40,50),b=c(20,30))
  x<-compute_es(dat,measure="IRR",design="independent_groups",input="incidence_counts",events1=a,events2=b,person_time1=1000,person_time2=800,zero_cell="none")
  dep<-joint_pair(column="count_covariance",values=c(10,5))
  y<-joint_attach(x,dep)
  expect_equal(y$sampling_covariance[1,2],10/(40*50)+5/(20*30))
  expect_equal(unname(diag(y$sampling_covariance)),x$data$vi)
  dep$count_covariance[1]<-1000
  expect_error(joint_attach(x,dep),"positive semidefinite")
})

test_that("continuous joint formulas agree with independently expanded derivatives", {
  dep<-joint_pair(column="correlation",values=c(.6,.4))
  for(metric in c("SMD","GLASS","MD","ROM")) for(correction in c("none","hedges_exact","hedges_approx")) {
    x<-joint_continuous(metric,correction); y<-joint_attach(x,dep)
    p<-x$inputs; s1<-p$sd1; s2<-p$sd2; n1<-p$n1; n2<-p$n2
    if(metric %in% c("SMD","GLASS")) {
      w1<-if(metric=="SMD") (n1-1)/(n1+n2-2) else rep(0,2)
      w2<-1-w1; q<-w1*s1^2+w2*s2^2; J<-x$data$J; g<-x$data$yi
      expected<-prod(J)/sqrt(prod(q))*(.6*prod(s1)/60+.4*prod(s2)/50)+
        prod(g)/(2*prod(q))*(prod(w1)*.6^2*prod(s1^2)/59+prod(w2)*.4^2*prod(s2^2)/49)
    } else if(metric=="MD") expected<-.6*prod(s1)/60+.4*prod(s2)/50 else
      expected<-.6*prod(s1/p$m1)/60+.4*prod(s2/p$m2)/50
    expect_equal(y$sampling_covariance[1,2],expected)
    expect_equal(unname(diag(y$sampling_covariance)),x$data$vi)
    expect_identical(y$data,x$data)
  }
  x<-joint_continuous("GLASS",ref=1); y<-joint_attach(x,dep)
  expected<-prod(x$data$J)/(2*3)*(.6*2*3/60+.4*1*2/50)+prod(x$data$yi)*.6^2/(2*59)
  expect_equal(y$sampling_covariance[1,2],expected)
})

test_that("SMD shared controls, sign reversal and source conventions are preserved", {
  dat<-data.frame(a=c("A","B"),b="C",m1=c(4,5),m2=2,s1=c(2,3),s2=1)
  run<-function(dat,metric="SMD",method="JOINT_DELTA") {
    x<-compute_es(dat,measure=metric,design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=s1,sd2=s2,n1=50,n2=50,reference_group=2,variance_method=method)
    compute_es_covariance(x,"s",a,b,"x","post",TRUE,TRUE)
  }
  x<-run(dat); q<-c((4+1)/2,(9+1)/2)
  expected<-prod(x$data$J)/(50*sqrt(prod(q)))+prod(x$data$yi)*.25/(2*49*prod(q))
  expect_equal(x$sampling_covariance[1,2],expected)
  expect_error(run(dat,method="LS"),"JOINT_DELTA")
  y<-run(dat,"GLASS")
  expect_equal(y$sampling_covariance[1,2],prod(y$data$J)/50+prod(y$data$yi)/(2*49))
  rev<-dat; rev[2,c("a","b")]<-rev[2,c("b","a")];rev[2,c("m1","m2")]<-rev[2,c("m2","m1")];rev[2,c("s1","s2")]<-rev[2,c("s2","s1")]
  expect_equal(run(rev)$sampling_covariance[1,2],-x$sampling_covariance[1,2])
  expect_equal(run(dat[2:1,])$sampling_covariance,unname(x$sampling_covariance)[2:1,2:1],ignore_attr=TRUE)
  bad<-compute_es(data.frame(t=2),design="independent_groups",input="student_t",t=t,df=98,n1=50,n2=50,variance_method="JOINT_DELTA")
  expect_equal(bad$data$status,"incompatible_design")
})

pearson_fixture <- function(metric="COR",dat=NULL,R=NULL) {
  if(is.null(R)) R<-matrix(c(1,.3,.4,.2,.3,1,.5,.1,.4,.5,1,.25,.2,.1,.25,1),4,4,
    dimnames=list(letters[1:4],letters[1:4]))
  if(is.null(dat)) dat<-data.frame(v1=c("a","a","c"),v2=c("b","c","d"),r=c(.3,.4,.25),n=100)
  x<-compute_es(dat,measure=metric,design="independent_observations",input="correlation",r=r,n_total=n)
  compute_es_covariance(x,study_id="s",variable1=v1,variable2=v2,correlation_matrices=list(s=R),common_sample=TRUE,independent_studies=TRUE)
}

test_that("Pearson kernels match the expanded correlation formula for shared and distinct variables", {
  x<-pearson_fixture(); z<-pearson_fixture("ZCOR")
  R<-x$covariance_provenance$correlation_matrices$s
  kernel<-function(a,b,c,d) R[a,c]*R[b,d]+R[a,d]*R[b,c]-R[a,b]*(R[a,c]*R[a,d]+R[b,c]*R[b,d])-
    R[c,d]*(R[a,c]*R[b,c]+R[a,d]*R[b,d])+R[a,b]*R[c,d]/2*(R[a,c]^2+R[a,d]^2+R[b,c]^2+R[b,d]^2)
  expect_equal(x$sampling_covariance[1,2],kernel(1,2,1,3)/99)
  expect_equal(x$sampling_covariance[1,3],kernel(1,2,3,4)/99)
  expect_equal(unname(diag(x$sampling_covariance)),x$data$vi)
  expect_equal(unname(diag(z$sampling_covariance)),z$data$vi)
  expect_equal(z$sampling_covariance,x$sampling_covariance/outer(1-x$data$yi^2,1-x$data$yi^2)*99/97)
  delta<-transform_es(x,"fisher_z")
  expect_equal(delta$sampling_covariance,z$sampling_covariance*97/99)
  p<-pearson_fixture(dat=x$original_data[3:1,])
  expect_equal(unname(p$sampling_covariance),unname(x$sampling_covariance)[3:1,3:1])
})

test_that("Pearson rejects missing matrices, inconsistent inputs and partial overlap", {
  x<-pearson_fixture(); R<-x$covariance_provenance$correlation_matrices$s
  dat<-x$original_data;dat$n[2]<-99
  expect_error(pearson_fixture(dat=dat),"Common sample sizes")
  dat<-x$original_data;dat$r[1]<-.31
  expect_error(pearson_fixture(dat=dat),"disagree")
  R[1,2]<-NA
  expect_error(pearson_fixture(R=R),"finite")
  R<-matrix(-.9,4,4,dimnames=list(letters[1:4],letters[1:4]));diag(R)<-1
  expect_error(pearson_fixture(R=R),"positive semidefinite")
  expect_error(compute_es_covariance(x,study_id="s",variable1=v1,variable2=v2,independent_studies=TRUE),"common_sample")
})

test_that("joint input matrices reject globally inconsistent pairwise specifications", {
  dat<-data.frame(outcome=c("x","y","z"),events=50)
  x<-compute_es(dat,measure="PR",design="single_group",input="proportion_counts",events=events,n_total=100,zero_cell="none")
  dep<-data.frame(study_id="s",arm_id="A",outcome1=c("x","x","y"),time1="post",outcome2=c("y","z","z"),time2="post",joint_events=c(50,50,0))
  expect_error(joint_attach(x,dep,TRUE),"positive semidefinite")
})

test_that("continuous covariance agrees with existing joint-summary network implementation", {
  arms<-data.frame(study="s",arm=c("A","B","C"),mean=c(4,5,2),sd=c(2,3,1),n=c(60,55,50))
  for(metric in c("SMD","GLASS")) {
    net<-network_smd_data(arms,"study","arm","mean","sd","n",standardizer=if(metric=="SMD") "pair_pooled" else "control_sd",correction=TRUE)
    dat<-data.frame(a=c("B","C"),b="A",m1=c(5,2),m2=4,s1=c(3,1),s2=2,n1=c(55,50),n2=60)
    x<-compute_es(dat,measure=metric,design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=s1,sd2=s2,n1=n1,n2=n2,reference_group=2,variance_method="JOINT_DELTA")
    y<-compute_es_covariance(x,"s",a,b,"x","post",TRUE,TRUE)
    expect_equal(y$data$yi,net$data$effect)
    expect_equal(unname(y$sampling_covariance),unname(net$sampling_covariance$s))
  }
})

test_that("joint covariance preserves units, row names and study separation", {
  x<-joint_continuous(); dep<-joint_pair(column="correlation",values=c(.6,.4))
  original<-joint_attach(x,dep)
  dat<-x$original_data
  dat[2,c("m1","m2","sd1","sd2")]<-dat[2,c("m1","m2","sd1","sd2")]*100
  scaled<-compute_es(dat,measure="SMD",design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,variance_method="JOINT_DELTA")
  expect_equal(joint_attach(scaled,dep)$sampling_covariance,original$sampling_covariance)
  dep_rev<-dep;dep_rev[c("outcome1","outcome2")]<-dep_rev[c("outcome2","outcome1")]
  expect_equal(joint_attach(x,dep_rev)$sampling_covariance,original$sampling_covariance)
  permuted<-original;permuted$sampling_covariance<-permuted$sampling_covariance[2:1,2:1]
  expect_equal(joint_attach(permuted,dep)$sampling_covariance,original$sampling_covariance)
  bad<-original;bad$sampling_covariance[1,2]<-bad$sampling_covariance[2,1]<-0
  expect_error(joint_attach(bad,dep),"existing sampling covariance")
  bad<-x;bad$data$vi[1]<-2*bad$data$vi[1]
  expect_error(joint_attach(bad,dep),"diagonal")
  d<-rbind(x$original_data,x$original_data);d$study<-rep(c("s","t"),each=2);d$id<-c("ax","ay","bx","by")
  z<-compute_es(d,measure="GLASS",design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=sd1,sd2=sd2,n1=n1,n2=n2,reference_group=2,variance_method="JOINT_DELTA",effect_id=id,study_id=study)
  dep2<-dep;dep2$study_id<-"t"
  z<-compute_es_covariance(z,study_id=study,arm1="A",arm2="C",outcome_id=outcome,time_id="post",independent_arms=TRUE,independent_studies=TRUE,dependence=rbind(dep,dep2),same_participants=TRUE)
  expect_equal(unname(z$sampling_covariance[1:2,3:4]),matrix(0,2,2))
  expect_identical(rownames(z$sampling_covariance),d$id)
  expect_equal(unname(diag(z$sampling_covariance)),z$data$vi)
})

test_that("repeated time points use the same explicit pair semantics", {
  x<-joint_binary();x$original_data$time<-c("pre","post")
  dep<-joint_pair();dep$outcome1<-dep$outcome2<-"event";dep$time1<-"pre";dep$time2<-"post"
  y<-compute_es_covariance(x,"s","A","C","event",time,TRUE,TRUE,dependence=dep,same_participants=TRUE)
  expect_equal(y$sampling_covariance,joint_attach(joint_binary(),joint_pair())$sampling_covariance)
})

test_that("JOINT_DELTA reconstruction routes share marginal and joint conventions", {
  d<-data.frame(a=c("A","B"),b="C",m1=c(4,5),m2=2,s1=c(2,3),s2=1,n1=c(60,55),n2=50)
  run<-function(route) {
    fit<-compute_es(d,measure="SMD",design="independent_groups",input=route,m1=m1,m2=m2,sd1=s1,sd2=s2,n1=n1,n2=n2,
      se1=s1/sqrt(n1),se2=s2/sqrt(n2),se_type="unadjusted_mean",
      lower1=m1-qt(.975,n1-1)*s1/sqrt(n1),upper1=m1+qt(.975,n1-1)*s1/sqrt(n1),
      lower2=m2-qt(.975,n2-1)*s2/sqrt(n2),upper2=m2+qt(.975,n2-1)*s2/sqrt(n2),ci_level1=.95,ci_level2=.95,ci_method="student_t",variance_method="JOINT_DELTA")
    compute_es_covariance(fit,"s",a,b,"x","post",TRUE,TRUE)
  }
  a<-run("means_sd")
  expect_equal(run("means_se")$sampling_covariance,a$sampling_covariance)
  expect_equal(run("means_ci")$sampling_covariance,a$sampling_covariance)
  expect_true(all(a$provenance$variance_basis=="joint_normal_summary_delta"))
  expect_match(a$provenance$variance_formula[1],"q=sum",fixed=TRUE)
})
