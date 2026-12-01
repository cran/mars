test_that("node-splitting matches independent analytical triangle estimates", {
  d<-data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),g=rep(c(.2,.6,.2),3),v=.04)
  f<-network_meta(d,"s","a","b","g","v")
  for(method in c("conditional","ML")) {
    n<-network_nodesplit(f,method)
    expect_true(all(n$estimable))
    expect_equal(n$direct,c(.2,.6,.2),tolerance=1e-8)
    expect_equal(n$indirect,rep(.4,3),tolerance=1e-8)
    expect_equal(n$se,rep(.2,3),tolerance=1e-8)
    expect_equal(n$direct_indirect_covariance,rep(0,3),tolerance=1e-8)
    for(level in c(.80,.95)) {
      ci <- network_nodesplit(f,method,level=level,adjust="holm")
      expect_equal(ci$direct_lower,ci$direct-qnorm((1+level)/2)*sqrt(.04/3))
      expect_equal(ci$indirect_upper,ci$indirect+qnorm((1+level)/2)*sqrt(.08/3))
      expect_equal(ci$direct_upper-ci$direct,ci$direct-ci$direct_lower)
      expect_equal(ci$indirect_upper-ci$indirect,ci$indirect-ci$indirect_lower)
      expect_equal(ci$p_value,n$p_value)
    }
  }
  expect_equal(network_design_incoherence(f,"ML")$global$statistic,1,tolerance=1e-8)
})

test_that("a multi-arm study cannot supply its own independent indirect evidence", {
  arms<-data.frame(s=rep(1:4,each=3),t=rep(c("A","B","C"),4),m=rep(c(0,.2,.5),4),sd=1,n=50)
  z<-network_arm_data(arms,"s","t",mean="m",sd="sd")
  f<-network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
      observation_id="observation_id",sampling_covariance=z$sampling_covariance)
  n<-network_nodesplit(f)
  expect_false(any(n$estimable));expect_true(all(n$direct_studies==4));expect_true(all(n$indirect_studies==0))
  expect_true(all(grepl("No independent indirect",n$reason)))
  expect_true(all(is.finite(n$direct_lower)))
  expect_true(all(is.na(n$indirect_lower)))
  expect_false(network_design_incoherence(f)$global$estimable)
})

test_that("multi-arm direct contrasts are recovered from a basis and allocation is invariant", {
  arms<-data.frame(s=c(rep("multi",3),rep("ab",2),rep("ac",2)),
    t=c("A","B","C","A","B","A","C"),m=c(0,.2,.5,0,.3,0,.6),sd=1,n=50)
  z<-network_arm_data(arms,"s","t",mean="m",sd="sd")
  fit<-function(d,S) network_meta(d,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=S)
  f<-fit(z$data,z$sampling_covariance);n<-network_nodesplit(f)
  bc<-n[n$treatment_1=="B",];expect_true(bc$estimable)
  expect_equal(bc$direct,.3,tolerance=1e-8);expect_equal(bc$indirect,.3,tolerance=1e-8)
  d<-z$data;S<-f$fit$sampling_covariance;T<-diag(nrow(d))
  ii<-which(d$study_id=="multi");T[ii,ii]<-rbind(c(1,0),c(-1,1))
  d$effect<-as.numeric(T%*%d$effect);S<-T%*%S%*%t(T);dimnames(S)<-list(d$observation_id,d$observation_id)
  d$treatment_1[ii[2]]<-"B";d$variance<-diag(S)
  r<-fit(d,S);nn<-network_nodesplit(r)
  expect_equal(n$direct,nn$direct,tolerance=1e-8);expect_equal(n$indirect,nn$indirect,tolerance=1e-8)
  expect_equal(n$se,nn$se,tolerance=1e-8)
  expect_equal(network_design_incoherence(f)$global,network_design_incoherence(r)$global,tolerance=1e-8)
  expect_equal(network_design_incoherence(f)$local,network_design_incoherence(r)$local,tolerance=1e-8)
})

test_that("transitivity describes categorical and numeric modifiers including missing categories", {
  d<-data.frame(s=1:4,a="A",b="B",age=c(20,30,40,50),risk=c("low","low","high",NA))
  x<-network_transitivity(d,"s","a","b",c("age","risk"))
  expect_equal(x$mean[x$type=="numeric"],35)
  expect_equal(sum(x$proportion[x$type=="categorical"]),1)
  expect_equal(x$observed[x$category=="low" & !is.na(x$category)],2L)
})

test_that("heterogeneity profile brackets the ML estimate", {
  d<-consistent_fixture();f<-consistent_fit(d,heterogeneity="common")
  p<-network_heterogeneity_profile(f)
  expect_true(p$lower<=p$tau2 && p$tau2<=p$upper)
  expect_true(p$lower>=0)
})

test_that("influence refits preserve covariance and report disconnected omissions", {
  d<-data.frame(s=1:3,a=c("A","A","B"),b=c("B","B","C"),g=c(.2,.3,.4),v=.04)
  f<-network_meta(d,"s","a","b","g","v")
  result<-network_influence(f)
  expect_false(result$summary$estimable[result$summary$omitted=="3"])
  expect_true(any(grepl("reference|Unknown|rank|treatment",result$summary$reason)))
  expect_true(all(vapply(result$fits,function(x) nrow(x$fit$sampling_covariance)==2,logical(1))))
  original <- serialize(result$summary,NULL)
  compact <- capture.output(returned <- print(result$summary))
  expect_s3_class(result$summary,"data.frame")
  expect_false(any(grepl("estimable",compact,fixed=TRUE)))
  expect_true(any(grepl("Unknown|reference|rank|treatment",compact)))
  expect_true(any(grepl("estimable",capture.output(print(result$summary,detailed=TRUE)),fixed=TRUE)))
  expect_identical(returned,result$summary)
  expect_identical(serialize(result$summary,NULL),original)
})

test_that("one observation and independent node-split plots handle unavailable evidence", {
  d<-data.frame(s="one",a="A",b="B",g=.3,v=.04)
  f<-network_meta(d,"s","a","b","g","v")
  expect_false(network_design_incoherence(f)$global$estimable)
  expect_false(network_nodesplit(f)$estimable)
  file<-tempfile(fileext="png");grDevices::png(file)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  expect_silent(network_incoherence_plot(f,display="nodesplit"))
})
