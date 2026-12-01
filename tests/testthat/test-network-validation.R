test_that("covariance-aware diagnostics distinguish incoherence and nonestimability", {
  d<-data.frame(id=as.character(1:30),s=1:30,a=rep(c("A","A","B"),10),
       b=rep(c("B","C","C"),10),g=rep(c(.2,.4,1),10),v=.04)
  f<-consistent_fit(d)
  conditional<-network_design_incoherence(f)
  likelihood<-network_design_incoherence(f,"ML")
  expect_equal(conditional$global$statistic,likelihood$global$statistic,tolerance=1e-8)
  expect_lt(likelihood$global$p_value,.001)
  tree<-consistent_fit(d[d$a=="A",])
  expect_false(network_design_incoherence(tree)$global$estimable)
  S<-diag(d$v);dimnames(S)<-list(d$id,d$id)
  scenarios<-network_covariance_sensitivity(f,list(independent=S))
  expect_equal(scenarios[[1]]$effects$total,f$effects$total)
})

test_that("local sampling blocks do not reuse global category indices", {
  d<-data.frame(s=rep(1:4,each=2), e=factor(c("z","z","x","z","y","z","x","y")),
                 g=c(.5,.7,.1,.4,.3,.8,.2,.4),v=seq(.03,.10,.01))
  fit<-estimation(data=d,studyID="s",effectID="e",effect_name="g",variance="v",
                  varcov_type="multilevel",structure="DIAG2",tau2=.02,estimation_method="MLE")
  H<-stats::model.matrix(~e-1,d); V<-diag(d$v)
  for(ii in split(1:8,d$s)) V[ii,ii]<-V[ii,ii]+.02*tcrossprod(H[ii,,drop=FALSE])
  expected<-solve(crossprod(H,solve(V,H)),crossprod(H,solve(V,d$g)))
  expect_equal(as.numeric(fit$beta_r),as.numeric(expected),tolerance=1e-6)
})

test_that("signed site deviations induce the intended multilevel covariance", {
  d<-data.frame(id=as.character(1:16),s=rep(1:4,each=4),site=rep(c(1,1,2,2),4),
                a="A",b=rep(c("B","C"),8),g=rep(c(.2,.5,.4,.6),4),v=.04)
  f<-consistent_fit(d,random_levels="site",heterogeneity="common",tau2=c(.03,.02))
  V<-f$fit$V
  expect_equal(V[1,1],.09)
  expect_equal(V[1,2],.025)
  expect_equal(V[1,3],.03)
  expect_equal(V[1,4],.015)
  dd<-d;dd$a[2]<-"C";dd$b[2]<-"A";dd$g[2]<--dd$g[2]
  r<-consistent_fit(dd,random_levels="site",heterogeneity="common",tau2=c(.03,.02))
  expect_equal(f$effects$total,r$effects$total)
})

test_that("common study SD produces genuine contrast redundancy", {
  a<-data.frame(s="1",t=c("A","B","C"),m=c(0,.4,.7),sd=c(1,1.2,.9),n=c(30,40,50))
  z<-network_smd_data(a,"s","t","m","sd","n",standardizer="study_pooled",all_contrasts=TRUE)
  expect_equal(z$data$effect[3],z$data$effect[2]-z$data$effect[1])
  expect_error(network_meta_coherent(z$data,"study_id","treatment_1","treatment_2","effect","variance",
        observation_id="observation_id",sampling_covariance=z$sampling_covariance,covariance_repair="roundoff"),"Singular")
  p<-network_smd_data(a,"s","t","m","sd","n",standardizer="pair_pooled",all_contrasts=TRUE)
  expect_gt(abs(p$data$effect[3]-p$data$effect[2]+p$data$effect[1]),1e-4)
})
