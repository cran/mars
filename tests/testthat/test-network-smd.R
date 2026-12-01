test_that("shared-control SMD covariance follows the declared joint delta method", {
  d<-data.frame(s="s1",t=c("A","B","C"),m=c(0,.4,.7),sd=1,n=50)
  z<-network_smd_data(d,"s","t","m","sd","n",correction=FALSE)
  expect_equal(z$data$effect,c(.4,.7))
  expect_equal(unname(diag(z$sampling_covariance[[1]])),.04+c(.4,.7)^2/(4*49))
  expect_equal(z$sampling_covariance[[1]][1,2],.02+.4*.7/(8*49))
  f<-network_meta_coherent(z$data,"study_id","treatment_1","treatment_2","effect","variance",
        sampling_covariance=z$sampling_covariance,observation_id="observation_id",diagnostics=FALSE)
  expect_equal(unname(f$basic_effects),c(0,.4,.7))
  g<-network_smd_data(d,"s","t","m","sd","n")
  expect_equal(g$data$effect,z$data$effect*g$data$hedges_correction)
})

test_that("repeated SMDs use supplied correlations and overlap", {
  d<-data.frame(id=letters[1:4],s="s1",t=rep(c("A","B"),each=2),
     m=c(0,0,.4,.7),sd=1,n=50,time=rep(c(0,1),2))
  R<-diag(4);R[1,2]<-R[2,1]<-R[3,4]<-R[4,3]<-.6;dimnames(R)<-list(d$id,d$id)
  expect_error(network_smd_data(d,"s","t","m","sd","n",time="time"),"correlations")
  z<-network_smd_data(d,"s","t","m","sd","n",time="time",arm_observation_id="id",
                      correlations=list(s1=R),correction=FALSE)
  expect_equal(z$sampling_covariance[[1]][1,2],.6*.04+.4*.7*.6^2/(4*49))
  dd<-d;dd$n[2]<-40
  expect_error(network_smd_data(dd,"s","t","m","sd","n",time="time",arm_observation_id="id",
                      correlations=list(s1=R)),"overlap")
  f<-network_meta_repeated(d,"s","t","m","sd","n",time="time",measure="SMD",
          arm_observation_id="id",correlations=list(s1=R),treatment_effects="by_time")
  expect_s3_class(f,"nma_coherent")
})
