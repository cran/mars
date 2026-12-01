test_that("arm constructors produce shared-control covariance on each effect scale", {
  d<-data.frame(s="s",t=c("A","B","C"),m=c(1,2,4),sd=c(1,2,3),n=c(20,30,40),e=c(3,8,12))
  for(measure in c("MD","logOR","logRR","RD")) {
    z<-network_arm_data(d,"s","t",measure,mean="m",sd="sd",events="e")
    v<-switch(measure,MD=d$sd^2/d$n,logOR=1/d$e+1/(d$n-d$e),logRR=1/d$e-1/d$n,RD=(d$e/d$n)*(1-d$e/d$n)/d$n)
    expect_equal(unname(z$sampling_covariance[[1]][1,2]),v[1])
    expect_equal(z$data$variance,v[1]+v[-1])
  }
  z<-network_arm_data(d,"s","t",mean="m",sd="sd")
  expect_equal(z$data$effect,c(1,3))
  expect_equal(nrow(z$data),2)
})

test_that("zero-cell correction is coherent across all study arms", {
  d<-data.frame(s="s",t=c("A","B","C"),e=c(0,4,8),n=20)
  z<-network_arm_data(d,"s","t","logOR",events="e")
  value<-log((d$e+.5)/(d$n-d$e+.5))
  expect_equal(z$data$effect,value[-1]-value[1])
  expect_equal(z$metadata$corrected_studies,"s")
  expect_error(network_arm_data(d,"s","t","logOR",events="e",correction=0),"Zero cells")
})
