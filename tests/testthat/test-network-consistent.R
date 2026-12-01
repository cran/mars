test_that("one-stage GLS equals the closed form and zero random effects", {
  d <- consistent_fixture(); S <- diag(.04,12); dimnames(S)<-list(d$id,d$id)
  for(i in seq(1,11,2)) S[i,i+1]<-S[i+1,i]<-.015
  f <- consistent_fit(d,sampling_covariance=S)
  X <- f$fit$design_matrix; W<-solve(S); vc<-solve(crossprod(X,W%*%X))
  expect_equal(unname(f$fit$beta),as.numeric(vc%*%crossprod(X,W%*%d$g)))
  expect_equal(unname(f$fit$vcov),unname(vc))
  z<-consistent_fit(d,sampling_covariance=S,heterogeneity="common",tau2=0)
  expect_equal(f$fit$beta,z$fit$beta)
  expect_equal(f$fit$vcov,z$fit$vcov)
})

test_that("one-stage random networks are invariant to reference and signed row permutation", {
  d <- consistent_fixture(); f<-consistent_fit(d,heterogeneity="common")
  r <- consistent_fit(d,heterogeneity="common",reference="B")
  expect_equal(f$effects$total,r$effects$total,tolerance=1e-6)
  expect_equal(f$effects$total_se,r$effects$total_se,tolerance=1e-6)
  expect_equal(f$fit$variances,r$fit$variances,tolerance=1e-6)
  dd<-d; dd$a[c(2,5)]<-d$b[c(2,5)]; dd$b[c(2,5)]<-d$a[c(2,5)]; dd$g[c(2,5)]<--d$g[c(2,5)]
  z<-consistent_fit(dd[12:1,],heterogeneity="common")
  expect_equal(f$effects$total,z$effects$total,tolerance=1e-6)
  expect_equal(f$effects$total_se,z$effects$total_se,tolerance=1e-6)
})

test_that("named Omega gives contrast-specific prediction variances", {
  d<-consistent_fixture(); O<-matrix(c(.1,.02,.02,.3),2,dimnames=list(c("d_B","d_C"),c("d_B","d_C")))
  f<-consistent_fit(d,heterogeneity="unstructured",tau2=O)
  p<-network_prediction_intervals(f)
  expect_equal(p$tau2_prediction,c(.1,.3,.36))
  out <- capture.output(print(p, digits = 3))
  expect_true(any(grepl("tau2_prediction", out, fixed = TRUE)))
  expect_false(any(grepl("Added prediction variance", out, fixed = TRUE)))
  rounded <- p
  rounded$tau2_prediction <- c(.100001, .100002, .100003)
  expect_false(any(grepl("Added prediction variance",
    capture.output(print(rounded, digits = 2)), fixed = TRUE)))
  A<-matrix(c(-1,-1,0,1),2); OB<-A%*%O%*%t(A)
  dimnames(OB)<-list(c("d_A","d_C"),c("d_A","d_C"))
  r<-consistent_fit(d,reference="B",heterogeneity="unstructured",tau2=OB)
  expect_equal(f$effects$total,r$effects$total)
  expect_equal(f$effects$total_se,r$effects$total_se)
})

test_that("outcome means remain separate and prediction detects missing strata", {
  d<-consistent_fixture(); dd<-d; dd$id<-paste0(dd$id,"b"); dd$g<-dd$g+.3
  d$o<-"depression"; dd$o<-"anxiety"; d<-rbind(d,dd)
  f<-consistent_fit(d,outcome="o",treatment_effects="by_outcome")
  expect_equal(f$effects$total[1:2]-f$effects$total[4:5],rep(.3,2))
  expect_error(predict(f,data.frame(treatment_1="A",treatment_2="B")),"strata")
  expect_error(consistent_fit(d,random_levels="s",heterogeneity="common"),"identifiable")
})

test_that("unstructured estimation and CR1 expose their inference", {
  d<-consistent_fixture(); f<-consistent_fit(d,heterogeneity="unstructured")
  expect_true(min(eigen(f$fit$Omega,symmetric=TRUE)$values)>=-1e-10)
  expect_identical(f$fit$convergence,0L)
  r<-consistent_fit(d,inference="CR1")
  expect_equal(r$df,5)
  expect_true(all(r$fit_coefficients$se_source=="cluster_robust_CR1"))
  d$b<-"B"; d$a[1]<-"C"; d$b[1]<-"D"
  expect_error(consistent_fit(d),"rank deficient")
})

test_that("downstream evidence, league tables, and contributions use fitted covariance", {
  d<-consistent_fixture(); f<-consistent_fit(d)
  expect_true(is.matrix(network_league_table(f)))
  expect_true(all(abs(rowSums(f$contribution_matrix)-100)<1e-8))
  expect_equal(f$effects$direct_n_studies,c(6L,6L,0L))
  expect_true(all(is.finite(f$effects$indirect[f$effects$direct_n_studies==0])))
  dd<-d;dd$id<-paste0(dd$id,"_2");d$o<-"one";dd$o<-"two"
  both<-consistent_fit(rbind(d,dd),outcome="o",treatment_effects="by_outcome")
  expect_length(network_league_table(both),2)
  expect_equal(names(network_league_table(both)),c("one","two"))
})
