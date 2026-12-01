nma_example_data <- function() {
  data.frame(study=1:12,trt1=rep(c("A","A","B"),4),trt2=rep(c("B","C","C"),4),
    yi=c(.2,.6,.2,.3,.5,.3,.1,.7,.1,.4,.6,.2),vi=seq(.03,.06,length.out=12))
}

test_that("all three interfaces estimate treatment means jointly", {
  d<-nma_example_data()
  fits<-lapply(c("coherent","multivariate","multilevel","wls"),function(model)
    network_meta(d,"study","trt1","trt2","yi","vi",model_type=model,heterogeneity="none",reference="A"))
  X<-nma_design_matrix(data.frame(treatment_1=d$trt1,treatment_2=d$trt2),c("B","C"))
  expected<-solve(crossprod(X,X/d$vi),crossprod(X,d$yi/d$vi))
  for(f in fits) {
    expect_s3_class(f,"nma_coherent")
    expect_equal(as.numeric(f$fit$beta),as.numeric(expected),tolerance=1e-10)
    expect_equal(f$effects$total[3],f$effects$total[2]-f$effects$total[1])
    expect_equal(f$fit$vcov,fits[[1]]$fit$vcov)
  }
  expect_equal(network_meta(d,"study","trt1","trt2","yi","vi")$model_type,"coherent")
})

test_that("dependence requires supplied covariance or explicit independence", {
  d<-consistent_fixture()
  for(model in c("coherent","multivariate","multilevel"))
    expect_error(network_meta(d,"s","a","b","g","v",model_type=model),"sampling_covariance")
  expect_s3_class(network_meta(d,"s","a","b","g","v",assume_independent=TRUE),"nma_coherent")
  expect_error(network_meta(d,"s","a","b","g","v",tau_components="comparison"),"Unknown network arguments")
})

test_that("multilevel signed covariance is coding invariant", {
  set.seed(17)
  d<-data.frame(s=rep(1:12,each=6),site=rep(rep(1:3,each=2),12),a="A",b=rep(c("B","C"),36),
    g=rnorm(72,.3,.3),v=.04,id=paste0("i",1:72))
  d$sitefull<-interaction(d$s,d$site)
  S<-diag(d$v);dimnames(S)<-list(d$id,d$id)
  for(ii in split(1:72,d$sitefull)) S[ii,ii]<-matrix(c(.04,.01,.01,.04),2)
  fit<-function(z,S,reference="A") network_meta(z,"s","a","b","g","v",model_type="multilevel",
    random_levels="site",tau2=c(.03,.02),reference=reference,sampling_covariance=S,observation_id="id")
  f<-fit(d,S); X<-f$fit$design_matrix
  r<-fit(d,S,"B")
  expect_equal(f$effects$total,r$effects$total,tolerance=1e-8)
  expect_equal(f$effects$total_se,r$effects$total_se,tolerance=1e-8)
  z<-d;ii<-seq(2,72,2);z$a[ii]<-d$b[ii];z$b[ii]<-d$a[ii];z$g[ii]<- -d$g[ii]
  sign<-rep(c(1,-1),36);SS<-S*outer(sign,sign)
  z<-z[72:1,];r<-fit(z,SS)
  expect_equal(f$effects$total,r$effects$total,tolerance=1e-8)
  expect_equal(f$effects$total_se,r$effects$total_se,tolerance=1e-8)
  nested<-network_meta(d,"s","a","b","g","v",model_type="multilevel",nested_levels="site",
    tau2=c(study=.03,site=.02),sampling_covariance=S,observation_id="id")
  expect_equal(predict(nested,data.frame(treatment_1="A",treatment_2="B"),interval="prediction",new_levels="site")$tau2_prediction,.02)
  expect_equal(f$effects$total,nested$effects$total)
  pred<-predict(f,data.frame(treatment_1="A",treatment_2="B"),interval="prediction",new_levels="site")
  expect_equal(pred$tau2_prediction,.02)
  expect_equal(predict(f,data.frame(treatment_1="A",treatment_2="B"),interval="prediction")$tau2_prediction,.05)
  expect_error(network_meta(d,"s","a","b","g","v",model_type="multilevel",random_levels="s",
    sampling_covariance=S,observation_id="id"),"not identifiable")
})

test_that("unstructured multivariate covariance preserves prediction variance", {
  d<-consistent_fixture();S<-diag(d$v);dimnames(S)<-list(d$id,d$id)
  O<-matrix(c(.08,.02,.02,.05),2,dimnames=list(c("d_B","d_C"),c("d_B","d_C")))
  f<-network_meta(d,"s","a","b","g","v",model_type="multivariate",tau2=O,sampling_covariance=S,observation_id="id")
  expect_equal(f$model_type,"multivariate")
  expect_equal(predict(f,data.frame(treatment_1="B",treatment_2="C"),interval="prediction")$tau2_prediction,.09)
})

test_that("moderator formulas use treatment interactions and support prediction", {
  d<-nma_example_data();d$age<-seq(-1,1,length.out=nrow(d));d$risk<-rep(c("low","high"),6)
  f<-network_meta(d,"study","trt1","trt2","yi","vi",moderators=~age+risk)
  expect_equal(ncol(f$fit$design_matrix),6L)
  p<-predict(f,data.frame(treatment_1="A",treatment_2="B",age=0,risk="low"),se.fit=TRUE)
  expect_true(is.finite(p$estimate))
})

test_that("joint objects support league tables, contribution plots, bias and component models", {
  d<-nma_example_data();f<-network_meta(d,"study","trt1","trt2","yi","vi")
  expect_true(is.matrix(network_league_table(f)))
  expect_true(all(abs(rowSums(f$contribution_matrix)-100)<1e-8))
  expect_equal(network_design_incoherence(f)$global,f$design_incoherence$global)
  expect_identical(f$incoherence,f$design_incoherence)
  expect_s3_class(network_component_meta(f),"cnma_mars")
  expect_true(is.data.frame(network_bias_test(f)$coefficients))
  file<-tempfile(fileext="png");grDevices::png(file)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  expect_silent(network_contribution_heatmap(f,show_values=FALSE))
})

test_that("multivariate NMA preserves cross-outcome covariance with partially reported outcomes", {
  set.seed(21)
  d<-expand.grid(s=1:8,b=c("B","C"),o=c("pain","function"),stringsAsFactors=FALSE)
  d<-d[!(d$s %in% 1:2 & d$o=="pain"),]
  d$a<-"A";d$g<-rnorm(nrow(d),.4,.2);d$v<-.04;d$id<-paste0("i",seq_len(nrow(d)))
  S<-diag(d$v);dimnames(S)<-list(d$id,d$id)
  for(ii in split(seq_len(nrow(d)),d$s)) S[ii,ii]<-diag(.03,length(ii))+.01
  O<-matrix(.005,4,4);diag(O)<-.04
  coordinates<-c("d_B::stratum1","d_C::stratum1","d_B::stratum2","d_C::stratum2")
  dimnames(O)<-list(coordinates,coordinates)
  f<-network_meta(d,"s","a","b","g","v",model_type="multivariate",outcome="o",
    treatment_effects="by_outcome",tau2=O,sampling_covariance=S,observation_id="id")
  X<-f$fit$Z;V<-S
  for(ii in split(seq_len(nrow(d)),d$s)) V[ii,ii]<-V[ii,ii]+X[ii,,drop=FALSE]%*%O%*%t(X[ii,,drop=FALSE])
  expected<-solve(crossprod(X,solve(V,X)),crossprod(X,solve(V,d$g)))
  expect_equal(as.numeric(f$fit$beta),as.numeric(expected),tolerance=1e-8)
  expect_equal(length(f$league_tables),2L)
  expect_true(all(is.finite(f$effects$total)))
})

test_that("pairwise convenience constructor carries safe covariance into fitting", {
  d<-data.frame(s=rep(1:4,each=3),t=rep(c("A","B","C"),4),m=rep(c(0,.3,.6),4),sd=1,n=50)
  z<-network_pairwise_data(d,"s","t",mean="m",sd="sd",n="n",effect_measure="MD")
  f<-network_meta(z,"study","treatment_1","treatment_2","effect","variance",observation_id="observation_id")
  expect_equal(nrow(f$fit$data),8L)
  expect_equal(f$sampling_assumption,"supplied covariance")
  expect_true(any(f$fit$sampling_covariance[row(f$fit$sampling_covariance)!=col(f$fit$sampling_covariance)]>0))
})

test_that("common heterogeneity is invariant to treatment relabeling", {
  d<-consistent_fixture();f<-consistent_fit(d,heterogeneity="common")
  labels<-c(A="X",B="Z",C="Y")
  d$a<-unname(labels[d$a]);d$b<-unname(labels[d$b])
  r<-network_meta(d,"s","a","b","g","v",reference="X",heterogeneity="common",assume_independent=TRUE)
  order<-unname(labels[f$treatments])
  expect_equal(unname(f$league_table),unname(r$league_table[order,order]),tolerance=1e-6)
  expect_equal(unname(f$league_table_se),unname(r$league_table_se[order,order]),tolerance=1e-6)
})

test_that("estimated unstructured covariance preserves reference-equivalent contrasts", {
  set.seed(81)
  d<-data.frame(s=rep(1:24,each=2),a="A",b=rep(c("B","C"),24),g=rnorm(48,.4,.35),v=.02)
  f<-network_meta(d,"s","a","b","g","v",model_type="multivariate",assume_independent=TRUE)
  r<-network_meta(d,"s","a","b","g","v",model_type="multivariate",reference="B",assume_independent=TRUE)
  expect_equal(f$fit$convergence,0L);expect_equal(r$fit$convergence,0L)
  expect_equal(f$effects$total,r$effects$total,tolerance=1e-5)
  expect_equal(f$effects$total_se,r$effects$total_se,tolerance=1e-5)
})

test_that("formula prediction preserves fitted categorical contrasts", {
  d<-nma_example_data();d$age<-seq(-1,1,length.out=nrow(d));d$risk<-factor(rep(c("low","high"),6))
  previous<-options(contrasts=c("contr.sum","contr.poly"));on.exit(options(previous),add=TRUE)
  f<-network_meta(d,"study","trt1","trt2","yi","vi",moderators=~age+risk)
  nd<-data.frame(treatment_1="A",treatment_2="B",age=0,risk="low")
  expected<-predict(f,nd)$estimate
  options(contrasts=c("contr.treatment","contr.poly"))
  expect_equal(predict(f,nd)$estimate,expected)
})
