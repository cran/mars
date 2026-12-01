small_study_fit <- function(method="REML",data=bcg,formula=yi~1,tau2=NULL) mars(data,
  studyID="trial",formula=formula,variance="vi",varcov_type="univariate",structure="univariate",
  estimation_method=method,tau2=tau2)

test_that("fixed tau2, reflected source variances and observed row order are preserved", {
  f<-small_study_fit(tau2=.2);saved<-f
  z<-trim_fill(f,side="right")
  expect_true(z$fixed_tau2)
  expect_equal(z$original$tau2,.2);expect_equal(z$adjusted$tau2,.2)
  expect_identical(f,saved)
  expect_identical(z$data$effect[!z$data$imputed],as.numeric(bcg$yi))
  expect_equal(z$data$variance[z$data$imputed],bcg$vi[z$data$source_row[z$data$imputed]])
  expect_equal(z$data$effect[z$data$imputed],2*z$reflection_center-bcg$yi[z$data$source_row[z$data$imputed]])
  shuffled<-trim_fill(small_study_fit(data=bcg[13:1,],tau2=.2),side="right")
  expect_equal(shuffled$adjusted,z$adjusted,tolerance=1e-9)
  zero<-trim_fill(small_study_fit(tau2=0),side="left")
  expect_equal(zero$original$tau2,0);expect_equal(zero$adjusted$tau2,0)
  expect_no_error(capture.output(print(z)))
})

test_that("zero-fill and constant results preserve the ordinary analysis", {
  for(estimator in c("L0","R0","Q0")) {
    z<-trim_fill(small_study_fit(),side="left",estimator=estimator)
    expect_equal(z$n_imputed,0L)
    expect_equal(nrow(z$data),nrow(bcg))
    expect_identical(z$original,z$adjusted)
  }
  d<-data.frame(trial=1:10,yi=1,vi=.1)
  expect_equal(trim_fill(small_study_fit(data=d,tau2=0),side="left",estimator="R0")$n_imputed,0L)
  expect_error(trim_fill(small_study_fit(data=d,tau2=0)),"constant SEs")
})

test_that("unsupported trim-and-fill models and nonconvergence fail explicitly", {
  f<-small_study_fit()
  expect_error(trim_fill(f,side="right",maxiter=1),"did not converge")
  expect_error(trim_fill(f,side="left",maxiter=NA),"finite scalar")
  expect_error(trim_fill(f,side="left",tol=0),"finite scalar")
  expect_error(trim_fill(small_study_fit(formula=yi~year)),"intercept-only")
  repeated<-f;repeated$data$trial<-rep(1:7,length.out=nrow(bcg))
  repeated$Ss<-lapply(split(bcg$vi,repeated$data$trial),function(v) {
    S<-diag(v,length(v));attr(S,"observation_local")<-TRUE;S
  })
  expect_error(trim_fill(repeated,side="left"),"independent effect")
  small<-bcg[1:2,]
  expect_error(trim_fill(small_study_fit(data=small,tau2=0),side="left"),"three independent")
  ml<-mars(school,formula=effect~1+(1|district/study),studyID="district",variance="var",
    structure="multilevel",varcov_type="multilevel")
  expect_error(trim_fill(ml),"univariate")
  expect_error(trim_fill(mars_lasso_univariate(bcg,yi~year,"trial","vi",selection="fixed",lambda=.1)),"ordinary")
})

test_that("ordinary, publication-bias and precomputed funnels expose filled data and chosen centers", {
  f<-small_study_fit();pub<-structure(list(mars_object=f,model_data=data.frame(effect=bcg$yi,
    se=sqrt(bcg$vi),fitted=0),adjusted_center=99),class="pub_bias")
  grDevices::pdf(tempfile(fileext=".pdf"));on.exit(grDevices::dev.off())
  plain<-funnel_plot(f)
  expect_false(any(plain$imputed));expect_null(attr(plain,"trim_fill"))
  expect_equal(attr(plain,"center"),as.numeric(f$beta_r))
  augmented<-funnel_plot(f,trim_fill=TRUE,trim_fill_args=list(side="right"))
  z<-attr(augmented,"trim_fill")
  expect_s3_class(z,"mars_trimfill");expect_equal(sum(augmented$imputed),z$n_imputed)
  expect_equal(attr(augmented,"center"),z$adjusted$estimate)
  via_pub<-funnel_plot(pub,trim_fill=TRUE,trim_fill_args=list(side="right"))
  expect_equal(attr(via_pub,"trim_fill")$adjusted,z$adjusted)
  expect_equal(attr(funnel_plot(z,y_axis="precision"),"center"),z$adjusted$estimate)
  expect_equal(attr(funnel_plot(f,trim_fill=TRUE,trim_fill_args=list(side="right"),center="observed"),"center"),
    weighted.mean(bcg$yi,1/bcg$vi))
  expect_no_error(funnel_plot(f,xlim=c(-3,2),ylim=c(1,0)))
  expect_error(funnel_plot(f,trim_fill_args=list(side="left")),"requires")
  expect_error(funnel_plot(f,trim_fill=TRUE,trim_fill_args=list(object=f)),"Unsupported")
  expect_error(funnel_plot(z,trim_fill=FALSE),"precomputed")
})

test_that("public Egger matches independent regression and is invariant to effect units", {
  f<-small_study_fit();z<-egger_test(f)
  expect_s3_class(z,"mars_egger");expect_true(z$ok)
  reference<-lm(I(bcg$yi/sqrt(bcg$vi))~I(1/sqrt(bcg$vi)))
  expect_equal(z$coefficients,unname(coef(reference)),tolerance=1e-10)
  other<-pb_egger_test(bcg$yi*1e-10,bcg$vi*1e-20,bcg$trial)
  expect_equal(z$intercept,other$intercept,tolerance=1e-8)
  expect_equal(unname(z$intercept_se),unname(other$intercept_se),tolerance=1e-8)
  expect_equal(unname(z$p_value),unname(other$p_value),tolerance=1e-8)
  pub<-structure(list(mars_object=f),class="pub_bias")
  expect_equal(egger_test(pub)$intercept,z$intercept)
  expect_no_error(capture.output(print(z)))
  moderate<-egger_test(small_study_fit(formula=yi~ablat))
  expect_equal(ncol(moderate$design),3L)
  expect_true(moderate$ok)
  expect_false(pb_egger_test(1:5,rep(.1,5),1:5)$ok)
  expect_false(pb_egger_test(1:5,c(-1,rep(.1,4)),1:5)$ok)
})

test_that("network and scale-location fits are never given ordinary trim-and-fill", {
  d<-data.frame(study=1:8,a="A",b=rep(c("B","C"),4),yi=seq(.1,.8,length.out=8),vi=seq(.02,.1,length.out=8))
  nma<-network_meta(d,"study","a","b","yi","vi",model_type="wls")
  expect_error(network_funnel_plot(nma,trim_fill=TRUE),"unsupported for network")
  expect_error(trim_fill(nma),"ordinary")
  expect_error(egger_test(nma),"network_bias_test")
  f<-small_study_fit();f$scale_formula<-~year
  expect_error(trim_fill(f),"without scale formulas")
  f<-small_study_fit();f$structure<-"UN"
  expect_error(trim_fill(f),"univariate")
})

test_that("Egger inherits broader parent robust clusters and permits a deliberate override", {
  d<-transform(bcg,district=rep(1:5,length.out=nrow(bcg)))
  f<-mars(d,studyID="trial",formula=yi~1,variance="vi",varcov_type="univariate",structure="univariate",robustID="district")
  ex<-pb_extract_model_inputs(f)
  expected<-pb_egger_test(ex$yi,ex$vi,d$district,mean_design=ex$X)
  inherited<-egger_test(f)
  expect_equal(inherited$n_clusters,5)
  expect_equal(inherited$cluster_column,"district")
  expect_equal(inherited$intercept_se,expected$intercept_se,tolerance=1e-10)
  expect_equal(inherited$df,4)
  explicit<-egger_test(f,cluster="trial")
  expect_equal(explicit$n_clusters,nrow(bcg))
  expect_error(egger_test(f,cluster="absent"),"must name a column")
  z<-publication_bias(f,method="beta_binomial",n_bins=3,starts=1,maxit=1)
  expect_equal(z$egger_test$n_clusters,inherited$n_clusters)
  expect_equal(z$egger_test$intercept_se,inherited$intercept_se,tolerance=1e-10)
})
