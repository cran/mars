pb_fixed_parent <- function(tau=0) mars(bcg,formula=yi~1,studyID="trial",variance="vi",
  varcov_type="univariate",structure="univariate",estimation_method="MLE",tau2=tau)

test_that("fixed zero and positive parent heterogeneity is preserved in selection fitting and profiles", {
  for(tau in c(0,.2)) {
    parent<-pb_fixed_parent(tau);ex<-pb_extract_model_inputs(parent)
    expect_false(ex$estimate_tau)
    expect_equal(vapply(ex$blocks,function(b)as.numeric(b$full_cov-b$sampling_cov),numeric(1)),rep(tau,nrow(bcg)))
    fit<-publication_bias(parent,method="beta_binomial",n_bins=3,starts=1,maxit=1)
    expect_identical(fit$covariance_mode,"fixed_mars_structure")
    expect_false("tau2"%in%names(fit$selection))
    profile<-profile_context_pub_bias(fit)
    expect_equal(profile$eval_obj(profile$full_par),2*fit$objective,tolerance=1e-9)
  }
})

test_that("small positive variances and rescaled effects use exactly matched sampling SEs", {
  d<-data.frame(id=1:10,y=seq(-2,2,length.out=10)*1e-7,v=1e-14)
  parent<-mars(d,formula=y~1,studyID="id",variance="v",varcov_type="univariate",structure="univariate",tau2=0)
  ex<-pb_extract_model_inputs(parent)
  se<-unlist(lapply(ex$blocks,function(b)b$se_sampling),use.names=FALSE)
  expect_equal(se,sqrt(d$v),tolerance=1e-14)
  expect_equal(pb_pvalue_from_effect(ex$yi,se)[1],2*pnorm(-2),tolerance=1e-12)
  expect_equal(pb_pvalue_from_effect(ex$yi,se),pb_pvalue_from_effect(ex$yi*1e7,se*1e7),tolerance=1e-12)
  # Covariance is the single sampling source, even if an extraneous variance column differs.
  parent$data$v<-rep(.5,10)
  expect_equal(pb_extract_model_inputs(parent)$vi,d$v,tolerance=1e-14)
})

test_that("robust comparison intervals retain coefficient-specific reference and confidence level", {
  d<-transform(bcg,cluster=rep(1:5,length.out=nrow(bcg)))
  f<-mars(d,formula=yi~year,studyID="trial",variance="vi",varcov_type="univariate",structure="univariate",
    estimation_method="MLE",robustID="cluster",robust_args=list(type="CR1S",inference="naive-t"))
  for(level in c(.9,.95)) {
    expected<-mars_robust_coefficient_table(f,level)
    observed<-pb_unadjusted_coefficients(f,rev(expected$attribute),"robust",level)
    expect_equal(observed$unadjusted_ci_lower,rev(expected$lower))
    expect_equal(observed$unadjusted_ci_upper,rev(expected$upper))
    expect_equal(observed$unadjusted_df,rev(expected$df))
    expect_identical(observed$unadjusted_reference,rev(expected$inference))
  }
})

test_that("selection plots distinguish raw kernels from optional grid normalization", {
  grDevices::pdf(file=tempfile(fileext=".pdf"));on.exit(grDevices::dev.off())
  grid<-seq(.1,.9,length.out=5)
  for(method in c("beta_selection","logistic_selection")) {
    selection<-if(method=="beta_selection") c(alpha=2,beta=3) else c(logit_intercept=-2,logit_slope=1)
    object<-structure(list(method=method,selection=selection,p_value_min=1e-12),class="pub_bias")
    raw<-selection_plot(object,normalize=FALSE,p_grid=grid)
    normalized<-selection_plot(object,normalize=TRUE,p_grid=grid)
    expected<-if(method=="beta_selection") grid*(1-grid)^2 else plogis(-2-log(grid))
    expect_equal(raw$weight_plot,expected)
    expect_equal(normalized$weight_plot,expected/max(expected))
    expect_false(identical(raw$weight_plot,normalized$weight_plot))
    expect_error(selection_plot(object,normalize=NA),"TRUE or FALSE")
  }
})

test_that("effective quadrature settings reach scalar integrals and profiling", {
  received<-NULL
  local_mocked_bindings(pb_beta_normalizer_scalar=function(...) {received<<-list(...);1})
  settings<-list(rel_tol=1e-7,subdivisions=99L,bivariate_rel_tol=1e-6,bivariate_subdivisions=77L)
  pb_selection_normalizer(0,1,1,2,2,"left",1e-5,"beta_selection",10,121,8,integration_control=settings)
  expect_equal(received$rel.tol,1e-7);expect_equal(received$subdivisions,99L)
})

test_that("multiple starts are deterministic and diagnose selection and stationarity", {
  f<-pb_fixed_parent(.2)
  set.seed(712);before<-.Random.seed
  fit<-publication_bias(f,method="beta_binomial",n_bins=3,maxit=300,control=list(reltol=1e-10),
    integration_control=list(rel_tol=1e-8))
  expect_identical(.Random.seed,before)
  diag<-fit$optimization_diagnostics
  expect_equal(nrow(diag$starts),3)
  expect_equal(sum(diag$starts$selected),1)
  eligible<-with(diag$starts,valid & convergence==0)
  if(any(eligible)) expect_equal(fit$objective,min(diag$starts$objective[eligible]))
  expect_equal(diag$scaled_gradient,max(abs(diag$gradient))/(1+abs(fit$objective)))
  expect_identical(fit$integration_control$rel_tol,1e-8)
  profile<-profile_context_pub_bias(fit)
  expect_equal(profile$eval_obj(profile$full_par),2*fit$objective,tolerance=1e-8)
  strict<-publication_bias(f,method="beta_binomial",n_bins=3,starts=1,maxit=1,gradient_tol=1e-30)
  expect_false(strict$inference_info$ok)
  expect_true(all(is.na(strict$coefficients$std_error)))
})

test_that("invalid public controls and unsupported quadrature arguments fail clearly", {
  f<-pb_fixed_parent()
  for(args in list(list(n_bins=NA_real_),list(n_bins=c(3,4)),list(maxit=Inf),list(starts=4),
    list(starts=.5),list(level=1),list(gradient_tol=0),list(funnel_plot=NA),
    list(control=list(fnscale=-1)),list(control=list(parscale=-1)),list(control=list(unknown=1)),
    list(control=list(reltol=1e-8,reltol=1e-7)),list(integration_control=list(rel_tol=NA_real_)),
    list(integration_control=list(subdivisions=1.5)),list(integration_control=list(unknown=1)))) {
    expect_error(do.call(publication_bias,c(list(mars_object=f,method="beta_binomial"),args)))
  }
  expect_error(publication_bias(f,integration_points=121),"not supported")
  expect_error(publication_bias(f,control=list(parscale=rep(1,8))),"match the number")
})
