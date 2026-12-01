cor_validation_data <- function() data.frame(ID=c(5,1,4,2,3),N=c(40,500,80,200,100),
  B_A=c(.1,.6,.2,.4,.3),C_A=c(.2,.7,.3,.5,.4),C_B=c(.3,.8,.4,.6,.5))
cor_validation_fit <- function(d=cor_validation_data(),variables=c("B_A","C_A","C_B"))
  mars(d,studyID="ID",effectID="numID",sample_size="N",effectsize_type="cor",
       variable_names=variables,varcov_type="weighted",estimation_method="FE")

test_that("study and pair identities survive permutations and missing correlations", {
  d<-cor_validation_data();a<-cor_validation_fit(d)
  b<-cor_validation_fit(d[5:1,],c("C_B","B_A","C_A"))
  ra<-extract_model(a,a$variable_names);rb<-extract_model(b,b$variable_names)
  expect_equal(ra$beta_matrix[rownames(rb$beta_matrix),colnames(rb$beta_matrix)],rb$beta_matrix)
  pa<-path_model(a,"C ~ A+B");pb<-path_model(b,"C ~ A+B")
  expect_equal(pa$computed_vcov,pb$computed_vcov,tolerance=1e-5)
  expect_equal(pa$parameter_estimates,pb$parameter_estimates,tolerance=1e-5)
  dd<-d;dd$C_B[2]<-NA
  expect_no_error(cor_validation_fit(dd))
  expect_true(all(is.finite(a$varcov_beta)))
  expect_null(ra$tau)
  expect_equal(path_model(a,"C ~ A+B")$fit_method,"wls")
  expect_error(df_to_corr(d,c("B_A","C_A","A_B")),"column|pair")
})

test_that("Olkin-Siotani defaults and missing averages are explicit", {
  R<-matrix(c(1,.2,.3,.2,1,.4,.3,.4,1),3);R2<-R;R2[1,2]<-R2[2,1]<-NA
  expect_equal(olkin_siotani(list(R,R),c(100,100)),olkin_siotani(list(R,R),c(100,100),"average"))
  expect_equal(olkin_siotani(list(R,R2),c(100,100),"average")[[1]],OS(R)/100)
  expect_error(olkin_siotani(list(R),-1),"sample size")
})

test_that("saturated path WLS and descriptive delta covariance match independent algebra", {
  R<-matrix(c(1,.2,.3,.2,1,.4,.3,.4,1),3,dimnames=list(c("A","B","C"),c("A","B","C")))
  V<-diag(c(.001,.004,.009))
  o<-list(beta_r=matrix_to_lower_vector(R),varcov_beta=V,est_values=list(Tau=NULL),
    sample_size=500,variable_names=c("B_A","C_A","C_B"))
  f<-path_model(o,"C ~ A+B")
  expect_lt(f$fit_measures$Model[["Chi2"]],1e-5)
  expect_equal(f$fit_measures$Model[["df"]],0)
  fun<-function(x) {rr<-lower_vector_to_symmetric(x);diag(rr)<-1;as.vector(solve(rr[1:2,1:2],rr[1:2,3]))}
  x<-matrix_to_lower_vector(R);h<-1e-6
  J<-sapply(seq_along(x),function(j){hi<-lo<-x;hi[j]<-hi[j]+h;lo[j]<-lo[j]-h;(fun(hi)-fun(lo))/(2*h)})
  expected<-J%*%V%*%t(J)
  expect_equal(unname(f$computed_vcov),expected,tolerance=1e-5)
  descriptive<-path_model(o,"C ~ A+B",fit_method="descriptive")
  expect_equal(unname(descriptive$computed_vcov),expected,tolerance=1e-8)
  expect_true(is.na(descriptive$fit_measures$Model[["Chi2"]]))
  expect_lt(model_fit("C ~ A+B",R,N=500)$Model[["Chi2"]],1e-6)
  expect_true(is.na(model_fit("C ~ A+B",R,N=500)$Model[["pvalue"]]))
  rounded<-R;rounded[1,2]<-rounded[1,2]+1e-7
  expect_no_error(model_fit("C ~ A+B",rounded,N=500))
  expect_error(model_fit("A ~ B\nB ~ A",R,N=500),"acyclic")
  expect_error(cfa_from_synthesis(o,"A =~ B+C"),"factor names")
  effects<-path_effects(f,list(direct="A -> C"))
  expect_equal(effects$std_error,sqrt(expected[1,1]),tolerance=1e-5)
})

test_that("reports center intervals and refit actual study omissions", {
  fit<-cor_validation_fit();r<-synthesis_factor_report(fit,include_publication_bias=FALSE)
  tab<-r$publication_tables$pooled_correlation
  expect_equal(tab$ci_lower,tab$pooled_r-qnorm(.975)*tab$se)
  expect_true(all(r$plots$influence$estimable))
  expect_gt(max(r$plots$influence$max_abs_change),.01)
  fit$cor_synthesis_args<-NULL
  expect_equal(nrow(synthesis_factor_report(fit,include_publication_bias=FALSE)$plots$influence),0)
})

test_that("reliability policies do not borrow another study's reliability", {
  d<-data.frame(Variable1="A",Variable2="B",study="S2");o<-list(study_id="study")
  rel<-data.frame(variable=c("A","B"),study=c("S2","S1"),reliability=c(.64,.81))
  expect_error(apply_attenuation_correction(o,d,.5,rel),"Missing reliability")
  out<-apply_attenuation_correction(o,d,.5,rel,"skip")
  expect_equal(out$corr,.5);expect_equal(out$info$n_rows_skipped,1)
  expect_equal(apply_attenuation_correction(o,d,.5,rel,"assume_1")$corr,.625)
  expect_true(is.na(lookup_reliability(list(type="global",global=c(A=.8)),"B")))
})

test_that("mixed matrices use common weights, support one moderator and preserve RNG", {
  set.seed(5);d<-data.frame(yi=rnorm(100),vi=runif(100,.01,.1),x=rnorm(100),z=rnorm(100),study=rep(1:50,each=2))
  old<-.Random.seed
  m<-mixed_corr_meta(d,moderators=c("x","z"),bootstrap=60,seed=1,cluster_id="study",use_fisher_z=FALSE)
  expect_identical(old,.Random.seed)
  expect_equal(m$corr_matrix["x","z"],weighted_pearson(d$x,d$z,1/d$vi))
  expect_true(all(m$weighted_matrix[lower.tri(m$weighted_matrix)]))
  expect_equal(m$bootstrap_diagnostics$independent_units,50)
  expect_null(m$mars_object$est_values$Tau)
  expect_equal(unname(m$varcov_matrix),unname(cov(m$mars_object$bootstrap_corr_draws)))
  one<-mixed_corr_meta(d,moderators="x",bootstrap=60,seed=1)
  expect_equal(dim(one$varcov_matrix),c(1L,1L))
  expect_equal(path_model(one,"yi ~ x")$fit_method,"wls")
  expect_error(mixed_corr_meta(d,moderators="x",bootstrap=2.5),"integer")
})

test_that("factor WLS and EFA recover a known matrix and expose uncertainty", {
  load<-c(.7,.8,.6,.9);R<-tcrossprod(load);diag(R)<-1
  dimnames(R)<-list(paste0("x",1:4),paste0("x",1:4));pairs<-combn(colnames(R),2)
  o<-list(beta_r=matrix_to_lower_vector(R),varcov_beta=diag(6)*1e-6,
    est_values=list(Tau=NULL),sample_size=500,variable_names=paste(pairs[2,],pairs[1,],sep="_"))
  f<-cfa_from_synthesis(o,"F =~ x1+x2+x3+x4")
  expect_equal(f$standardized_loadings$standardized_loading,load,tolerance=1e-4)
  expect_true(all(is.finite(f$standardized_loadings$standardized_se)))
  expect_equal(f$fit_measures$Model[["df"]],2)
  expect_true(is.na(f$fit_measures$RMSEA))
  e<-efa_from_synthesis(o,se_method="simulation",se_draws=50,se_seed=1)
  expect_equal(unname(e$implied_matrix),unname(R),tolerance=1e-4)
  expect_true(e$se_diagnostics$sufficient)
  expect_true(all(is.finite(e$loading_se)))
  expect_error(efa_from_synthesis(o,factor_retention="parallel"),"unit count")
  expect_equal(nrow(efa_from_synthesis(o,factor_retention="parallel",parallel_n=100,parallel_draws=50,se_seed=1)$factor_retention$eigenvalues),4)
  expect_error(path_model(o,"F =~ x1+x2+x3+x4",fit_method="wls",synthesis_method="average"),"data")
})
