lasso_example <- function() {
  x<-seq(-2,2,length.out=24)
  data.frame(id=1:24,x=x,z=cos(1:24),y=2+.6*x+.05*sin(1:24),v=.05)
}

test_that("penalized GLS agrees with an independent orthogonal soft-threshold solution", {
  d<-lasso_example();lambda<-.3
  fit<-mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=lambda,heterogeneity="none")
  z<-as.numeric(scale(d$x));w<-1/d$v
  reference<-sign(sum(w*z*d$y))*max(abs(sum(w*z*d$y))-lambda*nrow(d),0)/sum(w*z^2)
  expect_equal(unname(coef(fit,standardized=TRUE)["x"]),reference,tolerance=1e-7)
  expect_equal(unname(coef(fit)["(Intercept)"]),mean(d$y),tolerance=1e-7)
  zero<-mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=1000,heterogeneity="none")
  expect_identical(unname(coef(zero)["x"]),0)
  expect_equal(unname(coef(zero)["(Intercept)"]),mean(d$y),tolerance=1e-7)
  expect_true(all(zero$path_diagnostics$converged))
  expect_lt(fit$path_diagnostics$mean_kkt,1e-5)
})

test_that("CV holds out groups, selects documented rules and preserves RNG", {
  d<-lasso_example();set.seed(42);before<-.Random.seed
  fit<-mars_lasso_univariate(d,y~x+z,"id","v",lambda_grid=c(10,1,.1),folds=3,seed=2)
  expect_identical(.Random.seed,before)
  expect_s3_class(fit,"mars_lasso")
  expect_true(all(fit$fold_diagnostics$status=="ok"))
  expect_equal(length(unique(fit$fold_scores$group)),24)
  expect_true(all(vapply(split(fit$fold_scores$fold,fit$fold_scores$group),function(z)length(unique(z))==1,logical(1))))
  best<-which.min(fit$cv$mean_nll)
  acceptable<-fit$cv$lambda[fit$cv$mean_nll<=fit$cv$mean_nll[best]+fit$cv$se_nll[best]]
  expect_equal(fit$lambda,max(acceptable))
  minfit<-mars_lasso_univariate(d,y~x+z,"id","v",lambda_grid=c(10,1,.1),folds=3,seed=2,selection="min")
  expect_equal(minfit$lambda,minfit$cv$lambda[which.min(minfit$cv$mean_nll)])
  expect_equal(predict(fit,matrix_action="none"),fit$fitted_values)
  expect_false(any(c("SE","p_value","lower","upper")%in%names(summary(fit)$coefficients)))
  expect_error(coef(fit,s=.234),"match")
  expect_equal(coef(fit,s=fit$lambda),coef(fit))
  expect_equal(coef(fit,s=fit$lambda,standardized=TRUE),coef(fit,standardized=TRUE))
})

test_that("standardization and transformations use training information only", {
  d<-lasso_example()
  f<-mars_lasso_univariate(d,y~scale(x)+poly(z,2),"id","v",selection="fixed",lambda=.1,heterogeneity="none")
  a<-predict(f,data.frame(x=1,z=.2))
  b<-predict(f,data.frame(x=c(1,1000),z=c(.2,1000)))
  expect_equal(a,unname(b[1]),ignore_attr=TRUE)
  args<-f$refit_args;train<-d[1:18,];test<-d[19:24,]
  first<-mars_lasso_fold(args,train,test,c(.1),1)
  test$y<-test$y+10
  second<-mars_lasso_fold(args,train,test,c(.1),1)
  expect_true(all(first$diagnostics$status=="ok"))
  expect_true(all(second$diagnostics$status=="ok"))
  # The held-out score changes; fitting, transforms and variance estimates remain training-only.
  expect_false(isTRUE(all.equal(first$scores$nll,second$scores$nll)))
})

lasso_correlation_example <- function() data.frame(id=letters[1:12],N=seq(60,170,10),
  b_a=seq(.1,.3,length.out=12),c_a=seq(.2,.4,length.out=12),c_b=seq(.3,.5,length.out=12),z=1:12)

test_that("multivariate correlations retain baselines, matched covariance and bounded predictions", {
  d<-lasso_correlation_example()
  f<-mars_lasso_multivariate(d,"id","cor",sample_size="N",variable_names=c("b_a","c_a","c_b"),
    multivariate_covs=~z,lambda_grid=c(1,.1),folds=3,seed=1)
  expect_true(all(f$penalty_factor[grepl("outcome_",names(f$penalty_factor))]==0))
  expect_true(all(f$cv$eligible))
  expect_true(all(abs(predict(f,data.frame(numID=1:3,z=100)))<=1))
  matrices<-predict(f,type="matrix",matrix_action="error")
  expect_length(matrices,12)
  expect_true(all(attr(matrices,"diagnostics")$valid_before))
  separate<-mars_lasso_multivariate(d,"id","cor",sample_size="N",variable_names=c("b_a","c_a","c_b"),
    multivariate_covs=~z,outcome_specific=TRUE,selection="fixed",lambda=.1,heterogeneity="none")
  expect_equal(sum(separate$penalty_factor>0),3)
  expect_equal(predict(separate,matrix_action="none"),separate$fitted_values)
  expect_false(anyDuplicated(names(f$data))>0)
})

test_that("high dimensional models, categorical contrasts and penalty factors are explicit", {
  d<-lasso_example()
  d$category<-factor(rep(c("a","b","c"),8))
  f<-mars_lasso_univariate(d,y~x+category,"id","v",selection="fixed",lambda=.5,
    heterogeneity="none",penalty_factor=c(x=0))
  expect_equal(f$penalty_factor["x"],c(x=0))
  expect_error(mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=.1,
    penalty_factor=c("(Intercept)"=1)),"unpenalized")
  expect_error(predict(f,data.frame(x=1,category="new")),"level")
  set.seed(12);wide<-data.frame(id=1:10,y=rnorm(10),v=.1,matrix(rnorm(150),10,15))
  fixed<-reformulate(paste0("X",1:15),response="y")
  h<-mars_lasso_univariate(wide,fixed,"id","v",selection="fixed",lambda=1,heterogeneity="none")
  expect_true(h$path_diagnostics$converged)
  expect_true(any(coef(h)[-1]==0))
  expect_true(any(grepl("rank deficient",h$notes)))
})

test_that("unavailable fits and unsupported arguments are not silently accepted", {
  d<-lasso_example()
  expect_error(mars_lasso_univariate(d,y~x,"id","v",lambda_grid=c(.1,.1)),"distinct")
  expect_error(mars_lasso_univariate(d,y~x,"id","v",folds=2),"at least three")
  expect_error(mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=-1),"nonnegative")
  expect_error(mars_lasso_univariate(d,y~x,"id","v",estimation_method="REML"),"Unsupported")
  expect_error(mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=.1,maxit=1),"convergence")
  d$category<-letters[1:24]
  expect_error(mars_lasso_univariate(d,y~category,"id","v",lambda_grid=c(1,.1),folds=3),"No lambda succeeded")
  expect_error(mars_lasso_univariate(d,y~.,"id","v"),"dot")
})

test_that("EM and missing-record removal use fold-specific preprocessing", {
  set.seed(6);d<-data.frame(id=1:30,x=rnorm(30),z=rnorm(30),v=.1);d$y<-.5*d$x+.2*d$z+rnorm(30,sd=.1)
  d$x[c(3,6,12)]<-NA
  f<-suppressWarnings(mars_lasso_univariate(d,y~x+z,"id","v",missing="em",lambda_grid=c(1,.1),folds=3,seed=1))
  expect_true(all(f$fold_diagnostics$status=="ok"))
  expect_equal(predict(f,data.frame(x=NA_real_,z=1)),unname(predict(f,data.frame(x=c(NA_real_,100),z=c(1,100)))[1]),ignore_attr=TRUE)
  g<-mars_lasso_univariate(d,y~x+z,"id","v",selection="fixed",lambda=.1,heterogeneity="none")
  expect_length(g$response,27)
})

test_that("correlated-covariance GLS LASSO matches an independent split-variable optimizer", {
  set.seed(10);d<-data.frame(id=rep(1:12,each=2),pair=rep(c("a","b"),12),N=100,
    nt=50,nc=50,control_id="c",z=rep(seq(-1,1,length.out=12),each=2))
  d$yi<-rep(c(.1,.4),12)+.3*d$z+rnorm(24,sd=.03)
  fit<-mars_lasso_multivariate(d,"id","smd",effectID="pair",sample_size="N",effectsize_name="yi",
    varcov_type="smd_shared_control",multivariate_covs=~z,selection="fixed",lambda=.2,heterogeneity="none")
  c<-fit$context;rows<-unlist(c$info$block_rows,use.names=FALSE)
  X<-c$X[rows,,drop=FALSE];y<-c$y[rows];W<-solve(mars_rf_dense_bdiag(c$info$Ss))
  objective<-function(par) {
    b<-c(par[1:2],par[3]-par[4]);r<-y-drop(X%*%b)
    drop(crossprod(r,W%*%r))/(2*c$groups)+.2*(par[3]+par[4])
  }
  reference<-optim(c(0,0,.1,0),objective,method="L-BFGS-B",lower=c(-Inf,-Inf,0,0),
    control=list(factr=1e5,maxit=1000))
  b<-c(reference$par[1:2],reference$par[3]-reference$par[4])
  expect_equal(unname(coef(fit,standardized=TRUE)),b,tolerance=1e-5)
  expect_lt(fit$path_diagnostics$mean_kkt,1e-5)
})

test_that("effect scale is canonical across input spelling", {
  d<-lasso_correlation_example()
  a<-mars_lasso_multivariate(d,"id","COR",sample_size="N",variable_names=c("b_a","c_a","c_b"),
    multivariate_covs=~z,selection="fixed",lambda=.1,heterogeneity="none")
  expect_identical(a$effectsize_type,"cor")
  expect_identical(a$prediction_scale,"fisher_z")
  expect_equal(predict(a,matrix_action="none"),a$fitted_values)
  expect_error(mars_lasso_univariate(lasso_example(),y~x,"id","v",outcome_specific=TRUE),"multivariate")
})

expect_lasso_interfaces_equal <- function(main,direct,newdata=NULL) {
  expect_s3_class(main,"mars_lasso")
  expect_false(inherits(main,"mars"))
  for(field in c("lambda","coefficients","tau","coefficient_path","variance_path",
                "cv","fold_assignments","fold_scores","fold_diagnostics",
                "path_diagnostics","penalty_factor","prediction_scale","fitted_values",
                "standardized_coefficients","objective","residuals","response")) {
    expect_identical(main[[field]],direct[[field]],info=field)
  }
  expect_identical(coef(main),coef(direct))
  left<-summary(main);right<-summary(direct);left$call<-right$call<-NULL
  expect_identical(left,right)
  expect_identical(predict(main,newdata=newdata,matrix_action="none"),
                   predict(direct,newdata=newdata,matrix_action="none"))
}

test_that("mars LASSO and dedicated univariate interfaces use identical fits and grouped CV", {
  d<-lasso_example()
  controls<-list(lambda_grid=c(1,.1),folds=3,selection="min",seed=2)
  main<-mars(d,studyID="id",formula=y~x+z,variance="v",lasso=TRUE,lasso_args=controls)
  direct<-do.call(mars_lasso_univariate,c(list(data=d,formula=y~x+z,studyID="id",variance="v"),controls))
  expect_lasso_interfaces_equal(main,direct,data.frame(x=c(-1,1),z=c(.2,.3)))
  alias<-controls;alias$K<-alias$folds;alias$folds<-NULL
  alias$all_lasso_metrics<-FALSE;alias$lambda_tolerance<-0
  expect_lasso_interfaces_equal(mars(d,studyID="id",formula=y~x+z,variance="v",lasso=TRUE,
    estimation_method="MLE",lasso_args=alias),direct)
  for(lambda in c(0,1)) {
    main<-mars(d,studyID="id",formula=y~x,variance="v",lasso=TRUE,
      lasso_args=list(selection="fixed",lambda=lambda,heterogeneity="none"),tol=1e-9)
    direct<-mars_lasso_univariate(d,y~x,"id","v",selection="fixed",lambda=lambda,
      heterogeneity="none",tol=1e-9)
    expect_lasso_interfaces_equal(main,direct)
    expect_equal(unname(coef(main)[1]),mean(d$y),tolerance=1e-7)
  }
})

test_that("mars LASSO and dedicated multilevel and multivariate interfaces align", {
  d<-lasso_example();d$id<-rep(letters[1:8],each=3);d$study<-seq_len(nrow(d))
  controls<-list(lambda_grid=c(1,.1),folds=3,seed=1)
  main<-mars(d,studyID="id",formula=y~x+(1|id/study),variance="v",structure="multilevel",
    lasso=TRUE,lasso_args=controls)
  direct<-do.call(mars_lasso_multilevel,c(list(data=d,formula=y~x+(1|id/study),studyID="id",variance="v"),controls))
  expect_lasso_interfaces_equal(main,direct,data.frame(x=c(-1,1)))
  d<-lasso_correlation_example()
  inputs<-list(data=d,studyID="id",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),multivariate_covs=~z)
  main<-do.call(mars,c(inputs,list(lasso=TRUE,lasso_args=controls)))
  direct<-do.call(mars_lasso,c(inputs,controls))
  expect_lasso_interfaces_equal(main,direct,data.frame(numID=1:3,z=5))
  explicit<-do.call(mars,c(inputs,list(structure="DIAG1",lasso=TRUE,lasso_args=controls)))
  expect_lasso_interfaces_equal(explicit,direct)
  expect_identical(predict(main,type="matrix",matrix_action="none"),
                   predict(direct,type="matrix",matrix_action="none"))
  set.seed(7)
  d<-data.frame(id=rep(1:8,each=2),pair=rep(c("a","b"),8),N=100,nt=50,nc=50,
    control_id="c",yi=rnorm(16),x=rep(seq(-1,1,length.out=8),each=2))
  inputs<-list(data=d,studyID="id",effectID="pair",sample_size="N",effectsize_type="smd",
    effectsize_name="yi",varcov_type="smd_shared_control",multivariate_covs=~x)
  controls<-list(selection="fixed",lambda=.1,outcome_specific=TRUE)
  expect_lasso_interfaces_equal(do.call(mars,c(inputs,list(lasso=TRUE,lasso_args=controls))),
    do.call(mars_lasso,c(inputs,controls)))
})

test_that("main LASSO routing shares defaults and rejects ambiguous or unsupported options", {
  d<-lasso_example()
  expect_identical(formals(mars)$lasso_args,quote(list()))
  main<-function(...) mars(d,studyID="id",formula=y~x,variance="v",lasso=TRUE,...)
  expect_error(main(estimation_method="REML"),"uses ML")
  expect_error(main(weights=diag(24)),"does not support")
  expect_error(main(scale_formula=~x),"does not support")
  expect_error(main(tau2=0),"does not support")
  expect_error(main(robustID="id"),"does not support")
  expect_error(main(robust_args=list(type="CR2")),"does not support")
  expect_error(main(intercept=TRUE),"does not support")
  expect_error(main(optim_method="BFGS"),"does not support")
  expect_error(main(seed=2),"lasso_args")
  expect_error(main(lasso_args=list(K=3,folds=3)),"one of K and folds")
  expect_error(main(lasso_args=list(all_lasso_metrics=TRUE)),"always retained")
  expect_error(main(lasso_args=list(lambda_tolerance=.01)),"unsupported")
  expect_error(main(lasso_args=list(lambda=.1,lambda=.2)),"uniquely named")
  expect_error(main(lasso_args=list(data=d)),"Unsupported lasso_args")
  expect_error(main(tol=1e-8,lasso_args=list(tol=1e-8)),"Supply tol once")
  expect_error(mars(d,studyID="id",lasso=NA),"TRUE or FALSE")
  expect_error(mars(lasso_correlation_example(),studyID="id",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),structure="UN",lasso=TRUE),"diagonal heterogeneity")
  local_mocked_bindings(mars_lasso=function(...) list(...))
  routed<-main()
  expect_false(any(c("lambda_grid","folds","selection","tol")%in%names(routed)))
  expect_identical(routed$structure,"univariate")
})
