rf_audit_cor <- function() data.frame(id=letters[1:12],N=seq(60,170,10),
  b_a=seq(.1,.3,length.out=12),c_a=seq(.2,.4,length.out=12),c_b=seq(.3,.5,length.out=12),z=1:12)
rf_audit_fit <- function(d, ...) mars_rf_multivariate(d,"id","pair",sample_size="N",effectsize_type="cor",
  variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~z,
  num_trees=3,minsplit=1000,seed=2,...)

test_that("correlation preparation preserves columns once and rejects response collisions", {
  d <- rf_audit_cor(); f <- rf_audit_fit(d)
  expect_false(anyDuplicated(names(f$data)) > 0)
  expect_equal(f$predictors$z, rep(d$z,each=3))
  d$ri <- 1:12
  expect_error(mars_rf_multivariate(d,"id","pair",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~ri,num_trees=1),"collide")
  expect_true(all(vapply(f$forest,function(t) "z" %in% t$predictors,logical(1))))
  expect_named(f$oob_by_effect,c("effect","n","evaluated","coverage","rmse","r2"))
})

test_that("formulas preserve parenthesized predictors, transformed responses and interactions", {
  d <- data.frame(id=rep(1:12,each=2),x=rep(c(0,1),12),z=rep(1:12,each=2),v=.1)
  d$y <- d$x*d$z
  f <- mars_rf_univariate(d,log(y+2)~x+(z),"id","v",num_trees=2,seed=1)
  expect_setequal(f$candidate_predictors,c("x","z"))
  expect_equal(f$response,log(d$y+2))
  expect_error(mars_rf_univariate(d,y~x+(1|id),"id","v",num_trees=1),"Random terms")
  expect_error(mars_rf_univariate(d,y~y,"id","v",num_trees=1),"Response")
  expect_error(mars_rf_multilevel(d,y~(1|id),"id","v",num_trees=1),"at least one predictor")
  g <- mars_rf_multilevel(d,y~x*z+(1|id),"id","v",num_trees=2,minsplit=1000,seed=1)
  expect_true(any(grepl("interaction",names(g$forest[[1]]$fit$tree$linear_model$coefficients))))
  expect_equal(predict(g,d,re_form="population"),d$y,tolerance=1e-6)
  expect_equal(predict(g,d[1,,drop=FALSE],re_form="population"),predict(g,d,re_form="population")[1])
})

test_that("missing removal and controls are explicit", {
  d <- data.frame(id=1:12,x=1:12,y=sin(1:12),v=.1);d$v[1]<-NA
  f <- mars_rf_univariate(d,y~x,"id","v",num_trees=2,seed=1)
  expect_length(f$response,11)
  expect_error(mars_rf_univariate(d,y~x,"id","v",missing="keep",num_trees=1),"strictly positive")
  expect_error(mars_rf_univariate(d,y~x,"id","v",num_trees=1,num.tree=2),"Unused")
  expect_error(mars_rf(d,formula=y~x,studyID="id",variance="v",varcov_type="univariate",structure="typo"),"arg")
  expect_error(mars_rf_univariate(d,y~x,"id","v",structure="multilevel"),"wrapper")
  d$v[1]<-.1;d$x<-as.character(rep(NA,12))
  expect_warning(g <- mars_rf_multilevel(d,y~x+(1|id),"id","v",missing="keep",num_trees=2,minsplit=100,seed=1),NA)
  expect_true(all(is.finite(g$fitted)))
})

test_that("Fisher-z covariance and bounded response predictions are matched", {
  d <- rf_audit_cor(); f <- rf_audit_fit(d)
  expect_identical(f$prediction_scale,"fisher_z")
  new <- data.frame(numID=1:3,z=100)
  expect_true(all(abs(predict(f,new)) <= 1))
  expect_equal(predict(f,new),tanh(predict(f,new,type="working")))
  expect_equal(predict(f,matrix_action="none"),f$fitted)
  root <- f$forest[[1]]; raw <- mars_rf_bootstrap_sample(root$sampled_units,f$resample_id,
    mars_rf_prepare_effectsize_data(d,"id","pair","N","cor",c("b_a","c_a","c_b"),NULL,"weighted",FALSE,"remove",~z)$covariance_info)
  J <- diag(1/(1-f$response[raw$index]^2))
  info <- mars_rf_fisher_covariance(raw$covariance_info,f$response[raw$index])
  expect_equal(mars_rf_node_covariance_matrix(seq_along(raw$index),info),
    J%*%mars_rf_node_covariance_matrix(seq_along(raw$index),raw$covariance_info)%*%J)
  mats <- predict(f,type="matrix",matrix_action="error")
  expect_length(mats,12)
  expect_true(all(attr(mats,"diagnostics")$valid_before))
  expect_error(predict(f,new,type="matrix"),"ID column")
})

test_that("invalid predicted matrices require an explicit repair", {
  f <- rf_audit_fit(rf_audit_cor()); nd <- f$data[1:3,]
  values <- c(.9,.9,-.9)
  expect_error(mars_rf_correlation_predictions(f,nd,values,"matrix","error"),"Invalid")
  expect_warning(mars_rf_correlation_predictions(f,nd,values,"matrix","warn"),"semidefinite")
  repaired <- mars_rf_correlation_predictions(f,nd,values,"matrix","repair")
  diag <- attr(repaired,"diagnostics")
  expect_true(diag$repaired);expect_gt(diag$max_abs_change,0)
  expect_gte(diag$min_eigenvalue_after,-1e-8)
})

test_that("distinct original groups govern leaves and unsupported tau summaries", {
  d <- data.frame(id=1,x=1:8,y=sin(1:8),v=.1)
  f <- mars_rf_multilevel(d,y~x+(1|id),"id","v",num_trees=2,minsplit=100,seed=1)
  expect_true(all(f$fit_diagnostics$estimator == "GLS_insufficient"))
  expect_true(all(is.na(f$random_tau)))
  expect_match(paste(capture.output(print(f)),collapse="\n"),"fallback: 2")
  x <- data.frame(x=1:8); y <- c(rep(0,4),rep(10,4))
  expect_null(mars_rf_best_split(x,y,rep(1,8),1,groups=rep(1:2,each=4),min_studies=2))
  ci <- mars_rf_covariance_info(data.frame(id=rep(1:2,each=4)),"id",rep(list(diag(.1,4)),2))
  b <- mars_rf_bootstrap_sample(c("1","1"),rep(1:2,each=4),ci)
  fit <- mars_rf_leaf_fit(x,y,1:8,b$covariance_info,"multivariate")
  expect_equal(fit$n_studies,1)
})

test_that("weighting choices use only in-bag data and preserve RNG", {
  d <- data.frame(id=1:12,x=1:12,y=c(0:10,100),v=seq(.1,1.2,.1))
  set.seed(41);before <- .Random.seed
  f <- mars_rf_univariate(d,y~x,"id","v",num_trees=1,minsplit=100,weighting="random",seed=2)
  expect_identical(.Random.seed,before)
  oob <- !d$id %in% f$forest[[1]]$sampled_units
  dd <- d;dd$y[oob] <- dd$y[oob]+1000
  g <- mars_rf_univariate(dd,y~x,"id","v",num_trees=1,minsplit=100,weighting="random",seed=2)
  expect_equal(f$forest[[1]]$weight_tau,g$forest[[1]]$weight_tau)
  expect_equal(f$fitted,g$fitted)
  expect_gte(f$forest[[1]]$weight_tau,0)
  u <- mars_rf_univariate(d,y~x,"id","v",num_trees=1,minsplit=100,weighting="uniform",seed=2)
  expect_equal(unname(u$fitted[1]),mean(d$y[match(u$forest[[1]]$sampled_units,d$id)]))
})

test_that("grouped validation and permutation evaluate held-out groups", {
  d <- data.frame(id=rep(1:18,each=2),x=rep(1:18,each=2),v=.1)
  d$y <- d$x+rep(c(-.1,.1),18)
  f <- mars_rf_multilevel(d,y~x+(1|id),"id","v",num_trees=3,minsplit=1000,seed=1)
  set.seed(12); before <- .Random.seed
  v <- mars_rf_validate(f,folds=3,seed=2,permutation_repeats=2)
  expect_identical(.Random.seed,before)
  expect_true(all(v$folds$status == "ok"))
  expect_equal(v$coverage,1)
  expect_equal(length(unique(v$predictions$group)),18)
  expect_true(all(vapply(split(v$predictions$fold,v$predictions$group),function(z) length(unique(z))==1,logical(1))))
  expect_gt(v$permutation_importance$importance,0)
  expect_equal(rf_importance(f,type="permutation",validation=v),v$permutation_importance)
  expect_equal(v$metrics["rmse"],c(rmse=sqrt(weighted.mean((v$predictions$actual-v$predictions$predicted)^2,v$predictions$weight))))
  expect_identical(f$selection,"node")
  ft <- mars_rf_multilevel(d,y~x+(1|id),"id","v",num_trees=2,minsplit=1000,selection="tree",seed=1)
  expect_identical(ft$selection,"tree")
})

test_that("EM prediction and validation freeze training moments", {
  set.seed(4);d <- data.frame(id=1:30,x=rnorm(30),z=rnorm(30),v=.1)
  d$y <- d$x+d$z;d$x[c(3,8,12)]<-NA
  expect_warning(f <- mars_rf_univariate(d,y~x+z,"id","v",missing="em",num_trees=2,seed=1),"single completion")
  a <- predict(f,data.frame(x=NA_real_,z=1))
  b <- predict(f,data.frame(x=c(NA_real_,1000),z=c(1,1000)))
  expect_equal(a,b[1])
  v <- suppressWarnings(mars_rf_validate(f,folds=3,seed=2))
  expect_equal(v$coverage,1)
  expect_true(all(v$folds$status == "ok"))
})

test_that("node selection can use different moderator subsets within one tree", {
  d <- expand.grid(x=1:4,z=1:4);d$id<-1:16;d$y<-d$x+3*d$z;d$v<-.1
  ci <- mars_rf_covariance_info(d,"id",rep(list(matrix(.1)),16))
  set.seed(1)
  f <- mars_rf_fit_tree(d[c("x","z")],d$y,rep(1,16),1:16,ci,"univariate",as.character(d$id),
    minsplit=2,minbucket=1,cp=0,maxdepth=3,selection="node",mtry=1)
  expect_setequal(names(f$variable_importance),c("x","z"))
  expect_true(all(f$variable_importance > 0))
})

test_that("sample-size moderators preserve original names", {
  d <- rf_audit_cor();names(d)[names(d)=="N"] <- "sample_n"
  f <- mars_rf_multivariate(d,"id","pair",sample_size="sample_n",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~sample_n,
    num_trees=2,minsplit=1000,seed=2)
  expect_equal(f$predictors$sample_n,rep(d$sample_n,each=3))
  expect_true(all(is.finite(predict(f,f$data,matrix_action="none"))))
})

test_that("grouped validation reports failures without substituting training predictions", {
  d <- data.frame(id=1:6,x=letters[1:6],y=1:6,v=.1)
  f <- mars_rf_univariate(d,y~x,"id","v",num_trees=2,seed=1)
  v <- mars_rf_validate(f,folds=3,seed=2)
  expect_true(all(v$folds$status=="failed"))
  expect_equal(v$coverage,0)
  expect_true(all(is.na(v$metrics)))
  expect_equal(nrow(v$predictions),0)
})

test_that("multivariate formulas cannot include all generated fields", {
  d <- rf_audit_cor()
  expect_error(mars_rf_multivariate(d,"id",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~.,num_trees=1),"dot formulas")
  expect_error(mars_rf_multivariate(d,"id",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~b_a,num_trees=1),"response columns")
  f <- mars_rf_multivariate(d,"id",sample_size="N",effectsize_type="cor",
    variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",num_trees=2,minsplit=1000,seed=1)
  expect_identical(f$forest[[1]]$predictors,"effect_id")
})
