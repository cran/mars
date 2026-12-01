rf_test_data <- function() {
  data.frame(id=rep(letters[1:6],each=2), child=rep(1:2,6),
             y=c(0,1,2,4,8,11,2,6,-1,2,4,8), x=rep(1:2,6),
             v=rep(c(.2,.8),6))
}

rf_test_ci <- function(d) {
  mars_rf_covariance_info(d,"id",lapply(split(d$v,d$id), function(v) diag(v,length(v))))
}

test_that("covariance, GLS and weights follow observation order", {
  d <- data.frame(id=c("b","a","c"),y=c(9,1,4),x=1:3,v=c(9,1,4))
  p <- mars_rf_prepare_formula_data(d,y~x,"id","v","univariate","univariate","remove")
  expect_equal(p$case_weights,(1/d$v)/mean(1/d$v))
  ci <- list(block_rows=list(a=1:2,b=3:4),Ss=list(a=diag(c(1,2)),b=diag(c(10,20))))
  idx <- c(3,4,1,2)
  expect_equal(diag(mars_rf_node_covariance_matrix(idx,ci)),c(10,20,1,2))
  x <- data.frame(x=0:3); y <- c(5,-1,2,10)
  a <- mars_rf_leaf_fit(x,y,1:4,ci,"gls")
  b <- mars_rf_leaf_fit(x[idx,,drop=FALSE],y[idx],idx,ci,"gls")
  X <- model.matrix(~x,x); W <- diag(1/c(1,2,10,20))
  beta <- drop(solve(crossprod(X,W%*%X),crossprod(X,W%*%y)))
  expect_equal(a$linear_model$coefficients,beta,tolerance=1e-8)
  expect_equal(a$linear_model$coefficients,b$linear_model$coefficients,tolerance=1e-8)
  expect_equal(drop(mars_rf_build_node_model_matrix(a$linear_model,x)%*%a$linear_model$coefficients),unname(drop(X%*%beta)))
})

test_that("bootstrap duplicates have independent covariance and retain multiplicity", {
  d <- data.frame(id=c("a","b"),y=c(0,10),x=1,v=c(1,2))
  ci <- rf_test_ci(d)
  b <- mars_rf_bootstrap_sample(c("a","a","b"),d$id,ci)
  expect_equal(b$index,c(1L,1L,2L))
  expect_equal(mars_rf_node_covariance_matrix(1:3,b$covariance_info),diag(c(1,1,2)))
  d <- data.frame(id=paste0("s",1:10),y=(1:10)^2,x=1,v=1)
  f <- mars_rf_univariate(d,y~x,"id","v",num_trees=1,minsplit=100,seed=2)
  sampled <- f$forest[[1]]$sampled_units
  expect_equal(f$forest[[1]]$fit$tree$n,10)
  expect_equal(sum(f$forest[[1]]$inbag_counts),10)
  expect_equal(unname(f$fitted[1]),mean(d$y[match(sampled,d$id)]))
})

test_that("forest predictions are scalar per row and transformations are frozen", {
  d <- data.frame(id=1:20,y=c(rep(0,10),rep(10,10)),x=1:20,v=1)
  set.seed(101); before <- .Random.seed
  f <- mars_rf_univariate(d,y~scale(x),"id","v",num_trees=7,minsplit=4,minbucket=2,seed=1)
  expect_identical(.Random.seed,before)
  a <- predict(f,data.frame(x=10))
  b <- predict(f,data.frame(x=c(10,1000)))
  expect_length(a,1)
  expect_equal(a,b[1])
  expect_equal(predict(f,d[1:3,]),predict(f,d[1:3,"x",drop=FALSE]))
  expect_length(predict(f,data.frame(x=numeric())),0)
  expect_equal(as.numeric(mars_rf_align_newdata(f,data.frame(x=10))[1,1]),as.numeric(scale(d$x)[10]))
  p <- c(20:1)
  g <- mars_rf_univariate(d[p,],y~scale(x),"id","v",num_trees=7,minsplit=4,minbucket=2,seed=1)
  expect_equal(predict(f,data.frame(x=1:20)),predict(g,data.frame(x=1:20)),tolerance=1e-8)
})

test_that("one additive split objective is invariant to predictor units", {
  d <- data.frame(id=1:8,y=c(0,0,0,1,5,5,6,6),x=1:8,v=1)
  ci <- rf_test_ci(d)
  build <- function(x) mars_rf_fit_tree(data.frame(x=x),d$y,rep(1,8),1:8,ci,
    "multivariate",as.character(d$id),minsplit=4,minbucket=2,cp=.001,maxdepth=1)
  a <- build(d$x); b <- build(.01*d$x)
  expect_equal(a$tree$is_leaf,b$tree$is_leaf)
  expect_equal(a$variable_importance,b$variable_importance)
  expect_equal(mars_rf_predict_tree(a,data.frame(x=d$x)),mars_rf_predict_tree(b,data.frame(x=.01*d$x)),tolerance=1e-6)
  expect_equal(a$tree$risk,mars_rf_weighted_loss(d$y,rep(1,8)))
  expect_equal(unname(a$variable_importance),a$tree$risk-a$tree$left$risk-a$tree$right$risk)
})

test_that("multilevel ML matches independent profiling", {
  d <- rf_test_data(); ci <- rf_test_ci(d)
  ctx <- mars_rf_group_context(d,"id")
  fit <- mars_rf_leaf_fit(data.frame(x=d$x),d$y,seq_len(nrow(d)),ci,"multilevel",ctx,"id")
  expect_equal(fit$estimator,"ML")
  X <- model.matrix(~x,d); S <- diag(d$v); Z <- model.matrix(~0+factor(id),d)
  objective <- function(tau) {
    V <- S+tau*tcrossprod(Z); W<-solve(V)
    beta<-solve(crossprod(X,W%*%X),crossprod(X,W%*%d$y))
    r<-d$y-X%*%beta
    as.numeric(determinant(V,logarithm=TRUE)$modulus)+drop(t(r)%*%W%*%r)
  }
  ref <- optimize(objective,c(0,100),tol=1e-9)
  expect_equal(unname(fit$tau),ref$minimum,tolerance=2e-4)
  expect_equal(fit$objective,ref$objective,tolerance=1e-6)
  V<-S+unname(fit$tau)*tcrossprod(Z)
  beta<-solve(crossprod(X,solve(V,X)),crossprod(X,solve(V,d$y)))
  expect_equal(unname(fit$linear_model$coefficients),drop(unname(beta)),tolerance=1e-6)
  u<-drop(unname(fit$tau)*crossprod(Z,solve(V,d$y-X%*%beta)))
  expect_equal(unname(as.vector(fit$random_effects$id)),unname(u),tolerance=1e-6)
})

test_that("multivariate ML estimates outcome-specific variances and preserves coefficient names", {
  d <- rf_test_data(); ci <- rf_test_ci(d)
  x<-data.frame(effect_id=factor(d$child))
  fit<-mars_rf_leaf_fit(x,d$y,seq_len(nrow(d)),ci,"multivariate")
  expect_equal(fit$estimator,"ML")
  expect_named(fit$linear_model$coefficients,c("(Intercept)","effect_id2"))
  expect_true(all(is.finite(mars_rf_build_node_model_matrix(fit$linear_model,x)%*%fit$linear_model$coefficients)))
  for(j in 1:2) {
    rows<-d$child==j
    ref<-optimize(function(tau) {
      v<-d$v[rows]+tau;mu<-weighted.mean(d$y[rows],1/v)
      sum(log(v)+(d$y[rows]-mu)^2/v)
    },c(0,100),tol=1e-9)
    expect_equal(unname(fit$tau[j]),ref$minimum,tolerance=3e-4)
  }
  failed <- mars_rf_leaf_fit(x,d$y,seq_len(nrow(d)),ci,"multivariate",maxit=0)
  expect_equal(failed$estimator,"GLS_fallback")
  expect_match(failed$diagnostic,"converge")
})

test_that("nested labels and duplicate bootstrap groups remain distinct", {
  d<-rf_test_data(); context<-mars_rf_group_context(d,c("id","child"))
  expect_equal(length(unique(context$child)),nrow(d))
  b<-mars_rf_bootstrap_sample(c("a","a","b"),d$id,rf_test_ci(d),context)
  expect_equal(length(unique(b$row_context$.rf_replica)),3)
  # Giving child IDs unique global names leaves the nested covariance model unchanged.
  f<-mars_rf_multilevel(d,y~x+(1|id/child),"id","v",num_trees=2,minsplit=100,seed=2)
  dd<-d;dd$child<-paste(dd$id,dd$child)
  g<-mars_rf_multilevel(dd,y~x+(1|id/child),"id","v",num_trees=2,minsplit=100,seed=2)
  expect_equal(f$fitted,g$fitted,tolerance=1e-6)
  nd<-data.frame(x=c(1,2),id="new",child=c(1,2))
  expect_equal(predict(f,nd),predict(f,nd[,"x",drop=FALSE]))
  expect_error(mars_rf_multilevel(d,y~x+(1+x|id),"id","v",num_trees=1),"random slopes")
})

test_that("OOB outcomes do not enter tree variance estimation", {
  d<-rf_test_data()
  f<-mars_rf_multilevel(d,y~x+(1|id/child),"id","v",num_trees=1,minsplit=100,seed=2)
  inbag<-f$forest[[1]]$sampled_units
  oob<-!d$id %in% inbag
  expect_true(any(oob))
  dd<-d;dd$y[oob]<-dd$y[oob]+100
  g<-mars_rf_multilevel(dd,y~x+(1|id/child),"id","v",num_trees=1,minsplit=100,seed=2)
  expect_equal(f$forest[[1]]$random_tau,g$forest[[1]]$random_tau)
  expect_equal(f$fitted,g$fitted)
  expect_equal(f$oob_predictions,g$oob_predictions)
  expect_true(all(f$oob_counts[!oob]==0))
})

test_that("missing predictors are routed consistently without disappearing", {
  d<-data.frame(id=1:5,y=c(0,0,1,1,100),x=c(0,0,1,1,NA),v=1)
  t<-mars_rf_fit_tree(d["x"],d$y,rep(1,5),1:5,rf_test_ci(d),"univariate",as.character(d$id),
                       minsplit=2,minbucket=1,cp=0,maxdepth=1)
  expect_equal(t$tree$left$n+t$tree$right$n,t$tree$n)
  pred<-mars_rf_predict_tree(t,d["x"])
  expect_true(all(is.finite(pred)))
  expect_equal(sum((d$y-pred)^2),t$tree$subtree_risk)
  expect_lt(unname(t$variable_importance),7921.2)
  f<-mars_rf_univariate(d,y~x,"id","v",missing="keep",num_trees=3,minsplit=2,minbucket=1,seed=3)
  expect_true(is.finite(predict(f,data.frame(x=NA_real_))))
})

test_that("invalid covariance, variances, IDs and controls are rejected", {
  d<-rf_test_data()
  for(value in c(0,-1,Inf)) {
    dd<-d;dd$v[1]<-value
    expect_error(mars_rf_univariate(dd,y~x,"id","v",num_trees=1),"strictly positive")
  }
  expect_error(mars_rf_validate_covariance(matrix(c(1,2,2,1),2)),"positive definite")
  expect_error(mars_rf_univariate(d,y~x,"id","v",num_trees=0),"num_trees")
  expect_error(mars_rf_univariate(d,y~x,"id","v",mtry=2,num_trees=1),"mtry")
  expect_error(mars_rf_univariate(d,y~x,"id","v",sample_fraction=0,num_trees=1),"sample_fraction")
})

test_that("correlation covariance pooling is repeated within the bootstrap sample", {
  d<-data.frame(id=letters[1:6],N=seq(50,100,10),b_a=seq(.1,.3,length.out=6),
                c_a=seq(.2,.4,length.out=6),c_b=seq(.3,.5,length.out=6),z=1:6)
  fit <- function(dat) mars_rf_multivariate(dat,"id","pair",sample_size="N",effectsize_type="cor",
       variable_names=c("b_a","c_a","c_b"),varcov_type="weighted",multivariate_covs=~z,
       num_trees=1,minsplit=1000,seed=2)
  f<-fit(d); sampled<-f$forest[[1]]$sampled_units
  dd<-d; oob<-!dd$id %in% sampled
  expect_true(any(oob))
  dd[oob,c("b_a","c_a","c_b")]<-dd[oob,c("b_a","c_a","c_b")]+.1
  g<-fit(dd)
  expect_equal(f$oob_predictions,g$oob_predictions,tolerance=1e-8)
  expect_equal(f$fitted,g$fitted,tolerance=1e-8)
  h<-fit(d[6:1,])
  expect_equal(predict(f,f$data),predict(h,f$data),tolerance=1e-6)
})

test_that("SMD shared-control covariance follows interleaved study rows", {
  d<-data.frame(id=rep(letters[1:4],each=2),pair=rep(1:2,4),N=100,
               yi=c(.1,.2,.2,.4,.3,.6,.5,.8),nt=50,nc=50,control_id="c",z=rep(1:4,each=2))
  fit <- function(dat) mars_rf_multivariate(dat,"id","pair",sample_size="N",effectsize_type="smd",
    effectsize_name="yi",varcov_type="smd_shared_control",multivariate_covs=~z,
    num_trees=2,minsplit=100,seed=1)
  f<-fit(d);g<-fit(d[c(1,3,5,7,2,4,6,8),])
  expect_equal(predict(f,d),predict(g,d),tolerance=1e-6)
})

test_that("EM-completed predictor forests do not advertise held-out OOB performance", {
  d<-data.frame(id=1:12,y=sin(1:12),x=1:12,z=c(2,4,3,8,5,9,7,10,12,11,15,13),v=.1)
  d$x[3]<-NA
  expect_warning(f<-mars_rf_univariate(d,y~x+z,"id","v",missing="em",num_trees=2,seed=1),
                 "deterministic single completion")
  expect_true(all(is.na(f$oob_predictions)))
  expect_match(f$oob_note,"unavailable")
  expect_true(all(is.finite(f$fitted)))
})
