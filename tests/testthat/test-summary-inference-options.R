summary_inference_fit <- function(method="REML", robust=FALSE, tau2=NULL) {
  d <- data.frame(study=seq_len(24), x=seq(-1,1,length.out=24),
                  cluster=rep(1:12,each=2), vi=seq(.02,.08,length.out=24))
  d$y <- .4+.25*d$x+rep(c(-.5,.2,.7,-.3),6)
  mars(d,formula=y~x,studyID="study",variance="vi",varcov_type="univariate",
       structure="univariate",estimation_method=method,
       robustID=if(robust) "cluster" else NULL,tau2=tau2)
}

test_that("summary inference is temporary and defaults remain unchanged", {
  f <- summary_inference_fit(robust=TRUE); before <- serialize(f,NULL)
  old <- summary(f)
  expect_null(old$inference_details)
  expect_equal(old$beta$SE,sqrt(diag(f$varcov_beta)))
  expect_equal(old$beta_robust$df,f$robust$df)
  z <- summary(f,inference="model",test="z",level=.9)
  expect_equal(z$beta$estimate,as.numeric(coef(f)))
  expect_true(all(is.infinite(z$beta$df)))
  expect_equal(z$beta$lower,z$beta$estimate-qnorm(.95)*z$beta$SE)
  expect_null(z$beta_robust)
  expect_identical(serialize(f,NULL),before)
  expect_output(print(z),"Summary inference: model")
  expect_error(summary(f,tesst="t"),"Unsupported")
  expect_error(summary(f,inference="invalid"),"arg")
})

test_that("HKSJ and modified HKSJ reproduce independent GLS calculations", {
  for(method in c("MLE","REML")) {
    f <- summary_inference_fit(method)
    X <- f$design_matrix; W <- f$weight_matrix; C <- solve(crossprod(X,W%*%X))
    rdf <- nrow(X)-ncol(X)
    scale <- as.numeric(crossprod(f$residuals,W%*%f$residuals))/rdf
    h <- summary(f,inference="model",test="hksj")
    expect_equal(h$beta$SE,sqrt(diag(C)*scale),ignore_attr=TRUE)
    expect_equal(h$beta$df,rep(rdf,ncol(X)))
    expect_equal(h$beta$p_value,2*pt(abs(coef(f)/sqrt(diag(C)*scale)),rdf,lower.tail=FALSE),ignore_attr=TRUE)
    expect_equal(h$inference_details$adjustment,scale)
    mod <- summary(f,test="hksj",hksj_adjust="modified")
    expect_equal(mod$beta$SE,sqrt(diag(C)*max(1,scale)),ignore_attr=TRUE)
    expect_equal(confint(f,test="hksj"),as.matrix(h$beta[,c("lower","upper")]),ignore_attr=TRUE)
    tt <- summary(f,test="t")
    expect_equal(tt$beta$SE,sqrt(diag(C)),ignore_attr=TRUE)
    expect_equal(tt$beta$df,rep(rdf,ncol(X)))
  }
  # A boundary estimate can give HKSJ scale < 1; modification must prevent shrinkage.
  d <- data.frame(study=1:8,y=seq(-.01,.01,length.out=8),vi=.2)
  f <- suppressWarnings(mars(d,formula=y~1,studyID="study",variance="vi",varcov_type="univariate",structure="univariate"))
  expect_lt(summary(f,test="hksj")$inference_details$adjustment,1)
  expect_equal(summary(f,test="hksj",hksj_adjust="modified")$beta$SE,summary(f)$beta$SE)
})

test_that("univariate model Satterthwaite matches analytic expected information", {
  for(method in c("MLE","REML")) {
    f <- summary_inference_fit(method)
    X <- f$design_matrix; W <- as.matrix(f$weight_matrix); C <- solve(crossprod(X,W%*%X))
    P <- if(method=="REML") W-W%*%X%*%C%*%t(X)%*%W else W
    info <- .5*sum(P*t(P))
    B <- W%*%X%*%C
    g <- colSums(B^2)
    expected <- 2*diag(C)^2*info/g^2
    s <- summary(f,inference="model",test="Satterthwaite")
    expect_equal(s$beta$df,expected,tolerance=1e-6,ignore_attr=TRUE)
    expect_equal(s$beta$SE,sqrt(diag(C)),ignore_attr=TRUE)
    expect_equal(confint(f,test="Satterthwaite"),as.matrix(s$beta[,c("lower","upper")]),ignore_attr=TRUE)
  }
  d <- data.frame(study=1:20,y=rep(c(-.8,-.3,.4,.9),5),vi=.02)
  f <- mars(d,formula=y~1,studyID="study",variance="vi",varcov_type="univariate",structure="univariate")
  expect_equal(summary(f,test="Satterthwaite")$beta$df,19,tolerance=1e-6)
})

test_that("multivariate model Satterthwaite respects outcome covariance", {
  k <- 24
  d <- data.frame(study=rep(seq_len(k),each=2),outcome=factor(rep(c("a","b"),k)),
     y=as.vector(rbind(rep(c(-.7,-.2,.3,.8),6),rep(c(.3,-.8,.6,-.1),6))),vi=.02)
  # The balanced REML solution is analytic. Use optim's standard factr to
  # avoid line-search failures from requiring improvement below roundoff.
  f <- structure(estimation(data=d,effect_name="y",studyID="study",effectID="outcome",
    variance="vi",varcov_type="multilevel",structure="UN",estimation_method="REML",
    control=list(factr=1e7)),class="mars")
  expect_equal(f$optim_values$convergence,0)
  expected_tau <- cov(matrix(d$y,ncol=2,byrow=TRUE))-diag(.02,2)
  expect_equal(f$est_values$Tau,expected_tau,tolerance=1e-6)
  s <- summary(f,test="Satterthwaite")
  expect_equal(s$beta$df,rep(k-1,2),tolerance=2e-5)
  expect_equal(s$beta$SE,summary(f)$beta$SE)
  expect_error(summary(f,test="hksj"),"independent univariate")
  r <- summary(f,inference="robust",cluster="study",test="Satterthwaite")
  expect_true(all(r$beta$df>0 & is.finite(r$beta$df)))
})

test_that("multilevel Satterthwaite recovers balanced between-study df", {
  k <- 16
  d <- data.frame(study=rep(seq_len(k),each=3),id=seq_len(3*k),vi=.02)
  d$y <- rep(rep(c(-.7,-.2,.3,.8),4),each=3)+rep(c(-.3,0,.3),k)
  f <- mars(d,formula=y~1+(1|study)+(1|id),studyID="study",variance="vi",
            varcov_type="multilevel",structure="multilevel")
  s <- summary(f,test="Satterthwaite")
  expect_equal(s$beta$df,k-1,tolerance=1e-5)
  r <- summary(f,inference="robust",cluster="study",test="Satterthwaite")
  expect_equal(r$beta$df,k-1,tolerance=1e-5)
  expect_error(summary(f,test="hksj"),"independent univariate")
  expect_error(summary(f,inference="robust",cluster="id"),"split dependent")
})

test_that("robust overrides match retained inference and preserve clusters", {
  f <- summary_inference_fit(robust=TRUE)
  r <- summary(f,inference="robust",test="Satterthwaite",robust_type="CR2")
  expect_equal(r$beta$SE,sqrt(diag(f$robust$vcov)),ignore_attr=TRUE)
  expect_equal(r$beta$df,f$robust$df)
  expect_equal(confint(f,inference="robust",test="Satterthwaite"),confint(f,type="robust"))
  t <- summary(f,inference="robust",test="t",robust_type="CR1")
  expect_equal(t$beta$df,rep(11,nrow(t$beta)))
  expect_equal(t$beta$SE,sqrt(diag(f$robust$vb_1)),ignore_attr=TRUE)
  expect_error(summary(summary_inference_fit(),inference="robust"),"clustering")
  expect_error(summary(f,inference="robust",test="hksj"),"cannot be combined")
  expect_error(summary(f,inference="robust",vcov_method="gls"),"cannot be combined")
  f$data$two_clusters <- rep(1:2,each=12)
  expect_error(summary(f,inference="robust",cluster="two_clusters",test="naive-tp"),"non-positive degrees")
})

test_that("unsupported combinations fail rather than silently change methods", {
  f <- summary_inference_fit(tau2=.1)
  expect_error(summary(f,test="hksj"),"estimated heterogeneity")
  expect_error(summary(f,test="Satterthwaite"),"estimated heterogeneity")
  f <- summary_inference_fit("MLE")
  expect_error(summary(f,test="hksj",vcov_method="observed"),"GLS")
  expect_error(summary(f,test="Satterthwaite",vcov_method="observed"),"GLS")
  expect_error(summary(f,test="z",hksj_adjust="modified"),"requires")
  expect_error(summary(f,level=1),"between")
  expect_error(confint(f,test="hksj",method="profile"),"Profile")
  f$optim_values$convergence <- 1
  expect_error(summary(f,test="Satterthwaite"),"did not converge")
  expect_error(summary(f,test="hksj"),"did not converge")
  f$optim_values$convergence <- 0; f$est_values$Tau[] <- 0
  expect_error(summary(f,test="Satterthwaite"),"boundary|positive-definite")
  f$scale_formula <- ~1
  expect_error(summary(f,test="Satterthwaite"),"location-scale")
})

summary_network_fit <- function() {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    y=c(.1,.8,.4,.9,.2,-.3,-.4,.6,1.1),v=.01)
  network_meta(d,"s","a","b","y","v",heterogeneity="common",diagnostics=FALSE)
}

test_that("network summaries compute contrast-specific df without altering fits", {
  f <- summary_network_fit(); before <- serialize(f,NULL)
  s <- summary(f,inference="model",test="Satterthwaite",level=.9)
  expect_equal(s$effects$total_df,rep(7,3),tolerance=1e-6)
  expect_equal(s$effects$total_se,f$effects$total_se)
  expect_equal(s$effects$total_ci_lower,s$effects$total-qt(.95,7)*s$effects$total_se,tolerance=1e-6)
  expect_identical(serialize(f,NULL),before)
  r <- summary(f,inference="robust",test="Satterthwaite",robust_type="CR2")
  expect_true(all(r$effects$total_df>0 & is.finite(r$effects$total_df)))
  expect_equal(r$effects$total_p_adjusted,p.adjust(r$effects$total_p_value,method=f$adjustment$method))
  expect_output(print(r),"Summary inference")
  expect_error(summary(f,test="hksj"),"unsupported")
  expect_error(summary(f,test="t"),"unsupported")
  expect_error(summary(f,tesst="z"),"Unsupported")
})

test_that("network confidence intervals use matching selected inference", {
  f <- summary_network_fit()
  s <- summary(f,inference="robust",robust_type="CR2",test="Satterthwaite")
  ci <- confint(f,inference="robust",robust_type="CR2",test="Satterthwaite")
  expect_equal(unname(ci),as.matrix(s$summary_inference$coefficients[,c("lower","upper")]),ignore_attr=TRUE)
  expect_equal(confint(s),ci)
  pair_ci <- confint(f,type="contrasts",test="Satterthwaite")
  t <- summary(f,inference="model",test="Satterthwaite")
  expect_equal(pair_ci$lower,t$effects$total_ci_lower)
  expect_equal(pair_ci$df,t$effects$total_df)
  expect_equal(vcov(s),s$summary_inference$vcov,ignore_attr=TRUE)
})

test_that("repeated-effects summaries preserve covariance and study allocation", {
  d <- data.frame(study=rep(1:16,each=2),outcome=rep(c("a","b"),16),vi=.02)
  d$y <- rep(rep(c(-.7,-.2,.3,.8),4),each=2)+rep(c(-.2,.2),16)
  f <- mars_repeated(d,"study","y","vi",outcome_id="outcome",heterogeneity="common",
     outcome_correlation="exchangeable",rho_outcome=.3)
  before <- serialize(f,NULL)
  s <- summary(f,test="Satterthwaite")
  expect_true(all(is.finite(s$coefficients$df) & s$coefficients$df>0))
  expect_equal(s$coefficients$std_error,f$coefficients$std_error)
  r <- summary(f,inference="robust",test="Satterthwaite")
  expect_equal(r$coefficients$df,15,tolerance=1e-6)
  expect_identical(serialize(f,NULL),before)
  expect_error(summary(f,test="hksj"),"unsupported")
  expect_error(summary(f,inference="robust",cluster="outcome"),"split dependent")
})

test_that("specialized model summaries reject unsupported analytic overrides", {
  expect_error(summary(structure(list(),class="mars_rf"),test="hksj"),"not supported")
  expect_error(summary(structure(list(),class="mars_lasso"),test="hksj"),"Unsupported")
  expect_error(summary(structure(list(),class="pub_bias"),test="Satterthwaite"),"not supported")
  expect_error(summary(structure(list(),class="path"),test="Satterthwaite"),"not supported")
  expect_error(summary(structure(list(),class="efa_mars"),test="hksj"),"not supported")
  expect_error(summary(structure(list(),class="mars_boot"),test="hksj"),"not supported")
  expect_error(summary(structure(list(),class="nma_boot"),test="hksj"),"not supported")
})

test_that("wrapper summaries propagate requested inference and errors", {
  f <- summary_inference_fit()
  hs <- structure(list(models=list(a=f),inference="Conditional on CV benchmarks"),class="hsmd")
  h <- summary(hs,test="hksj")
  expect_equal(h$a$beta$df,rep(22,2))
  expect_equal(attr(h,"inference_note"),hs$inference)
  m <- structure(list(stage1=f,stage2=f),class="masmr")
  out <- summary(m,test="hksj")
  expect_equal(out$stage2$beta,summary(f,test="hksj")$beta)
  expect_match(out$inference_note,"retain fitted")
  expect_error(summary(m,test="invalid"),"test must")
})

test_that("unstructured network covariance gives balanced contrast Satterthwaite df", {
  k <- 20
  d <- data.frame(s=rep(seq_len(k),each=2),a="A",b=rep(c("B","C"),k),
    y=as.vector(rbind(rep(c(-.7,-.2,.3,.8),5),rep(c(.3,-.8,.6,-.1),5))),v=.02)
  S <- as.matrix(Matrix::bdiag(replicate(k,matrix(c(.02,.005,.005,.02),2),simplify=FALSE)))
  d$id <- paste0("obs",seq_len(nrow(d))); dimnames(S) <- list(d$id,d$id)
  f <- network_meta_coherent(d,"s","a","b","y","v",heterogeneity="unstructured",
    sampling_covariance=S,observation_id="id",diagnostics=FALSE,control=list(maxit=5000))
  s <- summary(f,inference="model",test="Satterthwaite")
  expect_equal(s$fit_coefficients$df,rep(k-1,2),tolerance=1e-6)
  expect_equal(s$effects$total_df,rep(k-1,3),tolerance=1e-6)
  expect_output(print(s),"total_df")
  expect_equal(summary(f,inference="robust",test="t")$fit_coefficients$df,rep(k-1,2))
})
