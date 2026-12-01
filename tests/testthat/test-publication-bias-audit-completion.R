test_that("parent scale covariance and GLS agree for MLE, REML, and shuffled data", {
  dat <- bcg
  dat$year <- as.numeric(scale(dat$year))
  for(method in c("MLE","REML")) {
    for(ix in list(seq_len(nrow(bcg)),rev(seq_len(nrow(bcg))))) {
      f<-mars(dat[ix,],formula=yi~1,scale_formula=~year,studyID="trial",variance="vi",
              varcov_type="univariate",structure="univariate",estimation_method=method)
      v<-f$data$vi+as.numeric(f$est_values$Tau)
      expect_equal(diag(solve(f$invPsi)),v,tolerance=1e-10)
      expect_equal(as.numeric(f$beta_r),sum(f$data$yi/v)/sum(1/v),tolerance=1e-8)
      expect_equal(as.numeric(f$varcov_beta),1/sum(1/v),tolerance=1e-8)
      expect_equal(as.numeric(f$est_values$Tau),
                   exp(as.numeric(model.matrix(~year,f$data)%*%f$est_values$gamma)),tolerance=1e-8)
    }
  }
})

test_that("log kernels preserve extreme shapes and finite block likelihoods", {
  p<-c(.01,.5)
  expect_equal(pb_log_selection_weight(p,"beta_selection",30,30),
               29*log(p)+29*log1p(-p))
  expect_gt(diff(pb_log_selection_weight(p,"beta_selection",30,30)),90)
  A<-pb_selection_normalizer_block(rep(10,80),diag(.01,80),rep(.1,80),.1,1,
     "right",1e-5,"beta_selection",10,121,8,log_scale=TRUE)
  expect_equal(A,80*(-.9*log(1e-5)),tolerance=1e-10)
  b<-list(y=rep(10,80),X=matrix(1,80,1),full_cov=diag(.01,80),se_sampling=rep(.1,80))
  ll<-pb_loglik_components(c(10,log(.1),0),list(b),1,"right",1e-5,"beta_selection",10,121,8,FALSE)
  expect_equal(as.numeric(ll),sum(dnorm(b$y,10,.1,log=TRUE)),tolerance=1e-9)
  # Kernel normalizing constant cancels: beta density integral has a closed form.
  logA<-pb_beta_normalizer_scalar(0,1,1,1000,1000,"left",1e-5,log_scale=TRUE)
  expect_equal(logA,lbeta(1000,1000),tolerance=1e-8)
})

test_that("bivariate beta normalization matches an analytic correlated-normal identity", {
  rho<-.5;V<-matrix(c(1,rho,rho,1),2)
  ref<-.25+asin(rho/2)/(2*pi)
  for(tail in c("left","right")) {
    f<-function(mu) pb_bivariate_log_normalizer(mu,V,c(1,1),2,1,tail,1e-8,"beta_selection",10)
    expect_equal(exp(f(c(0,0))),ref,tolerance=1e-7)
    h<-1e-4
    derivative<-(exp(f(c(h,0)))-exp(f(c(-h,0))))/(2*h)
    expect_equal(derivative,if(tail=="left")1/(4*sqrt(pi)) else -1/(4*sqrt(pi)),tolerance=1e-6)
  }
  mu<-c(.1,-.2);se<-c(.8,1.1)
  a<-pb_bivariate_log_normalizer(mu,V,se,.8,1.2,"right",.02,"beta_selection",10)
  b<-pb_bivariate_log_normalizer(rev(mu),V[2:1,2:1],rev(se),.8,1.2,"right",.02,"beta_selection",10)
  expect_identical(a,b)
})

test_that("curvature and sandwich covariance use their mathematical definitions", {
  expect_false(invert_hessian_robust(matrix(c(1,2,2,1),2))$ok)
  expect_false(invert_hessian_robust(matrix(1,2,2))$ok)
  H<-diag(c(4,1));scores<-rbind(c(10,0),c(0,sqrt(.1)),c(0,0))
  z<-pb_inference_covariance(H,scores,"sandwich")
  expect_equal(z$vcov,solve(H)%*%crossprod(scores)%*%solve(H))
  expect_equal(z$vcov[1,1],6.25)
  expect_false(pb_inference_covariance(H,scores,"model",1)$ok)
})

test_that("Egger retains moderators and matches equivalent weighted regression", {
  y<-c(.05,.12,.08,.18,.5,.22,.8,.28,.9,.3);v<-seq(.01,.2,length.out=10)
  z<-pb_egger_test(y,v,1:10)
  ref<-lm(I(y/sqrt(v))~I(1/sqrt(v)))
  expect_equal(z$intercept,unname(coef(ref)[1]),tolerance=1e-10)
  expect_equal(z$intercept,unname(coef(lm(y~sqrt(v),weights=1/v))[2]),tolerance=1e-10)
  X<-cbind(1,rep(c(0,1),5))
  z<-pb_egger_test(y,v,1:10,mean_design=X)
  ref<-lm(y~0+sqrt(v)+X,weights=1/v)
  expect_equal(z$coefficients,unname(coef(ref)),tolerance=1e-9)
})

test_that("network bias GLS respects supplied dependence and row order", {
  d<-data.frame(study=rep(1:12,each=2),a="A",b=rep(c("B","C"),12),
                yi=seq(.1,.8,length.out=24)+sin(1:24)/10,
                vi=rep(seq(.02,.15,length.out=12),each=2),id=as.character(1:24))
  d$vi[seq(2,24,2)]<-d$vi[seq(2,24,2)]*seq(1.1,2.4,length.out=12)
  make<-function(rho,dat=d) {
    S<-lapply(split(d,d$study),function(x) {
      z<-diag(x$vi);z[1,2]<-z[2,1]<-rho*sqrt(prod(x$vi))
      dimnames(z)<-list(x$id,x$id);z
    })
    network_meta_coherent(dat,"study","a","b","yi","vi",observation_id="id",
                             sampling_covariance=S,heterogeneity="none")
  }
  f<-make(.7);z<-network_bias_test(f)
  X<-cbind(sqrt(f$fit$data$variance),f$fit$design_matrix)
  L<-chol(f$fit$V)
  # Whiten by the covariance factor, then solve ordinary least squares.
  Q<-forwardsolve(t(L),X);y<-forwardsolve(t(L),f$fit$data$effect)
  beta<-as.numeric(qr.solve(Q,y))
  expect_equal(z$coefficients$estimate,beta,tolerance=1e-9)
  residual<-f$fit$data$effect-X%*%beta
  B<-solve(crossprod(Q))
  U<-vapply(split(1:24,f$fit$data$study_id),function(i)
    as.numeric(t(X[i,,drop=FALSE])%*%solve(f$fit$V[i,i],residual[i])),numeric(3))
  expect_equal(unname(z$vcov),unname(B%*%tcrossprod(U)%*%B*12/11),tolerance=1e-9)
  independent<-network_bias_test(make(0))
  expect_false(isTRUE(all.equal(z$coefficients$std_error,independent$coefficients$std_error)))
  shuffled<-network_bias_test(make(.7,d[24:1,]))
  expect_equal(z$coefficients$estimate,shuffled$coefficients$estimate,tolerance=1e-9)
  expect_equal(z$vcov,shuffled$vcov,tolerance=1e-9)
  funnel<-nma_funnel_data(f)
  expect_equal(funnel$center,as.numeric(f$fit$design_matrix%*%f$fit$beta_r))
  expect_equal(funnel$comparison,nma_edge_label(f$fit$data$treatment_1,f$fit$data$treatment_2))
})

test_that("bivariate logistic normalizer matches independent Gaussian quadrature", {
  # Golub-Welsch nodes/weights for expectation under a standard normal.
  n<-80L;J<-matrix(0,n,n)
  J[cbind(1:(n-1),2:n)]<-sqrt(1:(n-1));J<-J+t(J)
  e<-eigen(J,symmetric=TRUE);nodes<-e$values;weights<-e$vectors[1,]^2
  pairs<-expand.grid(i=1:n,j=1:n)
  z<-rbind(nodes[pairs$i],nodes[pairs$j])
  V<-matrix(c(.4,.12,.12,.6),2);mu<-c(.1,.3);se<-c(.8,1.1)
  y<-mu+t(chol(V))%*%z
  p<-pnorm(y/se)
  w<-plogis(-1-.8*log(p))
  ref<-sum(w[1,]*w[2,]*weights[pairs$i]*weights[pairs$j])
  got<-exp(pb_bivariate_log_normalizer(mu,V,se,-1,.8,"left",1e-12,"logistic_selection",10))
  expect_equal(got,ref,tolerance=1e-8)
})

test_that("larger blocks factor across disconnected bivariate components", {
  V1<-matrix(c(1,.5,.5,1),2);V2<-matrix(c(1,-.2,-.2,1),2)
  V<-as.matrix(Matrix::bdiag(V1,V2))
  ref<-prod(.25+asin(c(.5,-.2)/2)/(2*pi))
  calc<-function(ix)pb_selection_normalizer_block(rep(0,4),V[ix,ix],rep(1,4),
       2,1,"left",1e-8,"beta_selection",10,121,8)
  expect_equal(calc(1:4),ref,tolerance=1e-7)
  expect_equal(calc(c(4,1,3,2)),calc(1:4),tolerance=1e-12)
})

test_that("Egger clustered SE agrees with an independent CR1S calculation", {
  y<-c(.05,.12,.08,.18,.5,.22,.8,.28,.9,.3);v<-seq(.01,.2,length.out=10)
  cluster<-rep(1:5,each=2);A<-cbind(1,1/sqrt(v))
  B<-solve(crossprod(A));b<-as.numeric(B%*%crossprod(A,y/sqrt(v)))
  r<-y/sqrt(v)-A%*%b
  U<-vapply(split(1:10,cluster),function(i)as.numeric(crossprod(A[i,,drop=FALSE],r[i])),numeric(2))
  expected<-B%*%tcrossprod(U)%*%B*5/4*9/8
  got<-pb_egger_test(y,v,cluster)
  expect_equal(unname(got$intercept_se^2),expected[1,1],tolerance=1e-10)
  expect_equal(got$df,4)
  expect_equal(unname(got$p_value),2*pt(abs(b[1]/sqrt(expected[1,1])),4,lower.tail=FALSE),tolerance=1e-10)
})

test_that("parent scale weights and robust covariance use the corrected variance", {
  d<-transform(bcg,year_centered=year-mean(year),cluster=rep(1:5,length.out=nrow(bcg)))
  f<-mars(d,formula=yi~1,scale_formula=~year_centered,studyID="trial",variance="vi",
    varcov_type="univariate",structure="univariate",estimation_method="MLE",
    robustID="cluster",robust_args=list(type="CR1S",inference="naive-t"))
  v<-f$data$vi+as.numeric(f$est_values$Tau)
  w<-1/v;B<-1/sum(w);mu<-as.numeric(f$beta_r)
  U<-vapply(split(seq_along(v),f$data$cluster),function(i)sum(w[i]*(f$data$yi[i]-mu)),numeric(1))
  expect_equal(as.numeric(f$relative_weights),w/sum(w),tolerance=1e-10)
  expect_equal(as.numeric(f$robust$vcov),B^2*sum(U^2)*5/4,tolerance=1e-9)
})
