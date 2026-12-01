# Independent reference: integrate in effect-size space over fixed intervals.
# Unlike the production implementation, this does not calculate CDF differences.
bb_reference_integral <- function(mu, s2, vi, a, b, tail, eps=1e-12, n=10,
                                  derivative=FALSE) {
  p_cuts <- sort(unique(c((0:n)/n, eps, 1-eps)))
  y_cuts <- switch(tail,
    left=qnorm(p_cuts)*sqrt(vi), right=-qnorm(p_cuts)*sqrt(vi),
    two.sided=c(0,qnorm(p_cuts/2)*sqrt(vi),-qnorm(p_cuts/2)*sqrt(vi)))
  cuts <- sort(unique(c(-Inf,y_cuts,mu,Inf)))
  integrand <- function(y) {
    p <- switch(tail,two.sided=2*pnorm(-abs(y/sqrt(vi))),
                right=pnorm(-y/sqrt(vi)),left=pnorm(y/sqrt(vi)))
    p <- pmin(pmax(p,eps),1-eps)
    j <- pmin(floor(n*p),n-1)
    w <- pmax(exp(lchoose(n-1,j)+lbeta(j+a,n-1-j+b)-lbeta(a,b)),1e-12)
    f <- w*dnorm(y,mu,sqrt(s2))
    if(derivative) f <- f*(y-mu)/s2
    f
  }
  sum(vapply(seq_len(length(cuts)-1L),function(i)
    integrate(integrand,cuts[i],cuts[i+1],rel.tol=1e-11,abs.tol=1e-13,
              subdivisions=1000L)$value,numeric(1)))
}

test_that("scalar beta-binomial normalization handles all tails and censoring atoms", {
  for(tail in c("two.sided","right","left")) {
    for(eps in c(0,1e-12,.2,.25,.49)) {
      for(n in c(3,10)) {
        got<-pb_binomial_normalizer_scalar(.15,.12,.04,.3,3,tail,eps,n)
        ref<-bb_reference_integral(.15,.12,.04,.3,3,tail,eps,n)
        expect_equal(got,ref,tolerance=1e-9)
      }
    }
  }
  # With no clipping across bins, null-normal p-values are uniform.
  for(tail in c("two.sided","right","left")) {
    expect_equal(pb_binomial_normalizer_scalar(0,1,1,.3,3,tail,0,10),.1,tolerance=1e-12)
    # Censoring at .2 and .8 places tail atoms in bins 2 and 8 (zero-based).
    j<-0:9;w<-exp(lchoose(9,j)+lbeta(j+.3,9-j+3)-lbeta(.3,3))
    expected<-.1*sum(w[3:8])+.2*w[3]+.2*w[9]
    expect_equal(pb_binomial_normalizer_scalar(0,1,1,.3,3,tail,.2,10),expected,tolerance=1e-12)
  }
})

test_that("beta-binomial mean derivatives are smooth and independently correct", {
  for(tail in c("two.sided","right","left")) {
    fn<-function(mu)pb_binomial_normalizer_scalar(mu,.12,.04,.3,3,tail,1e-12,10)
    expected<-bb_reference_integral(.15,.12,.04,.3,3,tail,derivative=TRUE)
    for(h in c(1e-4,1e-5,1e-6)) {
      expect_equal((fn(.15+h)-fn(.15-h))/(2*h),expected,tolerance=1e-6)
    }
  }
})

test_that("beta-binomial likelihood derivatives agree for every parameter", {
  y<-.23;v<-.04;p<-c(.15,log(.08),log(.3),log(3))
  block<-list(y=y,X=matrix(1,1,1),sampling_cov=matrix(v,1,1),se_sampling=sqrt(v))
  fn<-function(p)-pb_loglik_components(p,list(block),1,"two.sided",1e-12,
                                      "beta_binomial",10,121,8,TRUE)
  ref<-function(p) {
    mu<-p[1];tau<-exp(p[2]);a<-exp(p[3]);b<-exp(p[4])
    A<-bb_reference_integral(mu,v+tau,v,a,b,"two.sided")
    j<-floor(10*2*pnorm(-abs(y/sqrt(v))))
    -dnorm(y,mu,sqrt(v+tau),log=TRUE)-lchoose(9,j)-lbeta(j+a,9-j+b)+lbeta(a,b)+log(A)
  }
  expect_equal(fn(p),ref(p),tolerance=1e-9)
  h<-1e-3
  for(j in 1:4) {
    ej<-diag(4)[,j]*h
    expect_equal((fn(p+ej)-fn(p-ej))/(2*h),
                 (ref(p+ej)-ref(p-ej))/(2*h),tolerance=1e-7)
    for(k in 1:4) {
      ek<-diag(4)[,k]*h
      expect_equal((fn(p+ej+ek)-fn(p+ej-ek)-fn(p-ej+ek)+fn(p-ej-ek))/(4*h*h),
                   (ref(p+ej+ek)-ref(p+ej-ek)-ref(p-ej+ek)+ref(p-ej-ek))/(4*h*h),
                   tolerance=1e-5)
    }
  }
})

test_that("constant bin weights recover the normal density without tail truncation", {
  for(mu in c(-100,0,100)) {
    for(tail in c("two.sided","right","left")) {
      expect_equal(pb_binomial_normalizer_scalar(mu,.2,.04,1,1,tail,.2,10),.1,tolerance=1e-12)
    }
  }
  expect_true(is.na(pb_binomial_normalizer_scalar(0,Inf,1,.3,3,"right",0,10)))
})

test_that("BCG beta-binomial fit matches an independent likelihood and is grid invariant", {
  f<-mars(bcg,formula=yi~1,studyID="trial",variance="vi",varcov_type="univariate",
          structure="univariate",estimation_method="MLE")
  z<-publication_bias(f,method="beta_binomial",maxit=1000,control=list(reltol=1e-11))
  other<-publication_bias(f,method="beta_binomial",maxit=1000,control=list(reltol=1e-11),
                          integration_control=list(rel_tol=1e-10))
  expect_equal(z$convergence,0)
  expect_identical(z$objective,other$objective)
  expect_identical(z$coefficients,other$coefficients)
  # A second reference computes the raw-p distribution CDF before differencing.
  y<-z$model_data$effect;v<-z$model_data$se^2
  reference<-function(par) {
    mu<-par[1];tau<-exp(par[2]);a<-exp(par[3]);b<-exp(par[4])
    j<-0:9;logw<-lchoose(9,j)+lbeta(j+a,9-j+b)-lbeta(a,b)
    logw<-pmax(logw,log(1e-12))
    q<-qnorm(1-(0:10)/20)
    A<-vapply(v,function(vi) {
      c<-q*sqrt(vi);F<-pnorm((-c-mu)/sqrt(vi+tau))+pnorm((mu-c)/sqrt(vi+tau))
      sum(exp(logw)*diff(F))
    },numeric(1))
    obs<-pmin(floor(10*2*pnorm(-abs(y/sqrt(v)))),9)+1
    -sum(dnorm(y,mu,sqrt(v+tau),log=TRUE)+logw[obs]-log(A))
  }
  # Independent analytic gradient for the reference optimizer. Normal-CDF
  # derivatives and digamma derivatives avoid finite-difference termination
  # noise near the optimum; the production optimizer still uses its own path.
  reference_gradient<-function(par) {
    mu<-par[1];tau<-exp(par[2]);a<-exp(par[3]);b<-exp(par[4]);j<-0:9
    lw<-lchoose(9,j)+lbeta(j+a,9-j+b)-lbeta(a,b)
    w<-pmax(exp(lw),1e-12)
    da<-a*(digamma(j+a)-digamma(9+a+b)-digamma(a)+digamma(a+b))
    db<-b*(digamma(9-j+b)-digamma(9+a+b)-digamma(b)+digamma(a+b))
    da[lw<=log(1e-12)]<-db[lw<=log(1e-12)]<-0
    q<-qnorm(1-(0:10)/20)
    score<-vapply(seq_along(y),function(i) {
      V<-v[i]+tau;s<-sqrt(V);c<-q*sqrt(v[i])
      zl<-(-c-mu)/s;zr<-(mu-c)/s
      F<-pnorm(zl)+pnorm(zr);mass<-diff(F)
      dm<-diff((-dnorm(zl)+dnorm(zr))/s)
      zphi<-function(x){out<-x*dnorm(x);out[!is.finite(x)]<-0;out}
      dt<-diff(-tau*(zphi(zl)+zphi(zr))/(2*V))
      A<-sum(w*mass);obs<-min(floor(10*2*pnorm(-abs(y[i]/sqrt(v[i])))),9)+1
      c((y[i]-mu)/V-sum(w*dm)/A,
        tau*((y[i]-mu)^2/V^2-1/V)/2-sum(w*dt)/A,
        da[obs]-sum(w*da*mass)/A,db[obs]-sum(w*db*mass)/A)
    },numeric(4))
    -rowSums(score)
  }
  par<-c(z$coefficients$estimate[1],log(z$selection[c("tau2","alpha","beta")]))
  expect_equal(z$objective,reference(par),tolerance=1e-9)
  starts<-list(c(-.8,log(.28),0,0),c(-1,log(.1),log(.5),log(2)),
               c(-.5,log(.8),log(2),log(.5)))
  for(start in starts) {
    fd<-vapply(1:4,function(j){d<-diag(4)[,j]*1e-5;
      (reference(start+d)-reference(start-d))/2e-5},numeric(1))
    expect_equal(reference_gradient(start),fd,tolerance=1e-6)
    ref<-optim(start,reference,gr=reference_gradient,method="BFGS",
               control=list(reltol=1e-11,maxit=1000))
    expect_equal(ref$convergence,0)
    expect_lt(max(abs(reference_gradient(ref$par))),1e-4)
    expect_equal(z$objective,ref$value,tolerance=1e-7)
    expect_equal(unname(par),ref$par,tolerance=2e-4)
  }
})
