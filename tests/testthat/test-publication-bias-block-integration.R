# Independent reference in effect-size space, with selection boundaries fixed.
block_scalar_reference <- function(mu, v, sampling_v, a, b, method, tail, eps=1e-5) {
  pp <- sort(unique(c(0, 1, eps, 1-eps, (0:10)/10)))
  yy <- switch(tail, left=qnorm(pp)*sqrt(sampling_v),
               right=-qnorm(pp)*sqrt(sampling_v),
               two.sided=c(0, qnorm(pp/2)*sqrt(sampling_v), -qnorm(pp/2)*sqrt(sampling_v)))
  cuts <- sort(unique(c(-Inf, yy, mu, Inf)))
  f <- function(y) {
    z <- y/sqrt(sampling_v)
    p <- switch(tail,left=pnorm(z),right=pnorm(-z),two.sided=2*pnorm(-abs(z)))
    p <- pmin(pmax(p,eps),1-eps)
    w <- switch(method,
      beta_selection=exp((a-1)*log(p)+(b-1)*log1p(-p)),
      logistic_selection=plogis(a-b*log(p)),
      beta_binomial={j<-pmin(floor(10*p),9);exp(lchoose(9,j)+lbeta(j+a,9-j+b)-lbeta(a,b))})
    dnorm(y,mu,sqrt(v))*pmax(w,1e-12)
  }
  sum(vapply(seq_len(length(cuts)-1),function(i)
    integrate(f,cuts[i],cuts[i+1],rel.tol=1e-10,abs.tol=1e-13,
              subdivisions=1000L)$value,numeric(1)))
}

test_that("independent blocks agree with independent integrals and permutations", {
  mu<-c(.1,.6,-.2);v<-c(.1,.3,.07);sv<-c(.04,.12,.03)
  for(method in c("beta_selection","beta_binomial","logistic_selection")) {
    a<-if(method=="logistic_selection")-3 else .4
    for(tail in c("two.sided","left","right")) {
      calc<-function(m,ix=1:3,points=121,limit=8)
        pb_selection_normalizer_block(m[ix],diag(v[ix]),sqrt(sv[ix]),a,2,tail,
                                      1e-5,method,10,points,limit)
      ref<-function(m)prod(vapply(1:3,function(i)
        block_scalar_reference(m[i],v[i],sv[i],a,2,method,tail),numeric(1)))
      expect_equal(calc(mu),ref(mu),tolerance=1e-8)
      for(ix in list(c(3,1,2),c(2,3,1),3:1))
        expect_equal(calc(mu,ix),calc(mu),tolerance=1e-14)
      expect_identical(calc(mu,points=31,limit=1),calc(mu))
      for(j in 1:3) {
        d<-diag(3)[,j]*1e-5
        expect_equal((log(calc(mu+d))-log(calc(mu-d)))/2e-5,
                     (log(ref(mu+d))-log(ref(mu-d)))/2e-5,tolerance=1e-6)
      }
    }
  }
})

test_that("logistic integration has a closed-form null-normal benchmark", {
  # With a=0,b=1, w(p)=1/(1+p); null-normal p is uniform for every tail.
  for(tail in c("two.sided","left","right")) {
    for(eps in c(0,1e-12,.02)) {
      exact<-eps/(1+eps)+log(2-eps)-log(1+eps)+eps/(2-eps)
      expect_equal(pb_logistic_normalizer_scalar(0,1,1,0,1,tail,eps),
                   exact,tolerance=1e-10)
    }
  }
})

test_that("independent block likelihood equals the sum of scalar likelihoods", {
  y<-c(.2,.5,-.1);v<-c(.04,.12,.03)
  block<-list(y=y,X=cbind(1,c(0,1,2)),sampling_cov=diag(v),se_sampling=sqrt(v))
  separate<-lapply(1:3,function(i)list(y=y[i],X=block$X[i,,drop=FALSE],
                                    sampling_cov=matrix(v[i]),se_sampling=sqrt(v[i])))
  for(method in c("beta_selection","beta_binomial","logistic_selection")) {
    par<-c(.1,.2,log(.05),if(method=="logistic_selection")-3 else log(.4),log(2))
    ll<-function(p,blocks)sum(pb_loglik_components(p,blocks,2,"two.sided",1e-5,
                                                 method,10,121,8,TRUE))
    expect_equal(ll(par,list(block)),ll(par,separate),tolerance=1e-10)
    # Include nuisance parameters and mean moderators in the derivative checks.
    h<-1e-3
    for(j in seq_along(par)) {
      d<-diag(length(par))[,j]*h
      expect_equal((ll(par+d,list(block))-ll(par-d,list(block)))/2/h,
                   (ll(par+d,separate)-ll(par-d,separate))/2/h,tolerance=1e-8)
      expect_equal((ll(par+d,list(block))-2*ll(par,list(block))+ll(par-d,list(block)))/h^2,
                   (ll(par+d,separate)-2*ll(par,separate)+ll(par-d,separate))/h^2,
                   tolerance=1e-6)
    }
  }
})

test_that("independent integration does not change the random-number stream", {
  set.seed(401);before<-.Random.seed
  pb_selection_normalizer_block(c(.1,.6),diag(c(.1,.3)),sqrt(c(.04,.12)),.4,2,
                                "two.sided",1e-5,"beta_selection",10,121,8)
  expect_identical(.Random.seed,before)
})

test_that("unsupported larger connected components are rejected", {
  cov<-matrix(.1,3,3);diag(cov)<-1
  expect_error(pb_assert_independent_covariance(cov),"connected components larger than two")
  expect_error(pb_assert_independent_covariance(diag(c(1,NA_real_))),"finite")
  expect_error(pb_assert_independent_covariance(diag(c(1,0))),"positive variances")
})
