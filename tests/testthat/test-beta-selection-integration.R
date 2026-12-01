# Independent reference: integrate the selected normal density in y space,
# split only at the censoring thresholds (not the production z partitions).
beta_reference_integral <- function(mu, s2, vi, a, b, tail, eps) {
  ycuts <- if(tail == "two.sided") {
    c(0, qnorm(c(eps, 1-eps)/2)*sqrt(vi),
      -qnorm(c(eps, 1-eps)/2)*sqrt(vi))
  } else qnorm(c(eps, 1-eps))*sqrt(vi)
  cuts <- sort(unique(c(-Inf, ycuts, mu, Inf)))
  kernel <- function(y) {
    p <- switch(tail, two.sided=2*pnorm(-abs(y/sqrt(vi))),
                right=pnorm(-y/sqrt(vi)), left=pnorm(y/sqrt(vi)))
    p <- pmin(pmax(p,eps),1-eps)
    dnorm(y,mu,sqrt(s2))*pmax(p^(a-1)*(1-p)^(b-1),1e-12)
  }
  sum(vapply(seq_len(length(cuts)-1L), function(i)
    integrate(kernel,cuts[i],cuts[i+1L],rel.tol=1e-9,abs.tol=0,
              subdivisions=2000L)$value,numeric(1)))
}

test_that("censored beta integration matches the closed-form uniform-p integral", {
  for(tail in c("two.sided","right","left")) {
    for(ab in list(c(1,1),c(2,.2),c(.4,2),c(2,2))) {
      for(eps in c(1e-5,.02)) {
        a<-ab[1]; b<-ab[2]
        expected<-exp(lbeta(a,b))*(pbeta(1-eps,a,b)-pbeta(eps,a,b))+
          eps*(eps^(a-1)*(1-eps)^(b-1)+(1-eps)^(a-1)*eps^(b-1))
        got<-pb_beta_normalizer_scalar(0,1,1,a,b,tail,eps)
        expect_equal(got,expected,tolerance=1e-8)
      }
    }
  }
})

test_that("scalar beta normalizers and derivatives agree with independent integration", {
  for(tail in c("two.sided","right","left")) {
    for(mu in c(-.4,.15,.8)) {
      fn<-function(m)pb_beta_normalizer_scalar(m,.12,.04,.4,2,tail,1e-5)
      ref<-function(m)beta_reference_integral(m,.12,.04,.4,2,tail,1e-5)
      expect_equal(fn(mu),ref(mu),tolerance=1e-8)
      h<-1e-4
      expect_equal((fn(mu+h)-fn(mu-h))/(2*h),
                   (ref(mu+h)-ref(mu-h))/(2*h),tolerance=1e-6)
    }
  }
  # An adversarial broad-density candidate has a very broad proposed normal density.
  got<-pb_beta_normalizer_scalar(15.6774,2211.94+.04,.04,3.40093,.001051,"two.sided",1e-5)
  ref<-beta_reference_integral(15.6774,2211.94+.04,.04,3.40093,.001051,"two.sided",1e-5)
  expect_equal(got,ref,tolerance=1e-7)
})

test_that("scalar beta integration covers the whole distribution and uses full support independent of internal grid placeholders", {
  for(mu in c(-100,0,100)) {
    expect_equal(pb_beta_normalizer_scalar(mu,.5,.1,1,1,"two.sided",1e-5),1,tolerance=1e-12)
  }
  a<-pb_selection_normalizer(0,1,1,2,.2,"two.sided",1e-5,"beta_selection",10,31,1)
  b<-pb_selection_normalizer(0,1,1,2,.2,"two.sided",1e-5,"beta_selection",10,1001,8)
  expect_identical(a,b)
  expect_true(is.na(pb_beta_normalizer_scalar(0,Inf,1,2,.2,"two.sided",1e-5)))
})
