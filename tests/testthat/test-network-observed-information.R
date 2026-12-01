# Frozen counts: White (2015), p.967; symmetric side-split results: p.974.
# DOI 10.1177/1536867X1501500403. Only A-C has printed interval bounds;
# intervals for the other pairs can be derived from the printed gamma and SE.
white2015_side_split_fit <- function() {
  arms <- read.csv(test_path('fixtures','white2015-smoking-arms.csv'))
  b <- network_arm_data(arms,'study','treatment',measure='logOR',events='events')
  network_meta_coherent(b$data,'study_id','treatment_1','treatment_2','effect','variance',
    reference='A',sampling_covariance=b$sampling_covariance,observation_id='observation_id',
    heterogeneity='common',diagnostics=FALSE)
}

test_that("observed side-splitting reproduces White's published Stata output", {
  f <- white2015_side_split_fit()
  reference <- read.csv(test_path('fixtures','white2015-sidesplit-reference.csv'))
  x <- network_design_incoherence(f,local_covariance='observed')
  default <- network_design_incoherence(f)
  explicit <- network_design_incoherence(f,local_covariance='gls')
  expect_identical(default,explicit)
  expect_identical(x$global,default$global)
  expect_identical(x$local_covariance,'observed')
  r <- x$local[match(reference$comparison,x$local$comparison),]
  expect_true(all(r$estimable))
  expect_equal(r$gamma,reference$stata_gamma,tolerance=5e-7)
  expect_equal(r$se_gamma,reference$stata_se,tolerance=5e-7)
  expect_equal(round(r$p_value,3),reference$stata_p_printed)
  expect_equal(r$statistic,(r$gamma/r$se_gamma)^2,tolerance=1e-12)
  expect_equal(r$ci_lower,r$gamma-qnorm(.975)*r$se_gamma)
  expect_equal(r$ci_upper,r$gamma+qnorm(.975)*r$se_gamma)
  expect_equal(r$ci_lower[2],reference$stata_ci_lower_printed[2],tolerance=1e-6)
  expect_equal(r$ci_upper[2],reference$stata_ci_upper_printed[2],tolerance=1e-6)
  expect_equal(r$ci_lower,reference$stata_gamma-qnorm(.975)*reference$stata_se,tolerance=5e-7)
  expect_equal(r$ci_upper,reference$stata_gamma+qnorm(.975)*reference$stata_se,tolerance=5e-7)
  expect_identical(x$local$gamma,default$local$gamma)
  expect_identical(x$local$alternative_heterogeneity,default$local$alternative_heterogeneity)
  expect_gt(max(abs(x$local$se_gamma-default$local$se_gamma)),.001)
  holm <- network_design_incoherence(f,local_covariance='observed',adjust='holm')
  expect_equal(holm$local$p_adjusted,p.adjust(x$local$p_value,'holm'))
  expect_identical(holm$local$gamma,x$local$gamma)
  expect_identical(holm$local$ci_lower,x$local$ci_lower)
  out <- capture.output(print(x))
  expect_true(any(grepl('observed information (joint mean/heterogeneity)',out,fixed=TRUE)))
  expect_identical(x$local_coefficients$se_gamma,x$local$se_gamma)
})

test_that("observed covariance reduces to GLS for fixed heterogeneity", {
  arms <- read.csv(test_path('fixtures','white2015-smoking-arms.csv'))
  b <- network_arm_data(arms,'study','treatment',measure='logOR',events='events')
  for(tau in c(0,.4)) {
    f <- network_meta_coherent(b$data,'study_id','treatment_1','treatment_2','effect','variance',
      reference='A',sampling_covariance=b$sampling_covariance,observation_id='observation_id',
      heterogeneity='common',tau2=tau,diagnostics=FALSE)
    x <- network_design_incoherence(f,local_covariance='observed')
    y <- network_design_incoherence(f,local_covariance='gls')
    expect_identical(x$local,y$local)
    expect_identical(x$local_coefficients,y$local_coefficients)
  }
})

test_that("observed covariance reports boundaries and rejects incompatible tests", {
  d <- data.frame(s=1:9,a=rep(c('A','A','B'),3),b=rep(c('B','C','C'),3),
    y=rep(c(.2,.6,.2),3),v=.04)
  f <- network_meta_coherent(d,'s','a','b','y','v',heterogeneity='common',diagnostics=FALSE)
  x <- network_design_incoherence(f,local_covariance='observed')
  expect_false(any(x$local$estimable))
  expect_true(all(grepl('variance boundary',x$local$reason,fixed=TRUE)))
  expect_true(all(is.na(x$local$se_gamma)))
  expect_identical(x$global,network_design_incoherence(f)$global)
  expect_true(any(grepl('variance boundary',capture.output(print(x,detailed=TRUE,estimable_only=FALSE)),fixed=TRUE)))
  for(method in c('conditional','ML'))
    expect_error(network_design_incoherence(f,method=method,local_covariance='observed'),"requires method='wald'",fixed=TRUE)
  expect_error(network_design_incoherence(f,local_covariance='invalid'),'arg')
})

# Numerical differentiation supplies an independent check of all Hessian blocks,
# including the cross-information between mean and variance coefficients.
side_split_numerical_hessian <- function(fn,theta,h=1e-4) {
  ans <- matrix(0,length(theta),length(theta))
  for(i in seq_along(theta)) for(j in seq_along(theta)) {
    ei <- ej <- numeric(length(theta));ei[i] <- h;ej[j] <- h
    ans[i,j] <- (fn(theta+ei+ej)-fn(theta+ei-ej)-fn(theta-ei+ej)+fn(theta-ei-ej))/(4*h*h)
  }
  ans
}

test_that("joint observed information matches numerical REML curvature", {
  f <- white2015_side_split_fit(); d <- f$fit$data
  # White's A-C split: independent treatment-level construction, not the helper.
  shifts <- c(A=-.5,B=0,C=.5,D=0)
  eligible <- vapply(f$fit$blocks,function(ii) all(c('A','C') %in% c(d$treatment_1[ii],d$treatment_2[ii])),logical(1))
  w <- eligible[d$study_id]*(shifts[d$treatment_2]-shifts[d$treatment_1])
  A <- cbind(f$fit$design_matrix,w)
  fit <- nma_coherent_estimate(d$effect,A,f$fit$sampling_covariance,f$fit$blocks,
    f$fit$Z,f$fit$kernels,f$heterogeneity,NULL,'REML',f$control)
  K <- matrix(0,nrow(A),nrow(A))
  for(j in seq_along(f$fit$blocks)) {ii <- f$fit$blocks[[j]];K[ii,ii] <- f$fit$kernels[[1]][[j]]}
  objective <- function(theta) {
    V <- f$fit$sampling_covariance+tail(theta,1)*K
    r <- d$effect-as.numeric(A%*%head(theta,-1))
    .5*as.numeric(determinant(V,logarithm=TRUE)$modulus+
      determinant(crossprod(A,solve(V,A)),logarithm=TRUE)$modulus+crossprod(r,solve(V,r)))
  }
  num <- side_split_numerical_hessian(objective,c(fit$beta,unname(fit$variances)))
  obs <- nma_observed_coefficient_covariance(fit,A,d$effect)
  expect_equal(obs$information,num,tolerance=1e-5,ignore_attr=TRUE)
  expect_equal(obs$vcov,solve(num)[seq_len(ncol(A)),seq_len(ncol(A))],tolerance=1e-6,ignore_attr=TRUE)
  # Non-positive information is not silently repaired or replaced by GLS.
  fit$beta <- rep(0,ncol(A))
  expect_error(nma_observed_coefficient_covariance(fit,A,rep(0,nrow(A))),'not positive definite')
})

test_that("multiple variance parameters and unstructured covariance use joint curvature", {
  set.seed(27183)
  blocks <- split(seq_len(60),rep(seq_len(30),each=2))
  Z <- do.call(rbind,replicate(30,diag(2),simplify=FALSE))
  A <- cbind(Z,rep(seq(-1,1,length.out=30),each=2))
  S <- diag(rep(seq(.03,.12,length.out=30),each=2))
  kernels <- list(independent=replicate(30,diag(2),simplify=FALSE),
                  shared=replicate(30,matrix(1,2,2),simplify=FALSE))
  for(kind in c('common','unstructured')) {
    Omega <- if(kind=='common') .5*diag(2)+.6*matrix(1,2,2) else matrix(c(1,.3,.3,1.5),2)
    y <- as.numeric(A%*%c(.3,.5,.2))
    for(ii in blocks) y[ii] <- y[ii]+as.numeric(t(chol(S[ii,ii]+Omega))%*%rnorm(2))
    fit <- nma_coherent_estimate(y,A,S,blocks,Z,if(kind=='common') kernels else kernels[1],
      kind,NULL,'REML',list())
    expect_identical(fit$convergence,0L)
    expect_false(any(fit$boundary))
    obs <- nma_observed_coefficient_covariance(fit,A,y)
    varpars <- if(kind=='common') unname(fit$variances) else fit$Omega[lower.tri(fit$Omega,diag=TRUE)]
    objective <- function(theta) {
      p <- ncol(A); t <- theta[-seq_len(p)]
      O <- if(kind=='common') t[1]*diag(2)+t[2]*matrix(1,2,2) else matrix(c(t[1],t[2],t[2],t[3]),2)
      V <- S
      for(ii in blocks) V[ii,ii] <- V[ii,ii]+O
      r <- y-as.numeric(A%*%theta[seq_len(p)])
      .5*as.numeric(determinant(V,logarithm=TRUE)$modulus+
        determinant(crossprod(A,solve(V,A)),logarithm=TRUE)$modulus+crossprod(r,solve(V,r)))
    }
    num <- side_split_numerical_hessian(objective,c(fit$beta,varpars))
    expect_equal(obs$information,num,tolerance=2e-5,ignore_attr=TRUE)
    expect_equal(obs$vcov,solve(num)[seq_len(ncol(A)),seq_len(ncol(A))],tolerance=2e-6,ignore_attr=TRUE)
  }
})
