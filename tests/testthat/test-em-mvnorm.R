em_monotone_fixture <- function() {
  set.seed(811)
  z <- seq(-2,2,length.out=60)
  y <- 1+.7*z+rnorm(60,sd=.6)
  y[seq(2,60,3)] <- NA_real_
  cbind(y=y,z=z)
}

test_that("normal EM agrees with analytic monotone-pattern maximum likelihood", {
  x <- em_monotone_fixture(); obs <- !is.na(x[,1])
  lmfit <- lm(x[obs,1]~x[obs,2])
  a <- coef(lmfit)[1]; b <- coef(lmfit)[2]
  vz <- mean((x[,2]-mean(x[,2]))^2)
  ve <- mean(resid(lmfit)^2)
  expected_mu <- c(a+b*mean(x[,2]),mean(x[,2]))
  expected_S <- matrix(c(ve+b^2*vz,b*vz,b*vz,vz),2)
  fit <- em_impute_mvnorm(x)
  expect_true(fit$converged)
  expect_equal(unname(fit$mean),unname(expected_mu),tolerance=1e-6)
  expect_equal(unname(fit$covariance),unname(expected_S),tolerance=1e-6)
  expect_equal(unname(fit$x[!obs,1]),unname(a+b*x[!obs,2]),tolerance=1e-6)
  expect_identical(fit$x[!is.na(x)],x[!is.na(x)])
  expect_true(all(diff(fit$loglik_trace)>=-1e-8))
  expected_ll <- sum(dnorm(x[,2],mean(x[,2]),sqrt(vz),log=TRUE)) +
    sum(dnorm(x[obs,1],a+b*x[obs,2],sqrt(ve),log=TRUE))
  expect_equal(fit$loglik,expected_ll,tolerance=1e-7)
  # An entirely unobserved row supplies no likelihood information.
  extra <- em_impute_mvnorm(rbind(x,c(NA,NA)))
  expect_equal(extra$mean,fit$mean,tolerance=1e-6)
  expect_equal(extra$covariance,fit$covariance,tolerance=1e-6)
})

test_that("EM is invariant to units and offsets", {
  x <- em_monotone_fixture(); f <- em_impute_mvnorm(x)
  scales <- c(1e-6,1e6); offsets <- c(.01,-1e7)
  transformed <- sweep(sweep(x,2,scales,"*"),2,offsets,"+")
  g <- em_impute_mvnorm(transformed)
  back <- sweep(sweep(g$x,2,offsets),2,scales,"/")
  expect_equal(back,f$x,tolerance=1e-7)
  expect_equal(g$covariance,f$covariance*outer(scales,scales),tolerance=1e-7)
  expect_true(g$converged)
})

test_that("EM rejects unidentified and unsupported inputs and nonconvergence", {
  expect_error(em_impute_mvnorm(matrix(NA_real_,4,1)),"two observations")
  expect_error(em_impute_mvnorm(cbind(c(1,NA,3,4),c(Inf,2,3,4))),"finite")
  expect_error(em_impute_mvnorm(cbind(c(1,2,NA,NA),c(NA,NA,3,4))),"jointly observed")
  expect_error(em_impute_mvnorm(matrix(c(1,1,NA),3)),"constant")
  for(v in list(c(TRUE,FALSE,NA),c(0,1,NA),factor(c("a","b",NA))))
    expect_error(em_impute_moderators(data.frame(v=v),"v"),"continuous")
  d <- as.data.frame(em_monotone_fixture())
  expect_error(em_impute_moderators(d,names(d),max_iter=1),"did not converge")
  expect_false(em_impute_mvnorm(as.matrix(d),max_iter=1)$converged)
  expect_error(em_impute_mvnorm(as.matrix(d),max_iter=0),"Invalid")
})

test_that("study-level completion preserves known values and counts studies once", {
  d <- data.frame(study=rep(1:6,each=2),v=rep(c(10,20,30,40,50,NA),each=2))
  d$v[2] <- NA
  expect_warning(out <- em_impute_moderators(d,"v",studyID="study"),"single completion")
  expect_equal(out$data$v[2],10)
  expect_equal(out$data$v[11:12],c(30,30))
  expect_equal(out$info$n_units,6L)
  expect_identical(out$info$unit,"study")
  expect_false(out$info$uncertainty_accounted)
  repeated <- rbind(d,d[d$study==1,])
  expect_warning(again <- em_impute_moderators(repeated,"v",studyID="study"),"single completion")
  expect_equal(again$data$v[11:12],out$data$v[11:12])
  d$v[2] <- 11
  expect_error(em_impute_moderators(d,"v",studyID="study"),"study-level invariant")
})

test_that("numeric factor syntax is rejected in public calls", {
  d <- data.frame(study=1:15,yi=seq(-.5,.5,length.out=15),vi=.1,code=rep(1:3,5))
  d$code[1] <- NA
  expect_equal(em_categorical_columns(~base::factor(code)),"code")
  expect_error(mars(d,formula=yi~factor(code),studyID="study",variance="vi",
    varcov_type="univariate",structure="univariate",missing="em"),"categorical imputation")
})

test_that("mixed-pattern EM solves the observed normal likelihood score equations", {
  set.seed(53)
  x <- matrix(rnorm(240),80,3)%*%chol(matrix(c(1,.6,.3,.6,1,.5,.3,.5,1),3))
  x[matrix(runif(240)<.35,80,3)] <- NA
  fit <- em_impute_mvnorm(x)
  lower <- lower.tri(diag(3),diag=TRUE)
  par <- c(fit$mean,fit$covariance[lower])
  loglik <- function(par) {
    S <- matrix(0,3,3); S[lower] <- par[4:9]; S <- S+t(S)-diag(diag(S))
    sum(vapply(seq_len(nrow(x)),function(i) {
      o <- which(!is.na(x[i,])); if(!length(o)) return(0)
      v <- S[o,o,drop=FALSE]; r <- x[i,o]-par[o]
      -.5*(length(o)*log(2*pi)+as.numeric(determinant(v,logarithm=TRUE)$modulus)+
            as.numeric(crossprod(r,solve(v,r))))
    },numeric(1)))
  }
  gradient <- vapply(seq_along(par),function(j) {
    plus <- minus <- par; plus[j] <- plus[j]+1e-5; minus[j] <- minus[j]-1e-5
    (loglik(plus)-loglik(minus))/2e-5
  },numeric(1))
  expect_true(fit$converged)
  expect_lt(max(abs(gradient)),2e-4)
  expect_equal(loglik(par),fit$loglik,tolerance=1e-8)
})

test_that("complete categorical auxiliaries are preserved and condition completion", {
  set.seed(19)
  d <- data.frame(group=factor(rep(letters[1:3],each=20),levels=letters[1:4]),x=rnorm(60))
  d$x <- d$x + as.numeric(d$group)
  d$x[c(3,8,23,28,43,48)] <- NA
  expect_warning(f <- em_impute_moderators(d,c("x","group")),"single completion")
  expect_identical(f$data$group,d$group)
  expect_false(anyNA(f$data$x))
  expect_true("group" %in% f$info$model_columns)
})

test_that("forest preparation uses the same categorical and cluster safeguards", {
  d <- data.frame(study=1:15,yi=seq(-.5,.5,length.out=15),vi=.1,code=rep(1:3,5))
  d$code[1] <- NA
  expect_error(mars_rf_prepare_formula_data(d,yi~factor(code),"study","vi",
    "univariate","univariate","em"),"categorical imputation")
})
