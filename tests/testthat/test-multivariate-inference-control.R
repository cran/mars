inference_control_fixture <- function() {
  a <- c(-.5,.1,.4,-.2,.7,.2,-.4,.5,-.1,.3,.6,-.3)
  b <- c(.2,-.4,.5,.1,.6,-.2,-.5,.4,.3,-.1,.7,-.3)
  rows <- blocks <- vector("list", length(a))
  for(i in seq_along(a)) {
    j <- if(i == 1) 2L else if(i == 6) 1L else if(i %% 2) 2:1 else 1:2
    rows[[i]] <- data.frame(study = sprintf("s%02d", i),
      outcome = factor(c("stress","anxiety")[j], levels = c("stress","anxiety")),
      yi = c(.5+a[i],.3+b[i])[j], vi = c(.015,.02)[j])
    blocks[[i]] <- matrix(c(.015,.003,.003,.02),2)[j,j,drop=FALSE]
  }
  list(data=do.call(rbind,rows), S=as.matrix(Matrix::bdiag(blocks)))
}
fit_inference_control <- function(vcov_method="gls", control=list(maxit=1000)) {
  d <- inference_control_fixture()
  f <- estimation(data=d$data,effect_name="yi",studyID="study",effectID="outcome",
    variance="vi",varcov_type="multilevel",weights=solve(d$S),structure="UN",
    estimation_method="MLE",tol=1e3,control=control,vcov_method=vcov_method)
  structure(f,class="mars")
}

test_that("multivariate profiles preserve missing and reordered outcome indices", {
  f <- fit_inference_control()
  expect_equal(f$yID[[1]],2L)
  expect_equal(f$yID[[3]],2:1)
  ctx <- profile_context_mars(f)
  expect_equal(ctx$eval_obj(ctx$full_par),f$optim_values$value,tolerance=1e-10)
  expect_equal(length(ctx$param_names),length(f$optim_values$par))
  old <- f;old$yID <- NULL
  old_ctx <- profile_context_mars(old)
  expect_equal(old_ctx$eval_obj(old_ctx$full_par),f$optim_values$value,tolerance=1e-10)
  pr <- profile_likelihood(f,parameters=1:2,n_points=21,span=4)
  expect_true(all(is.finite(as.matrix(pr$summary[,c("ci_lower","ci_upper")]))))
  expect_true(all(vapply(pr$profiles,function(p) all(p$converged),logical(1))))
  ci <- confint(f,parm=1,method="profile",n_points=21,span=4)
  expect_equal(as.numeric(ci),as.numeric(pr$summary[1,c("ci_lower","ci_upper")]))
  expect_error(profile_likelihood(f,parameters="tau1",grid=c(-.1,.1)),"parameter bounds")
  bad <- f;bad$optim_values$value <- bad$optim_values$value+2
  expect_error(profile_likelihood(bad,parameters=1),"does not reproduce")
  bad <- f;bad$yID[[1]] <- 9L
  expect_error(profile_likelihood(bad,parameters=1),"Cannot evaluate")
})

test_that("optimizer controls and nonconvergence are explicit", {
  expect_error(fit_inference_control(control=list(maxit=0)),"positive integer")
  expect_error(fit_inference_control(control=list(100)),"named list")
  expect_warning(f <- withCallingHandlers(fit_inference_control(control=list(maxit=1)),
    warning=function(w) if(grepl("Hessian inversion failed",conditionMessage(w)))
      invokeRestart("muffleWarning")),"did not converge")
  expect_true(f$optim_values$convergence != 0)
  expect_output(print(summary(f)),"WARNING: optimization did not converge")
  expect_error(profile_likelihood(f,parameters=1),"did not converge")
  f$variable_names <- c("b_a","c_a","c_b")
  expect_error(cfa_from_synthesis(f,"F =~ a+b+c"),"did not converge")
  expect_error(vcov(f,vcov_method="observed"),"did not converge")
})

test_that("observed covariance uses the coefficient block of the inverse full Hessian", {
  f <- fit_inference_control()
  V <- 2 * solve(f$optim_values$hessian)
  V <- V[1:2,1:2]; dimnames(V) <- dimnames(vcov(f,vcov_method="observed"))
  expect_equal(vcov(f,vcov_method="observed"),V,tolerance=1e-10)
  obs <- fit_inference_control("observed")
  expect_equal(obs$varcov_beta,vcov(f,vcov_method="observed"),tolerance=1e-8)
  expect_equal(summary(obs)$beta$SE,sqrt(diag(V)),ignore_attr=TRUE)
  expect_equal(summary(f,vcov_method="observed")$beta$SE,sqrt(diag(V)),ignore_attr=TRUE)
  expect_equal(vcov(obs,vcov_method="gls"),vcov(f),ignore_attr=TRUE)
  expect_equal(summary(obs,vcov_method="gls")$beta$SE,summary(f)$beta$SE)
  ci <- confint(obs)
  expect_equal(as.numeric(ci[,2]-ci[,1]),2*qnorm(.975)*sqrt(diag(V)),ignore_attr=TRUE)
  expect_equal(as.numeric(obs$QM$value),as.numeric(crossprod(obs$beta_r,solve(V,obs$beta_r))))
  expect_null(obs$F_test)
  bad <- f;bad$estimator <- "REML"
  expect_error(vcov(bad,vcov_method="observed"),"requires an ML")
  expect_error(confint(bad,method="profile"),"require an ML")
  bad <- f;bad$optim_values$hessian[1,1] <- -100
  expect_error(vcov(bad,vcov_method="observed"),"positive-definite")
  bad <- f;bad$optim_values$par[bad$q_f+1] <- 1e-6
  expect_error(vcov(bad,vcov_method="observed"),"boundary")
  bad <- f;bad$est_values$Tau <- diag(c(0,.1))
  expect_error(vcov(bad,vcov_method="observed"),"boundary")
})

test_that("observed covariance includes scale parameters in ML location-scale fits", {
  set.seed(91)
  d <- data.frame(study=1:80,x=seq(-1,1,length.out=80),vi=.02)
  d$yi <- .3 + rnorm(80,sd=sqrt(d$vi+exp(-2+.5*d$x)))
  f <- mars(d,formula=yi~1,scale_formula=~x,studyID="study",variance="vi",
    varcov_type="univariate",structure="univariate",estimation_method="MLE",
    vcov_method="observed",control=list(maxit=1000))
  expect_equal(f$optim_values$convergence,0)
  expect_equal(as.numeric(vcov(f)),2*solve(f$optim_values$hessian)[1,1],tolerance=1e-10)
})

test_that("supplied correlation covariance is not mislabeled as GLS", {
  x <- list(beta_r=c(.3,.4,.5),varcov_beta=diag(3)*.001,
            variable_names=c("b_a","c_a","c_b"))
  expect_null(extract_model(x,x$variable_names)$synthesis$vcov_method)
  x$vcov_method <- "observed"
  expect_identical(extract_model(x,x$variable_names)$synthesis$vcov_method,"observed")
})

test_that("covariance choice preserves the joint-test target with multivariate moderators", {
  d <- inference_control_fixture()
  d$data$x <- rep(seq(-1,1,length.out=12),lengths(split(d$data$study,d$data$study)))
  f <- estimation(data=d$data,effect_name="yi",studyID="study",effectID="outcome",
    variance="vi",varcov_type="multilevel",weights=solve(d$S),structure="DIAG1",
    multivariate_covs=~x,estimation_method="MLE",tol=1e3,vcov_method="observed")
  expect_gt(f$q_f,f$q_r)
  expect_equal(f$QM$df,f$QM_gls$df)
  expect_equal(f$beta_r_int,f$beta_r_int_gls,ignore_attr=TRUE,tolerance=1e-7)
  expect_equal(as.numeric(f$QM$value),as.numeric(crossprod(f$beta_r_int,
    solve(f$varcov_beta_int,f$beta_r_int))),tolerance=1e-8)
})

test_that("multivariate homogeneity Q is invariant to mean-model coding", {
  d <- inference_control_fixture()
  f <- fit_inference_control()
  y <- d$data$yi
  X <- model.matrix(~outcome, d$data)
  W <- solve(d$S)
  beta <- solve(crossprod(X, W %*% X), crossprod(X, W %*% y))
  residual <- y-X %*% beta
  expected <- as.numeric(crossprod(residual, W %*% residual))
  expect_equal(as.numeric(f$QE$value), expected, tolerance=1e-10)
  expect_equal(f$QE$df, nrow(d$data)-2L)
  expect_equal(as.numeric(f$QE$p), pchisq(expected, f$QE$df, lower.tail=FALSE))
  expect_equal(sum(f$QE$joint_contributions$Q_contribution), expected)
  for(g in levels(d$data$outcome)) {
    j <- which(d$data$outcome == g)
    w <- 1/d$data$vi[j]
    q <- sum(w*(y[j]-weighted.mean(y[j],w))^2)
    row <- f$QE$components[f$QE$components$component == g, ]
    expect_equal(row$Q, q)
    expect_equal(row$df, length(j)-1L)
    expect_equal(row$p, pchisq(q, length(j)-1L, lower.tail=FALSE))
  }
  # Correlated-outcome marginal tests are not an additive decomposition.
  expect_gt(abs(sum(f$QE$components$Q)-expected), 1e-3)
})

test_that("ordinary univariate and moderator Q keep their existing calculation", {
  d <- data.frame(study=1:12, x=seq(-1,1,length.out=12),
    yi=c(.1,.5,.2,.6,.3,.8,.2,.9,.5,.7,.6,1), vi=seq(.02,.04,length.out=12))
  for(formula in list(yi~1,yi~x)) {
    f <- mars(d,formula=formula,studyID="study",variance="vi",
      varcov_type="univariate",structure="univariate",estimation_method="FE")
    X <- model.matrix(formula,d)
    old <- QE_compute(X, f$beta_fe, d$yi, diag(1/d$vi))
    expect_equal(f$QE,old)
    expect_null(f$QE$components)
  }
})

test_that("joint Q allocations can be signed and reduce to marginal Q when independent", {
  X <- kronecker(matrix(1,2,1),diag(2))
  y <- c(1,2,-1,-2)
  out <- QE_components(X,c(0,0),y,diag(4),rep(c("a","b"),2))
  expect_equal(out$components$Q,out$joint_contributions$Q_contribution)
  W <- kronecker(diag(2),matrix(c(1,-.9,-.9,1),2))
  out <- QE_components(X,c(0,0),y,W,rep(c("a","b"),2))
  expect_true(any(out$joint_contributions$Q_contribution < 0))
  expect_equal(sum(out$joint_contributions$Q_contribution),as.numeric(crossprod(y,W%*%y)))
})

test_that("Matrix-backed test statistics produce numeric p-values", {
  W <- Matrix::Matrix(diag(2), sparse = FALSE)
  X <- matrix(1, 2, 1)
  qe <- QE_compute(X, 0, c(1, 2), W)
  qm <- QM(c(1, 2), W)
  expect_equal(qe$p, stats::pchisq(5, 1, lower.tail = FALSE))
  expect_equal(qm$p, stats::pchisq(5, 2, lower.tail = FALSE))
  expect_equal(f_test(qm, W[1, 1, drop = FALSE], 6)$p,
               stats::pf(5, 2, 4, lower.tail = FALSE))
})
