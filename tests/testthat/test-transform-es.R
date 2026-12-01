audit_correlation <- function(measure="COR") compute_es(data.frame(r=c(.2,.4),n=c(80,100)),
  measure=measure,design="independent_observations",input="correlation",r=r,n_total=n)

test_that("Fisher delta preserves semipartial variance and specialized distinctions", {
  raw <- compute_es(data.frame(r=c(.2,-.3),R2=c(.3,.4)),measure="SPCOR",design="ordinary_regression",
    input="correlation",r=r,r_squared=R2,n_total=100,predictors=3)
  direct <- compute_es(raw$original_data,measure="ZSPCOR",design="ordinary_regression",
    input="correlation",r=r,r_squared=R2,n_total=100,predictors=3)
  z <- transform_es(raw,"fisher_z")
  expect_equal(z$data$yi,direct$data$yi); expect_equal(z$data$vi,direct$data$vi)
  expect_equal(z$data$scale,rep("fisher_z_semipartial",2))
  expect_equal(transform_es(z,"inverse_fisher")$data$vi,raw$data$vi)
  pearson <- audit_correlation()
  delta <- transform_es(pearson,"fisher_z")
  expect_equal(delta$data$vi,1/(c(80,100)-1))
  expect_false(isTRUE(all.equal(delta$data$vi,audit_correlation("ZCOR")$data$vi)))
  expect_equal(delta$original_result,pearson)
  expect_null(delta$sampling_covariance)
})

test_that("scalar delta covariance is aligned and propagated analytically", {
  x <- audit_correlation()
  V <- matrix(c(x$data$vi[1],.002,.002,x$data$vi[2]),2,2)
  dimnames(V) <- list(x$data$effect_id,x$data$effect_id)
  z <- transform_es(x,"fisher_z",V=V[2:1,2:1])
  J <- diag(1/(1-x$data$yi^2))
  expect_equal(unname(z$sampling_covariance),J%*%unname(V)%*%J)
  expect_equal(z$data$vi,diag(J%*%unname(V)%*%J))
  expect_error(transform_es(x,"fisher_z",V=V*2),"diagonal")
  bad <- V; bad[1,2]<-100; bad[2,1]<-100
  expect_error(transform_es(x,"fisher_z",V=bad),"positive semidefinite")
  bad <- V; bad[1,2]<-.003
  expect_error(transform_es(x,"fisher_z",V=bad),"symmetric")
  dimnames(bad)<-list(c("x","y"),c("x","y"))
  expect_error(transform_es(x,"fisher_z",V=bad),"effect IDs")
})

test_that("multivariate transformations require and use joint uncertainty", {
  x <- audit_correlation(); V <- diag(x$data$vi); V[1,2]<-V[2,1]<-.002
  f <- function(y) c(y[1]-y[2], y[1]/y[2])
  jac <- function(y) rbind(c(1,-1),c(1/y[2],-y[1]/y[2]^2))
  expect_error(transform_es(x,f,jacobian=jac,target_scale=c("contrast","ratio")),"full covariance")
  z <- transform_es(x,f,jacobian=jac,V=V,target_scale=c("contrast","ratio"),output_ids=c("diff","ratio"))
  expect_equal(z$data$yi,f(x$data$yi))
  expect_equal(unname(z$sampling_covariance),jac(x$data$yi)%*%V%*%t(jac(x$data$yi)))
  expect_equal(z$data$effect_id,c("diff","ratio"))
  expect_error(transform_es(x,f,jacobian=function(y) matrix(1,1,2),V=V,target_scale="bad"),"Jacobian")
})

test_that("custom transforms and domain failures remain explicit", {
  x <- audit_correlation()
  square <- transform_es(x,function(y) y^2,derivative=function(y) 2*y,target_scale="r_squared")
  expect_equal(square$data$vi,4*x$data$yi^2*x$data$vi)
  expect_equal(as.data.frame(square),square$data)
  expect_error(transform_es(x,function(y) y^2,target_scale="r_squared"),"derivative")
  expect_error(transform_es(x,function(y) y^2,derivative=function(y) 2*y),"target_scale")
  zero <- compute_es(data.frame(r=0,n=100),measure="COR",design="independent_observations",input="correlation",r=r,n_total=n)
  z <- transform_es(zero,function(y) y^2,derivative=function(y) 2*y,target_scale="r_squared")
  expect_equal(z$data$status,"derivative_degenerate"); expect_true(is.na(z$data$vi))
  expect_equal(transform_es(zero,"log")$data$status,"domain_error")
  expect_error(transform_es(zero,"log",errors="stop"),"domain")
  x$data$yi[1] <- NA
  expect_equal(transform_es(x,"fisher_z")$data$status,c("input_unavailable","ok"))
  empty <- audit_correlation(); empty$data<-empty$data[FALSE,]
  expect_equal(nrow(transform_es(empty,"fisher_z")$data),0)
})

test_that("logit and log derivatives match independent variance formulas", {
  x <- compute_es(data.frame(events=c(12,20),n=c(50,80)),measure="PR",design="single_group",
    input="proportion_counts",events=events,n_total=n,zero_cell="none")
  l <- transform_es(x,"logit")
  expect_equal(l$data$vi,1/c(12,20)+1/c(38,60))
  expect_equal(transform_es(l,"inverse_logit")$data$vi,x$data$vi)
  l <- transform_es(x,"log")
  expect_equal(l$data$vi,1/c(12,20)-1/c(50,80))
  expect_equal(transform_es(l,"exp")$data$vi,x$data$vi)
  expect_equal(transform_es(x,"fisher_z")$data$status,rep("incompatible_scale",2))
})

test_that("audit fixes retain MD and separately diagnose display overflow", {
  x <- compute_es(data.frame(row=1),measure="MD",design="independent_groups",input="means_sd",
    m1=2,m2=1,sd1=0,sd2=0,n1=10,n2=10)
  expect_equal(x$data$yi,1); expect_equal(x$data$status,"variance_unavailable")
  h <- compute_es(data.frame(row=1),measure="HR",design="survival",input="reported_log_se",
    estimate=710,estimate_se=.1,adjustment="adjusted")
  expect_equal(h$data$status,"ok"); expect_equal(h$display$status,"numerical_failure")
  expect_equal(h$display$display_scale,"hazard_ratio")
  expect_equal(transform_es(h,"exp")$data$status,"numerical_failure")
})

test_that("rounding compatibility is separated from contradictions without invented inputs", {
  f <- function(r,R2,...) compute_es(data.frame(row=1),measure="SPCOR",design="ordinary_regression",
    input="correlation",r=r,r_squared=R2,predictors=1,n_total=100,...)
  expect_equal(f(.32,.10)$data$status,"invalid_input")
  x <- f(.32,.10,r_digits=2,r_squared_digits=2)
  expect_equal(x$data$status,"rounding_ambiguous"); expect_equal(x$data$yi,.32)
  expect_true(is.na(x$data$vi)); expect_equal(x$inputs$r_squared,.10)
  expect_equal(f(.5,.10,r_digits=2,r_squared_digits=2)$data$status,"invalid_input")
  expect_equal(f(.32,.10,r_digits="two",r_squared_digits=2)$data$status,"invalid_input")
  expect_equal(f(.3,.09,r_digits=2,r_squared_digits=2)$data$status,"ok")
})

test_that("inference cautions do not select rows and formulas are auditable", {
  x <- compute_es(data.frame(r=.2,R2=.3),measure="ZSPCOR",design="ordinary_regression",input="correlation",
    r=r,r_squared=R2,predictors=3,n_total=20)
  expect_setequal(x$inference_notes$code,c("semipartial_distribution","small_effective_sample"))
  expect_equal(x$data$status,"ok")
  expect_equal(x$provenance$variance_formula,"v_SPCOR/(1-r^2)^2")
  expect_equal(x$provenance$variance_basis,"first_order_delta")
  x <- compute_es(data.frame(row=1),measure="PR",design="single_group",input="proportion_counts",
    events="invalid",n_total=20,zero_cell="none")
  expect_equal(x$data$status,"invalid_input")
})

test_that("delta propagation retains points and isolates failed rows", {
  x <- audit_correlation()
  x$data$vi[1] <- NA_real_
  a <- transform_es(x,"fisher_z")
  expect_equal(a$data$status,c("variance_unavailable","ok"))
  expect_equal(a$data$yi[1],atanh(.2))
  # A separately supplied known covariance can supply the missing marginal.
  V <- diag(c(.02,x$data$vi[2]))
  expect_true(all(transform_es(x,"fisher_z",V=V)$data$status=="ok"))
  x <- audit_correlation(); x$data$yi[1] <- NA_real_
  a <- transform_es(x,"fisher_z",V=diag(x$data$vi))
  expect_true(all(is.na(a$sampling_covariance[1,])))
  expect_equal(a$sampling_covariance[2,2],a$data$vi[2])
  x <- audit_correlation()
  a <- transform_es(x,identity,derivative=function(y) Inf,target_scale="identity")
  expect_equal(a$data$yi,x$data$yi)
  expect_true(all(a$data$status=="numerical_failure"))
  h <- compute_es(data.frame(row=1),measure="HR",design="survival",input="reported_log_se",
    estimate=-1000,estimate_se=.1,adjustment="adjusted")
  expect_equal(h$display$status,"numerical_failure")
  expect_equal(transform_es(h,"exp")$data$status,"numerical_failure")
})

test_that("covariance scaling avoids an overflowing derivative outer product", {
  x <- audit_correlation()
  x$data$yi <- c(1e-200,2e-200); x$data$vi <- c(1e-300,2e-300)
  V <- diag(x$data$vi)
  a <- transform_es(x,"log",V=V)
  expect_true(all(a$data$status=="ok"))
  expect_equal(unname(diag(a$sampling_covariance))/1e100,c(1,.5))
  expect_equal(a$data$vi/1e100,c(1,.5))
})
