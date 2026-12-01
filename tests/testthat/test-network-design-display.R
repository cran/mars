design_display_fit <- function() {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04)
  network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
}

test_that("design tests have focused native output without changing results", {
  f <- design_display_fit()
  for(method in c("wald","conditional","ML")) {
    x <- network_design_incoherence(f,method=method,adjust="holm")
    expect_s3_class(x,"nma_design_incoherence")
    stored <- serialize(x,NULL)
    out <- capture.output(returned <- print(x,digits=3))
    expect_identical(returned,x)
    expect_identical(serialize(x,NULL),stored)
    expect_true(any(grepl("Global test",out,fixed=TRUE)))
    expect_true(any(grepl("Degrees of freedom for each local test: 1",out,fixed=TRUE)))
    expect_true(any(grepl("p_adjusted",out,fixed=TRUE)))
    expect_false(any(grepl("alternative_convergence|alternative_heterogeneity|estimable reason",out)))
    detail <- capture.output(print(x,detailed=TRUE))
    expect_true(any(grepl("estimable",detail,fixed=TRUE)))
    if(method!="conditional") {
      expect_true(any(grepl("alternative_convergence",detail,fixed=TRUE)))
      expect_true(any(grepl("alternative_heterogeneity",detail,fixed=TRUE)))
    }
  }
  x <- network_design_incoherence(f)
  expect_false(any(grepl("p_adjusted",capture.output(print(x)),fixed=TRUE)))
  expect_true(any(grepl("p_adjusted",capture.output(print(x,detailed=TRUE)),fixed=TRUE)))
})

test_that("display filtering keeps unavailable rows and adjustment family intact", {
  x <- network_design_incoherence(design_display_fit(),adjust="holm")
  x$local$estimable[2] <- FALSE
  x$local$reason[2] <- "Unavailable example"
  x$local$statistic[2] <- x$local$p_value[2] <- NA_real_
  stored <- serialize(x,NULL)
  out <- capture.output(print(x))
  expect_false(any(grepl("A vs C|Unavailable example",out)))
  expect_true(any(grepl("family size: 3",out,fixed=TRUE)))
  full <- capture.output(print(x,detailed=TRUE,estimable_only=FALSE))
  expect_true(any(grepl("A vs C",full,fixed=TRUE)))
  expect_true(any(grepl("Unavailable example",full,fixed=TRUE)))
  expect_identical(serialize(x,NULL),stored)
  x$local$estimable[] <- FALSE
  x$global$estimable <- FALSE
  out <- capture.output(print(x))
  expect_true(any(grepl("No estimable local",out,fixed=TRUE)))
  expect_true(any(grepl("global design-by-treatment test is not estimable",out,fixed=TRUE)))
})

test_that("summary remembers display choices and print overrides them", {
  x <- network_design_incoherence(design_display_fit())
  stored <- serialize(x,NULL)
  s <- summary(x,digits=3,detailed=TRUE,estimable_only=FALSE)
  expect_identical(capture.output(print(s)),
    capture.output(print(x,digits=3,detailed=TRUE,estimable_only=FALSE)))
  expect_identical(capture.output(print(s,digits=5,detailed=FALSE,estimable_only=TRUE)),
    capture.output(print(x,digits=5)))
  expect_identical(serialize(x,NULL),stored)
  expect_identical(s$global,x$global)
  expect_identical(s$local,x$local)
  expect_error(summary(x,digits=0),"digits")
  expect_error(print(x,detailed=NA),"detailed")
  expect_error(summary(x,detailed=1),"detailed")
  expect_error(summary(x,estimable_only=NA),"estimable_only")
  x$local$df <- c(1L,2L,1L)
  out <- capture.output(print(x))
  expect_false(any(grepl("Degrees of freedom for each local test",out,fixed=TRUE)))
  expect_true(any(grepl("statistic df",out,fixed=TRUE)))
})


test_that("single-stratum gamma and intervals match an analytical triangle", {
  f <- design_display_fit()
  for(method in c("wald","conditional","ML")) {
    x <- network_design_incoherence(f,method=method,adjust="holm")
    expect_equal(x$local$gamma,c(-.2,.2,-.2),tolerance=1e-8)
    expect_equal(x$local$se_gamma,rep(.2,3),tolerance=1e-8)
    expect_equal(x$local$ci_lower,x$local$gamma-qnorm(.975)*.2,tolerance=1e-8)
    expect_equal(x$local$ci_upper,x$local$gamma+qnorm(.975)*.2,tolerance=1e-8)
    expect_identical(x$local$contrast,c("B - A","C - A","C - B"))
    expect_equal(x$local_coefficients$gamma,x$local$gamma)
    expect_equal(x$local_coefficients$se_gamma,x$local$se_gamma)
    expect_equal(x$local$statistic,(x$local$gamma/x$local$se_gamma)^2,tolerance=1e-8)
    out <- capture.output(print(x,digits=3))
    heading <- if(method=="ML") "Symmetric side-splitting likelihood-ratio tests" else
      "Symmetric side-splitting Wald tests"
    expect_true(any(grepl(heading,out,fixed=TRUE)))
    expect_false(any(grepl("White (2015)",out,fixed=TRUE)))
    expect_true(any(grepl("ci_lower",out,fixed=TRUE)))
    expect_true(any(grepl("pointwise 95%",out,fixed=TRUE)))
    unadjusted <- network_design_incoherence(f,method=method)
    expect_equal(x$local$gamma,unadjusted$local$gamma)
    expect_equal(x$local$ci_lower,unadjusted$local$ci_lower)
    expect_equal(x$local$ci_upper,unadjusted$local$ci_upper)
  }
})

test_that("multi-arm gamma uses White's half shifts and the full covariance", {
  arms <- data.frame(s=c(rep("abc",3),rep("ab",2),rep("ac",2),rep("bc",2)),
    t=c("A","B","C","A","B","A","C","B","C"),
    m=c(0,.2,.5,0,.3,0,.6,0,.4),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd")
  f <- network_meta_coherent(z$data,"study_id","treatment_1","treatment_2",
    "effect","variance",reference="A",observation_id="observation_id",
    sampling_covariance=z$sampling_covariance,diagnostics=FALSE)
  d <- f$fit$data
  eligible <- d$study_id %in% c("abc","ab")
  shift <- c(A=-.5,B=.5,C=0)
  w <- eligible*(shift[d$treatment_2]-shift[d$treatment_1])
  A <- cbind(f$fit$design_matrix,w)
  W <- solve(f$fit$V)
  C <- solve(t(A)%*%W%*%A)
  beta <- C%*%t(A)%*%W%*%d$effect
  for(method in c("wald","conditional","ML")) {
    x <- network_design_incoherence(f,method=method)
    r <- x$local[x$local$comparison=="A vs B",]
    expect_equal(r$gamma,as.numeric(tail(beta,1)),tolerance=1e-8)
    expect_equal(r$se_gamma,unname(sqrt(tail(diag(C),1))),tolerance=1e-8)
  }
})

test_that("multiple strata retain separate gamma coefficients and joint tests", {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04,o="first")
  dd <- d; dd$s <- dd$s+9; dd$o <- "second"; dd$g <- dd$g*2
  f <- network_meta_coherent(rbind(d,dd),"s","a","b","g","v",outcome="o",
    treatment_effects="by_outcome",assume_independent=TRUE,diagnostics=FALSE)
  for(method in c("wald","conditional","ML")) {
    x <- network_design_incoherence(f,method=method)
    expect_true(all(x$local$df==2))
    expect_true(all(is.na(x$local$gamma)))
    r <- x$local_coefficients[x$local_coefficients$comparison=="A vs B",]
    expect_identical(r$stratum,c("o=first","o=second"))
    expect_equal(r$gamma,c(-.2,-.4),tolerance=1e-8)
    expect_equal(r$se_gamma,c(.2,.2),tolerance=1e-8)
    expect_equal(x$local$statistic[1],sum((r$gamma/r$se_gamma)^2),tolerance=1e-8)
    expect_true(any(grepl("Gamma coefficients by mean stratum",capture.output(print(x)),fixed=TRUE)))
  }
})

test_that("unavailable side splits retain missing gamma and interval fields", {
  d <- data.frame(s="one",a="A",b="B",g=.3,v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
  for(method in c("wald","conditional","ML")) {
    x <- network_design_incoherence(f,method=method)
    expect_false(x$local$estimable)
    expect_true(all(is.na(x$local[,c("gamma","se_gamma","ci_lower","ci_upper")])))
    expect_false(any(x$local_coefficients$estimable))
  }
})

test_that("refitted random-effects gamma covariance matches balanced analytical REML", {
  d <- data.frame(s=1:12,a=rep(c("A","A","B"),4),b=rep(c("B","C","C"),4),
    g=c(.2,.9,-.4,.4,.7,0,-.1,1.2,.5,.8,.2,.1),v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",heterogeneity="common",diagnostics=FALSE)
  X <- cbind(c(1,0,-1),c(0,1,1))[rep(1:3,4),]
  A <- cbind(X,as.numeric(d$a=="A" & d$b=="B"))
  C <- solve(crossprod(A)); beta <- as.numeric(C%*%crossprod(A,d$g))
  residual <- d$g-as.numeric(A%*%beta)
  sigma2 <- max(.04,sum(residual^2)/(nrow(A)-ncol(A)))
  x <- network_design_incoherence(f,method="wald")
  r <- x$local[x$local$comparison=="A vs B",]
  expect_equal(r$gamma,beta[3],tolerance=1e-7)
  expect_equal(r$se_gamma,sqrt(sigma2*C[3,3]),tolerance=1e-7)
  expect_equal(r$statistic,beta[3]^2/(sigma2*C[3,3]),tolerance=1e-7)
  expect_equal(r$ci_lower,beta[3]-qnorm(.975)*sqrt(sigma2*C[3,3]),tolerance=1e-7)
})
