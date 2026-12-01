hsmd_test_prep <- function(d, ...) hsmd_effect_sizes(d,mT,sdT,nT,mC,sdC,nC,...)
hsmd_test_fit <- function(d, ...) hsmd(d,mT,sdT,nT,mC,sdC,nC,study=Study,probs=.5,...)
hsmd_test_multi <- function() {
  d <- hsmd_example_1[rep(1:16,each=2),]
  d$Study <- rep(1:16,each=2); d$effect <- rep(1:2,16)
  d$N <- d$nT+d$nC; d$r2do <- .5
  d$mT <- d$mT+ifelse(d$effect==2,.5,0)
  d
}

test_that("HSMD formulas match independent calculations and preserve units", {
  d <- hsmd_example_1
  p <- hsmd_test_prep(d)
  sd <- sqrt(((d$nT-1)*d$sdT^2+(d$nC-1)*d$sdC^2)/(d$nT+d$nC-2))
  expected <- (d$mT-d$mC)/sd
  J <- 1-3/(4*(d$nT+d$nC-2)-1)
  expect_equal(p$effect_sizes$d,expected)
  expect_equal(p$effect_sizes$g,J*expected)
  expect_equal(p$effect_sizes$vg,J^2*(1/d$nT+1/d$nC+expected^2/(2*(d$nT+d$nC))))
  for(k in c(1e-8,1e8)) {
    dd <- d; dd[c("mT","mC","sdT","sdC")] <- dd[c("mT","mC","sdT","sdC")]*k
    expect_equal(hsmd_test_prep(dd)$effect_sizes,p$effect_sizes,tolerance=1e-10)
  }
})

test_that("quantiles have distinct labels and grouped scalar probabilities work", {
  d <- hsmd_example_1;d$group <- rep(c("a","b"),8)
  p <- hsmd_test_prep(d,probs=c(.251,.254))
  expect_equal(p$prob_names,c("25p1","25p4"))
  expect_false(isTRUE(all.equal(p$effect_sizes$d25p1,p$effect_sizes$d25p4)))
  expect_error(hsmd_test_prep(d,probs=c(.5,.5)),"distinct")
  one <- hsmd_test_prep(d,probs=.5,cv_by=group)
  expect_equal(dim(one$cv_benchmarks$treatment),c(2L,1L))
  expect_equal(unname(one$cv_benchmarks$treatment["a",1]),median(d$sdT[d$group=="a"]/abs(d$mT[d$group=="a"])))
  supplied <- hsmd_test_prep(d,probs=.5,cv_by=group,cv_benchmarks=one$cv_benchmarks)
  expect_equal(supplied$effect_sizes,one$effect_sizes)
  single <- hsmd_test_prep(d[d$group=="a",],probs=.5,cv_by=group)
  expect_equal(dim(single$cv_benchmarks$treatment),c(1L,1L))
})

test_that("missing SDs and unrelated missing data do not discard harmonized effects", {
  d <- hsmd_example_1;d$sdT[1] <- NA_real_
  f <- hsmd_test_fit(d)
  expect_equal(f$summary$n_effects,c(15,16))
  expect_equal(f$summary$n_studies,c(15,16))
  expect_true(is.finite(f$effect_sizes$d50[1]))
  expect_equal(f$summary$avwW[2],hsmd_avewithin(unlist(f$models$HSMD_50$Ss)))
  d$unrelated <- NA_real_
  expect_equal(hsmd_test_fit(d)$summary,f$summary)
  d$mod <- 1:16;d$mod[2]<-NA_real_
  g <- hsmd_test_fit(d,formula=~mod)
  expect_true(all(g$summary$n_effects[g$summary$method=="HSMD_50"]==15))
})

test_that("outcome covariance preserves g variance and transforms both axes", {
  d <- hsmd_test_multi()
  f <- hsmd_test_fit(d,structure="DIAG1",effectID=effect,sample_size=N,measure="g",estimation_method="MLE")
  p <- f$data; J <- 1-3/(4*(p$nT+p$nC-2)-1)
  for(label in c("SMD","HSMD_50")) {
    suffix <- if(label=="SMD") "" else "50"
    S <- f$models[[label]]$Ss[[1]]
    expect_equal(diag(S),p[[paste0("vg",suffix)]][1:2])
    ds <- p[[paste0("d",suffix)]][1:2]
    expected <- J[1]*J[2]*((1/p$nT[1]+1/p$nC[1])*.5+ds[1]*ds[2]*.5^2/(2*(p$nT[1]+p$nC[1])))
    expect_equal(S[1,2],expected)
  }
  d$nt <- 1000;d$nc <- 1000
  ff <- hsmd_test_fit(d,structure="DIAG1",effectID=effect,sample_size=N,measure="g",estimation_method="MLE")
  expect_equal(ff$summary,f$summary)
  expect_equal(ff$data$nt,d$nT)
  expect_equal(f$heterogeneity$component,rep(c("1","2"),2))
  incomplete <- d[-1,]
  incomplete$r2do[1] <- NA_real_
  single_fit <- hsmd_test_fit(incomplete,structure="DIAG1",effectID=effect,sample_size=N,measure="g",estimation_method="MLE")
  expect_equal(dim(single_fit$models$HSMD_50$Ss[[1]]),c(1L,1L))
  expect_equal(single_fit$summary$n_effects,rep(31,4))
  # Test the shared helper directly: a singleton study needs no correlation.
  singleton <- data.frame(Study=1,nt=20,nc=20,g=.3,vg=.08)
  S <- WithinVarCov(singleton,"g","Study",variance="vg")
  expect_equal(S[[1]],matrix(.08,1,1))
  expect_error(WithinVarCov(data.frame(Study=c(1,1),nt=c(20,30),nc=20,g=c(.3,.4),vg=.08,r2do=.5),"g","Study","vg"),"unequal overlap")
  expect_error(WithinVarCov(data.frame(Study=c(1,1),nt=20,nc=20,g=c(.3,.4),vg=.08),"g","Study","vg"),"r2do")
})

test_that("multilevel heterogeneity is separate from regression coefficients", {
  d <- hsmd_example_1;d$district<-rep(1:4,each=4);d$StudyID<-1:16
  f <- suppressWarnings(hsmd(d,mT,sdT,nT,mC,sdC,nC,study=district,probs=.5,structure="multilevel",formula=~1+(1|district/StudyID),estimation_method="MLE"))
  expect_s3_class(f, "hsmd")
  expect_equal(f$structure, "multilevel")
  expect_true(all(vapply(f$models, inherits, logical(1), what = "mars")))
  expect_true(all(vapply(f$models, function(x) identical(x$structure, "multilevel"), logical(1))))
  expect_true(all(is.na(f$summary$tau2)))
  expect_equal(f$heterogeneity$component,rep(c("district","StudyID"),2))
  expect_equal(f$heterogeneity$tau2[f$heterogeneity$method=="SMD"],diag(f$models$SMD$est_values$Tau))
})

test_that("invalid HSMD inputs fail instead of producing plausible numbers", {
  d <- hsmd_example_1
  bad <- d;bad$mT<-factor(bad$mT);expect_error(hsmd_test_prep(bad),"numeric")
  bad <- d;bad$sdT[1]<-Inf;expect_error(hsmd_test_prep(bad),"finite")
  bad <- d;bad$nC[1]<-2.5;expect_error(hsmd_test_prep(bad),"integers")
  bad <- d;bad$mT[1]<-0;expect_error(hsmd_test_prep(bad),"nonzero")
  bad <- d;bad$sdT<-0;bad$sdC<-0;expect_error(hsmd_test_prep(bad),"positive")
  bad <- d;bad$sdT<-NA_real_;expect_error(hsmd_test_prep(bad),"finite observed CVs")
  expect_error(hsmd_test_prep(d,cv_benchmarks=list(treatment=c(0,.5,1),control=c(.2,.5,1))),"positive")
})


test_that("shared-control covariance applies both Hedges corrections", {
  d <- data.frame(nt=c(30,40),nc=25,yi=c(.4,.6))
  original <- metric_pair_covariance(d,1,2,"smd","yi")
  J <- 1-3/(4*(d$nt+d$nc-2)-1)
  d$yi <- d$yi*J; d$.mars_smd_correction <- J
  expect_equal(metric_pair_covariance(d,1,2,"smd","yi"),original*prod(J))
})
