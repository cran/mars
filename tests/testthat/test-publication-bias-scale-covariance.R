test_that("univariate scale-location selection conditions on the fitted variance", {
  dat <- bcg
  dat$year <- as.numeric(scale(dat$year))
  f<-mars(dat,formula=yi~1,scale_formula=~year,studyID="trial",variance="vi",
          varcov_type="univariate",structure="univariate",estimation_method="MLE")
  before<-f$invPsi
  e<-pb_extract_model_inputs(f)
  actual<-as.matrix(Matrix::bdiag(lapply(e$blocks,function(b)b$full_cov)))
  expect_false(e$estimate_tau)
  expect_equal(diag(actual),f$data$vi+as.numeric(f$est_values$Tau),tolerance=1e-10)
  expect_gt(diff(range(diag(actual)-f$data$vi)),1e-4)
  z<-publication_bias(f,method="beta_binomial",maxit=500)
  expect_false("tau2" %in% names(z$selection))
  expect_equal(z$covariance_mode,"fixed_mars_structure")
  expect_match(z$standard_error_note,"uncertainty is not propagated")
  expect_true(is.finite(z$objective))
  ctx<-profile_context(z)
  expect_equal(ctx$eval_obj(ctx$full_par),2*z$objective,tolerance=1e-9)
  expect_identical(f$invPsi,before)
})

test_that("multilevel scale covariance preserves study-specific components", {
  set.seed(746)
  d<-data.frame(study=rep(1:30,each=3),unit=1:90,
                x=rep(rep(0:1,each=15),each=3),v=.02)
  d$y<-rep(rnorm(30,0,rep(c(.1,.8),each=15)),each=3)+rnorm(90,0,.2)
  f<-suppressWarnings(mars(d,formula=y~1+(1|study/unit),
       scale_formula=list(study=~1+x,unit=~1),studyID="study",variance="v",
       varcov_type="multilevel",structure="multilevel",estimation_method="MLE"))
  e<-pb_extract_model_inputs(f)
  actual<-as.matrix(Matrix::bdiag(lapply(e$blocks,function(b)b$full_cov)))
  expect_equal(unname(actual),unname(as.matrix(solve(f$invPsi))),tolerance=1e-10)
  expect_gt(diff(range(f$est_values$Tau_by_study[,1])),.1)
  for(i in seq_along(e$blocks)) {
    expected<-diag(.02+f$est_values$Tau_by_study[i,2],3)+
      matrix(f$est_values$Tau_by_study[i,1],3,3)
    expect_equal(unname(e$blocks[[i]]$full_cov),unname(expected),tolerance=1e-9)
  }
  expect_error(publication_bias(f),"connected components larger than two")
  # Interleave rows, with the parent precision and designs permuted consistently.
  ix<-c(seq(3,90,3),seq(1,90,3),seq(2,90,3))
  f$data<-f$data[ix,];f$design_matrix<-f$design_matrix[ix,,drop=FALSE]
  f$invPsi<-f$invPsi[ix,ix]
  permuted<-pb_extract_model_inputs(f)
  for(i in seq_along(e$blocks))
    expect_equal(unname(permuted$blocks[[i]]$full_cov),
                 unname(e$blocks[[i]]$full_cov[c(3,1,2),c(3,1,2)]),tolerance=1e-9)
})

test_that("scale covariance extraction rejects missing or incompatible precision", {
  f<-list(invPsi=diag(c(2,3)))
  expect_equal(pb_scale_covariance_blocks(f,list(1L,2L),2L),
               list(matrix(.5),matrix(1/3)),tolerance=1e-12)
  f$invPsi<-NULL
  expect_error(pb_scale_covariance_blocks(f,list(1L,2L),2L),"fitted precision")
  f$invPsi<-diag(c(1,-1))
  expect_error(pb_scale_covariance_blocks(f,list(1L,2L),2L),"positive definite")
  f$invPsi<-matrix(c(1,.2,.2,1),2)
  expect_error(pb_scale_covariance_blocks(f,list(1L,2L),2L),"independent study blocks")
})
