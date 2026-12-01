sens_scenarios <- function() list(A=data.frame(S=0),B=data.frame(S=1))
sens_bounds <- function(term='S:M',lower=-.1,upper=.1,scale='standardized_mean_difference') {
  masmr_bounds(setNames(rep(lower,length.out=length(term)),term),setNames(rep(upper,length.out=length(term)),term),
    meaning='Difference in methodological shifts',units='analysis units per contrast',
    justification='Prespecified synthetic validation scenario; not an empirical recommendation',
    source='Constructed data',status='stress_test',analysis_scale=scale)
}
sens_missing <- function() {
  d <- data.frame(study=1:18,S=rep(c(0,1,0),each=6),M=rep(c(0,0,1),each=6),vi=.0075)
  d$yi <- .2+.15*d$S-.05*d$M+rep(c(-.02,-.01,0,0,.01,.02),3)
  masmr(d,'M','S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',
    structure='univariate',measure='SMD',tau2=0)
}

test_that('missing interaction yields exact target-specific bounds and known covariance intervals', {
  f <- sens_missing(); dep <- masmr_departures(~S:M); b <- sens_bounds()
  expect_equal(b$table$term,'S:M')
  for(m in c(0,1,.75)) {
    z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=c(0,1)),dep,b,c(1-m,m),
      covariance='known',total_covariance=diag(.0075,18))
    expect_equal(z$result$estimate,.15,tolerance=1e-12)
    expect_equal(z$result$std_error,.05,tolerance=1e-12)
    expect_equal(drop(z$distortion),-m,tolerance=1e-12)
    expect_equal(z$result$point_low,.15-m*.1)
    expect_equal(z$result$conf_high,.15+qnorm(.975)*.05+m*.1)
    expect_equal(z$result$expanded_estimable,m==0)
    expect_equal(z$target$weights,c(1-m,m))
  }
})

test_that('scientific calibration is retained and asymmetric ranges use correct signs', {
  b <- masmr_bound_difference('S:M',c(.2,.6),c(.6,1.2),divisor=10,
    meaning='Difference in assessor shifts',units='SMD per category contrast',
    justification='Hypothetical elicitation using a fixed reference SD of ten',
    source='Illustrative panel',status='elicited',analysis_scale='standardized_mean_difference')
  expect_equal(b$table$lower,0);expect_equal(b$table$upper,.1)
  expect_equal(b$calibration$divisor,10)
  a <- masmr_sensitivity(sens_missing(),sens_scenarios(),data.frame(M=1),masmr_departures(~S:M),b)
  expect_equal(a$result$point_low,.15);expect_equal(a$result$point_high,.25)
  expect_equal(a$result$conf_low,.15-qnorm(.975)*.05)
})

test_that('bounds reject absent rationale, misnamed terms, and wrong analysis scales', {
  expect_error(masmr_bounds(c(x=-1),c(y=1),'a','b','c','d','stress_test','e'),'named')
  expect_error(masmr_bounds(c(x=-1),c(x=1),'a','b','','d','stress_test','e'),'nonempty')
  f <- sens_missing();d <- masmr_departures(~S:M)
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),d,sens_bounds('wrong')),'terms')
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),d,sens_bounds(scale='log_odds_ratio')),'analysis_scale')
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),d,sens_bounds(),covariance='known',total_covariance=diag(-1,18)),'Covariance')
})

sens_multi <- function(measures=c(a='SMD',b='OR'),cor=.4,units=NULL,robust=FALSE) {
  set.seed(901)
  d <- data.frame(study=rep(1:24,each=2),outcome=factor(rep(c('a','b'),24)),
    S=rep(rnorm(24),each=2),M=rep(rnorm(24),each=2),vi=rep(c(.02,.04),24))
  d$yi <- .2+.3*d$S+.1*d$M+as.numeric(d$outcome=='b')*.2+rnorm(48,sd=.2)
  V <- as.matrix(Matrix::bdiag(rep(list(matrix(c(.02,cor*sqrt(.02*.04),cor*sqrt(.02*.04),.04),2)),24)))
  f <- masmr(d,'M','S',outcome='outcome',effectsize_name='yi',studyID='study',variance='vi',
    varcov_type='multilevel',structure='UN',measure=measures,units=units,sampling_covariance=V,
    estimation_method='REML',tau2=diag(c(.03,.05)),robustID=if(robust)'study' else NULL)
  list(fit=f,V=V)
}

test_that('different multivariate measures preserve outcome designs, sampling covariance and target covariance', {
  a <- sens_multi(); f <- a$fit
  z <- masmr_contrast(f,sens_scenarios(),data.frame(M=0))
  expect_equal(nrow(z$result),2L)
  expect_equal(f$measure_info$analysis_scale,c('standardized_mean_difference','log_odds_ratio'))
  X <- f$joint$design_matrix;W <- f$joint$weight_matrix
  A <- solve(crossprod(X,W%*%X),crossprod(X,W))
  expect_equal(as.numeric(coef(f$joint)),unname(drop(A%*%f$joint$effect_size)),tolerance=1e-10)
  expect_equal(z$covariance,z$contrast_matrix%*%solve(crossprod(X,W%*%X))%*%t(z$contrast_matrix))
  expect_equal(as.matrix(Matrix::bdiag(lapply(f$joint$Ss,as.matrix))),a$V)
  expect_error(masmr_contrast(f,sens_scenarios(),data.frame(M=0),inference='KH'),'independent')
  expect_error(masmr_contrast(f,sens_scenarios(),data.frame(M=0),outcome='other'),'Unknown')
})

test_that('multivariate departures are outcome-specific with independent scale bounds', {
  f <- sens_multi()$fit
  b <- sens_bounds(c('a::S:M','b::S:M'),lower=c(-.1,-log(1.2)),upper=c(.1,log(1.2)),
    scale=c('standardized_mean_difference','log_odds_ratio'))
  z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M,TRUE),b)
  expect_equal(nrow(z$result),2L)
  expect_equal(dim(z$outcomes$a$distortion),c(1L,2L))
  expect_equal(z$outcomes$a$bounds$table$upper,c(.1,log(1.2)))
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=0),masmr_departures(~S:M),sens_bounds()),'Mixed measures')
})

test_that('generic multivariate MD and Fisher z are accepted without implicit transformations', {
  expect_error(sens_multi(c(a='MD',b='ZCOR')),'MD requires')
  a <- sens_multi(c(a='MD',b='ZCOR'),units=c(a='IQ points',b='Fisher z'))
  expect_equal(a$fit$measure_info$analysis_scale,c('raw_mean_difference','fisher_z'))
  expect_equal(a$fit$joint$effect_size,a$fit$analysis_data$yi)
  z <- masmr_contrast(a$fit,sens_scenarios(),data.frame(M=0))
  expect_equal(z$result$outcome,c('a','b'))
})

test_that('multilevel sensitivity respects correlated sampling and random effects', {
  set.seed(120)
  d <- data.frame(study=rep(1:18,each=3),S=rnorm(54),M=rnorm(54),vi=.04)
  d$yi <- .1+.25*d$S-.1*d$M+rep(rnorm(18,sd=.3),each=3)+rnorm(54,sd=.2)
  V <- as.matrix(Matrix::bdiag(rep(list(matrix(.012,3,3)+diag(.028,3)),18)))
  f <- masmr(d,'M','S',formula=yi~1+(1|study),studyID='study',variance='vi',
    varcov_type='multilevel',structure='multilevel',measure='RR',sampling_covariance=V,tau2=.09)
  b <- sens_bounds(scale='log_risk_ratio')
  z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M),b)
  expect_true(is.finite(z$result$std_error))
  expect_equal(z$result$inference_status,'approximate')
  yy <- f$joint$effect_size-.1*f$analysis_data$S*f$analysis_data$M
  g <- f$refit(yy)
  expect_equal(g$effect_size,yy)
  expect_equal(as.matrix(Matrix::bdiag(g$Ss)),V)
  grid <- matrix(c(-.1,0,.1),ncol=1,dimnames=list(NULL,'S:M'))
  ref <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M),b,covariance='refit',grid=grid)
  expect_equal(ref$result$interval_scope,'finite_grid')
  expect_equal(ref$result$conf_low,min(ref$grid$conf_low))
  expect_equal(ref$result$conf_high,max(ref$grid$conf_high))
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=0),masmr_departures(~S:M),b,inference='KH',grid=grid),'independent')
})

test_that('finite grids retain declaration, recompute KH scale and do not claim continuum coverage', {
  f <- sens_missing();g <- matrix(c(-.1,0,.1),ncol=1,dimnames=list(NULL,'S:M'))
  z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),masmr_departures(~S:M),sens_bounds(),
    inference='mKH',grid=g)
  expect_equal(nrow(z$grid),3L)
  expect_equal(z$result$interval_scope,'finite_grid')
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),masmr_departures(~S:M),sens_bounds(),covariance='refit'),'grid')
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=1),masmr_departures(~S:M),sens_bounds(),covariance='refit',grid=g*3),'outside')
})

test_that('curvature contamination and pure-method target cancellation are distinct', {
  d <- data.frame(study=1:30,M=seq(-1,1,length.out=30),vi=.0075)
  d$S <- d$M^2+.15*rep(c(-1,1),15)
  d$yi <- .2+.05*d$M+.15*d$S+.2*d$M^2
  f <- masmr(d,'M','S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',measure='SMD',tau2=0)
  b <- sens_bounds('I(M^2)',lower=.2,upper=.2)
  z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=0),masmr_departures(~I(M^2)),b)
  expect_equal(unname(drop(z$target_departure)),0)
  expect_equal(z$result$estimate,.313730796159099,tolerance=1e-12)
  expect_equal(z$result$point_low,.15,tolerance=1e-12)
  expect_true(z$estimable)
})

test_that('outcome refits preserve metadata and full multivariate sampling blocks', {
  a <- sens_multi();f <- a$fit
  g <- f$refit(f$joint$effect_size-.03*f$analysis_data$M*f$analysis_data$S)
  expect_equal(as.matrix(Matrix::bdiag(g$Ss)),a$V)
  expect_equal(dim(g$design_matrix),dim(f$joint$design_matrix))
  expect_equal(colnames(g$design_matrix),colnames(f$joint$design_matrix))
})

test_that('null-direction bound and bounded normal calibration match exact example', {
  z <- masmr_sensitivity(sens_missing(),sens_scenarios(),data.frame(M=1),masmr_departures(~S:M),
    sens_bounds(),covariance='known',total_covariance=diag(.0075,18))
  expect_equal(z$result$undetectable_shift_bound,.1)
  expect_equal(z$result$interval_change_multiplier,.520018007729971,tolerance=1e-8)
  half <- (z$result$bounded_normal_high-z$result$bounded_normal_low)/2
  expect_equal(pnorm((half-.1)/.05)+pnorm((half+.1)/.05)-1,.95,tolerance=1e-5)
})

test_that('mixed-outcome family retains joint covariance and explicit Bonferroni level', {
  f <- sens_multi()$fit
  b <- sens_bounds(c('a::S:M','b::S:M'),scale=c('standardized_mean_difference','log_odds_ratio'))
  a <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M,TRUE),b,adjustment='bonferroni')
  expect_equal(a$component_level,.975)
  expect_equal(dim(a$baseline_contrast_covariance),c(2L,2L))
  expect_equal(a$adjustment,'bonferroni')
})

test_that('UN covariance parameters follow all fixed coefficients with moderators', {
  par <- c(rep(12,6),.2,.1,.3)
  expected <- matrix(c(.04,.02,.02,.10),2)
  expect_equal(correlation_structures(par,q_r=2,q_f=6,structure='UN'),expected)
  expect_equal(correlation_export(par,q_r=2,q_f=6,structure='UN'),expected)
  der <- tau_derivative_mats(par,6,2,'UN')
  expect_true(all(vapply(der,function(x)any(abs(x)>1e-7),logical(1))))
})

test_that('robust covariance and actual contrast df are recomputed at candidate departures', {
  f <- sens_multi(robust=TRUE)$fit
  b <- sens_bounds(c('a::S:M','b::S:M'),scale=c('standardized_mean_difference','log_odds_ratio'))
  grid <- matrix(c(-.1,-.1,0,0,.1,.1),ncol=2,byrow=TRUE,
                 dimnames=list(NULL,c('a::S:M','b::S:M')))
  z <- masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M,TRUE),b,
    covariance='refit',inference='robust',grid=grid,threshold=c(a=.05,b=log(1.1)))
  expect_true(all(is.finite(z$outcomes$a$grid$df)))
  expect_true(all(z$outcomes$a$grid$df>0))
  expect_equal(z$result$threshold,c(.05,log(1.1)))
  expect_gt(diff(range(z$outcomes$a$grid$std_error)),0)
  expect_error(masmr_sensitivity(f,sens_scenarios(),data.frame(M=.5),masmr_departures(~S:M,TRUE),b,
                               inference='robust',grid=grid),'requires')
})
