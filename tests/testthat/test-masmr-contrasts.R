contrast_fixture <- function(interaction=TRUE, robust=FALSE) {
  set.seed(7102)
  d<-data.frame(study=1:60,M=factor(rep(c('a','b'),30)),S=rnorm(60),vi=seq(.04,.12,length.out=60))
  d$yi<-.2+.3*d$S+.4*(d$M=='b')+.2*d$S*(d$M=='b')+rnorm(60,sd=.3)
  args<-list(data=d,methodology_mods='M',substantive_mods='S',formula=yi~1,
    studyID='study',variance='vi',varcov_type='univariate',structure='univariate',
    estimation_method='REML',interactions=if(interaction)'S:M' else NULL)
  if(robust) {args$robustID<-'study';args$robust_args<-list(type='CR2',inference='Satterthwaite')}
  do.call(masmr,args)
}
scenarios <- function() list(low=data.frame(S=-.5),high=data.frame(S=.5))

test_that('shared targets reproduce independent matrix contrasts and covariance', {
  f<-contrast_fixture(); m<-data.frame(M=c('a','b')); w<-c(.25,.75)
  a<-masmr_contrast(f,scenarios(),m,w)
  tt<-terms(~M+S+S:M)
  x0<-model.matrix(tt,data.frame(M=factor(c('a','b')),S=-.5))
  x1<-model.matrix(tt,data.frame(M=factor(c('a','b')),S=.5))
  L<-crossprod(w,x1-x0); b<-coef(f$joint); V<-vcov(f$joint)
  expect_equal(a$result$estimate,drop(L%*%b))
  expect_equal(a$result$std_error,sqrt(drop(L%*%V%*%t(L))))
  expect_equal(a$target$weights,w)
  # Shared covariance, not the sum of two marginal mean variances.
  expect_equal(a$covariance[3,3],a$covariance[1,1]+a$covariance[2,2]-2*a$covariance[1,2])
  expect_gt(abs(a$covariance[1,2]),0)
})

test_that('additive and single-profile contrasts have expected invariances', {
  f<-contrast_fixture(FALSE)
  a<-masmr_contrast(f,scenarios(),data.frame(M='a'))
  b<-masmr_contrast(f,scenarios(),data.frame(M=c('a','b')),c(.1,.9))
  expect_equal(a$result$estimate,unname(coef(f$joint)['S']))
  expect_equal(a$result$estimate,b$result$estimate)
  expect_equal(a$result$std_error,b$result$std_error)
  z<-masmr_contrast(f,scenarios(),data.frame(M=c('a','a')),c(1,3))
  expect_equal(z$result$estimate,a$result$estimate)
  expect_equal(z$result$std_error,a$result$std_error)
})

test_that('interaction contrasts respond to methodological targets', {
  f<-contrast_fixture()
  a<-masmr_contrast(f,scenarios(),data.frame(M='a'))
  b<-masmr_contrast(f,scenarios(),data.frame(M='b'))
  expect_equal(b$result$estimate-a$result$estimate,unname(coef(f$joint)['Mb:S']))
})

test_that('factor recoding preserves equivalent contrasts', {
  f<-contrast_fixture(); d<-f$analysis_data; d$M<-relevel(d$M,'b')
  g<-masmr(d,'M','S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',structure='univariate',interactions='S:M')
  m<-data.frame(M=c('a','b'))
  a<-masmr_contrast(f,scenarios(),m);b<-masmr_contrast(g,scenarios(),m)
  expect_equal(a$result$estimate,b$result$estimate,tolerance=1e-5)
  expect_equal(a$result$std_error,b$result$std_error,tolerance=1e-5)
})

test_that('nonlinear terms use fitted transformations', {
  f<-contrast_fixture();d<-f$analysis_data
  g<-masmr(d,'M','poly(S, 2)',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',structure='univariate')
  a<-masmr_contrast(g,scenarios(),data.frame(M='a'))
  xx<-model.matrix(g$prediction_spec$terms,model.frame(g$prediction_spec$terms,data.frame(S=c(-.5,.5),M=factor(c('a','a'),levels=c('a','b'))),xlev=g$prediction_spec$xlevels))
  expect_equal(a$result$estimate,drop((xx[2,]-xx[1,])%*%coef(g$joint)))
})

test_that('invalid targets and incompatible interactions are rejected', {
  f<-contrast_fixture();m<-data.frame(M=c('a','b'))
  expect_error(masmr_contrast(f,scenarios(),m,c(-1,2)),'target_weights')
  expect_error(masmr_contrast(f,scenarios(),m,c(0,0)),'target_weights')
  expect_error(masmr_contrast(f,list(a=data.frame(S=0),b=data.frame(T=1)),m),'substantive')
  expect_error(masmr_contrast(f,scenarios(),data.frame(M='new')),'new level')
  expect_error(masmr_contrast(f,scenarios(),m,level=1),'level')
  expect_error(masmr_contrast(f,scenarios(),m,inference='robust'),'robust')
  d<-f$analysis_data
  expect_error(masmr(d,'M','S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',interactions='S:S'),'interactions')
})

test_that('support flags retain requested weights including zero-weight rows', {
  f<-contrast_fixture();s<-list(low=data.frame(S=0),high=data.frame(S=100))
  expect_warning(a<-masmr_contrast(f,s,data.frame(M=c('a','b')),c(.2,.8)),'support')
  expect_equal(a$target$weights,c(.2,.8))
  expect_equal(a$support$flagged_share$flagged_target_weight,c(1,0)[match(a$support$flagged_share$scenario,c('high','low'))])
  expect_true(all(a$support$profiles$outside_range[a$support$profiles$scenario=='high']))
  expect_equal(nrow(a$support$methodology_groups),2L)
})

test_that('KH and modified KH use joint weights and residual df', {
  f<-contrast_fixture();X<-f$joint$design_matrix;W<-f$joint$weight_matrix
  r<-f$joint$effect_size-drop(X%*%coef(f$joint));df<-nrow(X)-ncol(X)
  q<-drop(crossprod(r,W%*%r))/df
  a<-masmr_contrast(f,scenarios(),data.frame(M='a'))
  b<-masmr_contrast(f,scenarios(),data.frame(M='a'),inference='KH')
  c<-masmr_contrast(f,scenarios(),data.frame(M='a'),inference='mKH')
  expect_equal(b$result$df,df)
  expect_equal(b$result$std_error,a$result$std_error*sqrt(q))
  expect_equal(c$result$std_error,a$result$std_error*sqrt(max(1,q)))
})

test_that('robust contrast df and covariance are calculated for the actual contrast', {
  f<-contrast_fixture(robust=TRUE)
  a<-masmr_contrast(f,scenarios(),data.frame(M=c('a','b')),c(.3,.7),inference='robust')
  L<-a$contrast_matrix;rb<-f$joint$robust
  expect_equal(a$result$std_error,sqrt(drop(L%*%rb$vcov%*%t(L))))
  expect_equal(a$result$df,robust_df_for_contrasts(rb$internals,L,rb$inference,rb$n_clusters,ncol(L)))
  expect_true(is.finite(a$result$df))
})

test_that('dependent formula fits preserve covariance and reject independent KH', {
  d<-contrast_fixture()$analysis_data
  d$study<-rep(1:30,each=2)
  f<-suppressWarnings(masmr(d,'M','S',formula=yi~1+(1|study),studyID='study',variance='vi',
    varcov_type='multilevel',structure='multilevel',interactions='S:M'))
  a<-masmr_contrast(f,scenarios(),data.frame(M=c('a','b')))
  L<-a$contrast_matrix
  expect_equal(a$result$std_error,sqrt(drop(L%*%vcov(f$joint)%*%t(L))))
  expect_equal(sum(a$support$methodology_groups$n_records),nrow(d))
  expect_error(masmr_contrast(f,scenarios(),data.frame(M='a'),inference='KH'),'independent')
})

test_that('missing combinations are distinct from unknown factor levels', {
  d<-contrast_fixture()$analysis_data
  d$B<-factor(ifelse(d$M=='a','x',sample(c('x','y'),nrow(d),replace=TRUE)))
  f<-masmr(d,c('M','B'),'S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',structure='univariate')
  expect_warning(a<-masmr_contrast(f,scenarios(),data.frame(M='a',B='y')),'support')
  expect_true(all(a$support$profiles$absent_combination))
  expect_equal(a$target$weights,1)
})

test_that('zero-weight unsupported rows do not cause a support warning', {
  f<-contrast_fixture();d<-f$analysis_data
  # Both levels valid; make S=0 unsupported in level b only.
  d$S[d$M=='b']<-d$S[d$M=='b']+20
  g<-masmr(d,'M','S',formula=yi~1,studyID='study',variance='vi',varcov_type='univariate',structure='univariate')
  expect_warning(a<-masmr_contrast(g,scenarios(),data.frame(M=c('a','b')),c(1,0)),NA)
  expect_equal(a$target$weights,c(1,0))
  expect_equal(a$support$flagged_share$flagged_target_weight,c(0,0))
})
