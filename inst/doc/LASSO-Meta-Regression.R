## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE,comment="#>")

## ----package------------------------------------------------------------------
library(mars)

## ----equivalent-interfaces----------------------------------------------------
controls <- list(lambda_grid=c(10,1,.1), folds=3, seed=2, selection="1se")
direct <- do.call(mars_lasso_univariate, c(list(
  data=teacher_expectancy, formula=yi~year+weeks,
  studyID="study", variance="vi"), controls))
main <- mars(teacher_expectancy, studyID="study", formula=yi~year+weeks,
  variance="vi", lasso=TRUE, lasso_args=controls)
stopifnot(identical(coef(main), coef(direct)),
  identical(main$cv, direct$cv),
  identical(predict(main), predict(direct)))
coef(main)

## ----univariate---------------------------------------------------------------
fit_uni <- mars_lasso_univariate(
  teacher_expectancy, yi ~ year + weeks, "study", "vi",
  lambda_grid=c(10,1,.1,.01), folds=3, seed=1
)
summary(fit_uni)
coef(fit_uni)
coef(fit_uni, standardized=TRUE)

## ----univariate-prediction----------------------------------------------------
predict(fit_uni, teacher_expectancy[1:4,c("year","weeks")])
fit_uni$path_diagnostics

## ----paths, fig.width=9, fig.height=4-----------------------------------------
old_par <- par(mfrow=c(1,2))
plot(fit_uni,type="cv")
plot(fit_uni,type="coefficients")
par(old_par)

## ----folds--------------------------------------------------------------------
fit_uni$fold_assignments
fit_uni$cv
head(fit_uni$fold_scores)
fit_uni$fold_diagnostics

## ----fixed-penalty------------------------------------------------------------
fit_fixed <- mars_lasso_univariate(
  teacher_expectancy, yi ~ year + weeks, "study", "vi",
  selection="fixed", lambda=.1, penalty_factor=c(year=0)
)
coef(fit_fixed)
fit_fixed$penalty_factor

## ----multilevel---------------------------------------------------------------
fit_ml <- mars_lasso_multilevel(
  school, effect ~ year + (1 | district/study), "district", "var",
  lambda_grid=c(1,.1,.01), folds=3, seed=2
)
summary(fit_ml)
predict(fit_ml,school[1:4,"year",drop=FALSE])

## ----correlation--------------------------------------------------------------
set.seed(11)
cor_data <- data.frame(
  id=1:18, N=120,
  b_a=seq(.1,.35,length.out=18)+rnorm(18,sd=.005),
  c_a=seq(.2,.4,length.out=18)+rnorm(18,sd=.005),
  c_b=seq(.3,.5,length.out=18)+rnorm(18,sd=.005),
  z=seq(-1,1,length.out=18)
)
fit_cor <- mars_lasso_multivariate(
  cor_data,"id","cor",sample_size="N",variable_names=c("b_a","c_a","c_b"),
  multivariate_covs=~z,lambda_grid=c(1,.1,.01),folds=3,seed=3
)
summary(fit_cor)

## ----correlation-matrices-----------------------------------------------------
first <- fit_cor$data[fit_cor$data$study==fit_cor$data$study[1],,drop=FALSE]
predict(fit_cor,first,type="working")
matrices <- predict(fit_cor,first,type="matrix",matrix_action="error")
matrices[[1]]
attr(matrices,"diagnostics")

## ----smd----------------------------------------------------------------------
smd_example <- data.frame(
  id=rep(1:15,each=2), pair=rep(c("a","b"),15), N=100,nt=50,nc=50,
  control_id="control", z=rep(seq(-1,1,length.out=15),each=2)
)
smd_example$yi <- rep(c(.1,.3),15)+.2*smd_example$z+.04*sin(1:30)
fit_smd <- mars_lasso_multivariate(
  smd_example,"id","smd",effectID="pair",sample_size="N",effectsize_name="yi",
  varcov_type="smd_shared_control",multivariate_covs=~z,
  lambda_grid=c(1,.1,.01),folds=3,seed=4
)
coef(fit_smd)

