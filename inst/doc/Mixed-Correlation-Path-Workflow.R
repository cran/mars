## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE,comment="#>")
library(mars)

## ----data---------------------------------------------------------------------
set.seed(205)
k <- 120
x <- rnorm(k)
binary <- factor(rep(c("no","yes"),k/2))
ordinal <- ordered(cut(x+rnorm(k),breaks=c(-Inf,-.7,0,.7,Inf),labels=1:4))
d <- data.frame(study=1:k,yi=.3*x+.2*(binary=="yes")+rnorm(k,sd=.4),
  vi=runif(k,.02,.08),x=x,binary=binary,ordinal=ordinal)
mixed <- mixed_corr_meta(d,moderators=c("x","binary","ordinal"),
  bootstrap=250,seed=12,cluster_id="study")
mixed$corr_matrix
mixed$method_matrix
mixed$pair_details
mixed$bootstrap_diagnostics

## ----latent, eval=FALSE-------------------------------------------------------
# latent <- mixed_corr_meta(d,moderators=c("x","binary","ordinal"),
#   correlation_scale="latent",weighting="inverse_variance",bootstrap=1000,
#   cluster_id="study",fallback="error",seed=12)

## ----path---------------------------------------------------------------------
fit <- path_model(mixed,"yi ~ x+binary+ordinal")
fit$fit_method
summary(fit)

## ----resampling---------------------------------------------------------------
boot <- path_model(mixed,"yi ~ x+binary+ordinal",se_method="bootstrap",
  se_draws=100,se_seed=14)
boot$se_diagnostics

## ----one-moderator------------------------------------------------------------
one <- mixed_corr_meta(d,moderators="x",bootstrap=100,seed=12)
one$varcov_matrix

