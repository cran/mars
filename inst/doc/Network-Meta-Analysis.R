## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE,comment="#>")
library(mars)

## ----contrast-data------------------------------------------------------------
d <- data.frame(id=paste0("i",1:18), study=rep(1:12,c(rep(2,6),rep(1,6))),
  a="A",b=c(rep(c("B","C"),6),rep(c("B","C"),3)),
  effect=c(.2,.5,.3,.7,.1,.6,.4,.8,.2,.4,.3,.6,.1,.5,.4,.8,.2,.6),variance=.04)
S <- diag(d$variance); dimnames(S)<-list(d$id,d$id)
for(ii in split(seq_len(nrow(d)),d$study)) if(length(ii)==2) S[ii,ii]<-matrix(c(.04,.015,.015,.04),2)
fit <- network_meta(d,"study","a","b","effect","variance",reference="A",
  observation_id="id",sampling_covariance=S,heterogeneity="common")
fit
network_league_table(fit)

## ----display-comparisons, eval=FALSE------------------------------------------
# summary(fit, comparisons="all")
# print(fit, comparisons="all")
# summary(fit, digits=3)
# print(summary(fit, digits=3), digits=5)

## ----reference----------------------------------------------------------------
reference_B <- network_meta(d,"study","a","b","effect","variance",reference="B",
  observation_id="id",sampling_covariance=S,heterogeneity="common")
stopifnot(isTRUE(all.equal(fit$effects$total,reference_B$effects$total,tolerance=1e-7)))

## ----multiplicity-------------------------------------------------------------
adjusted <- network_meta(d,"study","a","b","effect","variance",reference="A",
  observation_id="id",sampling_covariance=S,heterogeneity="common",adjust="holm")
adjusted$effects[,c("treatment_1","treatment_2","total","total_se",
  "total_p_value","total_p_adjusted")]
adjusted$adjustment

## ----arms---------------------------------------------------------------------
arms <- data.frame(study=rep(1:4,each=3),treatment=rep(c("A","B","C"),4),
  mean=c(0,.3,.6,0,.2,.5,0,.4,.7,0,.3,.5),sd=1,n=60)
a <- network_arm_data(arms,"study","treatment",mean="mean",sd="sd")
arm_fit <- network_meta(a$data,"study_id","treatment_1","treatment_2","effect","variance",
  observation_id="observation_id",sampling_covariance=a$sampling_covariance)
arm_fit$effects[,c("treatment_1","treatment_2","total","total_se")]

## ----multivariate-------------------------------------------------------------
Omega <- matrix(c(.04,.015,.015,.06),2,
  dimnames=list(c("d_B","d_C"),c("d_B","d_C")))
mv <- network_meta(d,"study","a","b","effect","variance",reference="A",
  model_type="multivariate",tau2=Omega,observation_id="id",sampling_covariance=S)
network_prediction_intervals(mv)

## ----multilevel---------------------------------------------------------------
sites <- data.frame(study=rep(1:8,each=4),site=rep(rep(1:2,each=2),8),
  a="A",b=rep(c("B","C"),16),effect=rep(c(.2,.5,.4,.7),8),variance=.04,
  id=paste0("site",1:32))
site_S <- diag(sites$variance);dimnames(site_S)<-list(sites$id,sites$id)
for(ii in split(seq_len(nrow(sites)),interaction(sites$study,sites$site)))
  site_S[ii,ii]<-matrix(c(.04,.01,.01,.04),2)
ml <- network_meta(sites,"study","a","b","effect","variance",model_type="multilevel",
  random_levels="site",tau2=c(study=.03,site=.02),
  observation_id="id",sampling_covariance=site_S)
predict(ml,data.frame(treatment_1="A",treatment_2="B"),interval="prediction",new_levels="site")

## ----network-summary-inference------------------------------------------------
summary(fit, inference="model", test="z", level=0.90)
robust_summary <- summary(adjusted, inference="robust", robust_type="CR2",
  test="Satterthwaite", level=0.90, comparisons="all")
robust_summary

# Extract total treatment-contrast intervals using the same inference settings.
confint(adjusted, type="contrasts", inference="robust", robust_type="CR2",
  test="Satterthwaite", level=0.90)

## ----network-model-satterthwaite----------------------------------------------
heterogeneous_data <- data.frame(
  study=1:9, a=rep(c("A","A","B"),3), b=rep(c("B","C","C"),3),
  effect=c(.1,.8,.4,.9,.2,-.3,-.4,.6,1.1), variance=.01
)
heterogeneous_fit <- network_meta(heterogeneous_data,"study","a","b",
  "effect","variance",reference="A",heterogeneity="common")
summary(heterogeneous_fit, inference="model", test="Satterthwaite")

## ----profile------------------------------------------------------------------
network_heterogeneity_profile(fit)

## ----assessment---------------------------------------------------------------
network_design_incoherence(fit)
network_nodesplit(fit)
network_influence(fit)$summary

## ----figures, fig.width=7, fig.height=5---------------------------------------
network_forest_plot(fit,prediction=TRUE)
network_contribution_heatmap(fit)

