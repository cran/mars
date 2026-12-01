# Run from the source root: Rscript inst/compute-es/validation/covariance-check.R
# Outside the source tree, load an installed mars containing these routes.
if (dir.exists("R") && file.exists("DESCRIPTION")) pkgload::load_all(quiet=TRUE) else library(mars)
set.seed(9162026)
B <- 6000L
N <- 250L
results <- list()
record <- function(label, estimates, predicted) {
  empirical <- stats::cov(estimates)
  ratios <- c(diag(empirical)/diag(predicted), empirical[1,2]/predicted[1,2])
  if(any(!is.finite(ratios)) || any(abs(ratios-1)>.12)) stop(label, ": simulation discrepancy exceeds 12% tolerance")
  results[[length(results)+1L]] <<- data.frame(measure=label,variance1_ratio=ratios[1],
    variance2_ratio=ratios[2],covariance_ratio=ratios[3])
}
attach_joint <- function(x,dep,single=FALSE) {
  if(single) compute_es_covariance(x,"s",arm1="T",outcome_id=outcome,time_id="post",independent_arms=TRUE,
    independent_studies=TRUE,dependence=dep,same_participants=TRUE) else
    compute_es_covariance(x,"s","T","C",outcome,"post",TRUE,TRUE,dependence=dep,same_participants=TRUE)
}
dep <- data.frame(study_id="s",arm_id=c("T","C"),outcome1="x",time1="post",outcome2="y",time2="post")
# Independent raw normal arm samples, then empirical means/SDs and effects.
normal_draws <- function(mu,sd,rho) {
  Z<-matrix(rnorm(2*N),N,2)
  sweep(sweep(Z%*%chol(matrix(c(1,rho,rho,1),2)),2,sd,`*`),2,mu,`+`)
}
summary_draws <- t(replicate(B, {
  T<-normal_draws(c(4,5),c(2,3),.6); C<-normal_draws(c(2,3),c(1,2),.4)
  c(colMeans(T)-colMeans(C),apply(T,2,sd),apply(C,2,sd))
}))
dat<-data.frame(outcome=c("x","y"),m1=c(4,5),m2=c(2,3),s1=c(2,3),s2=c(1,2))
for(metric in c("SMD","GLASS")) {
  x<-compute_es(dat,measure=metric,design="independent_groups",input="means_sd",m1=m1,m2=m2,sd1=s1,sd2=s2,
    n1=N,n2=N,reference_group=2,variance_method="JOINT_DELTA")
  j<-dep;j$correlation<-c(.6,.4)
  predicted<-attach_joint(x,j)$sampling_covariance
  denominator<-if(metric=="SMD") sqrt((summary_draws[,3:4]^2+summary_draws[,5:6]^2)/2) else summary_draws[,5:6]
  estimates<-sweep(summary_draws[,1:2]/denominator,2,x$data$J,`*`)
  record(metric,estimates,predicted)
}
# Complete bivariate Bernoulli samples from explicit 2x2 multinomials.
N<-400L
binary_draws<-function(p,q,both) {
  cell<-rmultinom(B,N,c(both,p-both,q-both,1-p-q+both))
  cbind(cell[1,]+cell[2,],cell[1,]+cell[3,])/N
}
T<-binary_draws(.25,.30,.14);C<-binary_draws(.20,.25,.08)
dat<-data.frame(outcome=c("x","y"),e1=c(.25,.30)*N,b1=c(.75,.70)*N,e2=c(.20,.25)*N,b2=c(.80,.75)*N)
for(metric in c("PR","PLO","PLN","OR","RR","RD")) {
  single<-metric %in% c("PR","PLO","PLN")
  f<-switch(metric,PR=identity,RD=identity,PLO=qlogis,OR=qlogis,PLN=log,RR=log)
  x<-if(single) compute_es(dat,measure=metric,design="single_group",input="proportion_counts",events=e1,n_total=N,zero_cell="none") else
    compute_es(dat,measure=metric,design="independent_groups",input="binary_counts",events1=e1,non_events1=b1,events2=e2,non_events2=b2,zero_cell="none")
  j<-dep;j$joint_events<-round(c(.14,.08)*N);if(single) j<-j[1,,drop=FALSE]
  estimates<-if(single) f(T) else f(T)-f(C)
  record(metric,estimates,attach_joint(x,j,single)$sampling_covariance)
}
# Bivariate Poisson construction with a known shared component.
poisson_draws<-function(mu,common) {
  shared<-rpois(B,common)
  cbind(shared+rpois(B,mu[1]-common),shared+rpois(B,mu[2]-common))
}
T<-poisson_draws(c(400,500),100);C<-poisson_draws(c(200,300),50)
dat<-data.frame(outcome=c("x","y"),e1=c(400,500),e2=c(200,300))
x<-compute_es(dat,measure="IRR",design="independent_groups",input="incidence_counts",events1=e1,events2=e2,
  person_time1=1000,person_time2=800,zero_cell="none")
j<-dep;j$count_covariance<-c(100,50)
record("IRR",log(T/1000)-log(C/800),attach_joint(x,j)$sampling_covariance)
# Pearson and Fisher estimates from raw normal samples.
N<-250L
R<-matrix(c(1,.3,.4,.3,1,.5,.4,.5,1),3,3,dimnames=list(letters[1:3],letters[1:3]))
L<-chol(R)
rs<-t(replicate(B,{z<-matrix(rnorm(3*N),N,3)%*%L;S<-cor(z);c(S[1,2],S[1,3])}))
dat<-data.frame(v1="a",v2=c("b","c"),r=c(.3,.4))
for(metric in c("COR","ZCOR")) {
  x<-compute_es(dat,measure=metric,design="independent_observations",input="correlation",r=r,n_total=N)
  x<-compute_es_covariance(x,study_id="s",variable1=v1,variable2=v2,correlation_matrices=list(s=R),
    common_sample=TRUE,independent_studies=TRUE)
  record(metric,if(metric=="COR") rs else atanh(rs),x$sampling_covariance)
}
print(do.call(rbind,results),row.names=FALSE,digits=4)
cat("Seed 9162026; 6000 replications; ratios are empirical / plug-in model covariance.\n")
cat("These selected scenarios validate implementation, not universal small-sample performance.\n")
