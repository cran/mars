# Freeze the arm summary data from metabook::Senn2013 so regressions do not depend
# on external dataset updates. Reference results were checked against netmeta 3.7.0
# with identical input covariance and tau2, not its rounded contrast dataset.
senn2013_models <- local({
  cache <- NULL
  function() {
    if(!is.null(cache)) return(cache)
    arms <- read.csv(test_path('fixtures','senn2013-arms.csv'))
    basis <- network_arm_data(arms,'study','treatment',mean='mean',sd='sd',n='n')
    fit <- function(heterogeneity='common',tau2=NULL,adjust='holm') network_meta(basis$data,
      'study_id','treatment_1','treatment_2','effect','variance',reference='Placebo',
      observation_id='observation_id',sampling_covariance=basis$sampling_covariance,
      heterogeneity=heterogeneity,tau2=tau2,adjust=adjust,diagnostics=FALSE)
    cache <<- list(arms=arms,basis=basis,fit=fit,common=fit('none'),random=fit())
    cache
  }
})
