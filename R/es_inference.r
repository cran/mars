# Machine-readable variance provenance and non-exclusionary inference cautions.
es_variance_provenance <- function(data) {
  formulas <- c(MD="sd1^2/n1+sd2^2/n2",COR="(1-r^2)^2/(n_total-1)",
    ZCOR="1/(n_total-3)",PCOR="(1-r^2)^2/(n_total-predictors)",
    ZPCOR="1/(n_total-predictors-2)",
    SPCOR="((1-R2)^2+(R2-r^2)*(1-R2+r^2))/n_total",
    ZSPCOR="v_SPCOR/(1-r^2)^2",OR="1/a+1/b+1/c+1/d",
    RR="1/a-1/(a+b)+1/c-1/(c+d)",RD="p1*(1-p1)/n1+p2*(1-p2)/n2",
    PR="p*(1-p)/n_total",PLO="1/events+1/non_events",PLN="1/events-1/n_total",
    IRR="1/events1+1/events2",ROM="sd1^2/(n1*m1^2)+sd2^2/(n2*m2^2)",HR="estimate_se^2")
  formula <- unname(formulas[data$measure])
  smd <- data$measure %in% "SMD"
  formula[smd] <- ifelse(data$variance_method[smd]=="J2_LS",
    "J^2*(1/n1+1/n2+d^2/(2*(n1+n2)))","1/n1+1/n2+yi^2/(2*(n1+n2))")
  glass <- data$measure %in% "GLASS"
  formula[glass] <- ifelse(data$variance_method[glass]=="HET",
    "(sd_other/sd_reference)^2/(n_other-1)+1/(n_reference-1)+yi^2/(2*(n_reference-1))",
    ifelse(data$variance_method[glass]=="J2_LS","J^2*(1/n1+1/n2+d^2/(2*n_reference))",
      "1/n1+1/n2+yi^2/(2*n_reference)"))
  joint <- data$variance_method == "JOINT_DELTA"
  formula[joint & smd] <- "J^2*(sd1^2/n1+sd2^2/n2)/q+yi^2*sum(w_i^2*sd_i^4/(n_i-1))/(2*q^2); w_i=(n_i-1)/(n1+n2-2); q=sum(w_i*sd_i^2)"
  formula[joint & glass] <- "J^2*(sd1^2/n1+sd2^2/n2)/sd_reference^2+yi^2/(2*(n_reference-1))"
  kind <- rep("normal_theory_approximation",nrow(data))
  kind[data$measure %in% c("MD","RD","PR")] <- "plug_in_sampling_variance"
  kind[data$measure %in% c("OR","RR","PLO","PLN","IRR","ROM","SPCOR","ZSPCOR")] <- "first_order_delta"
  kind[data$measure %in% c("ZCOR","ZPCOR")] <- "specialized_fisher_variance"
  kind[joint] <- "joint_normal_summary_delta"
  kind[data$measure %in% "HR"] <- "reported_variance"
  data.frame(variance_formula=formula,variance_basis=kind,
    variance_available=is.finite(data$vi),stringsAsFactors=FALSE)
}

es_inference_notes <- function(data, inputs) {
  rows <- list()
  # Invalid reported types are handled by row diagnostics, not by these cautions.
  inputs <- lapply(inputs,function(x) if(is.numeric(x) && !is.factor(x)) x else rep(NA_real_,nrow(data)))
  add <- function(pick,code,message) {
    pick[is.na(pick)] <- FALSE
    if(any(pick)) rows[[length(rows)+1L]] <<- data.frame(effect_id=data$effect_id[pick],code=code,message=message)
  }
  k <- ifelse(data$measure %in% c("PCOR","ZPCOR","SPCOR","ZSPCOR"),inputs$predictors-1,0)
  add(data$measure %in% c("COR","ZCOR","PCOR","ZPCOR","SPCOR","ZSPCOR") & inputs$n_total-k<30,
    "small_effective_sample","Fewer than 30 effective observations: a screening flag, not a validity threshold; normal/delta intervals may have poor coverage.")
  add(data$measure %in% c("SPCOR","ZSPCOR"),"semipartial_distribution",
    "Semipartial variance depends on full-model R-squared under random-X normal theory. Fisher z is not variance stabilizing and does not guarantee normality.")
  add(data$measure %in% c("SMD","GLASS") & data$df<30,"small_standardizer_sample",
    "Standardizer df is below 30: exact bias correction does not make the variance or Wald interval exact.")
  add(data$measure %in% c("MD","ROM") & (inputs$n1<30 | inputs$n2<30),"small_arm_sample",
    "An arm has fewer than 30 observations: normal/delta interval coverage requires care; this is a screening heuristic.")
  binary <- data$measure %in% c("OR","RR","RD")
  sparse <- inputs$events1<5 | inputs$non_events1<5 | inputs$events2<5 | inputs$non_events2<5
  add(binary & sparse,"sparse_counts","An observed binomial cell is below 5: Wald/delta coverage may be poor; continuity corrections do not provide exact inference.")
  add(data$measure %in% c("PR","PLO","PLN") & (inputs$events<5 | inputs$n_total-inputs$events<5),
    "sparse_counts","An event/non-event count is below 5: inspect unavailable rows; filtering them can select on the observed outcome.")
  add(data$measure %in% "IRR" & (inputs$events1<5 | inputs$events2<5),"sparse_counts",
    "A Poisson event count is below 5: normal/delta inference may be inaccurate.")
  if(length(rows)) do.call(rbind,rows) else data.frame(effect_id=character(),code=character(),message=character())
}
