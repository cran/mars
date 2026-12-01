# Complete the route registry from the same variance definitions used in results.
es_registry_details <- function(registry) {
  registry$optional <- ifelse(registry$input=="means_ci","ci_tolerance (default 1e-8)","")
  registry$required <- gsub(", ci_tolerance","",registry$required,fixed=TRUE)
  registry$default_correction <- ifelse(registry$measure %in% c("SMD","GLASS"),"hedges_exact","none")
  registry$default_variance_method <- ifelse(registry$measure=="GLASS","HET","LS")
  registry$analysis_scale <- es_family_scale(registry$measure)
  registry$analysis_scale[registry$measure=="SMD"] <- "standardized_mean_difference"
  registry$analysis_scale[registry$measure=="GLASS"] <- "standardized_mean_difference"
  registry$analysis_scale[registry$measure=="MD"] <- "raw_mean_difference"
  registry$variance_formula <- vapply(seq_len(nrow(registry)),function(i) {
    methods <- strsplit(registry$variance_methods[i],"; ",fixed=TRUE)[[1]]
    d <- data.frame(measure=registry$measure[i],variance_method=methods,vi=NA_real_)
    paste(paste0(methods,": ",es_variance_provenance(d)$variance_formula),collapse="; ")
  },"")
  registry$effect_direction <- ifelse(registry$measure %in% c("SMD","MD","GLASS","OR","RR","RD","IRR","ROM"),
    "Group 1 minus group 2, or log(group 1/group 2) for ratios",
    ifelse(registry$measure=="HR","Direction of the supplied reported log hazard ratio",
      ifelse(registry$measure %in% c("PR","PLO","PLN"),"Frequency of the designated event","Sign of the supplied correlation or signed regression t")))
  formulas <- c(COR="yi=r",ZCOR="yi=atanh(r)",OR="yi=log(a)-log(b)-log(c)+log(d)",
    RR="yi=log(a/(a+b))-log(c/(c+d))",RD="yi=a/(a+b)-c/(c+d)",
    PR="yi=events/n_total",PLO="yi=log(events)-log(n_total-events)",PLN="yi=log(events/n_total)")
  for(m in names(formulas)) registry$estimate_formula[registry$measure==m] <- formulas[m]
  for(i in which(registry$measure %in% c("PCOR","ZPCOR","SPCOR","ZSPCOR"))) {
    semi <- registry$measure[i] %in% c("SPCOR","ZSPCOR")
    reconstruction <- if(registry$input[i]=="correlation") "r=reported correlation" else
      if(semi) "r=t*sqrt((1-r_squared)/(n_total-predictors-1))" else "r=t/sqrt(t^2+n_total-predictors-1)"
    registry$estimate_formula[i] <- paste0(reconstruction,"; yi=",if(startsWith(registry$measure[i],"Z")) "atanh(r)" else "r")
  }
  smd <- registry$measure=="SMD"
  registry$estimate_formula[smd] <- paste0(registry$estimate_formula[smd],"; yi=J*d (J=1 for correction='none')")
  registry$reference[registry$measure=="MD"] <- "Cochrane Handbook, chapter 6, reconstruction of arm summaries; metafor escalc, MD"
  registry$source_locator[registry$measure=="MD"] <- "Measures for quantitative variables: MD; selected arm-summary reconstruction is documented in compute_es"
  registry$reference[registry$measure=="GLASS"] <- "Hedges (1981), Distribution theory for Glass's estimator of effect size and related estimators"
  registry$source_locator[registry$measure=="GLASS"] <- "Measures for quantitative variables: SMD1 (LS/LS2) and SMD1H; reference arm explicitly selected"
  registry$reference[registry$measure %in% c("COR","ZCOR")] <- "metafor escalc, Pearson correlation coefficients: COR and ZCOR"
  registry$reference[registry$measure %in% c("PCOR","ZPCOR","SPCOR","ZSPCOR")] <- "Aloe and Becker (2012); Aloe and Thompson (2013); Aloe (2014); metafor escalc partial and semipartial correlations"
  registry$reference[registry$measure %in% c("OR","RR","RD")] <- "metafor escalc, measures for dichotomous variables: odds ratios, risk ratios and risk differences"
  registry$reference[registry$measure %in% c("PR","PLO","PLN")] <- "metafor escalc, proportions and transformed proportions: PR, PLO and PLN"
  registry$reference[registry$measure=="IRR"] <- "metafor escalc, measures for event counts per time unit: IRR"
  registry$reference[registry$measure=="ROM"] <- "Hedges et al. (1999); Lajeunesse (2011); metafor escalc, ratio of means (uncorrected LS)"
  registry$reference[registry$measure=="HR"] <- "Reported log hazard ratio and its matching standard error; no effect reconstruction"
  family <- !registry$measure %in% c("SMD","MD","GLASS")
  registry$source_locator[family] <- paste0("escalc definition of ",registry$measure[family],"; native route formulas and eligibility in compute-es/FAMILIES.md")
  registry$source_locator[registry$measure=="HR"] <- "compute-es/FAMILIES.md: reported log HR and matching SE; the originating survival model supplies the estimate"
  registry$source_url[registry$measure=="HR"] <- NA_character_
  registry$method_version[registry$measure %in% c("SMD","GLASS") & registry$input %in% c("means_sd","means_se","means_ci")] <- "1.6.0"
  rownames(registry) <- NULL
  registry
}
