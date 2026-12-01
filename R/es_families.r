# Native family calculations. Formula specification: inst/compute-es/FAMILIES.md.
es_family_registry <- function(template) {
  rows <- list()
  add <- function(measure,input,design,required,formula,assumptions) {
    z <- template[1,,drop=FALSE]
    z$measure <- measure; z$input <- input; z$design <- design
    z$route_id <- paste0(tolower(measure),".",input,".v1")
    z$required <- required; z$estimate_formula <- formula
    z$variance_methods <- "LS"; z$assumptions <- assumptions
    z$reference <- "metafor escalc reference; family-specific formulas in FAMILIES.md"
    z$source_url <- "https://wviechtb.github.io/metafor/reference/escalc.html"
    z$source_locator <- paste(measure,"definition and LS variance")
    z$method_version <- "1.3.0"
    rows[[length(rows)+1L]] <<- z
  }
  for(m in c("COR","ZCOR")) add(m,"correlation","independent_observations","r, n_total",
    "COR: yi=r; ZCOR: yi=atanh(r)","Independent bivariate-normal observations; Pearson correlation; no correction for attenuation")
  for(m in c("PCOR","ZPCOR","SPCOR","ZSPCOR")) {
    semi <- m %in% c("SPCOR","ZSPCOR")
    req <- if(semi) ", r_squared" else ""
    assumption <- "Ordinary OLS with intercept and independent normal observations; predictors counts focal predictor plus controls, excluding intercept; adjustment sets must be comparable"
    if(semi) assumption <- paste(assumption,"; random-X multivariate-normal LS variance; Fisher transform is not variance stabilizing")
    add(m,"correlation","ordinary_regression",paste0("r, n_total, predictors",req),
      "Reported (semi)partial r; apply atanh for Z measure",assumption)
    add(m,"regression_t","ordinary_regression",paste0("t, df, n_total, predictors",req),
      if(semi) "r=t*sqrt((1-R2)/(n-predictors-1))" else "r=t/sqrt(t^2+n-predictors-1)",assumption)
  }
  for(m in c("OR","RR","RD")) add(m,"binary_counts","independent_groups",
    "events1, non_events1, events2, non_events2, zero_cell",
    "OR: log odds ratio; RR: log risk ratio; RD: risk1-risk2",
    "Independent binomial arms; unadjusted contrast; zero-cell policy explicit; OR/RR yi are on log scale")
  for(m in c("PR","PLO","PLN")) add(m,"proportion_counts","single_group",
    "events, n_total, zero_cell","PR: p; PLO: logit(p); PLN: log(p)",
    "Independent Bernoulli observations; Wald/delta-method variance; boundary policy explicit")
  add("IRR","incidence_counts","independent_groups","events1, events2, person_time1, person_time2, zero_cell",
    "yi=log(events1/person_time1)-log(events2/person_time2)",
    "Independent Poisson counts; positive comparable person-time exposures; no overdispersion adjustment")
  for(input in c("means_sd","means_se","means_ci")) {
    req <- template$required[match(input,template$input)]
    add("ROM",input,"independent_groups",req,"yi=log(m1)-log(m2)",
      "Positive arithmetic means on a meaningful ratio scale; independent arms; LS delta-method variance; no small-sample bias correction")
  }
  add("HR","reported_log_se","survival","estimate, estimate_se, adjustment",
    "yi=reported log hazard ratio; vi=reported SE(log HR)^2",
    "Reported log hazard ratio and matching model-based or robust SE; proportional-hazards interpretation; adjustment status explicitly retained; no reconstruction from crude risks")
  do.call(rbind,rows)
}

es_compute_family <- function(row, correction, variance_method, conf_level, registry) {
  out <- es_empty_row()
  fail <- function(status,message) { out$status <- status; out$message <- message; out }
  route <- match(paste(row$measure,row$input),paste(registry$measure,registry$input))
  if(is.na(route)) return(fail("unsupported","Unknown measure/input combination; see es_methods()."))
  if(is.na(row$design) || row$design != registry$design[route])
    return(fail("incompatible_design",paste("This route requires design=",registry$design[route])))
  if(correction != "none" || variance_method != "LS")
    return(fail("incompatible_design","This family requires correction='none' and variance_method='LS'."))
  required <- strsplit(registry$required[route],", ",fixed=TRUE)[[1]]
  if(row$input == "means_ci") required <- c(required,"ci_tolerance")
  absent <- required[vapply(row[required],is.na,logical(1))]
  if(length(absent)) return(fail("missing_input",paste("Required:",paste(absent,collapse=", "))))
  numeric_required <- setdiff(required,c("zero_cell","adjustment","se_type","ci_method"))
  bad <- numeric_required[!vapply(row[numeric_required],function(x) is.numeric(x) && !is.factor(x) && is.finite(x),logical(1))]
  if(length(bad)) return(fail("invalid_input",paste("Finite numeric values required:",paste(bad,collapse=", "))))
  integer_counts <- function(x) all(is.finite(x) & x>=0 & x==floor(x))
  m <- row$measure; vi <- NA_real_
  if(m %in% c("COR","ZCOR","PCOR","ZPCOR","SPCOR","ZSPCOR")) {
    n <- row$n_total
    if(!integer_counts(n) || n<2) return(fail("invalid_input","n_total must be an integer >= 2."))
    partial <- !m %in% c("COR","ZCOR")
    semi <- m %in% c("SPCOR","ZSPCOR")
    if(partial) {
      k <- row$predictors
      if(!integer_counts(k) || k<1 || n-k-1<=0) return(fail("invalid_input","predictors must count all slopes; residual df=n_total-predictors-1 must be positive."))
      nu <- n-k-1; out$df <- nu
      if(row$input=="regression_t" && row$df != nu) return(fail("incompatible_design","Regression t requires df=n_total-predictors-1 (ordinary OLS, not robust or clustered t)."))
    }
    if(semi && (row$r_squared<0 || row$r_squared>=1)) return(fail("invalid_input","Full-model unadjusted R-squared must be in [0,1)."))
    rr <- row$r
    if(row$input=="regression_t") {
      if(semi) rr <- row$t*sqrt((1-row$r_squared)/nu) else {
        scale <- max(abs(row$t),sqrt(nu))
        rr <- (row$t/scale)/sqrt((row$t/scale)^2+nu/scale^2)
      }
    }
    if(!is.finite(rr) || abs(rr)>1) return(fail("invalid_input","Correlation must be in [-1,1]."))
    if(semi) {
      if(any(vapply(row[c("r_digits","r_squared_digits")],function(x)
        !is.na(x) && (!is.numeric(x) || is.factor(x)),logical(1))))
        return(fail("invalid_input","Reporting digits must be numeric integers."))
      precision <- c(row$r_digits,row$r_squared_digits)
      if(any(!is.na(precision) & (!is.finite(precision) | precision<0 | precision>15 | precision!=floor(precision))))
        return(fail("invalid_input","Reporting digits must be integers from 0 through 15."))
      inconsistent <- rr^2>row$r_squared+1e-12 || (k==1 && abs(rr^2-row$r_squared)>1e-10)
      if(inconsistent) {
        if(row$input=="correlation" && any(!is.na(precision))) {
          half <- ifelse(is.na(precision),0,.5*10^(-precision))
          interval <- pmax(-1,pmin(1,rr+c(-1,1)*half[1]))
          squared <- c(if(prod(interval)<=0) 0 else min(interval^2),max(interval^2))
          R2_interval <- pmax(0,pmin(1,row$r_squared+c(-1,1)*half[2]))
          feasible <- squared[1]<=R2_interval[2] && (k!=1 || squared[2]>=R2_interval[1])
          if(feasible) {
            out$yi <- if(startsWith(m,"Z") && abs(rr)<1) atanh(rr) else if(!startsWith(m,"Z")) rr else NA_real_
            out$note <- "Reported rounding intervals admit coherent values; original r and R-squared were not replaced."
            return(fail("rounding_ambiguous","Compatible with declared rounding, but exact summaries are inconsistent. Point retained; refine inputs or examine a rounding sensitivity analysis before assigning a variance."))
          }
        }
        return(fail("invalid_input","Semipartial r squared must not exceed full-model R-squared, and must equal it for one predictor; declared rounding does not resolve the discrepancy."))
      }
    }
    if(abs(rr)==1) {
      if(!startsWith(m,"Z")) out$yi <- rr
      return(fail("variance_unavailable","Perfect correlation has no usable Wald variance or finite Fisher-z estimate."))
    }
    yi <- if(startsWith(m,"Z")) atanh(rr) else rr
    out$yi <- yi
    if((!partial && n<=3) || (partial && m=="ZPCOR" && n-k-2<=0))
      return(fail("variance_unavailable","Insufficient effective sample size for this correlation variance."))
    vi <- switch(m,COR=(1-rr^2)^2/(n-1),ZCOR=1/(n-3),
      PCOR=(1-rr^2)^2/(n-k),ZPCOR=1/(n-k-2),
      SPCOR=((1-row$r_squared)^2+(row$r_squared-rr^2)*(1-row$r_squared+rr^2))/n,
      ZSPCOR=(((1-row$r_squared)^2+(row$r_squared-rr^2)*(1-row$r_squared+rr^2))/n)/(1-rr^2)^2)
  } else if(m %in% c("OR","RR","RD","PR","PLO","PLN","IRR")) {
    if(!row$zero_cell %in% c("none","add_half")) return(fail("invalid_input","zero_cell must be 'none' or 'add_half'."))
    if(m %in% c("RD","PR") && row$zero_cell != "none") return(fail("incompatible_design","Raw proportions and risk differences use zero_cell='none'; no pseudo-counts are applied."))
    if(m %in% c("OR","RR","RD")) {
      cells <- c(row$events1,row$non_events1,row$events2,row$non_events2)
      if(!integer_counts(cells) || any(c(sum(cells[1:2]),sum(cells[3:4]))<=0) || !is.finite(sum(cells)))
        return(fail("invalid_input","Binomial cells must be nonnegative integers with positive finite arm totals."))
      if((m %in% c("OR","RR") && cells[1]==0 && cells[3]==0) || (m=="OR" && cells[2]==0 && cells[4]==0))
        return(fail("uninformative","Both arms have no events (or no non-events for OR); no artificial ratio estimate is produced."))
      if(any(cells==0) && row$zero_cell=="add_half") {
        cells <- cells+.5; out$note <- "Added 0.5 to all four cells because at least one cell was zero."
      }
      a <- cells[1]; b <- cells[2]; c <- cells[3]; d <- cells[4]
      N1 <- a+b; N2 <- c+d; p1 <- a/N1; p2 <- c/N2
      if(m=="OR") { yi <- log(a)-log(b)-log(c)+log(d); vi <- sum(1/cells) }
      if(m=="RR") { yi <- log(a)-log(N1)-log(c)+log(N2); vi <- (b/N1)/a+(d/N2)/c }
      if(m=="RD") { yi <- p1-p2; vi <- p1*(1-p1)/N1+p2*(1-p2)/N2 }
    } else if(m=="IRR") {
      x <- c(row$events1,row$events2); exposure <- c(row$person_time1,row$person_time2)
      if(!integer_counts(x) || any(exposure<=0)) return(fail("invalid_input","Events must be nonnegative integers and person-time strictly positive."))
      if(all(x==0)) return(fail("uninformative","Both arms have zero events; no rate ratio is estimated."))
      if(any(x==0) && row$zero_cell=="add_half") {
        x <- x+.5; out$note <- "Added 0.5 to both event counts because one was zero; exposure unchanged."
      }
      yi <- log(x[1])-log(exposure[1])-log(x[2])+log(exposure[2]); vi <- sum(1/x)
    } else {
      x <- row$events; N <- row$n_total
      if(!integer_counts(c(x,N)) || N<1 || x>N) return(fail("invalid_input","Require integer 0 <= events <= n_total and n_total > 0."))
      counts <- c(x,N-x)
      if(any(counts==0) && row$zero_cell=="add_half") {
        counts <- counts+.5; out$note <- "Added 0.5 to events and non-events at a boundary; denominator increased by 1."
      }
      pp <- counts[1]/sum(counts)
      if(m=="PR") { yi <- pp; vi <- pp*(1-pp)/N }
      if(m=="PLO") { yi <- log(counts[1])-log(counts[2]); vi <- sum(1/counts) }
      if(m=="PLN") { yi <- log(pp); vi <- (counts[2]/sum(counts))/counts[1] }
    }
  } else if(m=="ROM") {
    if(!integer_counts(c(row$n1,row$n2)) || min(row$n1,row$n2)<=1 || min(row$m1,row$m2)<=0)
      return(fail("invalid_input","ROM requires positive means and integer arm sample sizes > 1."))
    rec <- es_reconstruct_summary(row)
    if(rec$status!="ok") return(fail(rec$status,rec$message))
    for(nm in intersect(names(out),names(rec))) out[[nm]] <- rec[[nm]]
    yi <- log(row$m1)-log(row$m2)
    vi <- (rec$sd1_used/row$m1/sqrt(row$n1))^2+(rec$sd2_used/row$m2/sqrt(row$n2))^2
  } else if(m=="HR") {
    if(!row$adjustment %in% c("adjusted","unadjusted")) return(fail("invalid_input","Declare adjustment='adjusted' or 'unadjusted' for the reported log HR."))
    if(row$estimate_se<=0) return(fail("invalid_input","estimate_se must be a positive SE on the log HR scale."))
    yi <- row$estimate; vi <- row$estimate_se^2
    out$note <- paste("Reported log hazard ratio retained;",row$adjustment)
  } else return(fail("unsupported","Unknown family."))
  if(!is.finite(yi)) return(fail("boundary_unavailable","Estimate is undefined/infinite at a boundary; consider an eligible explicit zero_cell policy."))
  out$yi <- yi
  if(!is.finite(vi) || vi<=0) return(fail("variance_unavailable","No positive finite sampling variance is available; point estimate retained."))
  se <- sqrt(vi); ci <- yi+c(-1,1)*stats::qnorm((1+conf_level)/2)*se
  if(any(!is.finite(ci))) return(fail("numerical_failure","Confidence interval overflowed."))
  out[c("vi","sei","ci_lb","ci_ub")] <- list(vi,se,ci[1],ci[2])
  out
}

es_family_scale <- function(measure) {
  scales <- c(COR="correlation",ZCOR="fisher_z",PCOR="partial_correlation",ZPCOR="fisher_z_partial",
    SPCOR="semipartial_correlation",ZSPCOR="fisher_z_semipartial",OR="log_odds_ratio",RR="log_risk_ratio",
    RD="risk_difference",PR="proportion",PLO="logit_proportion",PLN="log_proportion",IRR="log_rate_ratio",
    ROM="log_response_ratio",HR="log_hazard_ratio")
  unname(scales[measure])
}

es_display <- function(data) {
  out <- data[,c("effect_id","yi","ci_lb","ci_ub"),drop=FALSE]
  names(out)[2:4] <- c("estimate","ci_lb","ci_ub")
  out$measure <- data$measure
  out$analysis_scale <- data$scale
  out$display_scale <- data$scale
  raw_scales <- c(fisher_z="correlation",fisher_z_partial="partial_correlation",
    fisher_z_semipartial="semipartial_correlation",log_odds_ratio="odds_ratio",
    log_risk_ratio="risk_ratio",log_rate_ratio="rate_ratio",log_response_ratio="response_ratio",
    log_hazard_ratio="hazard_ratio",log_proportion="proportion",logit_proportion="proportion")
  pick_scale <- data$scale %in% names(raw_scales)
  out$display_scale[pick_scale] <- unname(raw_scales[data$scale[pick_scale]])
  out$status <- ifelse(is.finite(data$yi),"ok","unavailable")
  out$message <- rep("",nrow(data))
  transforms <- list(fisher=c("ZCOR","ZPCOR","ZSPCOR"),
    log=c("OR","RR","IRR","ROM","HR","PLN"),logit="PLO")
  for(nm in names(transforms)) {
    pick <- data$measure %in% transforms[[nm]]
    fun <- switch(nm,fisher=tanh,log=exp,logit=stats::plogis)
    out[pick,2:4] <- lapply(out[pick,2:4,drop=FALSE],fun)
  }
  overflow <- rowSums(is.infinite(as.matrix(out[,2:4,drop=FALSE])))>0
  underflow <- data$measure %in% transforms$log & rowSums(as.matrix(out[,2:4,drop=FALSE])==0,na.rm=TRUE)>0
  out$status[overflow | underflow] <- "numerical_failure"
  out$message[overflow | underflow] <- "Display transformation overflowed or underflowed; analysis-scale results are retained."
  bounded <- out$display_scale %in% c("proportion","correlation","partial_correlation","semipartial_correlation")
  lower <- ifelse(out$display_scale=="proportion",0,-1)
  outside <- bounded & ((!is.na(out$ci_lb) & out$ci_lb<lower) | (!is.na(out$ci_ub) & out$ci_ub>1))
  out$status[outside & !overflow & !underflow] <- "outside_parameter_bounds"
  out$message[outside & !overflow & !underflow] <- "Wald limits exceed parameter bounds; limits were not clipped."
  out$note <- rep("Back-transformed estimates/limits only; sampling variances remain on the analysis scale.",nrow(data))
  out
}
