# Summary-statistic reconstruction remains separate from the SMD engine.
es_reconstruct_summary <- function(row) {
  fail <- function(status,message) list(status=status,message=message)
  out <- list(status="ok",message="",note="")
  if(row$input == "means_sd") {
    if(row$sd1 < 0 || row$sd2 < 0) return(fail("invalid_input","SDs must be nonnegative."))
    out$sd1_used <- row$sd1; out$sd2_used <- row$sd2
    return(out)
  }
  if(row$input == "means_ci") {
    if(row$ci_method != "student_t") return(fail("incompatible_design","means_ci requires unadjusted two-sided Student-t arm-mean intervals (ci_method='student_t')."))
    if(row$ci_tolerance < 0 || row$ci_tolerance >= 1) return(fail("invalid_input","ci_tolerance must be a fraction in [0,1)."))
    for(i in 1:2) {
      lo <- row[[paste0("lower",i)]]; hi <- row[[paste0("upper",i)]]
      mu <- row[[paste0("m",i)]]; level <- row[[paste0("ci_level",i)]]
      if(level <= 0 || level >= 1 || hi <= lo) return(fail("invalid_input","Arm confidence levels must be in (0,1), with upper > lower."))
      half <- hi/2-lo/2
      roundoff <- 32*.Machine$double.eps*max(abs(c(mu,lo,hi)))
      if(!is.finite(half) || half <= roundoff) return(fail("numerical_failure","Arm CI width cannot be resolved reliably at the reported magnitude."))
      discrepancy <- abs(mu-(lo/2+hi/2))
      if(discrepancy > row$ci_tolerance*half + roundoff)
        return(fail("incompatible_design","Reported arm mean disagrees with its CI midpoint; check interval construction or specify a justified ci_tolerance for rounding."))
      crit <- stats::qt((1-level)/2,df=row[[paste0("n",i)]]-1,lower.tail=FALSE)
      row[[paste0("se",i)]] <- half/crit
      out[[paste0("ci_error",i)]] <- discrepancy/half
      if(discrepancy > roundoff) out$note <- "Nonzero midpoint discrepancy accepted under the supplied relative rounding tolerance; reported means retained."
    }
  }
  if(row$input %in% c("means_se","means_ci")) {
    if(row$input == "means_se" && row$se_type != "unadjusted_mean")
      return(fail("incompatible_design","means_se requires SEs of unadjusted arm means (se_type='unadjusted_mean'), not contrast or adjusted SEs."))
    if(any(c(row$se1,row$se2) < 0)) return(fail("invalid_input","Arm mean SEs must be nonnegative."))
    out$se1_used <- row$se1; out$se2_used <- row$se2
    out$sd1_used <- row$se1*sqrt(row$n1); out$sd2_used <- row$se2*sqrt(row$n2)
    if(any(!is.finite(c(out$sd1_used,out$sd2_used)))) return(fail("numerical_failure","Reconstructed arm SDs are not finite."))
    return(out)
  }
  if(row$total_sd_scope != "two_groups")
    return(fail("incompatible_design","sd_total must cover exactly the two combined groups (total_sd_scope='two_groups')."))
  if(row$sd_total <= 0) return(fail("invalid_input","Combined-sample SD must be strictly positive."))
  delta <- row$m1-row$m2
  if(!is.finite(delta)) return(fail("numerical_failure","Mean contrast overflowed."))
  N <- row$n1+row$n2; nu <- N-2
  scale <- max(row$sd_total,abs(delta))
  total <- (N-1)/nu*(row$sd_total/scale)^2
  between <- (row$n1/N)*(row$n2/nu)*(delta/scale)^2
  within <- total-between
  uncertainty <- 64*.Machine$double.eps*(total+between)
  if(within < -uncertainty) return(fail("invalid_input","Combined SD and means imply negative within-group variance."))
  if(within <= uncertainty) return(fail("numerical_failure","Positive within-group variance cannot be distinguished from zero/roundoff; no variance repair was applied."))
  out$sd_pooled <- scale*sqrt(within)
  out$d <- (delta/scale)/sqrt(within)
  if(any(!is.finite(c(out$sd_pooled,out$d)))) return(fail("numerical_failure","Pooled-SD reconstruction overflowed."))
  out$note <- "Recovered pooled SD from combined-sample sums of squares; individual arm SDs are not identified."
  out
}

#' Compute SMDs after combining disjoint subgroups within arms
#'
#' Reconstructs each arm's mean and SD, including between-subgroup variation,
#' and calls [compute_es()] for two explicitly selected arms. Subgroups must
#' partition each arm at the same outcome/time without overlapping participants.
#' @param data Data frame with one row per subgroup within an arm/outcome/time.
#' @param study_id,arm_id,subgroup_id,mean,sd,n Column names, quoted or unquoted,
#'   for study, arm, subgroup, mean, SD and sample size. Each subgroup requires
#'   finite numeric summaries, n an integer greater than 1 and SD nonnegative.
#' @param group1,group2 Explicit scalar arm labels; the contrast is group1 minus
#'   group2. Each study/outcome/time stratum must contain both selected arms.
#' @param disjoint Must be explicitly TRUE. This declares both disjoint subgroups
#'   within arms and independent participants across the two selected arms.
#'   Overlap cannot be detected from summaries; use another design if present.
#' @param outcome_id,time_id Optional column names separating outcome/time strata.
#'   Do not omit these if rows describe different outcomes or measurement times.
#' @param source_id Optional globally unique source-row ID column; defaults to
#'   original row numbers. Supplied IDs preserve traceability across input reorderings.
#' @param correction,variance_method,conf_level Passed to [compute_es()].
#'   variance_method accepts LS, J2_LS or JOINT_DELTA; use JOINT_DELTA when
#'   subsequent SMD covariance construction is required.
#' @return A `mars_es` object with original subgroup data in `original_data`,
#'   `aggregation$arms` containing reconstructed summaries, and
#'   `aggregation$source_map` linking source rows to arm and effect IDs.
#'   Unselected-arm rows are listed in `aggregation$excluded_source_ids`.
#'   effect_data retains one reconstructed comparison per effect for subsequent
#'   [compute_es_covariance()] calls. Covariance is not inferred by aggregation;
#'   repeated strata require explicit dependence and participant declarations.
#' @details
#' Let \eqn{n_j}, \eqn{m_j}, and \eqn{s_j} be the sample size, mean, and
#' standard deviation of subgroup \eqn{j}. The combined sample size, mean,
#' and variance are
#' \deqn{n = \sum_j n_j, \qquad m = \frac{\sum_j n_j m_j}{n},}{
#' n = sum_j(n_j), m = sum_j(n_j * m_j)/n,}
#' \deqn{s^2 = \frac{\sum_j (n_j-1)s_j^2 + \sum_j n_j(m_j-m)^2}{n-1}.}{
#' s^2 = [sum_j((n_j-1)*s_j^2) + sum_j(n_j*(m_j-m)^2)]/(n-1).}
#' Numeric validation applies to selected arms; unrelated arms are retained in
#' the original data but excluded explicitly. Duplicate subgroup identifiers
#' within a study/arm/outcome/time stratum are rejected.
#' @references
#' Higgins, J. P. T., Li, T., and Deeks, J. J. (2019). Choosing effect measures
#' and computing estimates of effect. In *Cochrane Handbook for Systematic
#' Reviews of Interventions* (2nd ed., pp. 143--176), section 6.5.2.10.
#' Wiley. \doi{10.1002/9781119536604.ch6}.
#' @examples
#' arms <- data.frame(study = 1, arm = rep(c("T", "C"), each = 2),
#'                    subgroup = rep(1:2, 2), m = c(12, 14, 10, 11),
#'                    s = c(3, 4, 3, 2), n = c(20, 25, 18, 22))
#' aggregate_es_subgroups(arms, study, arm, subgroup, m, s, n,
#'                        "T", "C", disjoint = TRUE)$aggregation$arms
#' @export
aggregate_es_subgroups <- function(data, study_id, arm_id, subgroup_id, mean, sd, n,
                                  group1, group2, disjoint,
                                  outcome_id=NULL,time_id=NULL,source_id=NULL,
                                  correction=c("hedges_exact","hedges_approx","none"),
                                  variance_method=c("LS","J2_LS","JOINT_DELTA"),conf_level=.95) {
  if(!is.data.frame(data) || anyDuplicated(names(data))) stop("data must have unique column names.")
  if(missing(disjoint) || !identical(disjoint,TRUE)) stop("Declare disjoint=TRUE only for independent, nonoverlapping subgroups/arms.")
  if(missing(group1) || missing(group2) || length(group1)!=1L || length(group2)!=1L ||
     anyNA(c(group1,group2)) || as.character(group1)==as.character(group2)) stop("Select distinct group1 and group2 arm labels.")
  correction <- match.arg(correction); variance_method <- match.arg(variance_method)
  caller <- parent.frame()
  expr <- as.list(substitute(list(study_id,arm_id,subgroup_id,mean,sd,n,outcome_id,time_id,source_id)))[-1]
  names(expr) <- c("study","arm","subgroup","mean","sd","n","outcome","time","source")
  cols <- lapply(expr,function(e) {
    if(identical(e,quote(NULL))) return(NULL)
    value <- if(is.symbol(e) && as.character(e) %in% names(data)) as.character(e) else eval(e,caller)
    if(is.null(value)) return(NULL)
    if(!is.character(value) || length(value)!=1L || !value %in% names(data)) stop("Subgroup inputs must identify data columns.")
    value
  })
  # Optional arguments omitted at the call site resolve to NULL through substitute.
  if(any(vapply(cols[1:6],is.null,logical(1)))) stop("Specify all required subgroup columns.")
  ids <- if(is.null(cols$source)) as.character(seq_len(nrow(data))) else as.character(data[[cols$source]])
  if(anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids))) stop("Source IDs must be unique and nonmissing.")
  dat <- data.frame(study=as.character(data[[cols$study]]),arm=as.character(data[[cols$arm]]),
    subgroup=as.character(data[[cols$subgroup]]),
    outcome=if(is.null(cols$outcome)) rep("overall",nrow(data)) else as.character(data[[cols$outcome]]),
    time=if(is.null(cols$time)) rep("overall",nrow(data)) else as.character(data[[cols$time]]),
    mean=data[[cols$mean]],sd=data[[cols$sd]],n=data[[cols$n]],source=ids,stringsAsFactors=FALSE)
  selected <- !is.na(dat$arm) & dat$arm %in% as.character(c(group1,group2))
  excluded <- ids[!selected]; dat <- dat[selected,,drop=FALSE]
  if(!nrow(dat)) stop("No selected arms are available.")
  idcols <- c("study","arm","subgroup","outcome","time")
  if(anyNA(dat[idcols]) || any(vapply(dat[idcols],function(x) any(!nzchar(x)),logical(1)))) stop("Selected subgroup identifiers must not be missing or empty.")
  if(anyDuplicated(dat[idcols])) stop("Duplicate subgroup rows within an arm/outcome/time stratum.")
  if(!all(vapply(dat[c("mean","sd","n")],is.numeric,logical(1))) ||
     any(!is.finite(as.matrix(dat[c("mean","sd","n")])))) stop("Selected subgroup summaries must be finite numeric values.")
  if(any(dat$sd<0 | dat$n<=1 | dat$n!=floor(dat$n))) stop("Subgroup SDs must be nonnegative and sample sizes integers > 1.")
  strata <- unique(dat[c("study","outcome","time")])
  strata <- strata[do.call(order,strata),,drop=FALSE]
  contrasts <- arms <- maps <- vector("list",nrow(strata))
  for(i in seq_len(nrow(strata))) {
    pick <- dat$study==strata$study[i] & dat$outcome==strata$outcome[i] & dat$time==strata$time[i]
    ss <- dat[pick,,drop=FALSE]
    if(!all(as.character(c(group1,group2)) %in% ss$arm)) stop("Each selected study/outcome/time stratum must contain both selected arms.")
    effect <- paste0("es",i)
    aa <- lapply(as.character(c(group1,group2)),function(label) {
      z <- ss[ss$arm==label,,drop=FALSE]
      # A reproducible summation order and centered means reduce numerical sensitivity.
      z <- z[order(z$subgroup),,drop=FALSE]
      N <- sum(z$n)
      if(!is.finite(N)) stop("Aggregated sample size overflowed.")
      mu <- z$mean[1]+sum((z$n/N)*(z$mean-z$mean[1]))
      scale <- max(z$sd,abs(z$mean-mu))
      S <- if(scale==0) 0 else scale*sqrt(sum((z$n-1)/(N-1)*(z$sd/scale)^2 + z$n/(N-1)*((z$mean-mu)/scale)^2))
      if(any(!is.finite(c(mu,S)))) stop("Aggregated summaries overflowed.")
      data.frame(effect_id=effect,study_id=strata$study[i],outcome_id=strata$outcome[i],time_id=strata$time[i],
        arm_id=label,arm_key=paste0(effect,if(label==as.character(group1)) ".1" else ".2"),mean=mu,sd=S,n=N)
    })
    a <- do.call(rbind,aa); arms[[i]] <- a
    maps[[i]] <- data.frame(source_id=ss$source,effect_id=effect,arm_key=a$arm_key[match(ss$arm,a$arm_id)],subgroup_id=ss$subgroup)
    contrasts[[i]] <- data.frame(effect_id=effect,study_id=strata$study[i],outcome_id=strata$outcome[i],time_id=strata$time[i],
      m1=a$mean[1],sd1=a$sd[1],n1=a$n[1],m2=a$mean[2],sd2=a$sd[2],n2=a$n[2])
  }
  comparisons <- do.call(rbind,contrasts)
  out <- compute_es(comparisons,design="independent_groups",input="means_sd",m1="m1",sd1="sd1",n1="n1",m2="m2",sd2="sd2",n2="n2",
    study_id="study_id",effect_id="effect_id",correction=correction,variance_method=variance_method,conf_level=conf_level)
  out$effect_data <- comparisons
  out$original_data <- data
  out$data$outcome_id <- comparisons$outcome_id; out$data$time_id <- comparisons$time_id
  out$aggregation <- list(arms=do.call(rbind,arms),source_map=do.call(rbind,maps),contrasts=comparisons,
    excluded_source_ids=excluded,disjoint=TRUE,group1=as.character(group1),group2=as.character(group2),
    method="disjoint_subgroups.v1",source_url="https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-06")
  out$provenance$preprocessing <- rep("disjoint_subgroups.v1",nrow(comparisons))
  out
}
