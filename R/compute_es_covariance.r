#' Construct sampling covariance for dependent effect sizes
#'
#' Attaches a named sampling covariance matrix to [compute_es()] results using
#' explicit participant, measurement and variable identities. Supports MD, ROM,
#' OR, RR, RD, IRR, PR, PLO, PLN, SMD, GLASS, COR and ZCOR. One measure per call.
#' @param x An untransformed `mars_es` result with all rows having status `ok`.
#' @param study_id,arm1,arm2,outcome_id,time_id Column names in `original_data`,
#'   quoted or unquoted, scalar labels, or row-aligned vectors. For arm methods,
#'   study, outcome, time and arm1 are required; arm2 is also required for
#'   contrasts. Proportions use arm1 only. An arm identifies a participant set,
#'   and an outcome/time pair identifies a measurement within that set.
#'   COR/ZCOR require study_id and variable1/variable2 instead.
#'   For results from [aggregate_es_subgroups()], identifiers are resolved
#'   against effect_data (one comparison per effect), not subgroup original_data.
#'   Its study_id, outcome_id and time_id columns describe the aggregated strata.
#' @param independent_arms Explicit TRUE for arm methods: distinct arm IDs in
#'   a study identify disjoint independent participant sets.
#' @param independent_studies Explicit TRUE: distinct studies are independent.
#' @param dependence Optional data frame with columns `study_id`, `arm_id`,
#'   `outcome1`, `time1`, `outcome2`, `time2`. Supply exactly one row per pair of
#'   distinct measurements within each arm, in either order. Additional numeric
#'   column: `correlation` for continuous outcomes; `joint_events` (number with
#'   both binary outcomes) for binomial outcomes; `count_covariance` (sampling
#'   covariance of the two aggregate event counts) for IRR. Zero dependence must
#'   be explicit. Unknown, duplicate and unused pairs are rejected. Measurements
#'   with binary pseudo-count corrections cannot use joint-event reconstruction.
#' @param same_participants Explicit TRUE for multiple outcomes/times within an
#'   arm: the same complete participant set supplies both measurements. Binary
#'   and continuous sample sizes must agree. Partial overlap is unsupported.
#' @param variable1,variable2 Variable identities for COR/ZCOR, resolved like
#'   study_id. Distinct variables are required within each reported correlation.
#' @param correlation_matrices Named list (one matrix per study) of complete,
#'   named, symmetric, positive-semidefinite Pearson correlation matrices for
#'   COR/ZCOR. Reported correlations must match the corresponding matrix entries.
#' @param common_sample Explicit TRUE for COR/ZCOR: every correlation in each
#'   study uses the same complete sample. Sample sizes must agree and be >= 5.
#' @return The original result with `sampling_covariance`, `covariance_blocks`
#'   and `covariance_provenance`. Estimates and marginal variances are preserved.
#'   Provenance includes identities, formulas, supplied dependence, and (for
#'   joint arm methods) the primitive covariance and Jacobian used to form V.
#'   Continuous joint calculations use standardized summary fluctuations to
#'   avoid overflow/underflow. primitive_coordinates and primitive_sd_scales
#'   record these coordinates; the reported Jacobian uses the same coordinates,
#'   so its product with primitive_covariance reconstructs V.
#' @details
#' See the installed `compute-es/COVARIANCE.md` for full formulas, definitions,
#' worked examples, assumptions and limitations. The following are plug-in
#' formulas; nonlinear transformations use first-order approximations.
#'
#' Shared arms at one outcome/time retain the original method:
#' \deqn{V=A\,\mathrm{diag}(q)\,A^T,}
#' with signed contrast matrix \eqn{A} and arm contribution variances
#' MD: \eqn{s^2/n}; ROM: \eqn{s^2/(nm^2)}; OR: \eqn{1/a+1/b};
#' RR: \eqn{1/a-1/n}; RD: \eqn{p(1-p)/n}; IRR: \eqn{1/a}.
#' Here \eqn{a} and \eqn{b} count events and non-events, \eqn{n=a+b}, and \eqn{p=a/n}.
#'
#' For repeated binary outcomes \eqn{j} and \eqn{k} on \eqn{n} participants, let \eqn{a_{jk}}{a_jk} count joint
#' events. Then \eqn{B_{jk}=(a_{jk}/n-p_j p_k)/n}.
#' Transform with derivatives 1 (PR/RD), \eqn{1/p} (PLN/RR), or
#' \eqn{1/[p(1-p)]} (PLO/OR), and the contrast signs: \eqn{V=D B D^T}.
#' For IRR, \eqn{B} is the supplied count covariance with Poisson diagonal \eqn{a},
#' and the signed log-count derivatives are \eqn{1/a}. Fixed exposures affect
#' point estimates but not these derivatives. Joint-event counts alone do not
#' identify recurrent-event count covariance.
#'
#' Under independent multivariate-normal observations within an arm,
#' \deqn{\mathrm{Cov}(\bar X_j,\bar X_k)=r_{jk}s_js_k/n,}
#' \deqn{\mathrm{Cov}(s_j^2,s_k^2)=2r_{jk}^2s_j^2s_k^2/(n-1).}
#' Mean/sample-variance cross covariances are zero under normality. For SMD/GLASS
#' write \eqn{y=J\Delta/\sqrt{q}}, \eqn{q=\sum_h w_h s_h^2}.
#' SMD uses \eqn{w_h=(n_h-1)/(n_1+n_2-2)}; GLASS puts weight 1 on the
#' declared reference arm. Mean derivatives are signed \eqn{J/\sqrt{q}};
#' sample-variance derivatives are \eqn{-y w_h/(2q)}. Use
#' `variance_method="JOINT_DELTA"` in compute_es for SMD/GLASS. Existing LS,
#' J2_LS and HET marginals are not silently rescaled or replaced.
#'
#' For Pearson correlations \eqn{r_{ab}}{r_ab} and \eqn{r_{cd}}{r_cd}, define
#' \deqn{K_{ab,cd}=r_{ac}r_{bd}+r_{ad}r_{bc}
#' -r_{ab}(r_{ac}r_{ad}+r_{bc}r_{bd})
#' -r_{cd}(r_{ac}r_{bc}+r_{ad}r_{bd})
#' +\tfrac12 r_{ab}r_{cd}(r_{ac}^2+r_{ad}^2+r_{bc}^2+r_{bd}^2).}
#' COR uses \eqn{K/(n-1)}. ZCOR uses
#' \eqn{K/[(n-3)(1-r_{ab}^2)(1-r_{cd}^2)]}, matching the specialized
#' Fisher marginal variance. Delta-transforming COR instead retains n-1.
#'
#' All joint matrices must be positive semidefinite; binary joint counts also
#' obey the feasible two-by-two table bounds. Pairwise feasibility and PSD are
#' necessary but not sufficient for a joint Bernoulli distribution with three
#' or more outcomes. Use joint counts from coherent participant-level data.
#' Covariance diagonals must match the source variances. No matrix repair,
#' automatic independence, overlap approximation or continuity correction of
#' joint counts is performed. Redundant contrasts may produce singular V;
#' choose a nonredundant set for fitting functions requiring invertible V.
#' @references
#' Steiger, J. H. (1980). Tests for comparing elements of a correlation matrix.
#' Psychological Bulletin, 87, 245-251. \doi{10.1037/0033-2909.87.2.245}.
#'
#' Oehlert, G. W. (1992). A note on the delta method.
#' *The American Statistician*, 46(1), 27--29.
#' \doi{10.1080/00031305.1992.10475842}.
#' @examples
#' dat <- data.frame(a=c("T1","T2"), b="C", m1=c(12,13), m2=10,
#'                   sd1=3, sd2=2, n1=30, n2=25)
#' es <- compute_es(dat, measure="SMD", design="independent_groups",
#'   input="means_sd", m1=m1, m2=m2, sd1=sd1, sd2=sd2, n1=n1, n2=n2,
#'   variance_method="JOINT_DELTA")
#' es <- compute_es_covariance(es, study_id="s1", arm1=a, arm2=b,
#'   outcome_id="score", time_id="post", independent_arms=TRUE,
#'   independent_studies=TRUE)
#' es$sampling_covariance
#' @export
compute_es_covariance <- function(x, study_id, arm1=NULL, arm2=NULL,
                                  outcome_id=NULL, time_id=NULL,
                                  independent_arms=FALSE, independent_studies=FALSE,
                                  dependence=NULL, same_participants=FALSE,
                                  variable1=NULL, variable2=NULL,
                                  correlation_matrices=NULL, common_sample=FALSE) {
  if(!inherits(x,"mars_es") || inherits(x,"mars_es_transform"))
    stop("x must be an untransformed compute_es result.")
  measure <- unique(x$data$measure)
  # Preserve the established implementation and its continuity-correction policy.
  if(length(measure)==1L && measure %in% c("MD","OR","RR","RD","ROM","IRR") && is.null(dependence)) {
    if(!is.null(correlation_matrices) || !missing(variable1) || !missing(variable2) || !identical(common_sample,FALSE))
      stop("Correlation-matrix arguments apply only to COR/ZCOR.")
    cl <- match.call(); cl[[1]] <- es_covariance_shared_arms
    cl <- cl[!names(cl) %in% c("dependence","same_participants","variable1","variable2","correlation_matrices","common_sample")]
    return(eval(cl, envir=parent.frame(), enclos=environment()))
  }
  source_data <- es_effect_source_data(x)
  d <- x$data; n <- nrow(d)
  if(!n || nrow(x$inputs)!=n || nrow(source_data)!=n || nrow(x$reconstruction)!=n)
    stop("Nonempty aligned compute_es rows are required; do not subset result components separately.")
  if(anyNA(d$effect_id) || anyDuplicated(d$effect_id) || !identical(d$effect_id,x$reconstruction$effect_id))
    stop("Effect IDs and reconstruction rows must be aligned and unique.")
  if(any(d$status!="ok") || any(!is.finite(d$yi) | !is.finite(d$vi) | d$vi<=0))
    stop("Every effect needs a finite estimate and positive variance with status ok.")
  if(length(measure)!=1L || !measure %in% c("MD","ROM","SMD","GLASS","OR","RR","RD","IRR","PR","PLO","PLN","COR","ZCOR"))
    stop("This method requires one supported measure.")
  if(!identical(independent_studies,TRUE)) stop("Explicit independent_studies=TRUE declarations are required.")
  pearson <- measure %in% c("COR","ZCOR")
  if(!pearson && !identical(independent_arms,TRUE)) stop("Explicit independent_arms=TRUE declarations are required.")
  arg_names <- if(pearson) c("study_id","variable1","variable2") else
    c("study_id","arm1",if(!measure %in% c("PR","PLO","PLN")) "arm2","outcome_id","time_id")
  expressions <- as.list(substitute(list(study_id=study_id,arm1=arm1,arm2=arm2,outcome_id=outcome_id,
    time_id=time_id,variable1=variable1,variable2=variable2)))[-1]
  caller <- parent.frame(); call_env <- environment()
  id <- lapply(arg_names,function(nm) {
    v <- tryCatch(eval(expressions[[nm]],source_data,caller), error=function(e) eval(as.name(nm),call_env))
    if(is.character(v) && length(v)==1L && v %in% names(source_data)) v <- source_data[[v]]
    if(!is.atomic(v) || !is.null(dim(v)) || !length(v) %in% c(1L,n) || anyNA(v))
      stop("Specify identifiers explicitly as nonmissing scalar labels or row-aligned vectors.")
    v <- rep_len(as.character(v),n)
    if(any(!nzchar(v))) stop("Identifiers must not be empty.")
    v
  }); names(id) <- arg_names
  known <- !is.na(d$study_id)
  if(any(known & d$study_id!=id$study_id)) stop("Study identifiers disagree with compute_es.")
  if(pearson) {
    if(!is.null(dependence) || !missing(arm1) || !missing(arm2) || !missing(outcome_id) || !missing(time_id) || !identical(same_participants,FALSE))
      stop("Arm/dependence arguments do not apply to COR/ZCOR.")
    return(es_covariance_pearson(x,id,correlation_matrices,common_sample))
  }
  if(!is.null(correlation_matrices) || !missing(variable1) || !missing(variable2) || !identical(common_sample,FALSE))
    stop("Correlation-matrix arguments apply only to COR/ZCOR.")
  if(measure %in% c("PR","PLO","PLN") && !missing(arm2)) stop("Single-group proportions use arm1 only.")
  if("arm2" %in% names(id) && any(id$arm1==id$arm2)) stop("An effect cannot contrast an arm with itself.")
  es_covariance_joint_arms(x,id,dependence,same_participants)
}

es_covariance_psd <- function(V, label) {
  if(!is.matrix(V) || !is.numeric(V) || nrow(V)!=ncol(V) || any(!is.finite(V)))
    stop(label," must be a finite numeric square matrix.")
  scale <- max(abs(V), .Machine$double.xmin)
  if(any(diag(V)<0) || max(abs(V-t(V)))>1e-10*scale ||
     min(eigen(V/scale,symmetric=TRUE,only.values=TRUE)$values)< -1e-10)
    stop(label," must be symmetric and positive semidefinite; no repair is applied.")
  invisible(V)
}

es_covariance_attach <- function(x,V,id,provenance) {
  dimnames(V) <- list(x$data$effect_id,x$data$effect_id)
  V <- es_validate_transform_covariance(V,x$data)
  if(!is.null(x$sampling_covariance)) {
    old <- es_validate_transform_covariance(x$sampling_covariance,x$data)
    if(any(abs(old-V)>1e-10*pmax(abs(old),abs(V))))
      stop("An existing sampling covariance disagrees; it will not be overwritten.")
  }
  x$sampling_covariance <- V
  x$covariance_blocks <- lapply(split(seq_len(nrow(V)),id$study_id),function(ii) V[ii,ii,drop=FALSE])
  x$covariance_provenance <- c(provenance,list(identities=data.frame(effect_id=x$data$effect_id,id),
    independent_studies=TRUE,diagonal_policy="preserved and validated",repair="none",rank=qr(V)$rank))
  x$assumptions$cross_effect_dependence <- rep(provenance$method,nrow(V))
  x
}

es_covariance_pearson <- function(x,id,matrices,common_sample) {
  if(!identical(common_sample,TRUE)) stop("COR/ZCOR require explicit common_sample=TRUE.")
  studies <- unique(id$study_id)
  if(!is.list(matrices) || is.null(names(matrices)) || anyDuplicated(names(matrices)) || !setequal(names(matrices),studies))
    stop("correlation_matrices must be a list named exactly by study.")
  if(any(x$data$design!="independent_observations" | x$data$correction!="none" | x$data$variance_method!="LS"))
    stop("COR/ZCOR require independent_observations, correction=none and variance_method=LS.")
  V <- matrix(0,nrow(x$data),nrow(x$data)); kernels <- list()
  for(st in studies) {
    ii <- which(id$study_id==st); R <- matrices[[st]]
    es_covariance_psd(R,"Correlation matrix")
    rn <- rownames(R); cn <- colnames(R)
    if(is.null(rn) || is.null(cn) || anyNA(c(rn,cn)) || any(!nzchar(c(rn,cn))) ||
       anyDuplicated(rn) || anyDuplicated(cn) || !identical(rn,cn)) stop("Correlation matrix needs matching unique variable names.")
    if(any(abs(R)>1) || any(abs(diag(R)-1)>1e-10)) stop("Correlation matrix must have unit diagonal and entries in [-1,1].")
    a <- match(id$variable1[ii],rn); b <- match(id$variable2[ii],rn)
    if(anyNA(c(a,b)) || any(a==b)) stop("Specify distinct variables present in the correlation matrix.")
    ns <- unique(x$inputs$n_total[ii])
    if(length(ns)!=1L || ns<5 || ns!=floor(ns)) stop("Common sample sizes must agree within study and be integers >= 5; partial overlap is unsupported.")
    r <- R[cbind(a,b)]
    if(any(abs(r-x$inputs$r[ii])>1e-10)) stop("Reported correlations disagree with correlation matrix entries.")
    expected <- if(x$data$measure[1]=="COR") r else atanh(r)
    if(any(abs(expected-x$data$yi[ii])>1e-10*pmax(1,abs(expected)))) stop("Correlation inputs disagree with effect estimates.")
    # Wishart covariance of unique sample-covariance elements; analytic
    # derivative of S_ab / sqrt(S_aa S_bb) at the supplied correlation matrix.
    pairs <- which(upper.tri(R,diag=TRUE),arr.ind=TRUE); q <- nrow(pairs)
    W <- outer(seq_len(q),seq_len(q),Vectorize(function(j,k)
      R[pairs[j,1],pairs[k,1]]*R[pairs[j,2],pairs[k,2]]+
      R[pairs[j,1],pairs[k,2]]*R[pairs[j,2],pairs[k,1]]))
    G <- matrix(0,length(ii),q)
    for(j in seq_along(ii)) {
      G[j,pairs[,1]==a[j] & pairs[,2]==a[j]] <- -r[j]/2
      G[j,pairs[,1]==b[j] & pairs[,2]==b[j]] <- -r[j]/2
      G[j,pairs[,1]==min(a[j],b[j]) & pairs[,2]==max(a[j],b[j])] <- 1
    }
    K <- G%*%W%*%t(G); kernels[[st]] <- K
    if(x$data$measure[1]=="COR") V[ii,ii] <- K/(ns-1) else
      V[ii,ii] <- K/outer(1-r^2,1-r^2)/(ns-3)
  }
  es_covariance_attach(x,V,id,list(method="pearson_common_sample.v1",measure=x$data$measure[1],
    formula=if(x$data$measure[1]=="COR") "V_ab,cd=K_ab,cd/(n-1)" else "V_ab,cd=K_ab,cd/((n-3)*(1-r_ab^2)*(1-r_cd^2))",
    kernel_formula="K_ab,cd=r_ac*r_bd+r_ad*r_bc-r_ab*(r_ac*r_ad+r_bc*r_bd)-r_cd*(r_ac*r_bc+r_ad*r_bd)+r_ab*r_cd*(r_ac^2+r_ad^2+r_bc^2+r_bd^2)/2",
    correlation_matrices=matrices,kernels=kernels,common_sample=TRUE,
    source_url="https://wviechtb.github.io/metafor/reference/rcalc.html"))
}


# Aggregation retains a separate comparison table; validate its row identities.
es_effect_source_data <- function(x) {
  if(is.null(x$effect_data)) return(x$original_data)
  source <- x$effect_data
  if(!is.data.frame(source) || anyDuplicated(names(source)) ||
     !"effect_id" %in% names(source) ||
     !identical(as.character(source$effect_id),x$data$effect_id))
    stop("effect_data must contain one aligned row per effect with matching effect_id.")
  source
}
