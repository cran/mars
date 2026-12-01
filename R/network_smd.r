#' Construct dependent Hedges SMDs from arm summaries
#'
#' Uses a joint first-order delta method under multivariate normal measurements,
#' independent randomized arms, and fixed sample sizes. Sampling covariance includes
#' both numerator and estimated-denominator uncertainty. This is an approximation,
#' not an exact finite-sample covariance formula. Pair-pooled SDs assume a common
#' population SD for interpretation on an additive network scale; unequal population
#' SDs can violate that interpretation. A control SD is tied to the chosen baseline.
#'
#' @param data Arm-level data, one row per study/treatment/outcome/time.
#' @param study_id,treatment,mean,sd,n Column names for study, arm, mean, SD, and size.
#' @param outcome,time Optional measurement columns.
#' @param arm_observation_id Unique row ID column; defaults to row numbers.
#' @param standardizer `pair_pooled`, `study_pooled` (within outcome/time), or
#'   `control_sd` (the first arm of each returned contrast).
#' @param correction Apply the exact gamma-ratio Hedges correction using the
#'   denominator degrees of freedom. The resulting sampling covariance remains
#'   a delta-method approximation.
#' @param correlations Named study matrices of individual-level correlations,
#'   dimension names matching arm observation IDs. Required for repeated measurements
#'   unless `assume_independent=TRUE`. Different arms must have zero correlation.
#' @param overlap Named study matrices of participant overlap counts. Required for
#'   correlated measurements with unequal sample sizes. With equal sizes and supplied
#'   correlations, omitted overlap means the same participants were measured.
#' @param assume_independent Explicitly assume independence for different measurement
#'   rows when correlations are unavailable.
#' @param all_contrasts Return every pair instead of baseline contrasts. Such rows
#'   can be redundant; the estimator rejects singular sampling covariance.
#' @return A list with `data`, named `sampling_covariance` study blocks, and
#'   `metadata`. Use the returned `observation_id` column when fitting.
#' @examples
#' arms <- data.frame(study = 1, treatment = c("A", "B", "C"),
#'                    m = c(10, 12, 13), s = c(3, 4, 3), n = c(25, 30, 28))
#'
#' network_smd_data(arms, "study", "treatment", "m", "s", "n",
#'                  assume_independent = TRUE)
#' @export
network_smd_data <- function(data, study_id, treatment, mean, sd, n,
                             outcome=NULL,time=NULL,arm_observation_id=NULL,
                             standardizer=c("pair_pooled","study_pooled","control_sd"),
                             correction=TRUE,correlations=NULL,overlap=NULL,
                             assume_independent=FALSE,all_contrasts=FALSE) {
  standardizer <- match.arg(standardizer)
  cols <- unique(c(study_id,treatment,mean,sd,n,outcome,time))
  if(!is.data.frame(data) || any(!cols %in% names(data)) ||
     any(!stats::complete.cases(data[,cols,drop=FALSE]))) stop("Missing arm summary columns or values.")
  if(any(!is.finite(data[[mean]])) || any(!is.finite(data[[sd]])) || any(data[[sd]]<=0) ||
     any(!is.finite(data[[n]])) || any(data[[n]]<3) || any(data[[n]]!=floor(data[[n]])))
    stop("Means and SDs must be finite, SDs positive, and sample sizes integers at least 3.")
  ids <- nma_observation_ids(data,arm_observation_id)
  dat <- data.frame(study=as.character(data[[study_id]]),treatment=as.character(data[[treatment]]),
                    mean=data[[mean]],sd=data[[sd]],n=data[[n]],id=ids,
                    outcome=if(is.null(outcome)) "overall" else as.character(data[[outcome]]),
                    time=if(is.null(time)) "overall" else as.character(data[[time]]))
  if(anyDuplicated(dat[,c("study","treatment","outcome","time")])) stop("Duplicate study/arm/outcome/time rows.")
  if(any(!nzchar(dat$study)) || any(!nzchar(dat$treatment))) stop("Study and treatment names must be nonempty.")
  validate_names <- function(x) if(!is.null(x) && (!is.list(x) || anyDuplicated(names(x)) ||
      !setequal(names(x),unique(dat$study)))) stop("Correlation/overlap blocks must be named by study.")
  validate_names(correlations); validate_names(overlap)
  results <- lapply(split(dat,dat$study),function(d) {
    m<-nrow(d); sid<-d$study[1]; same_arm<-outer(d$treatment,d$treatment,`==`)
    read_matrix <- function(x,name) {
      A<-as.matrix(x[[sid]])
      if(!is.numeric(A) || !identical(dim(A),c(m,m)) || any(!is.finite(A)) ||
         is.null(rownames(A)) || is.null(colnames(A)) || anyDuplicated(rownames(A)) ||
         anyDuplicated(colnames(A)) || !setequal(rownames(A),d$id) || !setequal(colnames(A),d$id))
        stop(name," must be a finite named matrix matching arm observation IDs.")
      A<-A[d$id,d$id,drop=FALSE]
      if(max(abs(A-t(A)))>1e-10) stop(name," must be symmetric.")
      A
    }
    if(is.null(correlations)) {
      if(any(same_arm & row(same_arm)!=col(same_arm)) && !assume_independent)
        stop("Repeated measurements require correlations or explicit assume_independent=TRUE.")
      R<-diag(m)
    } else {
      R<-read_matrix(correlations,"Correlations")
      if(any(abs(R)>1) || any(abs(diag(R)-1)>1e-10) || any(abs(R[!same_arm])>1e-10) ||
         min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)< -1e-10)
        stop("Correlations must be positive semidefinite, with unit diagonal and independent arms.")
    }
    if(is.null(overlap)) {
      if(any(same_arm & R!=0 & outer(d$n,d$n,`!=`)))
        stop("Correlated measurements with unequal sizes require participant overlap counts.")
      H<-outer(d$n,d$n,pmin)*same_arm
    } else {
      H<-read_matrix(overlap,"Overlap")
      if(any(H<0) || any(H!=floor(H)) || any(H>outer(d$n,d$n,pmin)) ||
         any(diag(H)!=d$n) || any(H[!same_arm]!=0)) stop("Invalid participant overlap counts.")
    }
    pop_cov<-R*outer(d$sd,d$sd)
    mean_cov<-H*pop_cov/outer(d$n,d$n)
    # For overlapping normal samples, tr(P_j P_k) accounts for separate centering.
    centering<-H-H/outer(d$n,rep(1,m))-H/outer(rep(1,m),d$n)+H^2/outer(d$n,d$n)
    variance_cov<-2*pop_cov^2*centering/outer(d$n-1,d$n-1)
    Sigma<-matrix(0,2*m,2*m); Sigma[seq_len(m),seq_len(m)]<-mean_cov
    Sigma[m+seq_len(m),m+seq_len(m)]<-variance_cov
    if(min(eigen(Sigma,symmetric=TRUE,only.values=TRUE)$values)< -1e-8*max(diag(Sigma)))
      stop("Overlap and correlation assumptions imply an invalid joint summary covariance.")
    strata<-interaction(d$outcome,d$time,drop=TRUE,lex.order=TRUE)
    rows<-list(); gradients<-list(); counter<-0L
    for(ii in split(seq_len(m),strata)) {
      ii<-ii[order(d$treatment[ii])]
      if(length(ii)<2) next
      pairs<-if(all_contrasts) t(utils::combn(ii,2)) else cbind(ii[1],ii[-1])
      for(k in seq_len(nrow(pairs))) {
        a<-pairs[k,1]; b<-pairs[k,2]; w<-numeric(m)
        den_ids<-switch(standardizer,pair_pooled=c(a,b),study_pooled=ii,control_sd=a)
        nu<-sum(d$n[den_ids]-1); w[den_ids]<-(d$n[den_ids]-1)/nu
        pooled<-sum(w*d$sd^2)
        J<-if(correction) exp(lgamma(nu/2)-.5*log(nu/2)-lgamma((nu-1)/2)) else 1
        g<-J*(d$mean[b]-d$mean[a])/sqrt(pooled)
        grad<-numeric(2*m); grad[a]<- -J/sqrt(pooled); grad[b]<-J/sqrt(pooled)
        grad[m+seq_len(m)]<- -g*w/(2*pooled)
        counter<-counter+1L
        rows[[counter]]<-data.frame(study_id=sid,treatment_1=d$treatment[a],treatment_2=d$treatment[b],
           effect=g,outcome=d$outcome[a],time=d$time[a],denominator_df=nu,hedges_correction=J,
           standardizer_sd=sqrt(pooled),stringsAsFactors=FALSE)
        gradients[[counter]]<-grad
      }
    }
    if(!length(rows)) return(NULL)
    out<-do.call(rbind,rows); out$observation_id<-paste0(sid,"::",seq_len(nrow(out)))
    A<-do.call(rbind,gradients); S<-A%*%Sigma%*%t(A)
    dimnames(S)<-list(out$observation_id,out$observation_id); out$variance<-diag(S)
    list(data=out,S=S)
  })
  results<-Filter(Negate(is.null),results)
  if(!length(results)) stop("No study has two arms for a common outcome/time.")
  out<-do.call(rbind,lapply(results,`[[`,"data")); rownames(out)<-NULL
  if(anyDuplicated(out$observation_id)) stop("Generated observation IDs collided; rename studies.")
  list(data=out,sampling_covariance=lapply(results,`[[`,"S"),
       metadata=list(metric=if(correction) "Hedges g" else "Cohen d",standardizer=standardizer,
                     covariance="joint normal-summary delta method",correlations=correlations,overlap=overlap,
                     assume_independent=assume_independent,
                     overlap_default="Same participants for correlated equal-size measurements",
                     coherence="Requires scientifically comparable standardizers and outcome/time definitions"))
}
