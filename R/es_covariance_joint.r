# Joint arm-summary covariance; exact equations and scope in COVARIANCE.md.
es_covariance_joint_arms <- function(x,id,dependence,same_participants) {
  d <- x$data; inp <- x$inputs; rec <- x$reconstruction; n <- nrow(d); measure <- d$measure[1]
  continuous <- measure %in% c("MD","ROM","SMD","GLASS")
  standardized <- measure %in% c("SMD","GLASS")
  single <- measure %in% c("PR","PLO","PLN")
  poisson <- measure=="IRR"
  if(standardized) {
    if(any(d$variance_method!="JOINT_DELTA")) stop("SMD/GLASS covariance requires variance_method='JOINT_DELTA'; existing marginal conventions are preserved.")
    if(any(!d$input %in% c("means_sd","means_se","means_ci"))) stop("Separate reconstructed arm SDs are required.")
  } else if(any(d$variance_method!="LS" | d$correction!="none"))
    stop("This family requires correction=none and variance_method=LS.")
  if(any(d$design!=if(single) "single_group" else "independent_groups")) stop("Incompatible design for arm covariance.")
  records <- list()
  for(i in seq_len(n)) {
    extra <- 0
    if(!continuous) {
      raw_cells <- if(single) c(inp$events[i],inp$n_total[i]-inp$events[i]) else if(poisson)
        c(inp$events1[i],inp$events2[i]) else unlist(inp[i,c("events1","non_events1","events2","non_events2")],use.names=FALSE)
      if(inp$zero_cell[i]=="add_half" && any(raw_cells==0)) extra <- .5
    }
    for(j in seq_len(if(single) 1L else 2L)) {
      if(continuous) {
        raw <- c(mean=inp[[paste0("m",j)]][i],sd=rec[[paste0("sd",j,"_used")]][i],n=inp[[paste0("n",j)]][i]); used <- raw
      } else if(poisson) {
        raw <- c(events=inp[[paste0("events",j)]][i],exposure=inp[[paste0("person_time",j)]][i]); used <- raw; used['events'] <- used['events']+extra
      } else {
        raw <- if(single) c(events=inp$events[i],non_events=inp$n_total[i]-inp$events[i]) else
          c(events=inp[[paste0("events",j)]][i],non_events=inp[[paste0("non_events",j)]][i])
        used <- raw+extra
      }
      if(any(!is.finite(c(raw,used)))) stop("Finite arm summaries are required.")
      records[[length(records)+1L]] <- list(study_id=id$study_id[i],arm_id=id[[paste0("arm",j)]][i],
        outcome=id$outcome_id[i],time=id$time_id[i],row=i,side=j,raw=raw,used=used,added=extra)
    }
  }
  fields <- c("study_id","arm_id","outcome","time")
  all_keys <- as.data.frame(lapply(fields,function(nm) vapply(records,`[[`,"",nm)),stringsAsFactors=FALSE); names(all_keys)<-fields
  keys <- unique(all_keys); keys <- keys[do.call(order,keys),,drop=FALSE]; rownames(keys)<-NULL
  m <- nrow(keys); keys$component_id <- paste0("component",seq_len(m))
  component <- integer(length(records)); raw <- used <- vector("list",m); added <- numeric(m)
  for(k in seq_len(m)) {
    rr <- which(Reduce(`&`,lapply(fields,function(nm) all_keys[[nm]]==keys[[nm]][k])))
    first <- records[[rr[1]]]
    for(j in rr) {
      z <- records[[j]]
      if(any(abs(z$raw-first$raw)>1e-10*pmax(abs(z$raw),abs(first$raw)))) stop("Inconsistent original summaries for shared arm/measurement.")
      if(any(abs(z$used-first$used)>1e-10*pmax(abs(z$used),abs(first$used)))) stop("Inconsistent zero-cell corrections for shared arm/measurement.")
    }
    component[rr] <- k; raw[[k]] <- first$raw; used[[k]] <- first$used; added[k] <- first$added
  }
  # Validate the long table and resolve pairs without concatenating identifiers.
  pairs <- matrix(integer(),0,2); dep <- dependence
  value_column <- if(continuous) "correlation" else if(poisson) "count_covariance" else "joint_events"
  if(!is.null(dep)) {
    cols <- c("study_id","arm_id","outcome1","time1","outcome2","time2",value_column)
    if(!is.data.frame(dep) || anyDuplicated(names(dep)) || any(!cols %in% names(dep)))
      stop("dependence needs columns: ",paste(cols,collapse=", "))
    if(any(!names(dep) %in% cols)) stop("Unknown dependence columns; use only the documented pair identifiers and ",value_column,".")
    for(nm in cols[1:6]) {
      if(!is.atomic(dep[[nm]]) || anyNA(dep[[nm]]) || any(!nzchar(as.character(dep[[nm]])))) stop("Dependence identifiers must be nonmissing and nonempty.")
      dep[[nm]] <- as.character(dep[[nm]])
    }
    if(!is.numeric(dep[[value_column]]) || any(!is.finite(dep[[value_column]]))) stop("Dependence values must be finite numeric values.")
    pairs <- matrix(0L,nrow(dep),2)
    for(j in seq_len(nrow(dep))) for(side in 1:2) {
      k <- which(keys$study_id==dep$study_id[j] & keys$arm_id==dep$arm_id[j] &
        keys$outcome==dep[[paste0("outcome",side)]][j] & keys$time==dep[[paste0("time",side)]][j])
      if(length(k)!=1L) stop("Unknown or unused arm measurement in dependence.")
      pairs[j,side] <- k
    }
    if(nrow(pairs)) {
      pairs <- cbind(pmin(pairs[,1],pairs[,2]),pmax(pairs[,1],pairs[,2]))
      if(any(pairs[,1]==pairs[,2]) || anyDuplicated(as.data.frame(pairs))) stop("Duplicate or self-pairs in dependence.")
    }
  }
  same_arm <- outer(keys$study_id,keys$study_id,`==`) & outer(keys$arm_id,keys$arm_id,`==`)
  needed <- which(upper.tri(same_arm) & same_arm,arr.ind=TRUE)
  if(nrow(needed) && !identical(same_participants,TRUE)) stop("Multiple outcomes/times require explicit same_participants=TRUE; partial overlap is unsupported.")
  if(nrow(pairs)!=nrow(needed)) stop("Multiple outcomes/times require one explicit dependence row for every within-arm measurement pair.")
  vals <- numeric(nrow(needed))
  for(j in seq_len(nrow(needed))) {
    hit <- which(pairs[,1]==needed[j,1] & pairs[,2]==needed[j,2])
    if(length(hit)!=1L) stop("Missing or unused dependence pair; independence cannot be inferred.")
    vals[j] <- dep[[value_column]][hit]
  }
  summary_matrix <- do.call(rbind,used)
  B <- matrix(0,m,m,dimnames=list(keys$component_id,keys$component_id))
  if(continuous) {
    ns <- summary_matrix[,"n"]; s <- summary_matrix[,"sd"]; means <- summary_matrix[,"mean"]
    R <- diag(m); dimnames(R)<-dimnames(B)
    for(j in seq_len(nrow(needed))) {
      a <- needed[j,1]; b <- needed[j,2]
      if(ns[a]!=ns[b]) stop("Same-participant measurements must have equal sample sizes; partial overlap is unsupported.")
      if(abs(vals[j])>1) stop("Continuous correlations must be in [-1,1].")
      R[a,b] <- R[b,a] <- vals[j]
    }
    es_covariance_psd(R,"Within-arm correlation matrix")
    # Work with standardized summary fluctuations; raw fourth powers can
    # overflow even when the final standardized covariance is well defined.
    active <- as.numeric(s > 0)
    B <- R*outer(active/sqrt(ns),active/sqrt(ns))
    Q <- 2*R^2*outer(active/sqrt(ns-1),active/sqrt(ns-1))
    Sigma <- matrix(0,2*m,2*m)
    Sigma[seq_len(m),seq_len(m)]<-B; Sigma[m+seq_len(m),m+seq_len(m)]<-Q
    primitive_names <- c(paste0(keys$component_id,".mean"),paste0(keys$component_id,".variance"))
  } else if(poisson) {
    events <- summary_matrix[,"events"]; diag(B)<-events
    for(j in seq_len(nrow(needed))) {
      a <- needed[j,1]; b <- needed[j,2]
      if(any(added[c(a,b)]>0)) stop("Repeated count covariance is unavailable with applied zero-cell corrections.")
      B[a,b]<-B[b,a]<-vals[j]
    }
    Sigma <- B; primitive_names <- paste0(keys$component_id,".count")
  } else {
    events <- summary_matrix[,"events"]; ns <- rowSums(summary_matrix); p <- events/ns
    diag(B) <- p*(1-p)/ns
    for(j in seq_len(nrow(needed))) {
      a <- needed[j,1]; b <- needed[j,2]; both <- vals[j]
      if(any(added[c(a,b)]>0)) stop("Joint events cannot be combined with applied zero-cell corrections.")
      if(ns[a]!=ns[b]) stop("Same-participant measurements must have equal sample sizes; partial overlap is unsupported.")
      if(both!=floor(both) || both<max(0,events[a]+events[b]-ns[a]) || both>min(events[a],events[b]))
        stop("joint_events violates feasible two-by-two table bounds.")
      B[a,b]<-B[b,a]<-(both/ns[a]-p[a]*p[b])/ns[a]
    }
    Sigma <- B; primitive_names <- paste0(keys$component_id,".proportion")
  }
  dimnames(Sigma)<-list(primitive_names,primitive_names)
  es_covariance_psd(Sigma,"Primitive covariance")
  D <- matrix(0,n,nrow(Sigma),dimnames=list(d$effect_id,primitive_names)); predicted <- numeric(n)
  for(i in seq_len(n)) {
    ri <- which(vapply(records,`[[`,0L,"row")==i); kk <- component[ri]
    signs <- if(single) 1 else c(1,-1)
    if(continuous) {
      if(standardized) {
        w <- if(measure=="SMD") (ns[kk]-1)/sum(ns[kk]-1) else as.numeric(seq_along(kk)==inp$reference_group[i])
        scale <- max(s[kk]); relative_sd <- s[kk]/scale
        q <- sum(w*relative_sd^2); J <- d$J[i]
        predicted[i] <- J*((means[kk[1]]-means[kk[2]])/scale)/sqrt(q)
        D[i,kk] <- signs*J*relative_sd/sqrt(q)
        D[i,m+kk] <- -predicted[i]*w*relative_sd^2/(2*q)
      } else {
        predicted[i] <- sum(signs*if(measure=="MD") means[kk] else log(means[kk]))
        D[i,kk] <- signs*if(measure=="MD") s[kk] else s[kk]/means[kk]
      }
    } else if(poisson) {
      predicted[i] <- sum(signs*(log(events[kk])-log(summary_matrix[kk,"exposure"])))
      D[i,kk] <- signs/events[kk]
    } else {
      contribution <- switch(measure,PR=p,RD=p,PLN=log(p),RR=log(p),PLO=stats::qlogis(p),OR=stats::qlogis(p))
      derivative <- switch(measure,PR=rep(1,m),RD=rep(1,m),PLN=1/p,RR=1/p,PLO=1/(p*(1-p)),OR=1/(p*(1-p)))
      predicted[i] <- sum(signs*contribution[kk]); D[i,kk] <- signs*derivative[kk]
    }
  }
  if(any(!is.finite(predicted)) || any(abs(predicted-d$yi)>1e-10*pmax(1,abs(d$yi)))) stop("Arm summaries disagree with effect estimates.")
  V <- D%*%Sigma%*%t(D)
  keys$original_summary <- I(raw); keys$used_summary <- I(used)
  formulas <- if(continuous) c(mean="Cov(mean_j,mean_k)=r_jk*s_j*s_k/n",variance="Cov(s_j^2,s_k^2)=2*r_jk^2*s_j^2*s_k^2/(n-1)",cross="Cov(mean_j,s_k^2)=0 under joint normality") else if(poisson)
    c(count="B_jj=events_j; B_jk=supplied Cov(N_j,N_k)") else c(binary="B_jk=(joint_events_jk/n-p_j*p_k)/n; B_jj=p_j*(1-p_j)/n")
  es_covariance_attach(x,V,id,list(method="joint_arm_summary_delta.v1",measure=measure,formula="V=D Sigma D^T",
    distribution_assumptions=if(continuous) "Independent multivariate-normal participant vectors within arms; sample means independent of sample covariance; fixed sample sizes" else if(poisson)
      "Poisson count marginals; fixed exposures; supplied valid joint count covariance treated as fixed" else
      "Independent participant Bernoulli vectors; coherent joint-event counts; same complete participants within arms",
    primitive_formulas=formulas,arms=keys,primitive_covariance=Sigma,jacobian=D,dependence=dependence,
    primitive_coordinates=if(continuous) "Mean fluctuations divided by arm SD; sample-variance fluctuations divided by arm SD squared; zero-SD components are constant" else "Original count or proportion coordinates",
    primitive_sd_scales=if(continuous) stats::setNames(s,keys$component_id) else NULL,
    same_participants=if(nrow(needed)) TRUE else NA,independent_arms=TRUE,
    source_url="https://wviechtb.github.io/metafor/reference/deltamethod.html"))
}
