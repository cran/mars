es_covariance_shared_arms <- function(x, study_id, arm1, arm2, outcome_id, time_id,
                                  independent_arms, independent_studies) {
  if(!inherits(x,"mars_es") || inherits(x,"mars_es_transform")) stop("x must be an untransformed compute_es result.")
  if(missing(independent_arms) || !identical(independent_arms,TRUE) ||
     missing(independent_studies) || !identical(independent_studies,TRUE))
    stop("Explicit independent_arms=TRUE and independent_studies=TRUE declarations are required.")
  if(missing(study_id) || missing(arm1) || missing(arm2) || missing(outcome_id) || missing(time_id))
    stop("Specify study, both arms, outcome and time explicitly.")
  source_data <- es_effect_source_data(x)
  d <- x$data; n <- nrow(d)
  if(!n || nrow(x$inputs)!=n || nrow(source_data)!=n || nrow(x$reconstruction)!=n)
    stop("Nonempty aligned compute_es rows are required; do not subset result components separately.")
  if(anyNA(d$effect_id) || anyDuplicated(d$effect_id) || !identical(d$effect_id,x$reconstruction$effect_id))
    stop("Effect IDs and reconstruction rows must be aligned and unique.")
  if(any(d$status!="ok") || any(!is.finite(d$yi) | !is.finite(d$vi) | d$vi<=0))
    stop("Every effect needs a finite estimate and positive variance with status ok; unresolved rows cannot be assigned covariance.")
  measure <- unique(d$measure)
  if(length(measure)!=1 || !measure %in% c("MD","OR","RR","RD","ROM","IRR"))
    stop("This method requires one supported measure: MD, OR, RR, RD, ROM or IRR.")
  if(any(d$design!="independent_groups" | d$correction!="none" | d$variance_method!="LS"))
    stop("Shared-arm covariance requires independent_groups, correction=none and variance_method=LS.")
  expr <- as.list(substitute(list(study_id,arm1,arm2,outcome_id,time_id)))[-1]
  names(expr) <- c("study","arm1","arm2","outcome","time")
  caller <- parent.frame(); call_env <- environment()
  arg_names <- c("study_id","arm1","arm2","outcome_id","time_id")
  id <- lapply(seq_along(expr),function(i) {
    v <- tryCatch(eval(expr[[i]],source_data,caller),error=function(e) eval(as.name(arg_names[i]),call_env))
    if(is.character(v) && length(v)==1 && v %in% names(source_data)) v <- source_data[[v]]
    if(!is.atomic(v) || !is.null(dim(v)) || !length(v) %in% c(1L,n) || anyNA(v)) stop("Identifiers must be nonmissing scalar labels or row-aligned vectors.")
    v <- rep_len(as.character(v),n)
    if(any(!nzchar(v))) stop("Identifiers must not be empty.")
    v
  }); names(id) <- names(expr)
  known_study <- !is.na(d$study_id)
  if(any(known_study & d$study_id!=id$study)) stop("Study identifiers disagree with those already stored by compute_es.")
  if(any(id$arm1==id$arm2)) stop("An effect cannot contrast an arm with itself.")
  for(st in unique(id$study)) {
    ii <- which(id$study==st)
    if(nrow(unique(data.frame(outcome=id$outcome[ii],time=id$time[ii])))!=1)
      stop("Multiple outcomes/times within a study need a joint covariance method; this batch cannot assume them independent.")
  }
  inp <- x$inputs; rec <- x$reconstruction
  records <- vector("list",2*n)
  for(i in seq_len(n)) {
    extra <- 0
    if(measure %in% c("OR","RR","RD")) {
      cells <- unlist(inp[i,c("events1","non_events1","events2","non_events2")],use.names=FALSE)
      if(inp$zero_cell[i]=="add_half" && any(cells==0)) extra <- .5
    }
    if(measure=="IRR" && inp$zero_cell[i]=="add_half" && any(c(inp$events1[i],inp$events2[i])==0)) extra <- .5
    for(j in 1:2) {
      if(measure %in% c("MD","ROM")) {
        raw <- c(mean=inp[[paste0("m",j)]][i],sd=rec[[paste0("sd",j,"_used")]][i],n=inp[[paste0("n",j)]][i])
        used <- raw
        q <- if(measure=="MD") (raw['sd']/sqrt(raw['n']))^2 else (raw['sd']/raw['mean']/sqrt(raw['n']))^2
        contribution <- if(measure=="MD") raw['mean'] else log(raw['mean'])
      } else if(measure=="IRR") {
        raw <- c(events=inp[[paste0("events",j)]][i],exposure=inp[[paste0("person_time",j)]][i])
        used <- raw; used['events'] <- used['events']+extra
        q <- 1/used['events']; contribution <- log(used['events'])-log(used['exposure'])
      } else {
        raw <- c(events=inp[[paste0("events",j)]][i],non_events=inp[[paste0("non_events",j)]][i])
        used <- raw+extra; a <- used['events']; b <- used['non_events']; N <- a+b; p <- a/N
        q <- switch(measure,OR=1/a+1/b,RR=(b/N)/a,RD=p*(1-p)/N)
        contribution <- switch(measure,OR=log(a)-log(b),RR=log(a)-log(N),RD=p)
      }
      if(any(!is.finite(c(raw,used,q,contribution))) || q<0) stop("Arm contribution is not finite; check the selected route and reporting policies.")
      records[[2*(i-1)+j]] <- list(study=id$study[i],arm=id[[paste0("arm",j)]][i],
        row=i,sign=if(j==1) 1 else -1,raw=raw,used=used,q=unname(q),contribution=unname(contribution),added=extra)
    }
  }
  keys <- unique(data.frame(study=vapply(records,`[[`,"","study"),arm=vapply(records,`[[`,"","arm")))
  keys <- keys[order(keys$study,keys$arm),,drop=FALSE]; rownames(keys)<-NULL
  keys$arm_key <- paste0("arm",seq_len(nrow(keys)))
  A <- matrix(0,n,nrow(keys),dimnames=list(d$effect_id,keys$arm_key))
  q <- contributions <- numeric(nrow(keys)); raw_summaries <- used_summaries <- vector("list",nrow(keys))
  same <- function(a,b) identical(names(a),names(b)) && all(abs(a-b)<=1e-10*pmax(abs(a),abs(b)))
  for(k in seq_len(nrow(keys))) {
    rr <- records[vapply(records,function(z) z$study==keys$study[k] && z$arm==keys$arm[k],logical(1))]
    first <- rr[[1]]
    for(z in rr) {
      if(!same(z$raw,first$raw)) stop("Inconsistent original summaries for shared arm ",keys$arm[k]," in study ",keys$study[k],"; summaries are not averaged.")
      if(!same(z$used,first$used)) stop("Inconsistent zero-cell corrections for shared arm ",keys$arm[k],"; contrast-specific policies cannot represent it as one arm.")
      A[z$row,k] <- z$sign
    }
    q[k] <- first$q; contributions[k] <- first$contribution
    raw_summaries[[k]] <- first$raw; used_summaries[[k]] <- first$used
  }
  predicted <- as.numeric(A%*%contributions)
  if(any(abs(predicted-d$yi)>1e-10*pmax(abs(d$yi),1))) stop("Arm contributions disagree with effect estimates; input provenance is inconsistent.")
  V <- tcrossprod(sweep(A,2,sqrt(q),`*`))
  V <- es_validate_transform_covariance(V,d)
  if(!is.null(x$sampling_covariance)) {
    existing <- es_validate_transform_covariance(x$sampling_covariance,d)
    if(any(abs(existing-V)>1e-10*pmax(abs(existing),abs(V))))
      stop("An existing sampling covariance disagrees; it will not be overwritten.")
  }
  blocks <- lapply(split(seq_len(n),id$study),function(ii) V[ii,ii,drop=FALSE])
  keys$contribution <- contributions; keys$variance <- q
  keys$original_summary <- I(raw_summaries); keys$used_summary <- I(used_summaries)
  formulas <- c(MD="sd_arm^2/n_arm",ROM="sd_arm^2/(n_arm*mean_arm^2)",OR="1/events_arm+1/non_events_arm",
    RR="1/events_arm-1/n_arm",RD="p_arm*(1-p_arm)/n_arm",IRR="1/events_arm")
  x$sampling_covariance <- V; x$covariance_blocks <- blocks
  x$covariance_provenance <- list(method="shared_independent_arms.v1",measure=measure,scale=unique(d$scale),
    arm_variance_formula=unname(formulas[measure]),formula="V=A diag(q) A^T",arms=keys,contrast_matrix=A,
    identities=data.frame(effect_id=d$effect_id,study_id=id$study,arm1=id$arm1,arm2=id$arm2,outcome=id$outcome,time=id$time),
    independent_arms=TRUE,independent_studies=TRUE,diagonal_policy="preserved and validated",repair="none",
    rank=qr(sweep(A,2,sqrt(q),`*`))$rank,
    source_url="https://wviechtb.github.io/metafor/reference/vcalc.html")
  x$assumptions$cross_effect_dependence <- rep("Explicit shared-arm covariance; disjoint arms and independent studies declared",n)
  x
}
