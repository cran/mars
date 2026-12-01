synthesis_bootstrap_vectors <- function(object,draws) {
  if(!is.null(object$bootstrap_corr_draws)) return(object$bootstrap_corr_draws)
  args <- object$cor_synthesis_args
  if(is.null(args)) stop("Bootstrap requires named correlation draws or an original correlation-synthesis refit specification.")
  dat <- args$data
  info <- rs_groups(dat,args$studyID,args$structure,args$formula,args$robustID)
  if(length(info$groups)<2) stop("Study bootstrap requires at least two independent units.")
  reps <- matrix(NA_real_,draws,length(object$variable_names),
    dimnames=list(NULL,object$variable_names))
  for(b in seq_len(draws)) {
    selected <- sample.int(length(info$groups),length(info$groups),replace=TRUE)
    sampled <- rs_sample(dat,info,selected,bootstrap=TRUE)
    tmp <- args;tmp$data <- sampled$data
    fit <- tryCatch(do.call(mars,tmp),error=function(e) NULL)
    if(!is.null(fit) && (is.null(fit$optim_values$convergence) ||
                         fit$optim_values$convergence == 0)) {
      beta <- if(is.null(fit$beta_r)) fit$beta_fe else fit$beta_r
      if(length(beta)==ncol(reps) && setequal(fit$variable_names,object$variable_names))
        reps[b,] <- as.numeric(beta)[match(object$variable_names,fit$variable_names)]
    }
  }
  reps
}

synthesis_align_efa <- function(load,reference,Phi) {
  k <- ncol(load)
  score <- abs(crossprod(scale(reference,center=FALSE),scale(load,center=FALSE)))
  permutations <- function(x) if(length(x)==1L) matrix(x,1) else
    do.call(rbind,lapply(seq_along(x),function(j) cbind(x[j],permutations(x[-j]))))
  if(k<=7L) {
    choices <- permutations(seq_len(k))
    sums <- apply(choices,1,function(z) sum(score[cbind(seq_len(k),z)]))
    order <- choices[which.max(sums),]
  } else {
    order <- integer(k);remaining <- seq_len(k)
    for(j in seq_len(k)) {order[j]<-remaining[which.max(score[j,remaining])];remaining<-setdiff(remaining,order[j])}
  }
  load <- load[,order,drop=FALSE];Phi <- Phi[order,order,drop=FALSE]
  signs <- sign(colSums(load*reference));signs[signs==0]<-1
  load <- sweep(load,2,signs,"*");Phi <- Phi*outer(signs,signs)
  list(loadings=load,Phi=Phi)
}

synthesis_efa_uncertainty <- function(object,R,V,fit,factors,rotation,method,draws,seed,fit_args=list()) {
  if(!is.numeric(draws) || length(draws)!=1L || !is.finite(draws) || draws<50 || draws!=as.integer(draws))
    stop("EFA uncertainty requires an integer se_draws >= 50.")
  if(!is.null(seed)) {
    had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) old <- get(".Random.seed",envir=.GlobalEnv)
    on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  vectors <- if(method=="bootstrap") synthesis_bootstrap_vectors(object,draws) else
    draw_corr_vectors(matrix_to_lower_vector(R),V,draws)
  if(!is.matrix(vectors) || ncol(vectors)!=ncol(V)) stop("EFA draws must match the pooled correlation vector.")
  if(method=="bootstrap") {
    if(is.null(colnames(vectors)) || !setequal(colnames(vectors),object$variable_names))
      stop("Bootstrap correlation draws must be named by variable pair.")
    vectors <- vectors[,object$variable_names,drop=FALSE]
  }
  if(nrow(vectors)>draws) vectors <- vectors[sample.int(nrow(vectors),draws),,drop=FALSE]
  reference <- as.matrix(fit$loadings)
  reps <- matrix(NA_real_,nrow(vectors),length(reference))
  for(j in seq_len(nrow(vectors))) {
    r <- vectors[j,]
    if(any(!is.finite(r)) || any(abs(r)>=1)) next
    rr <- lower_vector_to_symmetric(r);diag(rr)<-1
    if(!sem_strict_chol(rr)$ok) next
    f <- tryCatch(do.call(synthesis_factanal,c(list(covmat=rr,factors=factors,rotation=rotation),fit_args)),error=function(e) NULL)
    if(is.null(f)) next
    Phi <- if(is.null(f$rotmat)) diag(factors) else solve(crossprod(f$rotmat))
    aligned <- synthesis_align_efa(as.matrix(f$loadings),reference,Phi)
    reps[j,] <- as.vector(aligned$loadings)
  }
  keep <- rowSums(is.finite(reps))==ncol(reps);accepted<-sum(keep)
  source_ok <- method!="bootstrap" || is.null(object$bootstrap_diagnostics) ||
    isTRUE(object$bootstrap_diagnostics$sufficient)
  enough <- accepted>=50 && accepted>=.8*nrow(reps) && source_ok
  vc <- if(enough) stats::cov(reps[keep,,drop=FALSE]) else NULL
  se <- if(enough) matrix(sqrt(diag(vc)),nrow(reference),ncol(reference),dimnames=dimnames(reference)) else NULL
  list(vcov=vc,se=se,diagnostics=list(method=method,seed=seed,attempted=nrow(reps),
    accepted=accepted,rejected=sum(!keep),success_rate=mean(keep),sufficient=enough,
    source_bootstrap=if(method=="bootstrap") object$bootstrap_diagnostics else NULL,
    alignment=if(factors<=7) "Optimal permutation and sign matching" else "Greedy permutation and sign matching"),
    note=if(enough) "Loading uncertainty includes synthesis resampling, conditional on the selected factor count and rotation." else
      "EFA uncertainty withheld: at least 50 admissible fits, an 80% success rate, and sufficient upstream bootstrap draws are required.")
}

synthesis_parallel_analysis <- function(R,units,reps=200L,seed=NULL) {
  if(!is.numeric(units) || length(units)!=1 || !is.finite(units) || units<=ncol(R))
    stop("Parallel analysis requires independent unit count greater than the matrix dimension.")
  if(!is.numeric(reps) || length(reps)!=1 || !is.finite(reps) || reps<50 || reps!=as.integer(reps))
    stop("parallel_draws must be an integer >= 50.")
  if(!is.null(seed)) {
    had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) old<-get(".Random.seed",envir=.GlobalEnv)
    on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  random <- replicate(reps,eigen(stats::cor(matrix(stats::rnorm(units*ncol(R)),units,ncol(R))),
    symmetric=TRUE,only.values=TRUE)$values)
  observed <- eigen(R,symmetric=TRUE,only.values=TRUE)$values
  cutoff <- apply(random,1,stats::quantile,.95)
  list(eigenvalues=data.frame(component=seq_len(ncol(R)),observed=observed,null_95=cutoff),
    suggested_components=sum(observed>cutoff),
    note="Descriptive PCA parallel-analysis sensitivity using independent-unit count; not a calibrated factor-retention test for synthesized correlations.")
}
