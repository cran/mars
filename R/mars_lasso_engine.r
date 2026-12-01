# Gaussian block likelihood and coordinate descent for penalized mean models.
mars_lasso_design <- function(prep, formula = NULL, multivariate_covs = NULL,
                              outcome_specific = FALSE, spec = NULL, data = prep$model_data) {
  frozen <- attr(if(is.null(formula)) multivariate_covs else formula,
                 "mars_resample_design", exact = TRUE)
  if(is.null(spec) && !is.null(frozen)) {
    spec <- c(frozen, list(multivariate = is.null(formula), effect_col = prep$effect_id,
                          outcome_specific = outcome_specific))
    if(spec$multivariate) spec$effect_levels <- sort(unique(as.character(data[[prep$effect_id]])))
  }
  if(is.null(spec)) {
    fixed <- if(!is.null(formula)) mars_rf_parse_formula(formula)$fixed else multivariate_covs
    if(is.null(fixed)) fixed <- ~1
    frame <- stats::model.frame(fixed, data, na.action = stats::na.fail, drop.unused.levels = TRUE)
    for(nm in names(frame)) if(is.character(frame[[nm]])) frame[[nm]]<-factor(frame[[nm]])
    terms <- attr(frame, "terms")
    spec <- list(terms = terms, xlevels = lapply(frame[vapply(frame,is.factor,logical(1))],levels),
      multivariate = is.null(formula), effect_col = prep$effect_id, outcome_specific = outcome_specific)
    if(spec$multivariate) spec$effect_levels <- sort(unique(as.character(data[[prep$effect_id]])))
  } else frame <- stats::model.frame(spec$terms, data, na.action = stats::na.fail, xlev = spec$xlevels)
  M <- stats::model.matrix(spec$terms, frame, contrasts.arg = spec$contrasts)
  spec$contrasts <- attr(M, "contrasts")
  if(spec$multivariate) {
    effects <- as.character(data[[spec$effect_col]])
    if(anyNA(effects) || any(!effects %in% spec$effect_levels)) stop("Unknown or missing prediction effect IDs")
    B <- vapply(spec$effect_levels, function(e) as.numeric(effects == e), numeric(nrow(data)))
    B <- matrix(B,nrow(data),length(spec$effect_levels),dimnames=list(NULL,paste0("outcome_",spec$effect_levels)))
    M <- M[,colnames(M) != "(Intercept)",drop=FALSE]
    if(spec$outcome_specific && ncol(M)) M <- do.call(cbind,lapply(seq_len(ncol(B)),function(j) {
      out <- M*B[,j];colnames(out) <- paste0(colnames(B)[j],":",colnames(M));out
    }))
    X <- cbind(B,M); baseline <- seq_len(ncol(B))
  } else {
    X <- M; baseline <- which(colnames(X) == "(Intercept)")
  }
  if(!ncol(X) || any(!is.finite(X))) stop("A finite fixed-effect design is required")
  if(anyDuplicated(colnames(X))) stop("Fixed-effect column names must be distinct")
  list(X=X,baseline=baseline,spec=spec)
}

mars_lasso_prepare <- function(args, training = NULL) {
  prep_args <- args[intersect(names(args),names(formals(mars_rf_prepare_data)))]
  prep_args$require_predictors<-FALSE
  prep <- do.call(mars_rf_prepare_data,prep_args)
  design <- mars_lasso_design(prep,args$formula,args$multivariate_covs,args$outcome_specific,
    spec=if(is.null(training)) NULL else training$design$spec)
  y <- prep$response; info <- prep$covariance_info
  if(identical(prep$meta$effectsize_type,"cor") && args$prediction_scale == "fisher_z") {
    info <- mars_rf_fisher_covariance(info,y);y<-atanh(y)
  }
  info$bases <- lapply(info$block_rows,function(i) {
    if(prep$meta$structure == "multilevel") {
      out <- lapply(prep$random_context[i,,drop=FALSE],function(g) outer(g,g,`==`)*1)
    } else if(prep$meta$structure == "multivariate") {
      out <- lapply(design$spec$effect_levels,function(e)
        diag(as.numeric(as.character(prep$model_data[[prep$effect_id]][i]) == e),length(i)))
      names(out) <- paste0("outcome_",design$spec$effect_levels)
    } else out <- list(tau2=diag(length(i)))
    out
  })
  q <- length(info$bases[[1]])
  if(is.null(training) && args$heterogeneity == "estimate" && q > 1L) {
    columns <- lapply(seq_len(q),function(j) unlist(lapply(info$bases,function(b)as.numeric(b[[j]]))))
    if(qr(do.call(cbind,columns))$rank < q) stop("Variance components are indistinguishable; use heterogeneity='none' or simplify groups")
  }
  X <- design$X; baseline <- design$baseline
  penalty <- rep(1,ncol(X));penalty[baseline]<-0;names(penalty)<-colnames(X)
  if(!is.null(args$penalty_factor)) {
    supplied <- args$penalty_factor
    if(!is.numeric(supplied) || any(!is.finite(supplied) | supplied < 0)) stop("penalty_factor must be finite and nonnegative")
    if(is.null(names(supplied))) {
      if(length(supplied)!=ncol(X)) stop("Unnamed penalty_factor must match every design column")
      penalty[] <- supplied
    } else {
      if(anyDuplicated(names(supplied)) || any(!names(supplied)%in%colnames(X))) stop("Unknown or duplicated penalty_factor column names")
      penalty[names(supplied)] <- supplied
    }
    if(any(penalty[baseline]!=0)) stop("Intercepts and outcome baselines must remain unpenalized")
  }
  center <- rep(0,ncol(X));scale <- rep(1,ncol(X))
  if(args$standardize) {
    moderators <- setdiff(seq_len(ncol(X)),baseline)
    for(j in moderators) {
      # Centering without a baseline would change the specified mean model.
      if(length(baseline)) center[j] <- mean(X[,j])
      scale[j] <- stats::sd(X[,j]);if(!is.finite(scale[j]) || scale[j] <= 0) scale[j]<-1
    }
  }
  if(!is.null(training)) {center<-training$center;scale<-training$scale}
  standardized <- sweep(sweep(X,2,center),2,scale,"/")
  free <- which(penalty==0)
  if(is.null(training) && length(free) && qr(standardized[,free,drop=FALSE])$rank < length(free)) stop("Unpenalized design columns are rank deficient")
  list(prep=prep,X=standardized,X_original=X,y=y,info=info,penalty=penalty,
    center=center,scale=scale,design=design,groups=length(info$block_rows),
    em_spec=mars_rf_em_spec(prep$model_data,prep$missing_data$em))
}

mars_lasso_likelihood <- function(context,beta,tau,details=FALSE) {
  value <- 0;gradient <- numeric(length(tau));xx <- yy <- list()
  for(j in seq_along(context$info$block_rows)) {
    i <- context$info$block_rows[[j]];V<-context$info$Ss[[j]]
    for(k in seq_along(tau)) V<-V+tau[k]*context$info$bases[[j]][[k]]
    R<-chol(V);X<-context$X[i,,drop=FALSE];y<-context$y[i]
    A<-forwardsolve(t(R),X);z<-forwardsolve(t(R),y);res<-z-drop(A%*%beta)
    value<-value+sum(log(diag(R)))+.5*sum(res^2)
    if(length(tau)) {
      W<-chol2inv(R);u<-backsolve(R,res)
      for(k in seq_along(tau)) {
        D<-context$info$bases[[j]][[k]]
        gradient[k]<-gradient[k]+.5*(sum(W*t(D))-drop(crossprod(u,D%*%u)))
      }
    }
    if(details) {xx[[j]]<-A;yy[[j]]<-z}
  }
  out<-list(value=value/context$groups,gradient=gradient/context$groups)
  if(details) {out$X<-do.call(rbind,xx);out$y<-unlist(yy,use.names=FALSE)}
  out
}

mars_lasso_coordinate <- function(X,y,beta,penalty,lambda,groups,tol,maxit) {
  curvature<-colSums(X^2);threshold<-lambda*groups*penalty
  residual<-y-drop(X%*%beta)
  for(iter in seq_len(maxit)) {
    previous<-beta
    for(j in seq_along(beta)) {
      if(curvature[j]<=.Machine$double.eps) {new<-0} else {
        score<-sum(X[,j]*residual)+curvature[j]*beta[j]
        new<-sign(score)*max(abs(score)-threshold[j],0)/curvature[j]
      }
      residual<-residual+X[,j]*(beta[j]-new);beta[j]<-new
    }
    gradient<- -drop(crossprod(X,residual))/groups
    kkt<-ifelse(beta==0,pmax(abs(gradient)-lambda*penalty,0),abs(gradient+lambda*penalty*sign(beta)))
    if(max(kkt)<=tol && max(abs(beta-previous))<=tol*(1+max(abs(beta)))) break
  }
  list(beta=beta,kkt=max(kkt),iterations=iter)
}

mars_lasso_fit_one <- function(context,lambda,estimate_tau,maxit,tol,start=NULL) {
  p<-ncol(context$X);q<-length(context$info$bases[[1]])
  beta<-if(is.null(start)) rep(0,p) else start$beta
  tau<-if(is.null(start)) rep(0,q) else start$tau
  previous<-Inf;converged<-FALSE;variance_code<-0L
  if(!estimate_tau) tau[]<-0
  for(iter in seq_len(maxit)) {
    white<-mars_lasso_likelihood(context,beta,tau,TRUE)
    cd<-mars_lasso_coordinate(white$X,white$y,beta,context$penalty,lambda,context$groups,tol,10000L)
    beta<-cd$beta
    if(estimate_tau) {
      fit<-stats::optim(tau, function(t)mars_lasso_likelihood(context,beta,t)$value,
        function(t)mars_lasso_likelihood(context,beta,t)$gradient,method="L-BFGS-B",lower=rep(0,q),
        control=list(maxit=500L,factr=1e7,pgtol=tol))
      tau<-fit$par;variance_code<-fit$convergence
    }
    white<-mars_lasso_likelihood(context,beta,tau,TRUE)
    g<- -drop(crossprod(white$X,white$y-drop(white$X%*%beta)))/context$groups
    mean_kkt<-max(ifelse(beta==0,pmax(abs(g)-lambda*context$penalty,0),abs(g+lambda*context$penalty*sign(beta))))
    variance_kkt<-if(estimate_tau) max(ifelse(tau<=tol,pmax(-white$gradient,0),abs(white$gradient))) else 0
    objective<-white$value+lambda*sum(context$penalty*abs(beta))
    if(abs(previous-objective)<=tol*(1+abs(objective)) && max(mean_kkt,variance_kkt)<=max(1e-5,sqrt(tol)) && variance_code==0L) {
      converged<-TRUE;break
    }
    previous<-objective
  }
  list(beta=setNames(beta,colnames(context$X)),tau=setNames(tau,names(context$info$bases[[1]])),
    objective=objective,converged=converged,iterations=iter,mean_kkt=mean_kkt,variance_kkt=variance_kkt,
    variance_code=variance_code,lambda=lambda,
    diagnostic=if(converged) "" else "Mean/variance alternating optimization did not satisfy convergence checks")
}

mars_lasso_path_fit <- function(context,lambdas,estimate_tau,maxit,tol) {
  fits<-vector("list",length(lambdas));start<-NULL
  for(j in seq_along(lambdas)) {
    seed_start<-list(beta=rep(0,ncol(context$X)),
      tau=rep(max(stats::var(context$y)*.1,.01),length(context$info$bases[[1]])))
    initials<-if(estimate_tau) {
      if(is.null(start)) list(NULL,seed_start) else list(start,NULL,seed_start)
    } else list(start)
    candidates<-lapply(initials,function(initial)
      tryCatch(mars_lasso_fit_one(context,lambdas[j],estimate_tau,maxit,tol,initial),error=function(e)e))
    successful<-which(vapply(candidates,function(f)!inherits(f,"error") && isTRUE(f$converged),logical(1)))
    fit<-if(length(successful)) candidates[[successful[which.min(vapply(candidates[successful],function(f)f$objective,numeric(1)))]]] else candidates[[1]]
    if(!inherits(fit,"error")) {fit$attempted_starts<-length(initials);fit$successful_starts<-length(successful)}
    if(inherits(fit,"error")) fits[[j]]<-list(converged=FALSE,diagnostic=conditionMessage(fit),lambda=lambdas[j]) else {
      fits[[j]]<-fit;if(fit$converged) start<-fit
    }
  }
  fits
}

mars_lasso_original_beta <- function(context,beta) {
  original<-beta/context$scale
  offset<-sum(context$center*original)
  baseline<-context$design$baseline
  if(length(baseline)) original[baseline]<-original[baseline]-offset
  original
}

mars_lasso_predict_design <- function(context,newdata) {
  newdata<-mars_rf_em_predict(context$em_spec,as.data.frame(newdata))
  out<-mars_lasso_design(context$prep,spec=context$design$spec,data=newdata)$X
  if(!identical(colnames(out),colnames(context$X))) stop("Prediction design columns differ from training")
  sweep(sweep(out,2,context$center),2,context$scale,"/")
}
