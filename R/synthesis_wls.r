# Correlation-structure WLS uses the sampling covariance of the pooled moments.
synthesis_wls_spec <- function(model,R) {
  spec <- build_sem_spec(model,R)
  fp <- spec$free_params
  observed <- spec$observed_idx
  remove <- fp$matrix=="S" & fp$row==fp$col & fp$row %in% observed
  fixed_diag <- diag(spec$S_fixed)[observed]
  incoming <- unique(spec$directed_table$row)
  if(any(fixed_diag!=0 & (observed %in% incoming | fixed_diag!=1)))
    stop("WLS computes observed residual variances; fixed endogenous variances are unsupported.")
  spec$free_params <- fp[!remove,,drop=FALSE]
  latent_variance <- spec$free_params$matrix=="S" &
    spec$free_params$row==spec$free_params$col
  spec$free_params$start[latent_variance] <- log(.5)
  for(j in seq_len(nrow(spec$directed_table))) {
    tab <- spec$directed_table[j,]
    ix <- which(spec$free_params$matrix=="A" & spec$free_params$row==tab$row &
                  spec$free_params$col==tab$col)
    spec$directed_table$free_index[j] <- if(length(ix)) ix else NA_integer_
  }
  spec
}

synthesis_wls_matrices <- function(par,spec) {
  m <- build_sem_matrices(par,spec)
  obs <- spec$observed_idx
  diag(m$S_mat)[obs] <- 0
  B <- tryCatch(solve(diag(nrow(m$A_mat))-m$A_mat)[obs,,drop=FALSE],error=function(e) NULL)
  if(is.null(B)) return(NULL)
  rhs <- 1-diag(B %*% m$S_mat %*% t(B))
  residual <- tryCatch(solve(B[,obs,drop=FALSE]^2,rhs),error=function(e) NULL)
  if(is.null(residual) || any(!is.finite(residual)) || any(residual<0)) return(NULL)
  diag(m$S_mat)[obs] <- residual
  if(!sem_valid_covariance(m$S_mat)) return(NULL)
  m$C_mat <- B %*% m$S_mat %*% t(B)
  if(!sem_strict_chol(m$C_mat)$ok) return(NULL)
  m
}

synthesis_numeric_jacobian <- function(fun,par) {
  value <- fun(par)
  if(!length(par)) return(matrix(numeric(),length(value),0))
  J <- vapply(seq_along(par),function(j) {
    h <- 1e-5*max(1,abs(par[j])); hi <- lo <- par
    hi[j] <- hi[j]+h; lo[j] <- lo[j]-h
    (fun(hi)-fun(lo))/(2*h)
  },numeric(length(value)))
  matrix(J,nrow=length(value),ncol=length(par))
}

synthesis_model_wls <- function(model,R,V) {
  q <- as.integer(nrow(R)*(nrow(R)-1)/2)
  if(!is.matrix(V) || !is.numeric(V) || !identical(dim(V),c(q,q)) ||
     any(!is.finite(V)) || !isTRUE(all.equal(V,t(V),check.attributes=FALSE)) ||
     !sem_strict_chol(V)$ok)
    stop("WLS requires a matched, finite, symmetric positive-definite pooled-correlation covariance.")
  spec <- synthesis_wls_spec(model,R)
  W <- chol2inv(chol(V)); r <- matrix_to_lower_vector(R)
  moments <- function(par) {
    m <- synthesis_wls_matrices(par,spec)
    if(is.null(m)) return(rep(NA_real_,q))
    matrix_to_lower_vector(m$C_mat)
  }
  objective <- function(par) {
    diff <- r-moments(par)
    if(any(!is.finite(diff))) return(1e15)
    as.numeric(crossprod(diff,W%*%diff))
  }
  starts <- list(spec$free_params$start)
  # Deterministic starts improve recovery without changing the RNG state.
  for(scale in c(.5,1.5)) {
    z <- starts[[1]]; z[spec$free_params$matrix=="A"] <- z[spec$free_params$matrix=="A"]*scale
    starts[[length(starts)+1L]] <- z
  }
  fits <- lapply(starts,function(start) if(length(start))
    stats::optim(start,objective,method="BFGS",control=list(maxit=3000,reltol=1e-12)) else
      list(par=numeric(),value=objective(numeric()),convergence=0L))
  good <- vapply(fits,function(f) f$convergence==0 && is.finite(f$value) && f$value<1e14,logical(1))
  if(!any(good)) stop("WLS optimization failed to produce an admissible converged solution.")
  fits <- fits[good]; fit <- fits[[which.min(vapply(fits,`[[`,numeric(1),"value"))]]
  par <- fit$par; m <- synthesis_wls_matrices(par,spec)
  J <- synthesis_numeric_jacobian(moments,par)
  if(any(!is.finite(J))) stop("WLS solution is at a variance boundary; regular Jacobian inference is unavailable.")
  rank <- sem_jacobian_rank(J)
  if(rank<length(par)) stop("WLS model is locally unidentified: correlation Jacobian is rank deficient.")
  vc <- if(length(par)) solve(crossprod(J,W%*%J)) else matrix(numeric(),0,0)
  tab <- spec$directed_table
  tab$estimate <- m$A_mat[cbind(tab$row,tab$col)]
  directed_vcov <- matrix(0,nrow(tab),nrow(tab))
  free <- which(!is.na(tab$free_index))
  directed_vcov[free,free] <- vc[tab$free_index[free],tab$free_index[free],drop=FALSE]
  coefs <- lapply(split(seq_len(nrow(tab)),tab$line_id),function(ii)
    stats::setNames(tab$estimate[ii],tab$label[ii]))
  df <- q-rank; chi <- max(fit$value,0); null <- as.numeric(crossprod(r,W%*%r))
  lambda <- max(chi-df,0); lambda_null <- max(null-q,0)
  CFI <- if(lambda_null>0) 1-lambda/lambda_null else NA_real_
  TLI <- if(df>0 && lambda_null>0) 1-(lambda/df)/(lambda_null/q) else NA_real_
  SRMR <- sqrt(mean((r-moments(par))^2))
  indices <- stabilize_fit_indices(CFI,TLI,NA_real_,SRMR)
  fp <- spec$free_params
  fp$estimate <- ifelse(fp$transform=="exp",exp(par),par)
  derivative <- ifelse(fp$transform=="exp",exp(par),1)
  fp$std_error <- sqrt(pmax(diag(vc),0))*derivative
  fp$ci_lower <- fp$estimate-stats::qnorm(.975)*fp$std_error
  fp$ci_upper <- fp$estimate+stats::qnorm(.975)*fp$std_error
  list(path_coefficients=coefs,directed_table=tab,directed_vcov=directed_vcov,
    parameter_table=fp,parameter_vcov=vc,parameter_vector=par,wls_spec=spec,
    convergence=0L,admissible=TRUE,identification_rank=rank,
    Model=c(Chi2=chi,df=df,pvalue=if(df>0) stats::pchisq(chi,df,lower.tail=FALSE) else NA_real_),
    NullModel=c(Chi2Null=null,dfNull=q),CFI=indices$CFI,TLI=indices$TLI,
    RMSEA=NA_real_,RMSEA_CI=c(NA_real_,NA_real_),SRMR=indices$SRMR,
    fit_index_raw=indices$raw,fit_index_flags=indices$flags,
    A_mat=m$A_mat,S_mat=m$S_mat,C_mat=m$C_mat,fit_method="WLS",
    global_test_note="Asymptotic WLS chi-square conditional on the matched estimated sampling covariance; RMSEA is unavailable.")
}

synthesis_factor_details <- function(fit) {
  tab <- fit$directed_table
  if(is.null(tab)) return(list(loadings=NULL,factor_correlations=NULL))
  ii <- which(tab$is_measurement)
  factors <- unique(tab$from[ii])
  if(!length(factors)) return(list(loadings=NULL,factor_correlations=NULL))
  B <- solve(diag(nrow(fit$A_mat))-fit$A_mat)
  full <- B %*% fit$S_mat %*% t(B)
  dimnames(full) <- dimnames(fit$S_mat)
  latent <- full[factors,factors,drop=FALSE]
  out <- tab[ii,c("from","to","estimate"),drop=FALSE]
  names(out) <- c("factor","indicator","loading")
  out$standardized_loading <- out$loading*sqrt(diag(latent)[out$factor]) /
    sqrt(diag(fit$C_mat)[out$indicator])
  if(identical(fit$fit_method,"WLS")) {
    evaluate <- function(par) {
      m <- synthesis_wls_matrices(par,fit$wls_spec)
      t <- fit$directed_table;t$estimate <- m$A_mat[cbind(t$row,t$col)]
      synthesis_factor_details(list(directed_table=t,A_mat=m$A_mat,S_mat=m$S_mat,C_mat=m$C_mat))$loadings$standardized_loading
    }
    J <- synthesis_numeric_jacobian(evaluate,fit$parameter_vector)
    out$standardized_se <- sqrt(pmax(diag(J%*%fit$parameter_vcov%*%t(J)),0))
    out$standardized_ci_lower <- out$standardized_loading-stats::qnorm(.975)*out$standardized_se
    out$standardized_ci_upper <- out$standardized_loading+stats::qnorm(.975)*out$standardized_se
  }
  list(loadings=out,factor_correlations=stats::cov2cor(latent))
}
