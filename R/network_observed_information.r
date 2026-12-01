# Joint observed information of the unprofiled Gaussian (restricted) likelihood.
# At an interior estimate, linear variance coordinates give the same coefficient
# block as any smooth, invertible variance reparameterization (e.g. Cholesky).
nma_observed_coefficient_covariance <- function(fit,A,y,method="REML") {
  if(isTRUE(fit$fixed_covariance))
    return(list(vcov=fit$vcov,information=solve(fit$vcov),variance_parameters=character()))
  if(any(fit$boundary))
    stop("Observed-information covariance requires an interior heterogeneity estimate; the alternative is on a variance boundary.")
  n <- length(y)
  if(is.null(fit$Omega)) {
    derivatives <- lapply(fit$kernels,function(blocks) {
      K <- matrix(0,n,n)
      for(j in seq_along(fit$blocks)) {
        ii <- fit$blocks[[j]]; K[ii,ii] <- blocks[[j]]
      }
      K
    })
  } else {
    O <- fit$Omega
    indices <- which(lower.tri(O,diag=TRUE),arr.ind=TRUE)
    derivatives <- lapply(seq_len(nrow(indices)),function(k) {
      E <- matrix(0,nrow(O),ncol(O))
      i <- indices[k,1]; j <- indices[k,2]
      E[i,j] <- E[j,i] <- 1
      K <- matrix(0,n,n)
      for(ii in fit$blocks) K[ii,ii] <- fit$Z[ii,,drop=FALSE] %*% E %*% t(fit$Z[ii,,drop=FALSE])
      K
    })
    names(derivatives) <- paste0("Omega[",indices[,1],",",indices[,2],"]")
  }
  W <- fit$W
  WX <- W %*% A
  C <- fit$vcov
  u <- W %*% (y-as.numeric(A %*% fit$beta))
  J <- length(derivatives)
  D <- lapply(derivatives,function(K) crossprod(WX,K %*% WX))
  cross <- do.call(cbind,lapply(derivatives,function(K) crossprod(WX,K %*% u)))
  variance_info <- matrix(0,J,J)
  for(k in seq_len(J)) for(l in seq_len(k)) {
    K <- derivatives[[k]]; L <- derivatives[[l]]
    value <- as.numeric(crossprod(u,K %*% W %*% L %*% u))-
      .5*sum(diag(W %*% K %*% W %*% L))
    if(method=="REML") value <- value+
      sum(diag(C %*% crossprod(WX,K %*% W %*% L %*% WX)))-
      .5*sum(diag(C %*% D[[k]] %*% C %*% D[[l]]))
    variance_info[k,l] <- variance_info[l,k] <- value
  }
  H <- rbind(cbind(crossprod(A,WX),cross),cbind(t(cross),variance_info))
  H <- (H+t(H))/2
  # Scale before factorization so measurement units do not determine conditioning.
  if(any(!is.finite(H)) || any(diag(H)<=0))
    stop("Observed information is not positive definite; local covariance is unavailable.")
  scale <- sqrt(diag(H))
  R <- tryCatch(chol(H/outer(scale,scale)),error=function(e) NULL)
  if(is.null(R)) stop("Observed information is not positive definite; local covariance is unavailable.")
  covariance <- chol2inv(R)/outer(scale,scale)
  p <- ncol(A)
  list(vcov=covariance[seq_len(p),seq_len(p),drop=FALSE],
       information=H,variance_parameters=names(derivatives))
}
