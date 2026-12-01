

b_fe <- function(X, invS, Y) {
  chol2inv(chol(t(X) %*% invS %*% X)) %*% t(X) %*% invS %*% Y
}


QE <- function(X, b, Y, invS) {
  t(Y - X %*% b) %*% invS %*% (Y - X %*% b)
}


QE_compute <- function(X, b, Y, invS) {
  QE_value <- QE(X, b, Y, invS)
  QE_df <- length(Y) - length(b)
  QE_p <- pchisq(q = as.numeric(QE_value), df = QE_df, lower.tail = FALSE)

  # Brainstorm this
  list(value = QE_value,
       df = QE_df,
       p = QE_p)
}

# Marginal tests refit each outcome using its marginal sampling covariance.
# Joint allocations retain all cross-outcome terms and are not separate tests.
QE_components <- function(X, b, Y, invS, groups) {
  S <- chol2inv(chol(invS))
  residual <- as.numeric(Y - X %*% b)
  allocation <- residual * as.numeric(invS %*% residual)
  rows <- split(seq_along(Y), groups, drop = TRUE)
  marginal <- lapply(names(rows), function(g) {
    j <- rows[[g]]
    xx <- X[j, , drop = FALSE]
    qr_x <- qr(xx)
    rank <- qr_x$rank
    xx <- xx[, qr_x$pivot[seq_len(rank)], drop = FALSE]
    w <- chol2inv(chol(S[j, j, drop = FALSE]))
    bb <- b_fe(xx, w, Y[j])
    q <- as.numeric(QE(xx, bb, Y[j], w))
    df <- length(j) - rank
    data.frame(component = g, Q = q, df = df,
               p = if(df > 0) stats::pchisq(q, df, lower.tail = FALSE) else NA_real_)
  })
  joint <- data.frame(component = names(rows),
                      Q_contribution = vapply(rows, function(j) sum(allocation[j]), numeric(1)),
                      row.names = NULL)
  list(components = do.call(rbind, marginal), joint_contributions = joint)
}


QE_within <- function(data, effectID, effectsize_name, S_name) {
  if(is.numeric(S_name) && length(S_name) == nrow(data)) {
    data <- data
    data[[".mars_sampling_variance"]] <- S_name
    S_name <- ".mars_sampling_variance"
  }
  data_list <- split(data, data[effectID])
  QE_out <- lapply(data_list, function(xx) {
    if( nrow(xx) > 1){
      si <- xx[, S_name]
      S <- diag(xx[, S_name])
      Y <- xx[[effectsize_name]]
      X <- matrix(rep(1, nrow(xx)))
      b <- chol2inv(chol(t(X) %*% chol2inv(chol(S)) %*% X)) %*% t(X) %*% chol2inv(chol(S)) %*% Y
      wi <- 1/si
      QE_value <- sum(wi * ((Y - rep(b, nrow(xx))))^2)
      QE_df <- length(Y) - 1
      QE_p <- pchisq(q = QE_value, df = QE_df, lower.tail = FALSE)
      c("QE_value" = QE_value, "QE_df" = QE_df, "QE_p" = QE_p)
    } else { "only one effect size in this category" }
  }
  )
  return(QE_out)
}

within_var_avg <- function(weights, nStudy) {
  num <- (nStudy - 1) * sum(weights)
  den <- sum(weights)^2 - sum(weights^2)

  num / den
}


# I2

# multivariate for each outcome using common average
# q is the number of mean-model coefficients, not the total parameter count.
I2_within <- function(X, invS, Tau_est, q) {
  P <- invS - invS %*% X %*% chol2inv(chol(t(X) %*% invS %*% X)) %*% t(X) %*% invS
  100 * diag(Tau_est) / (diag(Tau_est) + (nrow(X) - q)/sum(diag(P)))
}


# Jackson et al. (2012)
I2_jackson <- function(X, invS, mu_cov) {
  xtwx_inv <- tryCatch(
    chol2inv(chol(t(X) %*% invS %*% X)),
    error = function(e) NULL
  )
  if(is.null(xtwx_inv)) {
    return(rep(NA_real_, nrow(mu_cov)))
  }

  v_mu <- diag(mu_cov)
  v_xtwx <- diag(xtwx_inv)
  k <- min(length(v_mu), length(v_xtwx))
  out <- rep(NA_real_, length(v_mu))

  ok <- is.finite(v_mu[seq_len(k)]) &
    is.finite(v_xtwx[seq_len(k)]) &
    v_mu[seq_len(k)] != 0
  out[seq_len(k)][ok] <- 100 * (v_mu[seq_len(k)][ok] - v_xtwx[seq_len(k)][ok]) / v_mu[seq_len(k)][ok]
  out
}

# Overall I2 from average between
I2_between <- function(X, invS, Tau_est, q) {
  P <- invS - invS %*% X %*% chol2inv(chol(t(X) %*% invS %*% X)) %*% t(X) %*% invS
  100 * sum(diag(Tau_est))/q / ( sum(diag(Tau_est))/q + (nrow(X) - q)/sum(diag(P)))
}

# QM

QM <- function(mu_est, mu_cov) {
  QM_value <- t(matrix(mu_est)) %*% chol2inv(chol(mu_cov)) %*% mu_est
  QM_df <- length(mu_est)
  QM_p <- pchisq(q = as.numeric(QM_value), df = QM_df, lower.tail = FALSE)

  list(value = QM_value,
       df = QM_df,
       p = QM_p)
}



# need to get the weights with the mixed effects
# Tau.est
# Ss
inverse_psi <- function(varcov, Tau_est, num_studies, yID, Z_list = NULL,
                        structure, inverse = TRUE, scale_model = FALSE) {

  if(isTRUE(scale_model) && identical(structure, "univariate")) {
    sampling <- vapply(seq_len(num_studies), function(i) {
      S <- mars_sampling_block(varcov[[i]], yID[[i]])
      if(length(S) != 1L) stop("Univariate scale models require one observation per study.")
      as.numeric(S)
    }, numeric(1))
    tau <- as.numeric(Tau_est)
    if(length(tau) != num_studies || any(!is.finite(tau)) || any(tau < 0))
      stop("Scale variances must match observations in fitted data order.")
    v <- sampling + tau
    if(any(!is.finite(v)) || any(v <= 0)) stop("Scale-model total variances must be positive.")
    return(diag(if(inverse) 1 / v else v, nrow = num_studies))
  }

  Tau <- diag(Tau_est)
  if(!is.null(Z_list)) {
      Psi <- lapply(seq_along(Z_list), function(i)
        sum_list(lapply(seq_along(Tau),function(j)
          as.matrix(Matrix::bdiag(lapply(Z_list[[i]][[j]], function(x)
            x %*% Tau[[j]] %*% t(x)))))) + varcov[[i]])
  } else {
    if(is.null(Tau_est)) {
      Psi <- vector(mode = "list", length = num_studies)
      if(structure == 'univariate') {
        for(i in seq_len(num_studies)){
          Psi[[i]] <- mars_sampling_block(varcov[[i]], yID[[i]])
        }
      } else {
        for(i in seq_len(num_studies)){
          if(is.matrix(varcov[[i]])) {
            Psi[[i]] <- mars_sampling_block(varcov[[i]], yID[[i]])
          } else {
            Psi[[i]] <- mars_sampling_block(as.matrix(varcov[[i]]), yID[[i]])
          }
        }
      }
    } else {
      if(structure == 'univariate') {
        Psi <- vector(mode = "list", length = num_studies)
        for(i in seq_len(num_studies)){
          Psi[[i]] <- mars_sampling_block(varcov[[i]], yID[[i]])  + Tau_est[yID[[i]]]
        }
      } else {
        Psi <- vector(mode = "list", length = num_studies)
        for(i in seq_len(num_studies)){
          Psi[[i]] <- mars_sampling_block(varcov[[i]], yID[[i]])  + Tau_est[yID[[i]], yID[[i]] ]
        }
      }
    }
  }

  if(inverse) {
    if(structure == 'univariate') {
      chol2inv(chol(diag(unlist(Psi), nrow = num_studies)))
    } else {
      chol2inv(chol(Matrix::bdiag(Psi)))
    }
  } else {
    if(structure == 'univariate') {
      diag(unlist(Psi), nrow = num_studies)
    } else {
      Matrix::bdiag(Psi)
    }

  }

}



b_mix <- function(X, invPsi, Y, tol = 1e-8, maxit = 5) {
  if(!is.matrix(X)) X <- as.matrix(X)
  if(!is.matrix(invPsi)) invPsi <- as.matrix(invPsi)

  part1 <- t(X) %*% invPsi %*% X

  # Force symmetry (numerical safeguard)
  part1 <- (part1 + t(part1)) / 2

  # Lightweight positive definiteness fix
  i <- 0
  eig_min <- min(eigen(part1, symmetric = TRUE, only.values = TRUE)$values)
  while(i < maxit && eig_min <= 0) {
    i <- i + 1
    diag(part1) <- diag(part1) + tol
    eig_min <- min(eigen(part1, symmetric = TRUE, only.values = TRUE)$values)
  }

  chol2inv(chol(part1)) %*% t(X) %*% invPsi %*% Y
}


covb_mix <- function(X, invPsi, tol = 1e-8, maxit = 5) { # with intercept

  part1 <- t(X) %*% invPsi %*% X

  # Force symmetry (numerical safeguard)
  part1 <- (part1 + t(part1)) / 2

  # Lightweight positive definiteness fix
  i <- 0
  eig_min <- min(eigen(part1, symmetric = TRUE, only.values = TRUE)$values)
  while(i < maxit && eig_min <= 0) {
    i <- i + 1
    diag(part1) <- diag(part1) + tol
    eig_min <- min(eigen(part1, symmetric = TRUE, only.values = TRUE)$values)
  }

  chol2inv(chol(part1))
  # chol2inv(chol(t(X) %*% invPsi %*% X))
}

# need to compute h2 from
QE_mix <- function(X, bmix, Y, invPsi){ # only for the Dtest
  t(Y - X %*% bmix) %*% invPsi %*% (Y - X %*% bmix)
}

#' @importFrom stats pf
#' @param QMmix Model heterogeneity test object containing `value` and `df`.
#' @param QEmix Residual heterogeneity statistic used as the denominator.
#' @param num_obs Number of observations contributing to the test.
#' @noRd
f_test <- function(QMmix, QEmix, num_obs) {
  # QMmix <- t(matrix(bmix)) %*% chol2inv(chol(covbmix)) %*% bmix
  # QEmix <- QE_mix(X, bmix, Y, invPsi)

  F_value <- QMmix[['value']] / QEmix

  df1 <- QMmix[['df']]
  df2 <- num_obs - QMmix[['df']]
  Fp_value <- pf(as.numeric(F_value), df1, df2, lower.tail = FALSE)

  list(value = F_value,
       df1 = df1,
       df2 = df2,
       p = Fp_value)
}

predicted_values <- function(beta, design_matrix) {
  design_matrix %*% beta
}

residual_values <- function(predicted_values, effect_size) {
  effect_size - predicted_values
}

robust_se <- function(data, clusterID, Psi, X,
                      cov_b, residuals, robust_args = list()) {
  control <- resolve_robust_args(robust_args)
  X <- as.matrix(X)
  Psi <- as.matrix(Psi)
  cov_b <- as.matrix(cov_b)
  residuals <- as.numeric(residuals)

  if(!is.character(clusterID) || length(clusterID) != 1L || !clusterID %in% names(data)) {
    stop("robustID must name one column in the analysis data.")
  }
  cluster <- data[[clusterID]]
  if(length(cluster) != nrow(X) || length(residuals) != nrow(X)) {
    stop("Robust covariance inputs do not align with the fitted design matrix.")
  }
  if(anyNA(cluster)) {
    stop("The robust clustering variable contains missing values.")
  }
  if(any(dim(Psi) != c(nrow(X), nrow(X))) || any(dim(cov_b) != c(ncol(X), ncol(X)))) {
    stop("Robust covariance matrices are not conformable with the fitted design matrix.")
  }

  cluster <- factor(cluster, levels = unique(cluster))
  cluster_index <- split(seq_len(nrow(X)), cluster)
  G <- length(cluster_index)
  N <- nrow(X)
  p <- ncol(X)
  if(G < 2L) {
    stop("Cluster-robust covariance requires at least two clusters.")
  }

  chol_psi <- tryCatch(chol(Psi), error = function(e) NULL)
  if(is.null(chol_psi)) {
    stop("The model-implied covariance could not be factorized for robust inference.")
  }
  # If R'R = Psi, solve(R', .) whitens with respect to Psi^{-1}.
  X_white <- forwardsolve(t(chol_psi), X)
  residuals_white <- as.numeric(forwardsolve(t(chol_psi), residuals))
  H <- X_white %*% cov_b %*% t(X_white)
  H <- (H + t(H)) / 2
  M <- diag(N) - H

  make_adjustments <- function(type) {
    scalar <- switch(
      type,
      CR0 = 1,
      CR1 = G / (G - 1),
      CR1P = if(G > p) G / (G - p) else NA_real_,
      CR1S = if(N > p) (G / (G - 1)) * ((N - 1) / (N - p)) else NA_real_,
      1
    )
    if(type %in% c("CR0", "CR1", "CR1P", "CR1S")) {
      if(!is.finite(scalar)) {
        stop(type, " is undefined for this combination of clusters and coefficients.")
      }
      return(lapply(cluster_index, function(idx) diag(sqrt(scalar), length(idx))))
    }

    exponent <- if(type == "CR2") -0.5 else -1
    lapply(cluster_index, function(idx) {
      robust_symmetric_power(M[idx, idx, drop = FALSE], exponent = exponent,
                             tol = control$tol)
    })
  }

  selected_type <- control$type
  adjustments <- tryCatch(make_adjustments(selected_type), error = function(e) e)
  fallback_message <- NULL
  if(inherits(adjustments, "error")) {
    if(control$fallback == "error") stop(adjustments)
    fallback_message <- paste0(selected_type, " was unavailable: ", conditionMessage(adjustments),
                               "; using ", control$fallback, ".")
    selected_type <- control$fallback
    adjustments <- make_adjustments(selected_type)
  }

  covariance_from_adjustments <- function(adj) {
    meat <- matrix(0, nrow = p, ncol = p)
    for(ii in seq_along(cluster_index)) {
      idx <- cluster_index[[ii]]
      score <- crossprod(X_white[idx, , drop = FALSE],
                         adj[[ii]] %*% residuals_white[idx])
      meat <- meat + tcrossprod(as.numeric(score))
    }
    cov_b %*% meat %*% cov_b
  }

  adjustment_for <- function(type) make_adjustments(type)
  vcov_selected <- covariance_from_adjustments(adjustments)
  vcov_cr0 <- covariance_from_adjustments(adjustment_for("CR0"))
  vcov_cr1 <- covariance_from_adjustments(adjustment_for("CR1"))
  vcov_cr1s <- covariance_from_adjustments(adjustment_for("CR1S"))

  internals <- list(
    X_white = X_white,
    residual_maker = M,
    bread = cov_b,
    cluster_index = cluster_index,
    adjustments = adjustments
  )
  df <- robust_df_for_contrasts(internals, diag(p), method = control$inference,
                                n_clusters = G, n_coefficients = p)

  dimnames(vcov_selected) <- dimnames(cov_b)
  dimnames(vcov_cr0) <- dimnames(cov_b)
  dimnames(vcov_cr1) <- dimnames(cov_b)
  dimnames(vcov_cr1s) <- dimnames(cov_b)

  structure(list(
    vcov = vcov_selected,
    type = selected_type,
    requested_type = control$type,
    inference = control$inference,
    df = df,
    n_clusters = G,
    n_coefficients = p,
    cluster = clusterID,
    target = control$target,
    level = control$level,
    fallback_message = fallback_message,
    # Additional covariance components and residual degrees of freedom.
    vb_0 = vcov_cr0,
    vb_1 = vcov_cr1,
    vb_2 = vcov_cr1s,
    residual_df = G - p,
    internals = internals
  ), class = "mars_robust")
}


#---------- for CI --------------------------

#' @importFrom stats qnorm
#' @param beta Numeric vector of coefficient estimates.
#' @param level Confidence level.
#' @param se Numeric vector of standard errors.
#' @noRd
ciFun <- function(beta, level, se) { # two for each one lower one upper
  crit <- qnorm(level/2, lower.tail=FALSE)
  Low <- c(beta - crit * se)
  Upp <- c(beta + crit * se)
  c(Low, Upp)
}

#ciFun(b, .95, sqrt(diag(covbmix)))
