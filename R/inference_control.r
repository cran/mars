# Shared checks for fitting, inference and downstream synthesis.
mars_check_convergence <- function(object, action = c("warn", "stop")) {
  action <- match.arg(action)
  code <- object$optim_values$convergence
  if(!is.null(code) && (!is.finite(code) || code != 0)) {
    msg <- paste0("MARS optimization did not converge (code ", code, "): ",
      object$optim_values$message, ". Increase control$maxit or inspect the model before inference.")
    if(action == "stop") stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }
  invisible(object)
}

mars_optim_control <- function(control, tol) {
  if(!is.list(control) || (length(control) &&
     (is.null(names(control)) || any(!nzchar(names(control))) || anyDuplicated(names(control)))))
    stop("control must be a named list of optimizer controls.")
  out <- utils::modifyList(list(factr = tol, maxit = 1000L), control)
  if(length(out$maxit) != 1L || !is.numeric(out$maxit) || !is.finite(out$maxit) ||
     out$maxit < 1 || out$maxit != as.integer(out$maxit))
    stop("control$maxit must be a positive integer.")
  out
}

mars_select_vcov <- function(object, vcov_method = NULL) {
  if(is.null(vcov_method)) vcov_method <- if(is.null(object$vcov_method)) "gls" else object$vcov_method
  vcov_method <- match.arg(vcov_method, c("gls", "observed"))
  if(is.null(object$varcov_beta_gls)) object$varcov_beta_gls <- object$varcov_beta
  if(is.null(object$beta_r_int_gls)) object$beta_r_int_gls <- object$beta_r_int
  if(is.null(object$varcov_beta_int_gls)) object$varcov_beta_int_gls <- object$varcov_beta_int
  if(is.null(object$QM_gls)) object$QM_gls <- object$QM
  if(is.null(object$F_test_gls)) object$F_test_gls <- object$F_test
  object$vcov_method <- vcov_method
  if(vcov_method == "gls") {
    object$varcov_beta <- object$varcov_beta_gls
    object$QM <- object$QM_gls
    object$F_test <- object$F_test_gls
    object$beta_r_int <- object$beta_r_int_gls
    object$varcov_beta_int <- object$varcov_beta_int_gls
  } else {
    if(!identical(object$estimator, "MLE"))
      stop("Observed-information coefficient covariance currently requires an ML (MLE) fit.")
    mars_check_convergence(object, "stop")
    if(isTRUE(object$fixed_tau2)) {
      object$varcov_beta <- object$varcov_beta_gls
    } else {
      H <- object$optim_values$hessian
      if(is.null(H) || any(!is.finite(H)) || !isSymmetric(H) ||
         inherits(try(chol(H), silent = TRUE), "try-error"))
        stop("Observed-information covariance requires a positive-definite full likelihood Hessian; no regularization is applied.")
      Tau <- object$est_values$Tau
      smallest_tau <- if(is.null(Tau)) Inf else if(is.matrix(Tau))
        min(eigen(Tau, symmetric = TRUE, only.values = TRUE)$values) else min(Tau)
      if(smallest_tau <= 1e-8)
        stop("Observed-information Wald inference is unavailable at a heterogeneity boundary; inspect profile likelihood instead.")
      par <- object$optim_values$par
      bounds <- params_helper(q_f=object$q_f, q_r=object$q_r,
        structure=object$structure, q_scale=length(par)-object$q_f,
        scale_model=!is.null(object$scale_formula))
      active_lower <- is.finite(bounds$lower) &
        par - bounds$lower <= 1e-7 * pmax(1,abs(bounds$lower))
      active_upper <- is.finite(bounds$upper) &
        bounds$upper - par <= 1e-7 * pmax(1,abs(bounds$upper))
      if(any(active_lower | active_upper))
        stop("Observed-information Wald inference requires an interior solution; an optimizer boundary is active.")
      p <- ncol(object$design_matrix)
      # Objective is -2 log L (up to constants). Invert the FULL Hessian first.
      V <- 2 * chol2inv(chol(H))
      object$varcov_beta <- V[seq_len(p), seq_len(p), drop = FALSE]
    }
  }
  if(vcov_method == "observed" && !is.null(object$varcov_beta)) {
    dimnames(object$varcov_beta) <- list(colnames(object$design_matrix), colnames(object$design_matrix))
  }
  if(vcov_method == "observed" && !is.null(object$beta_r)) {
    X0 <- object$design_matrix_intercept
    if(!is.null(X0)) {
      X <- object$design_matrix
      W <- object$weight_matrix
      # Preserve the original joint-test target under a covariance override.
      # The original intercept/effect means are a linear projection of the
      # full coefficient vector, including multivariate moderators.
      A <- solve(crossprod(X0, W %*% X0), crossprod(X0, W %*% X))
      object$beta_r_int <- A %*% object$beta_r
      object$varcov_beta_int <- A %*% object$varcov_beta %*% t(A)
      object$QM <- QM(object$beta_r_int, object$varcov_beta_int)
    } else if(is.null(object$QM_gls$df) || object$QM_gls$df == length(object$beta_r)) {
      object$QM <- QM(object$beta_r, object$varcov_beta)
    } else {
      object["QM"] <- list(NULL)
    }
    # The residual-scaled GLS F statistic is not an observed-information test.
    object["F_test"] <- list(NULL)
  }
  object
}
