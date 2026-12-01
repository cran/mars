# Tensor quadrature for two independent standard normal coordinates.
dta_normal_grid <- function(order) {
  jacobi <- matrix(0, order, order)
  off_diagonal <- cbind(seq_len(order - 1L), seq_len(order - 1L) + 1L)
  jacobi[off_diagonal] <- jacobi[off_diagonal[, 2:1]] <- sqrt(seq_len(order - 1L))
  rule <- eigen(jacobi, symmetric = TRUE)
  nodes <- as.matrix(expand.grid(rule$values, rule$values))
  log_weights <- 2 * log(abs(rule$vectors[1, ]))
  list(nodes = nodes, log_adjustment = as.vector(outer(log_weights, log_weights, "+")) +
         rowSums(nodes^2) / 2)
}

dta_binomial_factor <- function(par, structure) {
  lower <- if(structure == "UN") par[3L] else 0
  matrix(c(par[1L], lower, 0, par[2L]), 2L)
}

dta_binomial_log_kernel <- function(eta, events, failures) {
  events * stats::plogis(eta, log.p = TRUE) +
    failures * stats::plogis(eta, lower.tail = FALSE, log.p = TRUE)
}

dta_binomial_study <- function(mu, events, failures, L, grid) {
  total <- events + failures
  kernel <- function(eta) colSums(dta_binomial_log_kernel(eta, events, failures))
  derivatives <- function(eta) {
    p <- stats::plogis(eta)
    q <- stats::plogis(-eta)
    list(score = events * q - failures * p, information = total * p * q)
  }
  dta_adaptive_study(mu, L, grid, kernel, derivatives)
}

# Find the conditional mode in standard normal coordinates, then center
# and scale the normal quadrature rule at the mode.
dta_adaptive_study <- function(mu, L, grid, kernel, derivatives) {
  z <- c(0, 0)
  eta <- mu
  log_kernel <- kernel(matrix(eta, nrow = 2L))
  converged <- FALSE
  for(iteration in seq_len(100L)) {
    parts <- derivatives(eta)
    R <- chol(diag(2L) + crossprod(L, parts$information * L))
    score <- crossprod(L, parts$score) - z
    step <- as.numeric(backsolve(R, forwardsolve(t(R), score)))
    if(max(abs(step)) <= 1e-8 * (1 + max(abs(z)))) {
      converged <- TRUE
      break
    }
    for(backtrack in seq_len(60L)) {
      candidate <- z + step
      next_eta <- mu + as.numeric(L %*% candidate)
      next_kernel <- kernel(matrix(next_eta, nrow = 2L)) - sum(candidate^2) / 2
      if(is.finite(next_kernel) &&
         next_kernel >= log_kernel - 1e-12 * max(1, abs(log_kernel))) break
      step <- step / 2
    }
    if(backtrack == 60L) break
    z <- candidate
    eta <- next_eta
    log_kernel <- next_kernel
  }
  if(!converged) stop("Could not locate a study's conditional mode.")

  nodes <- sweep(backsolve(R, t(grid$nodes)), 1L, z, "+")
  logits <- sweep(L %*% nodes, 1L, mu, "+")
  weighted_kernel <- kernel(logits) - colSums(nodes^2) / 2 + grid$log_adjustment
  peak <- max(weighted_kernel)
  peak + log(sum(exp(weighted_kernel - peak))) - sum(log(diag(R)))
}

dta_binomial_fit <- function(X, events, failures, structure, quadrature, control) {
  p <- ncol(X)
  beta_index <- seq_len(p)
  column_scale <- apply(abs(X), 2L, max)
  X <- sweep(X, 2L, column_scale, "/")
  events <- matrix(events, nrow = 2L)
  failures <- matrix(failures, nrow = 2L)
  if(any(rowSums(events) == 0 | rowSums(failures) == 0))
    stop("Each endpoint must have both successes and failures across the included studies.")
  grid <- dta_normal_grid(quadrature)
  total <- events + failures
  # Center at the saturated log kernel to keep optimization tolerances useful
  # when the binomial totals are large.
  saturated <- colSums(events * log(pmax(events, 1) / total) +
                         failures * log(pmax(failures, 1) / total))
  objective <- function(par) {
    eta <- matrix(as.numeric(X %*% par[beta_index]), nrow = 2L)
    L <- dta_binomial_factor(par[-beta_index], structure)
    -sum(vapply(seq_len(ncol(eta)), function(i)
      dta_binomial_study(eta[, i], events[, i], failures[, i], L, grid) - saturated[i], numeric(1)))
  }

  # Empirical logits initialize the optimizer. The objective uses raw counts.
  beta_start <- qr.solve(X, as.vector(log(events + .5) - log(failures + .5)))
  lower <- c(rep(-Inf, p), 0, 0, if(structure == "UN") -Inf)
  control <- mars_optim_control(control, tol = 1e5)
  if(!is.null(control$fnscale) && !identical(as.numeric(control$fnscale), 1))
    stop("Binomial diagnostic models require control$fnscale = 1.")
  optim_values <- stats::optim(c(beta_start, .5, .5, if(structure == "UN") 0),
                               objective, method = "L-BFGS-B", lower = lower,
                               control = control)
  beta <- stats::setNames(optim_values$par[beta_index] / column_scale, colnames(X))
  L <- dta_binomial_factor(optim_values$par[-beta_index], structure)
  V <- matrix(NA_real_, p, p, dimnames = list(names(beta), names(beta)))
  if(optim_values$convergence == 0L) {
    H <- tryCatch(stats::optimHess(optim_values$par, objective), error = function(e) NULL)
    # An unidentified observed information matrix supplies no Wald covariance.
    if(!is.null(H) && all(is.finite(H)) && rcond(H) > 1e-10) {
      R <- tryCatch(chol(H), error = function(e) NULL)
      if(!is.null(R))
        V[,] <- chol2inv(R)[beta_index, beta_index] / outer(column_scale, column_scale)
    }
    optim_values$hessian <- H
  }
  log_likelihood <- sum(lchoose(total, events)) + sum(saturated) - optim_values$value
  fit <- list(coefficients = beta, vcov = V, tau = tcrossprod(L),
              optim_values = optim_values, estimation_method = "MLE",
              log_likelihood = log_likelihood, quadrature = quadrature)
  mars_check_convergence(fit)
  fit
}
