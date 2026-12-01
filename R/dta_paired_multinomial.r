# Log probabilities in pp, pn, np, nn order. A study shift adds the
# same amount to both main effects and leaves their interaction fixed.
dta_paired_log_prob <- function(par, shift = 0) {
  eta <- rbind(sum(par) + 2 * shift, par[1L] + shift, par[2L] + shift, 0)
  peak <- pmax(eta[1L, ], eta[2L, ], eta[3L, ], 0)
  centered <- eta - rep(peak, each = 4L)
  centered - rep(log(colSums(exp(centered))), each = 4L)
}

dta_paired_multinomial_study <- function(par, counts, L, grid) {
  totals <- colSums(counts)
  score <- c(2, 1, 1, 0)
  observed <- as.numeric(crossprod(score, counts))
  kernel <- function(shift) {
    colSums(counts[, 1L] * dta_paired_log_prob(par[1:3], shift[1L, ])) +
      colSums(counts[, 2L] * dta_paired_log_prob(par[4:6], shift[2L, ]))
  }
  derivatives <- function(shift) {
    p <- cbind(exp(dta_paired_log_prob(par[1:3], shift[1L])),
               exp(dta_paired_log_prob(par[4:6], shift[2L])))
    expected <- as.numeric(crossprod(score, p))
    centered <- outer(score, expected, "-")
    list(score = observed - totals * expected,
         information = totals * colSums(p * centered^2))
  }
  dta_adaptive_study(c(0, 0), L, grid, kernel, derivatives)
}

# Marginal logits at the mean study effects, and their fixed-effect gradients.
dta_paired_margins <- function(par) {
  softplus <- function(x) -stats::plogis(-x, log.p = TRUE)
  margins <- function(p) {
    shifted <- stats::plogis(p[1:2] + p[3L])
    list(logits = p[1:2] + softplus(rev(p[1:2]) + p[3L]) - softplus(rev(p[1:2])),
         gradient = cbind(matrix(c(1, shifted[1] - stats::plogis(p[1]),
                                  shifted[2] - stats::plogis(p[2]), 1), 2L),
                          rev(shifted)))
  }
  se <- margins(par[1:3])
  sp <- margins(par[4:6])
  list(logits = as.vector(rbind(se$logits, -sp$logits)),
       gradient = as.matrix(Matrix::bdiag(se$gradient, -sp$gradient))[c(1, 3, 2, 4), ])
}

dta_paired_multinomial_fit <- function(joint, structure, quadrature, control) {
  strata <- c("diseased", "non_diseased")
  joint <- joint[order(joint$study_id, match(joint$stratum, strata)), ]
  counts <- as.matrix(joint[c("pp", "pn", "np", "nn")])
  n <- nrow(counts) / 2L
  if(n < 2L) stop("At least two paired studies are required.")
  totals <- rowSums(counts)
  groups <- split(seq_len(nrow(counts)), factor(joint$stratum, levels = strata))
  pooled <- lapply(groups, function(i) colSums(counts[i, , drop = FALSE]))
  if(any(unlist(pooled) == 0))
    stop("Each joint outcome must be observed in at least one study within each stratum.")
  initial <- unlist(lapply(pooled, function(x) {
    log_counts <- log(x)
    c(log_counts[2:3] - log_counts[4L], sum(log_counts[c(1, 4)]) - sum(log_counts[2:3]))
  }), use.names = FALSE)
  saturated <- rowSums(counts * log(pmax(counts, 1) / totals))
  constants <- apply(counts, 1L, function(x) sum(lchoose(rev(cumsum(rev(x))), x)))
  study_saturated <- colSums(matrix(saturated, nrow = 2L))
  study_data <- lapply(seq_len(n), function(i) t(counts[2L * i + c(-1L, 0L), , drop = FALSE]))
  grid <- dta_normal_grid(quadrature)
  objective <- function(par) {
    L <- dta_binomial_factor(par[-(1:6)], structure)
    value <- tryCatch(-sum(vapply(study_data, function(x)
      dta_paired_multinomial_study(par[1:6], x, L, grid), numeric(1)) -
        study_saturated), error = function(e) Inf)
    if(is.finite(value)) value else 1e100
  }

  control <- mars_optim_control(control, tol = 1e5)
  if(!is.null(control$fnscale) && !identical(as.numeric(control$fnscale), 1))
    stop("Multinomial diagnostic models require control$fnscale = 1.")
  opt <- stats::optim(c(initial, .3, .3, if(structure == "UN") 0),
                       objective, method = "L-BFGS-B",
                       lower = c(rep(-Inf, 6L), 0, 0, if(structure == "UN") -Inf),
                       control = control)
  if(opt$value >= 1e100) stop("Could not evaluate the paired multinomial likelihood at the fit.")
  V <- matrix(NA_real_, 4L, 4L)
  margins <- dta_paired_margins(opt$par[1:6])
  if(opt$convergence == 0L) {
    H <- tryCatch(stats::optimHess(opt$par, objective), error = function(e) NULL)
    if(!is.null(H) && all(is.finite(H)) && rcond(H) > 1e-10) {
      R <- tryCatch(chol(H), error = function(e) NULL)
      if(!is.null(R)) V <- margins$gradient %*% chol2inv(R)[1:6, 1:6] %*% t(margins$gradient)
    }
    opt$hessian <- H
  }
  tau <- tcrossprod(dta_binomial_factor(opt$par[-(1:6)], structure))
  dimnames(tau) <- list(strata, strata)
  association <- data.frame(stratum = strata, odds_ratio = exp(opt$par[c(3, 6)]),
                            row.names = NULL)
  fit <- list(optim_values = opt, estimation_method = "MLE", structure = structure,
              coefficients = margins$logits, vcov = V, quadrature = quadrature,
              log_likelihood = sum(constants + saturated) - opt$value)
  mars_check_convergence(fit)
  list(fit = fit, tau = tau, association = association)
}
