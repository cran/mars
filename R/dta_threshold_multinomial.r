# Logistic interval masses in log space. The width term depends on the
# scale and cutoffs only, so it is constant as study locations vary.
dta_threshold_multinomial_study <- function(location, scale, L, study, grid) {
  parts <- lapply(seq_len(2L), function(j) {
    bins <- study[[j]]
    list(lower = bins$lower / scale[j], upper = bins$upper / scale[j],
         counts = bins$counts,
         width = sum(bins$counts * log(-expm1(-(bins$upper - bins$lower) / scale[j]))))
  })
  kernel <- function(eta) {
    value <- numeric(ncol(eta))
    for(j in seq_len(2L)) {
      bins <- parts[[j]]
      a <- outer(bins$lower, eta[j, ], "-")
      b <- outer(bins$upper, eta[j, ], "-")
      value <- value + bins$width + colSums(bins$counts *
        (stats::plogis(-a, log.p = TRUE) + stats::plogis(b, log.p = TRUE)))
    }
    value
  }
  derivatives <- function(eta) {
    score <- information <- numeric(2L)
    for(j in seq_len(2L)) {
      bins <- parts[[j]]
      a <- bins$lower - eta[j]
      b <- bins$upper - eta[j]
      pa <- stats::plogis(a)
      qa <- stats::plogis(-a)
      pb <- stats::plogis(b)
      qb <- stats::plogis(-b)
      score[j] <- sum(bins$counts * (pa - qb))
      information[j] <- sum(bins$counts * (pa * qa + pb * qb))
    }
    list(score = score, information = information)
  }
  dta_adaptive_study(location / scale, L / scale, grid, kernel, derivatives)
}

dta_threshold_multinomial_fit <- function(prepared, structure, quadrature, control) {
  score_bins <- prepared$score_bins
  limits <- range(prepared$cutoffs$threshold)
  center <- sum(limits / 2)
  unit <- max(abs(limits - center))
  groups <- split(score_bins, score_bins$study_id)
  if(length(groups) < 2L) stop("At least two studies are required for the multinomial model.")
  if(unit <= 0 || !is.finite(unit)) stop("At least two distinct thresholds are required.")

  strata <- c("diseased", "non_diseased")
  study_data <- lapply(groups, function(bins) {
    lapply(strata, function(stratum) {
      counts <- bins[[stratum]]
      occupied <- counts > 0
      counts <- counts[occupied]
      n <- sum(counts)
      list(lower = (bins$lower[occupied] - center) / unit,
           upper = (bins$upper[occupied] - center) / unit,
           counts = counts, saturated = sum(counts * log(counts / n)),
           constant = sum(lchoose(rev(cumsum(rev(counts))), counts)))
    })
  })
  score_ranges <- vapply(study_data, function(study)
    vapply(study, function(bins) c(any(is.finite(bins$lower)), any(is.finite(bins$upper))),
           logical(2L)), matrix(FALSE, 2L, 2L))
  if(any(rowSums(matrix(score_ranges, nrow = 4L)) == 0))
    stop("Each stratum needs observations on both sides of reported cutoffs across studies.")

  saturated <- vapply(study_data, function(study)
    sum(vapply(study, "[[", numeric(1), "saturated")), numeric(1))
  constant <- sum(vapply(study_data, function(study)
    sum(vapply(study, "[[", numeric(1), "constant")), numeric(1)))
  grid <- dta_normal_grid(quadrature)
  objective <- function(par) {
    scale <- exp(par[3:4])
    L <- dta_binomial_factor(par[-(1:4)], structure)
    value <- tryCatch(
      -sum(vapply(study_data, function(study)
        dta_threshold_multinomial_study(par[1:2], scale, L, study, grid), numeric(1)) - saturated),
      error = function(e) Inf
    )
    if(is.finite(value)) value else 1e100
  }

  # Start with common scales and locations inferred from empirical CDFs.
  location_start <- vapply(strata, function(stratum) {
    starts <- lapply(groups, function(bins) {
      counts <- bins[[stratum]]
      below <- cumsum(counts)[-length(counts)]
      above <- rev(cumsum(rev(counts)))[-1L]
      (bins$upper[-nrow(bins)] - center) / unit - .5 * (log(below + .5) - log(above + .5))
    })
    stats::median(unlist(starts, use.names = FALSE))
  }, numeric(1))
  lower <- c(-Inf, -Inf, -12, -12, 0, 0, if(structure == "UN") -Inf)
  upper <- c(Inf, Inf, 12, 12, rep(Inf, length(lower) - 4L))
  control <- mars_optim_control(control, tol = 1e5)
  if(!is.null(control$fnscale) && !identical(as.numeric(control$fnscale), 1))
    stop("Multinomial diagnostic models require control$fnscale = 1.")
  optim_values <- stats::optim(c(location_start, log(c(.5, .5)), .2, .2,
                                 if(structure == "UN") 0),
                               objective, method = "L-BFGS-B", lower = lower,
                               upper = upper, control = control)
  if(optim_values$value >= 1e100)
    stop("Could not evaluate the multinomial likelihood at the fitted parameters.")
  if(any(abs(optim_values$par[3:4]) >= 12 - 1e-6)) {
    optim_values$convergence <- 1L
    optim_values$message <- "A score scale reached its numerical optimization bound"
  }
  par <- optim_values$par
  V <- matrix(NA_real_, 4L, 4L)
  if(optim_values$convergence == 0L) {
    H <- tryCatch(stats::optimHess(par, objective), error = function(e) NULL)
    if(!is.null(H) && all(is.finite(H)) && rcond(H) > 1e-10) {
      R <- tryCatch(chol(H), error = function(e) NULL)
      if(!is.null(R)) V[,] <- chol2inv(R)[1:4, 1:4]
    }
    optim_values$hessian <- H
  }
  L <- dta_binomial_factor(par[-(1:4)], structure)
  tau <- tcrossprod(L * unit)
  dimnames(tau) <- list(strata, strata)
  fit <- list(optim_values = optim_values, estimation_method = "MLE",
              structure = structure,
              location = par[1:2], scale = exp(par[3:4]), vcov = V,
              center = center, unit = unit, quadrature = quadrature,
              log_likelihood = constant + sum(saturated) - optim_values$value)
  mars_check_convergence(fit)
  list(fit = fit, tau = tau,
       parameters = data.frame(stratum = strata, location = center + unit * fit$location,
                               scale = unit * fit$scale, row.names = NULL))
}
