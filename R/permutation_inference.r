rs_permutation_spec <- function(args, scheme = c("auto", "sign", "moderators"),
                                assume_exchangeable = FALSE) {
  scheme <- match.arg(scheme)
  args <- rs_prepare_args(rs_mars_args(args))
  if(args$structure != "univariate" || !is.null(args$effectsize_type) ||
     is.null(args$formula) || !is.null(args$weights) || !is.null(args$robustID) ||
     isTRUE(args$lasso) || !is.null(args$scale_formula))
    stop("Permutation inference supports independent univariate formula models without supplied weights, robust clustering, LASSO, or scale models.")
  if(!args$estimation_method %in% c("MLE", "REML"))
    stop("Permutation inference requires MLE or REML estimation.")
  data <- args$data
  rs_groups(data, args$studyID, args$structure, args$formula)
  if(anyDuplicated(data[[args$studyID]])) stop("Permutation inference requires one independent observation per study.")
  if(!is.symbol(args$formula[[2L]])) stop("Permutation inference requires an untransformed response column.")
  response <- as.character(args$formula[[2L]])
  if(!args$variance %in% names(data) || any(!is.finite(data[[args$variance]])) ||
     any(data[[args$variance]] <= 0)) stop("Permutation inference requires finite positive sampling variances.")
  frame <- stats::model.frame(args$formula, data, na.action = stats::na.fail)
  X <- stats::model.matrix(args$formula, frame)
  if(nrow(X) <= ncol(X) || qr(X)$rank != ncol(X))
    stop("Permutation inference requires a full-rank design with positive residual degrees of freedom.")
  if(any(!is.finite(stats::model.response(frame)))) stop("Permutation response must be finite.")
  intercept <- which(colnames(X) == "(Intercept)")
  if(scheme == "auto") scheme <- if(ncol(X) == 1L && length(intercept)) "sign" else "moderators"
  if(scheme == "sign" && (ncol(X) != 1L || !length(intercept)))
    stop("Sign permutation requires an intercept-only mean-effect model.")
  variables <- all.vars(stats::delete.response(stats::terms(args$formula, data = data)))
  if(scheme == "moderators") {
    if(!isTRUE(assume_exchangeable))
      stop("Moderator permutation requires assume_exchangeable = TRUE: moderator blocks must be exchangeable relative to effects and variances under the global null.")
    if(!length(variables) || any(!variables %in% names(data)) ||
       any(variables %in% c(response, args$studyID, args$variance)))
      stop("Moderator permutation requires data columns distinct from the response, variance, and study ID.")
  }
  tested <- if(scheme == "sign") colnames(X) else setdiff(colnames(X), "(Intercept)")
  ids <- if(scheme == "moderators") make.unique(c(tested, ".omnibus")) else tested
  kinds <- c(rep("coefficient", length(tested)), if(scheme == "moderators") "omnibus")
  list(args = args, data = data, scheme = scheme, response = response,
       variables = variables, n = nrow(data),
       tested = tested, statistic_ids = ids, statistic_kind = kinds,
       null = if(scheme == "sign") "Mean effect equals zero; independent symmetric errors" else
         "All moderator coefficients equal zero; exchangeable moderator blocks")
}

rs_random_transform <- function(spec) {
  if(spec$scheme == "sign") sample(c(-1, 1), spec$n, replace = TRUE) else sample.int(spec$n)
}

rs_permutation_data <- function(spec, transform) {
  data <- spec$data
  if(spec$scheme == "sign") data[[spec$response]] <- data[[spec$response]] * transform
  else data[, spec$variables] <- spec$data[transform, spec$variables, drop = FALSE]
  data
}

rs_permutation_stat <- function(fit, spec) {
  beta <- as.numeric(fit$beta_r)
  names(beta) <- colnames(fit$design_matrix)
  V <- as.matrix(fit$varcov_beta)
  terms <- spec$tested
  i <- match(terms, names(beta))
  if(anyNA(i) || any(!is.finite(beta[i])) || any(!is.finite(V)) ||
     any(diag(V)[i] <= 0)) stop("Non-estimable permutation statistic.")
  out <- stats::setNames(beta[i]/sqrt(diag(V)[i]), terms)
  if(spec$scheme == "moderators")
    out <- c(out, .omnibus = as.numeric(crossprod(beta[i], solve(V[i,i,drop=FALSE], beta[i]))))
  names(out) <- spec$statistic_ids
  out
}

rs_index_permutations <- function(x) {
  if(length(x) == 1L) return(matrix(x, nrow = 1L))
  do.call(rbind, lapply(seq_along(x), function(j)
    cbind(x[j], rs_index_permutations(x[-j]))))
}

rs_permutation_test <- function(args, number, future_seed, exact, scheme,
                                assume_exchangeable, alternative, max_exact, call) {
  number <- rs_count(number, "number_permutations")
  max_exact <- rs_count(max_exact, "max_exact")
  if(!is.logical(exact) || length(exact) != 1L || is.na(exact)) stop("exact must be TRUE or FALSE.")
  alternative <- match.arg(alternative, c("two.sided", "greater", "less"))
  spec <- rs_permutation_spec(args, scheme, assume_exchangeable)
  original <- rs_try(function() do.call(mars, spec$args), "stop")
  observed <- rs_permutation_stat(original, spec)
  if(exact) {
    possibilities <- if(spec$scheme == "sign") 2^spec$n else factorial(spec$n)
    if(!is.finite(possibilities) || possibilities > max_exact)
      stop("Exact enumeration exceeds max_exact; use random permutations or a smaller design.")
    transformations <- if(spec$scheme == "sign")
      as.matrix(expand.grid(rep(list(c(-1, 1)), spec$n))) else rs_index_permutations(seq_len(spec$n))
    out <- apply_replicates(seq_len(nrow(transformations)), function(i) {
      a <- spec$args; a$data <- rs_permutation_data(spec, transformations[i,])
      rs_try(function() do.call(mars, a), "keep")
    }, future_seed)
  } else {
    # Sampling and fitting share the future RNG stream; identity is included once.
    draws <- apply_replicates(seq_len(number), function(i) {
      a <- spec$args; a$data <- rs_permutation_data(spec, rs_random_transform(spec))
      rs_try(function() do.call(mars, a), "keep")
    }, future_seed)
    out <- c(list(original), draws)
  }
  statistics <- matrix(unlist(lapply(out, function(fit) {
    if(inherits(fit, "mars_resample_error")) return(rep(NA_real_, length(observed)))
    tryCatch(rs_permutation_stat(fit, spec), error = function(e) rep(NA_real_, length(observed)))
  })), nrow = length(out), byrow = TRUE)
  colnames(statistics) <- names(observed)
  out <- rs_list(out, "permutation", original, call)
  attr(out, "permutation") <- list(statistics = statistics, observed = observed,
    statistic_kind = spec$statistic_kind,
    exact = exact, alternative = alternative, scheme = spec$scheme, null = spec$null,
    requested = number, tolerance = sqrt(.Machine$double.eps))
  out
}

rs_permutation_summary <- function(object, quantiles) {
  quantiles <- rs_quantiles(quantiles)
  meta <- attr(object, "permutation", exact = TRUE)
  if(is.null(meta)) stop("Permutation inference requires output from replicate_permutation(); a plain list has no observed/null-statistic contract.")
  if(length(meta$statistic_kind) != ncol(meta$statistics) || anyDuplicated(colnames(meta$statistics)))
    stop("Permutation statistics require unique identifiers and explicit statistic-kind metadata.")
  M <- meta$statistics; observed <- meta$observed
  n <- nrow(M); count <- colSums(is.finite(M))
  p <- se <- stats::setNames(rep(NA_real_, ncol(M)), colnames(M))
  for(j in seq_len(ncol(M))) if(count[j] == n) {
    x <- M[,j]; target <- observed[j]
    tail <- if(meta$statistic_kind[j] == "omnibus") "greater" else meta$alternative
    tolerance <- meta$tolerance * max(1, abs(target))
    extreme <- switch(tail, two.sided = abs(x) >= abs(target)-tolerance,
                      greater = x >= target-tolerance, less = x <= target+tolerance)
    p[j] <- mean(extreme)
    # Exact probabilities have no Monte Carlo sampling uncertainty.
    se[j] <- if(meta$exact) 0 else sqrt(p[j]*(1-p[j])/max(1, n-1L))
  }
  q <- matrix(unlist(lapply(seq_len(ncol(M)), function(j) {
    x <- M[,j]; x <- x[is.finite(x)]
    if(length(x)) as.numeric(stats::quantile(x, quantiles, names = FALSE)) else rep(NA_real_, length(quantiles))
  })), nrow = ncol(M), byrow = TRUE)
  dimnames(q) <- list(colnames(M), paste0(format(quantiles*100, trim = TRUE), "%"))
  out <- list(summary = data.frame(observed_statistic = observed, p_value = p,
                                   monte_carlo_se = se, n_valid = count,
                                   sufficient = count == n),
              quantiles = q, robust_type = "permutation", number_repl = n,
              number_success = sum(rowSums(is.finite(M)) == ncol(M)),
              number_failed = sum(rowSums(is.finite(M)) != ncol(M)),
              exact = meta$exact, scheme = meta$scheme, null = meta$null,
              alternative = meta$alternative, interval_method = "none; null-statistic quantiles are not confidence intervals",
              model_information = alt_model_information(attr(object, "original_fit")),
              original_fit = attr(object, "original_fit"),
              boot_repl = as.data.frame(M, check.names = FALSE))
  class(out) <- "mars_boot"
  out
}
