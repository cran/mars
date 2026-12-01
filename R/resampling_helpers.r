# Shared resampling contracts. Independent units are never split across copies.
nma_resample_args <- function(data, treatment_1, treatment_2, args) {
  treatments <- sort(unique(c(as.character(data[[treatment_1]]), as.character(data[[treatment_2]]))))
  if(is.null(args$reference)) args$reference <- treatments[1L]
  args$.expected_treatments <- treatments
  args$moderators <- rs_freeze_formula(args$moderators, data)
  args
}

# Model-frame terms retain makepredictcall() state for poly(), scale() and splines.
rs_design_spec <- function(formula, data) {
  frame <- stats::model.frame(formula, data, na.action = stats::na.pass)
  for(nm in names(frame)) if(is.character(frame[[nm]])) frame[[nm]] <- factor(frame[[nm]])
  terms <- attr(frame, "terms")
  matrix <- stats::model.matrix(terms, frame)
  list(terms = terms, xlevels = stats::.getXlevels(terms, frame),
       contrasts = attr(matrix, "contrasts"), columns = colnames(matrix))
}

rs_design_matrix <- function(spec, data) {
  frame <- stats::model.frame(spec$terms, data, na.action = stats::na.pass,
                             xlev = spec$xlevels)
  matrix <- stats::model.matrix(spec$terms, frame, contrasts.arg = spec$contrasts)
  if(!identical(colnames(matrix), spec$columns))
    stop("Resample design differs from the original coefficient coordinates.")
  matrix
}

rs_freeze_formula <- function(formula, data, fixed = FALSE) {
  if(is.null(formula) || !inherits(formula, "formula")) return(formula)
  if(is.null(attr(formula, "mars_resample_design", exact = TRUE))) {
    design_formula <- if(fixed) parse_formula(formula)$fixed else formula
    attr(formula, "mars_resample_design") <- rs_design_spec(design_formula, data)
  }
  formula
}

rs_prepare_args <- function(args, source_fit = NULL) {
  if(is.null(args$structure)) args$structure <- if(!is.null(args$formula)) {
    if(length(parse_formula(args$formula)$randomeffect)) "multilevel" else "univariate"
  } else if(isTRUE(args$lasso)) "multivariate" else "UN"
  design_data <- args$data
  needs_design <- (!is.null(args$formula) && is.null(attr(args$formula, "mars_resample_design", exact = TRUE))) ||
    (!is.null(args$multivariate_covs) && is.null(attr(args$multivariate_covs, "mars_resample_design", exact = TRUE)))
  if(inherits(source_fit, "pub_bias")) source_fit <- source_fit$mars_object
  if(!is.null(source_fit$data)) {
    design_data <- source_fit$data
  } else if((identical(args$missing, "em") || isTRUE(args$lasso) ||
             identical(args$effectsize_type, "cor")) && needs_design) {
    design_data <- rs_try(function() do.call(mars, rs_mars_args(args)), "stop")$data
  } else if(!identical(args$missing, "em")) {
    design_data <- design_data[stats::complete.cases(design_data), , drop = FALSE]
  }
  args$formula <- rs_freeze_formula(args$formula, design_data, fixed = TRUE)
  if(is.list(args$scale_formula)) args$scale_formula <- lapply(args$scale_formula,
    rs_freeze_formula, data = design_data) else
      args$scale_formula <- rs_freeze_formula(args$scale_formula, design_data)
  if(!is.null(args$multivariate_covs)) {
    covs <- args$multivariate_covs
    if(is.null(attr(covs, "mars_resample_design", exact = TRUE))) {
      attr(covs, "mars_resample_design") <- rs_design_spec(
        stats::update(covs, ~ . - 1), design_data)
    }
    args$multivariate_covs <- covs
  }
  if(is.null(args$formula) && !is.null(args$effectID) && args$effectID %in% names(args$data) &&
     !identical(args$effectsize_type, "cor") && is.null(args$.expected_effects))
    args$.expected_effects <- unique(as.character(design_data[[args$effectID]]))
  args
}

rs_capture_args <- function(fun, envir, dots) {
  args <- mget(setdiff(names(formals(fun)), c("...", "leave_out")), envir = envir)
  c(args, dots)
}

rs_fit <- function(args) {
  if(!is.null(args$.expected_effects) &&
     !setequal(as.character(args$data[[args$effectID]]), args$.expected_effects))
    stop("Resample lost original outcomes; the original parameters are not estimable.")
  fit <- do.call(mars, rs_mars_args(args))
  target <- args$jackknife_target
  if(!is.null(target)) target <- match.arg(target,
    c("complete_data", "beta_selection", "beta_binomial", "logistic_selection"))
  if(!is.null(target) && target != "complete_data") {
    fit <- rs_try(function() fit, "stop")
    fit <- do.call(publication_bias,
      c(list(mars_object = fit, method = target), args$publication_bias_args))
  }
  fit
}

rs_count <- function(x, name, minimum = 1L) {
  if(!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
     x < minimum || x != floor(x) || x > .Machine$integer.max)
    stop(name, " must be a finite integer >= ", minimum, ".", call. = FALSE)
  as.integer(x)
}

rs_quantiles <- function(x) {
  if(!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
     any(x < 0 | x > 1) || anyDuplicated(x))
    stop("quantiles must be distinct finite probabilities in [0, 1].", call. = FALSE)
  x
}

rs_level <- function(x) {
  if(!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1)
    stop("level must be a finite probability strictly between zero and one.", call. = FALSE)
  x
}

rs_groups <- function(data, studyID, structure, formula = NULL, robustID = NULL) {
  if(!is.data.frame(data) || !nrow(data)) stop("data must be a non-empty data frame.")
  random <- if(structure == "multilevel") {
    if(is.null(formula)) stop("Multilevel resampling requires formula.")
    parse_randomname(parse_formula(formula)$randomeffect)
  } else character()
  ids <- unique(c(studyID, random, robustID))
  if(!length(ids) || anyNA(ids) || any(!ids %in% names(data)))
    stop("Resampling IDs must name columns in data.")
  if(length(robustID) > 1L) stop("Resampling requires a single robustID column.")
  for(nm in ids) if(anyNA(data[[nm]]) || any(!nzchar(as.character(data[[nm]]))))
    stop("Resampling IDs must be nonmissing and nonempty: ", nm)
  unit <- if(!is.null(robustID)) robustID else if(length(random)) random[1L] else studyID
  values <- unique(data[[unit]])
  groups <- lapply(values, function(x) which(data[[unit]] == x))
  # A dependence block must lie wholly inside the chosen independent unit.
  for(nm in unique(c(studyID, if(length(random)) random[1L]))) {
    spans <- tapply(as.character(data[[unit]]), as.character(data[[nm]]),
                    function(z) length(unique(z)))
    if(any(spans > 1L)) stop("Independent resampling units split a dependence block: ", nm)
  }
  list(groups = groups, values = values, unit = unit, ids = ids)
}

rs_weights <- function(weights, data, groups, selected, bootstrap = FALSE,
                       effectsize_type = NULL) {
  if(is.null(weights)) return(NULL)
  if(identical(effectsize_type, "cor"))
    stop("Resampling supplied weights for expanded correlation data is unsupported; use computed sampling covariance.")
  W <- as.matrix(weights)
  if(!is.numeric(W) || !identical(dim(W), c(nrow(data), nrow(data))) ||
     any(!is.finite(W)) || !isSymmetric(W) ||
     inherits(try(chol(W), silent = TRUE), "try-error"))
    stop("weights must be a positive-definite matrix aligned with every original data row.")
  membership <- integer(nrow(data))
  for(j in seq_along(groups)) membership[groups[[j]]] <- j
  cross <- outer(membership, membership, "!=")
  if(any(abs(W[cross]) > 1e-10 * max(1, max(abs(W)))))
    stop("Supplied weights couple independent resampling units; specify complete dependence blocks.")
  if(!bootstrap) {
    idx <- unlist(groups[selected], use.names = FALSE)
    return(W[idx, idx, drop = FALSE])
  }
  # Each duplicate is independent, including when W is an inverse covariance.
  blocks <- lapply(groups[selected], function(i) W[i, i, drop = FALSE])
  as.matrix(Matrix::bdiag(blocks))
}

rs_sample <- function(data, info, selected, weights = NULL, bootstrap = FALSE,
                      effectsize_type = NULL) {
  parts <- lapply(seq_along(selected), function(j) {
    d <- data[info$groups[[selected[j]]], , drop = FALSE]
    if(bootstrap) for(nm in info$ids)
      d[[nm]] <- paste0("resample_", j, "__", as.character(d[[nm]]))
    d
  })
  list(data = do.call(rbind, parts),
       weights = rs_weights(weights, data, info$groups, selected, bootstrap, effectsize_type))
}

rs_mars_args <- function(args) {
  if("num_bootstraps" %in% names(args))
    stop("Use number_bootstraps in replicate_bootstrap(); bootstrap_mars() fits one sample.")
  defaults <- formals(bootstrap_mars)
  for(nm in setdiff(names(defaults), c(names(args), "..."))) {
    value <- defaults[[nm]]
    if(identical(value, quote(expr = ))) {
      stop("Missing resampling argument: ", nm)
    } else args[nm] <- list(eval(value, envir = environment(bootstrap_mars)))
  }
  if(is.null(args$estimation_method)) args$estimation_method <- if(isTRUE(args$lasso)) "MLE" else "REML"
  if(is.null(args$structure)) args$structure <- if(!is.null(args$formula)) {
    if(length(parse_formula(args$formula)$randomeffect)) "multilevel" else "univariate"
  } else if(isTRUE(args$lasso)) "multivariate" else "UN"
  if(is.null(args$varcov_type)) args$varcov_type <- if(!is.null(args$formula)) args$structure else
    if(identical(args$effectsize_type, "cor")) "weighted" else NULL
  if(isTRUE(args$lasso) && any(c("K", "all_lasso_metrics", "lambda_tolerance") %in% names(args$lasso_args)))
    stop("Use current mars_lasso controls in lasso_args, including folds and selection.")
  if(is.null(args$tol)) args$tol <- NULL
  args[setdiff(names(args), c("jackknife_target", "publication_bias_args",
                            "scheme", "assume_exchangeable", "on_error", ".expected_effects"))]
}

rs_original_fit <- function(args) {
  rs_try(function() rs_fit(args), "stop")
}

rs_try <- function(FUN, on_error = c("warn", "stop", "keep")) {
  on_error <- match.arg(on_error)
  fit <- tryCatch(FUN(), error = function(e) e)
  if(!inherits(fit, "error")) {
    if(inherits(fit, "mars_lasso") &&
       !isTRUE(fit$path_diagnostics$converged[match(fit$lambda, fit$path_diagnostics$lambda)]))
      fit <- simpleError("Resample LASSO optimization did not converge.")
  }
  if(!inherits(fit, "error")) {
    code <- fit$optim_values$convergence
    if(is.null(code)) code <- if(is.list(fit$convergence)) fit$convergence$code else fit$convergence
    if(is.null(code) || identical(as.integer(code), 0L)) return(fit)
    fit <- simpleError("Resample optimization did not converge.")
  }
  if(on_error == "stop") stop(fit)
  if(on_error == "warn") warning(conditionMessage(fit), call. = FALSE)
  structure(list(message = conditionMessage(fit)), class = "mars_resample_error")
}

rs_list <- function(object, type, original_fit, call = NULL) {
  attr(object, "robust_type") <- type
  attr(object, "original_fit") <- original_fit
  attr(object, "call") <- call
  object
}

rs_flat_mars <- function(fit) {
  if(inherits(fit, "mars_lasso")) {
    beta <- fit$coefficients
    quantities <- list(heterogeneity = fit$tau)
  } else if(inherits(fit, "pub_bias")) {
    beta <- stats::setNames(fit$coefficients$estimate, fit$coefficients$term)
    quantities <- fit[c("selection", "objective", "adjusted_center")]
  } else {
    beta <- if(is.null(fit$beta_r)) fit$beta_fe else fit$beta_r
    beta <- stats::setNames(as.numeric(beta), colnames(fit$design_matrix))
    quantities <- fit[c("QE", "QE_w", "QM", "I2_within", "I2_jackson",
                        "I2_between", "fit_stats", "F_test")]
    quantities$est_values <- list(Tau = rs_tau_components(fit), gamma = fit$est_values$gamma)
    if(fit$structure %in% c("univariate", "multilevel"))
      quantities$sd <- sqrt(quantities$est_values$Tau)
  }
  statistics <- unlist(flatten_numeric_elements(quantities))
  if(length(statistics)) names(statistics) <- paste0("statistic.", names(statistics))
  out <- c(beta, statistics)
  if(anyDuplicated(names(out))) stop("Distinct resampling quantities have duplicate labels; retain unique coefficient names.")
  out
}

rs_frame <- function(object, original_fit, flatten, error_class) {
  ok <- !vapply(object, inherits, logical(1), what = error_class)
  original <- if(is.null(original_fit)) numeric() else flatten(original_fit)
  elements <- lapply(object[ok], flatten)
  terms <- unique(c(names(original), unlist(lapply(elements, names), use.names = FALSE)))
  if(!length(terms)) stop("No numeric resampling quantities are available.")
  M <- matrix(NA_real_, length(object), length(terms), dimnames = list(names(object), terms))
  for(j in seq_along(elements)) {
    v <- elements[[j]]
    if(anyDuplicated(names(v))) stop("Duplicate resampling parameter identifiers.")
    M[which(ok)[j], names(v)] <- v
  }
  list(data = as.data.frame(M, check.names = FALSE), original = original, ok = ok)
}

rs_distribution <- function(frame, type, original, level = .95) {
  level <- rs_level(level)
  M <- as.matrix(frame); n <- nrow(M)
  count <- colSums(is.finite(M))
  q <- function(prob) apply(M, 2, function(x) {
    x <- x[is.finite(x)]
    if(length(x)) as.numeric(stats::quantile(x, prob, names = FALSE)) else NA_real_
  })
  center <- stats::setNames(rep(NA_real_, ncol(M)), colnames(M))
  center[names(original)] <- original
  lower <- q((1-level)/2); upper <- q((1+level)/2)
  if(type == "bootstrap") {
    # Keep a descriptive median when no original model was supplied.
    if(!length(original)) center <- q(.5)
    enough <- count >= 2L & count >= .8*n
    lower[!enough] <- upper[!enough] <- NA_real_
    se <- apply(M, 2, function(x) stats::sd(x[is.finite(x)]))
    se[!enough] <- NA_real_
    out <- data.frame(point_estimate = center, ci_lower = lower, ci_upper = upper,
                      bootstrap_se = se, resample_median = q(.5),
                      n_valid = count, sufficient = enough)
  } else if(type == "jackknife") {
    changes <- sweep(M, 2, center, "-")
    max_change <- apply(changes, 2, function(x) {
      x <- x[is.finite(x)]; if(length(x)) max(abs(x)) else NA_real_
    })
    out <- data.frame(point_estimate = center, omission_median = q(.5),
      sensitivity_lower = lower, sensitivity_upper = upper,
      omission_min = q(0), omission_max = q(1), max_abs_change = max_change,
      n_valid = count, n_requested = n, complete = count == n)
  } else stop("Permutation summaries require an observed fit and null-statistic metadata.")
  rownames(out) <- colnames(M)
  out
}

rs_omission_changes <- function(frame, original) {
  center <- stats::setNames(rep(NA_real_, ncol(frame)), colnames(frame))
  center[names(original)] <- original
  as.data.frame(sweep(as.matrix(frame), 2, center, "-"), check.names = FALSE)
}

# Compare the inference produced by each fitted model, rather than estimating
# another sampling SE from the omission distribution.
rs_inference_rows <- function(parameter, estimate, se, level, df = Inf,
                              se_source = "model_based") {
  critical <- stats::qt((1 + level)/2, df = df)
  data.frame(parameter = parameter, se_source = se_source, estimate = as.numeric(estimate),
    se = as.numeric(se), ci_lower = as.numeric(estimate - critical*se),
    ci_upper = as.numeric(estimate + critical*se), df = df)
}

rs_mars_inference <- function(fit, level) {
  if(inherits(fit, "mars_lasso")) return(NULL)
  if(inherits(fit, "pub_bias")) {
    b <- fit$coefficients
    return(rs_inference_rows(b$term, b$estimate, b$std_error, level))
  }
  beta <- mars_fixed_coefficients(fit)
  V <- fit$varcov_beta
  if(is.null(V)) return(NULL)
  out <- rs_inference_rows(names(beta), beta, sqrt(diag(V)), level)
  if(!is.null(fit$robust)) {
    b <- mars_robust_coefficient_table(fit, level = level)
    out <- rbind(out, rs_inference_rows(names(beta), beta, b$SE, level,
      df = b$df, se_source = "cluster_robust"))
  }
  out
}

rs_jackknife_inference <- function(object, original_fit, extract, error_class, level) {
  original <- if(is.null(original_fit)) NULL else extract(original_fit, level)
  rows <- lapply(object, function(fit) {
    if(inherits(fit, error_class)) NULL else extract(fit, level)
  })
  templates <- do.call(rbind, c(list(original), rows))
  if(is.null(templates) || !nrow(templates))
    return(list(comparisons = data.frame(), summary = data.frame()))
  key <- function(x) paste0(x$se_source, "::", x$parameter)
  templates <- templates[!duplicated(key(templates)), , drop = FALSE]
  fields <- c("estimate", "se", "ci_lower", "ci_upper")
  baseline <- templates
  baseline[, c(fields, "df")] <- NA_real_
  if(!is.null(original)) baseline <- original[match(key(templates), key(original)), , drop = FALSE]
  units <- names(object)
  if(is.null(units)) units <- as.character(seq_along(object))
  comparisons <- do.call(rbind, lapply(seq_along(rows), function(i) {
    out <- templates
    out[, c(fields, "df")] <- NA_real_
    if(!is.null(rows[[i]])) {
      idx <- match(key(templates), key(rows[[i]]))
      out[, c(fields, "df")] <- rows[[i]][idx, c(fields, "df")]
    }
    out$omitted_unit <- units[i]
    out$original_df <- baseline$df
    for(nm in fields) {
      out[[paste0("original_", nm)]] <- baseline[[nm]]
      out[[paste0(nm, "_change")]] <- out[[nm]] - baseline[[nm]]
    }
    out
  }))
  rownames(comparisons) <- NULL
  finite_min <- function(x) if(any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
  finite_max <- function(x) if(any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  summary <- do.call(rbind, lapply(seq_len(nrow(templates)), function(j) {
    d <- comparisons[key(comparisons) == key(templates)[j], , drop = FALSE]
    valid <- is.finite(d$se) & is.finite(d$ci_lower) & is.finite(d$ci_upper)
    data.frame(parameter = templates$parameter[j], se_source = templates$se_source[j],
      original_se = baseline$se[j], original_ci_lower = baseline$ci_lower[j],
      original_ci_upper = baseline$ci_upper[j],
      omission_se_min = finite_min(d$se), omission_se_max = finite_max(d$se),
      max_abs_se_change = finite_max(abs(d$se_change)),
      max_abs_ci_lower_change = finite_max(abs(d$ci_lower_change)),
      max_abs_ci_upper_change = finite_max(abs(d$ci_upper_change)),
      n_valid = sum(valid), n_requested = length(object), complete = all(valid))
  }))
  list(comparisons = comparisons, summary = summary)
}

rs_summary <- function(object, type, quantiles, level = .95, original_fit = NULL) {
  if(!is.list(object) || !length(object)) stop("object must be a non-empty list of resample fits.")
  quantiles <- rs_quantiles(quantiles)
  if(is.null(original_fit)) original_fit <- attr(object, "original_fit", exact = TRUE)
  f <- rs_frame(object, original_fit, rs_flat_mars, "mars_resample_error")
  qs <- matrix(unlist(lapply(f$data, function(x) {
    x <- x[is.finite(x)]
    if(length(x)) as.numeric(stats::quantile(x, quantiles, names = FALSE)) else rep(NA_real_, length(quantiles))
  })), nrow = ncol(f$data), byrow = TRUE,
  dimnames = list(colnames(f$data), NULL))
  colnames(qs) <- paste0(format(quantiles*100, trim = TRUE), "%")
  first <- if(!is.null(original_fit)) original_fit else if(any(f$ok)) object[[which(f$ok)[1L]]] else NULL
  penalized <- inherits(first, "mars_lasso")
  distribution <- rs_distribution(f$data, type, f$original, level)
  if(penalized && type == "bootstrap") {
    se <- distribution$bootstrap_se
    distribution <- data.frame(point_estimate = distribution$point_estimate,
      resample_median = vapply(f$data, function(x) stats::median(x[is.finite(x)]), numeric(1)),
      sensitivity_lower = qs[,which.min(quantiles)], sensitivity_upper = qs[,which.max(quantiles)],
      bootstrap_se = se, n_valid = colSums(is.finite(as.matrix(f$data))), row.names = colnames(f$data))
  }
  if(penalized) {
    coefficient <- rownames(distribution) %in% names(first$penalty_factor)[first$penalty_factor > 0]
    distribution$selection_frequency <- NA_real_
    distribution$selection_frequency[coefficient] <- vapply(f$data[coefficient], function(x) {
      x <- x[is.finite(x)]; if(length(x)) mean(x != 0) else NA_real_
    }, numeric(1))
  }
  out <- list(summary = distribution, quantiles = qs,
              model_information = if(is.null(first)) NULL else tryCatch(alt_model_information(first), error = function(e) NULL),
              number_repl = length(object), number_success = sum(f$ok),
              number_failed = sum(!f$ok), robust_type = type, level = level,
              interval_method = if(penalized) "none; LASSO resampling describes selection stability" else
                if(type == "jackknife") "model-fit confidence intervals; leave-out sensitivity" else "percentile bootstrap",
              original_fit = original_fit, failures = object[!f$ok],
              boot_repl = if(type == "bootstrap") f$data else NULL,
              jack_repl = if(type == "jackknife") f$data else NULL,
              omission_changes = if(type == "jackknife") rs_omission_changes(f$data, f$original) else NULL)
  if(type == "jackknife") {
    inference <- rs_jackknife_inference(object, original_fit, rs_mars_inference,
      "mars_resample_error", level)
    out$jackknife_comparisons <- inference$comparisons
    out$jackknife_uncertainty <- inference$summary
  }
  class(out) <- "mars_boot"
  out
}
