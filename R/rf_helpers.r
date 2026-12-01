# Formula parsing uses R expressions so parentheses never imply random effects.
mars_rf_parse_formula <- function(formula) {
  if(!inherits(formula, "formula") || length(formula) != 3L) stop("Supply a two-sided formula")
  random <- character()
  has_bar <- function(x) is.call(x) && (identical(x[[1]], as.name("|")) || any(vapply(as.list(x)[-1], has_bar, logical(1))))
  strip <- function(x) {
    if(!is.call(x)) return(x)
    op <- if(is.symbol(x[[1]])) as.character(x[[1]]) else ""
    if(op == "(") return(strip(x[[2]]))
    if(op == "|") {
      random <<- c(random, paste0("(", paste(deparse(x), collapse = " "), ")"))
      return(NULL)
    }
    if(op == "+") {
      parts <- lapply(as.list(x)[-1], strip)
      parts <- parts[!vapply(parts, is.null, logical(1))]
      if(!length(parts)) return(NULL)
      return(Reduce(function(a,b) call("+", a,b), parts))
    }
    if(has_bar(x)) stop("Random terms must be additive random-intercept terms")
    x
  }
  rhs <- strip(formula[[3]])
  if(is.null(rhs)) rhs <- 1
  fixed <- stats::as.formula(call("~", rhs), env = environment(formula))
  list(outcome = paste(deparse(formula[[2]]), collapse = " "), fixed = fixed, randomeffect = random)
}

mars_rf_fisher_covariance <- function(info, response) {
  info$Ss <- lapply(seq_along(info$block_rows), function(j) {
    r <- response[info$block_rows[[j]]]
    J <- diag(1/(1-r^2), nrow = length(r))
    V <- J %*% info$Ss[[j]] %*% J
    mars_rf_validate_covariance(V)
    V
  }) |> stats::setNames(names(info$block_rows))
  info
}

mars_rf_split_weights <- function(info, y, weighting) {
  v <- mars_rf_variances(info, length(y)); tau <- NA_real_
  if(weighting == "uniform") return(rep(1, length(y)))
  if(weighting == "random" && length(unique(info$original_unit)) >= 2L) {
    objective <- function(t) {
      vv <- v+t; mu <- stats::weighted.mean(y, 1/vv)
      sum(log(vv)+(y-mu)^2/vv)
    }
    upper <- max(stats::var(y)*100, max(v)*100, 1)
    opt <- stats::optimize(objective, c(0,upper))
    tau <- if(objective(0) <= opt$objective) 0 else opt$minimum
  }
  w <- 1/(v+if(is.na(tau)) 0 else tau)
  w <- w/mean(w); attr(w, "tau") <- tau
  w
}

mars_rf_metrics_by_effect <- function(y, predicted, weights, effect) {
  do.call(rbind, lapply(unique(as.character(effect)), function(e) {
    i <- as.character(effect) == e
    data.frame(effect = e, n = sum(i), evaluated = sum(is.finite(predicted[i])),
      coverage = mean(is.finite(predicted[i])),
      rmse = mars_rf_weighted_rmse(y[i], predicted[i], weights[i]),
      r2 = mars_rf_weighted_r2(y[i], predicted[i], weights[i]))
  }))
}

mars_rf_correlation_predictions <- function(object, data, values, type, action) {
  group <- object$study_id; effect <- object$effect_id
  if(!group %in% names(data)) {
    if(type == "matrix" || action == "repair") stop("Complete matrix prediction requires the study/group ID column")
    if(any(abs(values) > 1) && action != "none") {
      if(action == "error") stop("Predicted correlations exceed [-1, 1]")
      warning("Predicted correlations exceed [-1, 1]; consider Fisher-z fitting", call. = FALSE)
    }
    return(values)
  }
  if(anyNA(data[[group]])) stop("Prediction group IDs must not be missing")
  mapping <- unique(object$data[c(effect, "Variable1", "Variable2")])
  vars <- unique(c(as.character(mapping$Variable1), as.character(mapping$Variable2)))
  rows <- split(seq_along(values), as.character(data[[group]]))
  matrices <- list(); diagnostics <- list()
  for(g in names(rows)) {
    i <- rows[[g]]; k <- match(as.character(data[[effect]][i]), as.character(mapping[[effect]]))
    complete <- length(i) == nrow(mapping) && !anyNA(k) && !anyDuplicated(k)
    if(!complete) {
      if(type == "matrix" || action == "repair") stop("Each prediction group must contain every effect ID exactly once")
      next
    }
    R <- diag(length(vars)); dimnames(R) <- list(vars,vars)
    for(j in seq_along(i)) {
      a <- as.character(mapping$Variable1[k[j]]); b <- as.character(mapping$Variable2[k[j]])
      R[a,b] <- R[b,a] <- values[i[j]]
    }
    minimum <- min(eigen(R,symmetric = TRUE, only.values = TRUE)$values)
    valid <- all(abs(R) <= 1+1e-12) && minimum >= -1e-8
    original <- R
    if(!valid && action == "error") stop("Invalid predicted correlation matrix for group ", g)
    if(!valid && action == "warn") warning("Predicted correlation matrix for group ", g,
      " is not positive semidefinite; use matrix_action='error' or inspect an explicit repair", call. = FALSE)
    if(!valid && action == "repair") {
      R <- as.matrix(Matrix::nearPD(R, corr = TRUE)$mat)
      for(j in seq_along(i)) values[i[j]] <- R[as.character(mapping$Variable1[k[j]]), as.character(mapping$Variable2[k[j]])]
    }
    matrices[[g]] <- R
    diagnostics[[g]] <- data.frame(group = g, valid_before = valid, min_eigenvalue_before = minimum,
      repaired = !valid && action == "repair", max_abs_change = max(abs(R-original)),
      min_eigenvalue_after = min(eigen(R,symmetric = TRUE, only.values = TRUE)$values))
  }
  if(type == "matrix") {
    attr(matrices, "diagnostics") <- if(length(diagnostics)) do.call(rbind, diagnostics) else data.frame()
    return(matrices)
  }
  if(action == "repair") attr(values, "matrix_diagnostics") <- do.call(rbind, diagnostics)
  values
}

# Freeze the EM auxiliary representation; future rows use training moments only.
mars_rf_em_spec <- function(data, info) {
  if(!isTRUE(info$applied)) return(NULL)
  auxiliary <- setdiff(info$model_columns, info$columns)
  spec <- list(info = info, auxiliary = auxiliary)
  if(length(auxiliary)) {
    frame <- stats::model.frame(~ ., data = data[auxiliary], na.action = stats::na.pass)
    spec$terms <- attr(frame, "terms")
    spec$levels <- lapply(frame[vapply(frame, is.factor, logical(1))], levels)
  }
  spec
}

mars_rf_em_predict <- function(spec, data) {
  if(is.null(spec)) return(data)
  info <- spec$info
  mars_rf_require_columns(data, info$model_columns)
  X <- as.matrix(data[info$columns])
  if(length(spec$auxiliary)) {
    categorical <- spec$auxiliary[vapply(data[spec$auxiliary], function(z) is.factor(z) || is.character(z), logical(1))]
    if(anyNA(data[categorical])) stop("Training EM does not support missing categorical prediction moderators")
    frame <- stats::model.frame(spec$terms, data = data, na.action = stats::na.pass, xlev = spec$levels)
    aux <- stats::model.matrix(spec$terms, frame)
    X <- cbind(X, aux[, colnames(aux) != "(Intercept)", drop = FALSE])
  }
  X <- X[, names(info$mean), drop = FALSE]
  for(i in seq_len(nrow(X))) {
    m <- which(is.na(X[i,])); o <- which(!is.na(X[i,]))
    if(!length(m)) next
    X[i,m] <- if(length(o)) info$mean[m] + info$covariance[m,o,drop=FALSE] %*%
      solve(info$covariance[o,o,drop=FALSE], X[i,o]-info$mean[o]) else info$mean[m]
  }
  for(nm in intersect(colnames(X), names(data))) if(is.numeric(data[[nm]])) {
    missing <- is.na(data[[nm]]); data[[nm]][missing] <- X[missing,nm]
  }
  data
}

# Explicit interaction terms also enter terminal linear models as derived columns.
mars_rf_formula_frame <- function(frame) {
  terms <- attr(frame, "terms")
  out <- mars_rf_sanitize_predictor_frame(frame)
  interactions <- which(attr(terms, "order") > 1L)
  if(length(interactions)) {
    mm <- stats::model.matrix(terms, frame)
    keep <- attr(mm, "assign") %in% interactions
    extra <- as.data.frame(mm[,keep,drop=FALSE])
    names(extra) <- paste0(".rf_interaction.", make.names(names(extra), unique = TRUE))
    out <- cbind(out, extra)
    names(out) <- make.names(names(out), unique = TRUE)
  }
  out
}
