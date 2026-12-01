
extract_model <- function(model,
                          variable_names,
                          vcov_source = c("model", "robust"),
                          synthesis_method = c("model", "average", "weighted"),
                          synthesis_transform = c("none", "fisher_z"),
                          missing_corr = c("available", "pairwise", "em"),
                          attenuation = c("none", "correct"),
                          reliability = NULL,
                          reliability_missing = c("error", "skip", "impute_mean", "assume_1"),
                          pd_adjust = c("none", "eigen_clip", "nearpd"),
                          pd_tol = 1e-8) {

  mars_check_convergence(model, "stop")
  vcov_source <- match.arg(vcov_source)
  synthesis_method <- match.arg(synthesis_method)
  synthesis_transform <- match.arg(synthesis_transform)
  missing_corr <- match.arg(missing_corr)
  attenuation <- match.arg(attenuation)
  reliability_missing <- match.arg(reliability_missing)
  pd_adjust <- match.arg(pd_adjust)

  if(is.null(model[['beta_r']])) {
    beta_vector <- model[['beta_fe']]
  } else {
    beta_vector <- model[['beta_r']]
  }

  pooled <- synthesize_corr_vector(
    model = model,
    method = synthesis_method,
    transform = synthesis_transform,
    missing_corr = missing_corr,
    attenuation = attenuation,
    reliability = reliability,
    reliability_missing = reliability_missing
  )
  attn_info <- list(applied = FALSE)
  if(!is.null(pooled)) {
    beta_vector <- pooled$vector
    attn_info <- pooled$attenuation
  }

  beta_matrix <- as.matrix(beta_vector)
  if(length(beta_vector)!=length(variable_names))
    stop("Correlation extraction requires one fitted mean per variable pair; moderated or intercept-coded coefficients need an explicitly evaluated correlation vector.")

  B <- lower_vector_to_symmetric(beta_matrix, diag = FALSE, order = NULL)

  diag(B) <- 1

  column_row_names <- extract_var_names(variable_names)
  rownames(B) <- colnames(B) <- column_row_names

  pd_info <- repair_corr_matrix(B, method = pd_adjust, tol = pd_tol)
  B <- pd_info$matrix

  V <- if(vcov_source == "robust") {
    if(is.null(model[["robust"]][["vcov"]])) {
      stop("vcov_source = 'robust' requires a MARS fit created with robustID.")
    }
    as.matrix(model[["robust"]][["vcov"]])
  } else {
    model[['varcov_beta']]
  }

  uncertainty_note <- NULL
  if(!is.null(pooled) || isTRUE(pd_info$adjusted)) {
    V <- NULL
    uncertainty_note <- paste(
      "Pooled-correlation uncertainty is unavailable for alternative pooling or",
      "a repaired matrix; the original estimator covariance cannot be reused."
    )
  }

  Tau <- model[['est_values']][['Tau']]
  tau2 <- if(is.null(Tau)) NULL else diag(Tau)
  rho <- if(is.null(Tau) || any(diag(Tau)<=0)) NULL else matrix_to_lower_vector(stats::cov2cor(Tau))

  list(beta_matrix = B,
       var_matrix = V,
       tau = tau2,
       rho = rho,
       synthesis = list(
         method = synthesis_method,
         transform = synthesis_transform,
         missing_corr = missing_corr,
         attenuation = attenuation,
         attenuation_info = attn_info,
         pd_adjust = pd_adjust,
         pd_adjusted = pd_info$adjusted,
         vcov_source = vcov_source,
         vcov_method = model$vcov_method,
         uncertainty_available = !is.null(V),
         uncertainty_note = uncertainty_note,
         min_eigen_before = pd_info$min_eigen_before,
         min_eigen_after = pd_info$min_eigen_after,
         max_abs_adjustment=pd_info$max_abs_adjustment,
         frobenius_adjustment=pd_info$frobenius_adjustment
       ))
}

synthesize_corr_vector <- function(model, method = "model", transform = "none",
                                   missing_corr = "available",
                                   attenuation = "none",
                                   reliability = NULL,
                                   reliability_missing = "error") {
  if(method == "model") {
    if(attenuation == "correct") {
      warning("attenuation='correct' is ignored when synthesis_method='model'. Use 'average' or 'weighted'.")
    }
    return(NULL)
  }

  dat <- model[["data"]]
  if(!is.data.frame(dat) || nrow(dat) == 0) {
    stop("Alternative pooling requires the original study correlation data")
  }

  effect_col <- model[["effect_size_name"]]
  if(is.null(effect_col) || !effect_col %in% names(dat)) {
    stop("Alternative pooling requires effect_size_name in data")
  }

  pair_col <- model[["effect_id"]]
  if(is.null(pair_col) || !pair_col %in% names(dat)) {
    stop("Alternative pooling requires effect_id in data")
  }

  target_len <- length(as.numeric(if(!is.null(model[["beta_r"]])) model[["beta_r"]] else model[["beta_fe"]]))
  if(!is.finite(target_len) || target_len <= 0) {
    target_len <- length(unique(dat[[pair_col]]))
  }

  n_col <- model[["sample_size_name"]]
  has_weights <- !is.null(n_col) && n_col %in% names(dat)
  if(method == "weighted" && !has_weights) {
    warning("Weighted correlation synthesis requested but no sample-size column found; using unweighted average.")
    method <- "average"
  }

  clamp_r <- function(x) pmin(pmax(as.numeric(x), -0.999999), 0.999999)
  vals <- clamp_r(dat[[effect_col]])
  attn_info <- list(
    applied = FALSE,
    n_rows_corrected = 0L,
    n_rows_skipped = 0L,
    n_missing_reliability = 0L,
    n_clipped = 0L
  )

  if(attenuation == "correct") {
    corr_out <- apply_attenuation_correction(
      model = model,
      data = dat,
      corr = vals,
      reliability = reliability,
      reliability_missing = reliability_missing
    )
    vals <- corr_out$corr
    attn_info <- corr_out$info
  }

  if(transform == "fisher_z") {
    vals <- atanh(vals)
  }

  pair_id <- dat[[pair_col]]
  idx <- split(seq_len(nrow(dat)), as.character(pair_id))
  pooled <- rep(NA_real_, target_len)
  names(pooled) <- as.character(seq_len(target_len))
  available_keys <- intersect(names(idx), names(pooled))
  for(pid in available_keys) {
    rows <- idx[[pid]]
    x <- vals[rows]
    pooled[pid] <- if(method == "weighted") {
      w <- as.numeric(dat[[n_col]][rows])
      stats::weighted.mean(x, w = w, na.rm = TRUE)
    } else {
      mean(x, na.rm = TRUE)
    }
  }

  # Completion operates on the correlation scale, after back-transformation.
  if(transform == "fisher_z") pooled <- tanh(pooled)

  model_base <- as.numeric(if(!is.null(model[["beta_r"]])) model[["beta_r"]] else model[["beta_fe"]])
  if(length(model_base) == length(pooled)) {
    if(missing_corr == "available") {
      pooled[!is.finite(pooled)] <- model_base[!is.finite(pooled)]
    } else if(missing_corr == "pairwise") {
      fill_val <- mean(pooled[is.finite(pooled)], na.rm = TRUE)
      if(!is.finite(fill_val)) fill_val <- mean(model_base, na.rm = TRUE)
      if(!is.finite(fill_val)) fill_val <- 0
      pooled[!is.finite(pooled)] <- fill_val
    } else if(missing_corr == "em") {
      pooled <- em_complete_corr_vector(pooled, fallback = model_base)
    }
  } else {
    fill_val <- mean(pooled[is.finite(pooled)], na.rm = TRUE)
    if(!is.finite(fill_val)) fill_val <- 0
    pooled[!is.finite(pooled)] <- fill_val
  }

  list(vector = as.numeric(pooled), attenuation = attn_info)
}

em_complete_corr_vector <- function(vec_r, fallback = NULL, tol = 1e-6, maxit = 200L) {
  k <- length(vec_r)
  p <- as.integer((1 + sqrt(1 + 8 * k)) / 2)
  if(p * (p - 1) / 2 != k) {
    out <- vec_r
    fill_val <- if(!is.null(fallback) && length(fallback) == k) mean(fallback, na.rm = TRUE) else mean(out, na.rm = TRUE)
    if(!is.finite(fill_val)) fill_val <- 0
    out[!is.finite(out)] <- fill_val
    return(out)
  }

  v <- vec_r
  miss <- !is.finite(v)
  if(!any(miss)) return(v)

  if(!is.null(fallback) && length(fallback) == k) {
    v[miss] <- fallback[miss]
  }
  if(any(!is.finite(v))) {
    fill_val <- mean(v[is.finite(v)], na.rm = TRUE)
    if(!is.finite(fill_val)) fill_val <- 0
    v[!is.finite(v)] <- fill_val
  }

  R <- lower_vector_to_symmetric(v, diag = FALSE)
  diag(R) <- 1

  miss_mat <- matrix(FALSE, nrow = p, ncol = p)
  miss_mat[lower.tri(miss_mat)] <- miss
  miss_mat <- miss_mat | t(miss_mat)

  for(it in seq_len(maxit)) {
    R_prev <- R
    R_pd <- as.matrix(Matrix::nearPD(R, corr = TRUE, keepDiag = TRUE)$mat)
    R <- R_prev
    R[miss_mat] <- R_pd[miss_mat]
    R <- (R + t(R)) / 2
    diag(R) <- 1
    if(max(abs(R - R_prev), na.rm = TRUE) < tol) break
  }

  out <- matrix_to_lower_vector(R)
  out
}

apply_attenuation_correction <- function(model, data, corr, reliability,
                                         reliability_missing = "error") {
  info <- list(
    applied = TRUE,
    n_rows_corrected = 0L,
    n_rows_skipped = 0L,
    n_missing_reliability = 0L,
    n_clipped = 0L
  )

  rel_lookup <- make_reliability_lookup(model = model, data = data, reliability = reliability)
  vars <- extract_pair_variables(model = model, data = data)
  study_col <- model[["study_id"]]
  if(is.null(study_col) || !study_col %in% names(data)) study_col <- NULL

  n <- length(corr)
  rel_x <- rel_y <- rep(NA_real_, n)
  for(i in seq_len(n)) {
    study_i <- if(!is.null(study_col)) as.character(data[[study_col]][i]) else NA_character_
    rel_x[i] <- lookup_reliability(rel_lookup, vars$v1[i], study_i)
    rel_y[i] <- lookup_reliability(rel_lookup, vars$v2[i], study_i)
  }

  miss <- !is.finite(rel_x) | !is.finite(rel_y)
  info$n_missing_reliability <- sum(miss)
  if(any(miss)) {
    if(reliability_missing == "error") {
      stop("Missing reliability values for some variable pairs. Supply reliability or change reliability_missing.")
    }
    if(reliability_missing == "skip") {
      rel_x[miss] <- rel_y[miss] <- 1
      info$n_rows_skipped <- sum(miss)
    }
    if(reliability_missing == "impute_mean") {
      mu <- mean(c(rel_x, rel_y), na.rm = TRUE)
      if(!is.finite(mu)) mu <- 1
      rel_x[!is.finite(rel_x)] <- mu
      rel_y[!is.finite(rel_y)] <- mu
    }
    if(reliability_missing == "assume_1") {
      rel_x[!is.finite(rel_x)] <- 1
      rel_y[!is.finite(rel_y)] <- 1
    }
  }

  denom <- sqrt(pmax(rel_x * rel_y, 1e-12))
  corr_new <- corr / denom
  corr_clip <- pmin(pmax(corr_new, -0.999999), 0.999999)
  info$n_rows_corrected <- n-info$n_rows_skipped
  info$n_clipped <- sum(abs(corr_new - corr_clip) > 0)

  list(corr = as.numeric(corr_clip), info = info)
}

make_reliability_lookup <- function(model, data, reliability) {
  if(is.null(reliability)) {
    stop("attenuation='correct' requires `reliability` input.")
  }
  if(is.numeric(reliability) && !is.null(names(reliability))) {
    if(any(!is.finite(reliability)) || any(reliability <= 0 | reliability > 1)) {
      stop("Reliability vector values must be finite in (0, 1].")
    }
    return(list(type = "global", global = reliability, by_study = NULL))
  }
  if(is.data.frame(reliability)) {
    nms <- names(reliability)
    var_col <- nms[tolower(nms) %in% c("variable", "var", "name")]
    rel_col <- nms[tolower(nms) %in% c("reliability", "rel", "alpha", "omega")]
    if(length(var_col) == 0 || length(rel_col) == 0) {
      stop("Reliability data.frame must include variable and reliability columns.")
    }
    var_col <- var_col[1]
    rel_col <- rel_col[1]
    df <- data.frame(
      variable = as.character(reliability[[var_col]]),
      reliability = as.numeric(reliability[[rel_col]]),
      stringsAsFactors = FALSE
    )
    if(any(!is.finite(df$reliability)) || any(df$reliability <= 0 | df$reliability > 1)) {
      stop("Reliability data.frame values must be finite in (0, 1].")
    }
    study_col <- nms[tolower(nms) %in% c("study", "studyid", "group")]
    if(length(study_col) > 0) {
      df$study <- as.character(reliability[[study_col[1]]])
      return(list(type = "study", global = NULL, by_study = df))
    }
    vec <- stats::setNames(df$reliability, df$variable)
    return(list(type = "global", global = vec, by_study = NULL))
  }
  stop("`reliability` must be a named numeric vector or a data.frame.")
}

extract_pair_variables <- function(model, data) {
  if(all(c("Variable1", "Variable2") %in% names(data))) {
    return(list(v1 = as.character(data$Variable1), v2 = as.character(data$Variable2)))
  }
  if(all(c("variable1", "variable2") %in% names(data))) {
    return(list(v1 = as.character(data$variable1), v2 = as.character(data$variable2)))
  }
  if("numID" %in% names(data) && !is.null(model[["variable_names"]])) {
    map <- strsplit(as.character(model[["variable_names"]]), "_")
    v1_map <- vapply(map, function(x) x[2], character(1))
    v2_map <- vapply(map, function(x) x[1], character(1))
    idx <- as.integer(data$numID)
    idx[idx < 1 | idx > length(v1_map)] <- NA_integer_
    v1 <- v1_map[idx]
    v2 <- v2_map[idx]
    return(list(v1 = as.character(v1), v2 = as.character(v2)))
  }
  stop("Unable to identify variable pairs for attenuation correction.")
}

lookup_reliability <- function(lookup, variable, study = NA_character_) {
  if(!is.list(lookup) || is.null(variable) || !nzchar(variable)) return(NA_real_)
  if(lookup$type == "global") {
    val <- lookup$global[variable]
    return(if(length(val) == 0) NA_real_ else as.numeric(val)[1])
  }
  if(lookup$type == "study") {
    df <- lookup$by_study
    idx <- which(df$variable == variable & df$study == study)
    if(length(idx) == 0) return(NA_real_)
    as.numeric(df$reliability[idx[1]])
  } else {
    NA_real_
  }
}

repair_corr_matrix <- function(R, method = "none", tol = 1e-8) {
  if(!is.matrix(R)) {
    R <- as.matrix(R)
  }
  dn <- dimnames(R)
  R <- (R + t(R)) / 2
  diag(R) <- 1

  R_before <- R
  eig_before <- suppressWarnings(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values))
  adjusted <- FALSE

  if(method == "eigen_clip") {
    eig <- eigen(R, symmetric = TRUE)
    vals <- pmax(eig$values, tol)
    R <- eig$vectors %*% diag(vals, nrow = length(vals)) %*% t(eig$vectors)
    R <- stats::cov2cor((R + t(R)) / 2)
    diag(R) <- 1
    adjusted <- eig_before <= tol
  } else if(method == "nearpd") {
    R_pd <- as.matrix(Matrix::nearPD(R, corr = TRUE, keepDiag = TRUE)$mat)
    R <- (R_pd + t(R_pd)) / 2
    diag(R) <- 1
    adjusted <- eig_before <= tol
  }

  adjusted <- max(abs(R - R_before)) > 1e-10
  eig_after <- suppressWarnings(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values))
  dimnames(R) <- dn
  list(
    matrix = R,
    adjusted = adjusted,
    min_eigen_before = eig_before,
    min_eigen_after = eig_after,
    max_abs_adjustment=max(abs(R-R_before)),
    frobenius_adjustment=sqrt(sum((R-R_before)^2))
  )
}
