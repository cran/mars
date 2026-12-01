# Helpers shared by the single-case effect-size constructors.
scd_validate_two_phase_data <- function(data, studyID, subjectID, outcome_name,
                                        phase_name, phase_order = NULL,
                                        extra_columns = character(0)) {
  if(!is.data.frame(data)) stop("data must be a data frame.")
  required <- unique(c(studyID, subjectID, outcome_name, phase_name, extra_columns))
  missing_columns <- setdiff(required, names(data))
  if(length(missing_columns) > 0L) {
    stop("The following columns are not present in data: ",
         paste(missing_columns, collapse = ", "))
  }
  out <- data[, required, drop = FALSE]
  out <- stats::na.omit(out)
  if(nrow(out) == 0L) stop("No complete rows remain after removing missing values.")

  labels <- unique(as.character(out[[phase_name]]))
  if(length(labels) != 2L) stop("Exactly two phase labels are required.")
  if(is.null(phase_order)) {
    phase_values <- out[[phase_name]]
    phase_order <- if(is.factor(phase_values)) {
      levels(phase_values)[levels(phase_values) %in% labels]
    } else {
      sort(labels)
    }
  }
  if(!is.character(phase_order) || length(phase_order) != 2L || !setequal(phase_order, labels)) {
    stop("phase_order must be a character vector matching the two observed phase labels.")
  }

  group_id <- interaction(out[[studyID]], out[[subjectID]], drop = TRUE, lex.order = TRUE)
  groups <- split(out, group_id, drop = TRUE)
  bad <- !vapply(groups, function(x) setequal(unique(as.character(x[[phase_name]])), phase_order), logical(1))
  if(any(bad)) {
    stop("Each study-subject combination must contain observations from both phases.")
  }
  list(data = out, groups = groups, phase_order = phase_order)
}

scd_direction_sign <- function(improvement) {
  improvement <- match.arg(improvement, c("increase", "decrease"))
  if(improvement == "increase") 1 else -1
}

scd_lag1 <- function(x) {
  x <- as.numeric(x)
  if(length(x) < 3L || !is.finite(stats::var(x)) || stats::var(x) == 0) return(NA_real_)
  rho <- suppressWarnings(stats::cor(x[-length(x)], x[-1L]))
  if(is.finite(rho)) rho else NA_real_
}

scd_ar1_multiplier <- function(rho, n) {
  if(!is.finite(rho) || n < 2L) return(1)
  lag <- seq_len(n - 1L)
  max(1 + 2 * sum((1 - lag / n) * rho^lag), .Machine$double.eps)
}

scd_group_phase_values <- function(df, outcome_name, phase_name, phase_order) {
  list(
    baseline = as.numeric(df[[outcome_name]][as.character(df[[phase_name]]) == phase_order[1L]]),
    intervention = as.numeric(df[[outcome_name]][as.character(df[[phase_name]]) == phase_order[2L]])
  )
}

#' Between-case standardized mean difference for replicated AB designs
#'
#' Calculates a case-adjusted standardized mean difference for replicated AB
#' single-case data and an approximate sampling variance. The estimator is a
#' small-sample corrected intervention coefficient from a linear model with
#' case fixed effects, divided by its residual standard deviation.
#'
#' @param data Data frame containing repeated observations.
#' @param studyID,subjectID,outcome_name,phase_name Character strings naming the
#'   study, case, outcome, and phase columns.
#' @param phase_order Character vector giving the baseline and intervention
#'   labels, in that order. If `NULL`, factor-level or alphabetical order is used.
#' @param improvement Whether an increase or decrease in the outcome is
#'   beneficial.
#' @param na_option Currently only `"listwise"` is supported.
#'
#' @return A data frame with one row per study. `yi` is the Hedges-style
#'   small-sample corrected case-adjusted standardized mean difference and `vi`
#'   is its delta-method sampling-variance approximation.
#' @details This initial implementation supports replicated AB data only: every
#' study must contain at least two cases and every case must contribute baseline
#' and intervention observations. It assumes independent residuals conditional
#' on case and phase. It is not a replacement for a design-specific mixed-model
#' BC-SMD for complex multiple-baseline, reversal, or serially correlated data.
#' @examples
#' dat <- data.frame(
#'   study = rep("S1", 12), case = rep(c("A", "B"), each = 6),
#'   phase = rep(rep(c("baseline", "intervention"), each = 3), 2),
#'   outcome = c(1, 2, 2, 4, 5, 5, 2, 2, 3, 5, 5, 6)
#' )
#' bc_smd_computation(dat, "study", "case", "outcome", "phase")
#' @export
bc_smd_computation <- function(data, studyID, subjectID, outcome_name, phase_name,
                               phase_order = NULL,
                               improvement = c("increase", "decrease"),
                               na_option = "listwise") {
  if(!identical(na_option, "listwise")) stop("Currently only na_option = 'listwise' is supported.")
  sign <- scd_direction_sign(improvement)
  prepared <- scd_validate_two_phase_data(data, studyID, subjectID, outcome_name,
                                          phase_name, phase_order)
  study_groups <- split(prepared$data, prepared$data[[studyID]], drop = TRUE)
  out <- lapply(study_groups, function(df) {
    cases <- split(df, df[[subjectID]], drop = TRUE)
    if(length(cases) < 2L) stop("bc_smd_computation requires at least two cases per study.")
    if(any(!vapply(cases, function(x) setequal(unique(as.character(x[[phase_name]])), prepared$phase_order), logical(1)))) {
      stop("Each case must contribute observations from both phases.")
    }
    fit_data <- data.frame(
      y = as.numeric(df[[outcome_name]]),
      case = factor(df[[subjectID]]),
      post = as.numeric(as.character(df[[phase_name]]) == prepared$phase_order[2L])
    )
    fit <- stats::lm(y ~ case + post, data = fit_data)
    df_residual <- stats::df.residual(fit)
    sigma <- stats::sigma(fit)
    if(df_residual <= 1L || !is.finite(sigma) || sigma <= 0) {
      stop("BC-SMD requires positive residual variation and at least two residual degrees of freedom.")
    }
    beta <- stats::coef(fit)[["post"]]
    var_beta <- stats::vcov(fit)["post", "post"]
    d <- beta / sigma
    correction <- 1 - 3 / (4 * df_residual - 1)
    yi <- sign * correction * d
    vi <- correction^2 * (var_beta / sigma^2 + d^2 / (2 * df_residual))
    phase_counts <- table(as.character(df[[phase_name]]))
    data.frame(
      study_id = df[[studyID]][1L], case_id = NA_character_, effect_id = "BC_SMD",
      metric = "BC-SMD", yi = yi, vi = vi,
      n_baseline = unname(phase_counts[prepared$phase_order[1L]]),
      n_intervention = unname(phase_counts[prepared$phase_order[2L]]),
      residual_df = df_residual, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

#' Log response ratio for single-case phase contrasts
#'
#' Computes the log response ratio between intervention and baseline phase means
#' and a delta-method sampling variance.
#'
#' @inheritParams bc_smd_computation
#' @param continuity Non-negative value added to every outcome before computing
#'   phase means. Use a positive value only when a documented continuity
#'   adjustment is appropriate for zero-valued rate or count outcomes.
#' @return A data frame with `yi` equal to
#'   \eqn{\log(\bar y_{\mathrm{intervention}}/\bar y_{\mathrm{baseline}})}{log(mean(intervention) / mean(baseline))}
#'   (or its sign-reversed version for decreasing outcomes) and delta-method
#'   variance `vi`.
#' @details Both phases require at least two observations for variance estimation.
#' Outcomes must be positive after adding `continuity`. The variance assumes
#' independent observations within and between phases.
#' @examples
#' dat <- data.frame(study = "S1", case = "A", phase = rep(c("A", "B"), each = 3),
#'                   outcome = c(2, 3, 4, 4, 6, 8))
#' log_response_ratio_computation(dat, "study", "case", "outcome", "phase")
#' @export
log_response_ratio_computation <- function(data, studyID, subjectID, outcome_name, phase_name,
                                           phase_order = NULL,
                                           improvement = c("increase", "decrease"),
                                           continuity = 0,
                                           na_option = "listwise") {
  if(!identical(na_option, "listwise")) stop("Currently only na_option = 'listwise' is supported.")
  if(!is.numeric(continuity) || length(continuity) != 1L || !is.finite(continuity) || continuity < 0) {
    stop("continuity must be one non-negative finite number.")
  }
  sign <- scd_direction_sign(improvement)
  prepared <- scd_validate_two_phase_data(data, studyID, subjectID, outcome_name,
                                          phase_name, phase_order)
  out <- lapply(prepared$groups, function(df) {
    values <- scd_group_phase_values(df, outcome_name, phase_name, prepared$phase_order)
    a <- values$baseline + continuity
    b <- values$intervention + continuity
    if(length(a) < 2L || length(b) < 2L) stop("LRR variance requires at least two observations in each phase.")
    if(any(a <= 0) || any(b <= 0)) stop("Outcomes must be positive after applying continuity.")
    mean_a <- mean(a); mean_b <- mean(b)
    yi <- sign * log(mean_b / mean_a)
    vi <- stats::var(a) / (length(a) * mean_a^2) + stats::var(b) / (length(b) * mean_b^2)
    data.frame(
      study_id = df[[studyID]][1L], case_id = df[[subjectID]][1L], effect_id = "LRR",
      metric = "log_response_ratio", yi = yi, vi = vi,
      n_baseline = length(a), n_intervention = length(b), continuity = continuity,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

#' Nonoverlap of all pairs for single-case phase contrasts
#'
#' Computes nonoverlap of all pairs (NAP) and a tie-corrected U-statistic
#' variance under independent observations.
#'
#' @inheritParams bc_smd_computation
#' @param variance_correction Either `"none"` or `"autocorrelation"`.
#'   The latter applies an AR(1)-style design-effect multiplier estimated from
#'   the outcome sequence within each case.
#' @return A data frame with NAP in `yi` and an approximate variance in `vi`.
#' @details NAP is the proportion of baseline-intervention pairs for which the
#' intervention observation is better, counting ties as one-half. The reported
#' variance is the tie-corrected null variance of the corresponding Mann-Whitney
#' U statistic, divided by the squared number of pairs. It is an approximation
#' and should be interpreted cautiously for serially dependent observations.
#' @examples
#' dat <- data.frame(study = "S1", case = "A", phase = rep(c("A", "B"), each = 3),
#'                   outcome = c(1, 2, 2, 3, 4, 5))
#' nap_computation(dat, "study", "case", "outcome", "phase")
#' @export
nap_computation <- function(data, studyID, subjectID, outcome_name, phase_name,
                            phase_order = NULL,
                            improvement = c("increase", "decrease"),
                            variance_correction = c("none", "autocorrelation"),
                            na_option = "listwise") {
  if(!identical(na_option, "listwise")) stop("Currently only na_option = 'listwise' is supported.")
  sign <- scd_direction_sign(improvement)
  variance_correction <- match.arg(variance_correction)
  prepared <- scd_validate_two_phase_data(data, studyID, subjectID, outcome_name,
                                          phase_name, phase_order)
  out <- lapply(prepared$groups, function(df) {
    values <- scd_group_phase_values(df, outcome_name, phase_name, prepared$phase_order)
    a <- values$baseline; b <- values$intervention
    if(length(a) == 0L || length(b) == 0L) stop("Both phases require at least one observation.")
    differences <- outer(b, a, function(bb, aa) sign * (bb - aa))
    u <- sum(differences > 0) + 0.5 * sum(differences == 0)
    nap <- u / (length(a) * length(b))
    all_values <- c(a, b)
    tie_sizes <- table(all_values)
    tie_term <- sum(tie_sizes^3 - tie_sizes)
    total_n <- length(all_values)
    var_u <- length(a) * length(b) / 12 * ((total_n + 1) - tie_term / (total_n * (total_n - 1)))
    rho <- scd_lag1(df[[outcome_name]])
    multiplier <- if(variance_correction == "autocorrelation") scd_ar1_multiplier(rho, total_n) else 1
    data.frame(
      study_id = df[[studyID]][1L], case_id = df[[subjectID]][1L], effect_id = "NAP",
      metric = "NAP", yi = nap, vi = var_u / (length(a) * length(b))^2 * multiplier,
      n_baseline = length(a), n_intervention = length(b), autocorrelation = rho,
      variance_correction = variance_correction, variance_multiplier = multiplier,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

#' Improvement rate difference for binary single-case outcomes
#'
#' Computes the intervention minus baseline improvement rate and its binomial
#' risk-difference variance.
#'
#' @inheritParams bc_smd_computation
#' @return A data frame with the improvement rate difference in `yi` and the
#'   independence-based binomial variance in `vi`.
#' @details Outcomes must be coded 0/1. With `improvement = "increase"`, one is
#' treated as improvement; with `improvement = "decrease"`, zero is treated as
#' improvement. The variance assumes independent binary observations.
#' @examples
#' dat <- data.frame(study = "S1", case = "A", phase = rep(c("A", "B"), each = 4),
#'                   outcome = c(0, 0, 1, 0, 1, 1, 1, 1))
#' ird_computation(dat, "study", "case", "outcome", "phase")
#' @export
ird_computation <- function(data, studyID, subjectID, outcome_name, phase_name,
                            phase_order = NULL,
                            improvement = c("increase", "decrease"),
                            na_option = "listwise") {
  if(!identical(na_option, "listwise")) stop("Currently only na_option = 'listwise' is supported.")
  improvement <- match.arg(improvement)
  prepared <- scd_validate_two_phase_data(data, studyID, subjectID, outcome_name,
                                          phase_name, phase_order)
  out <- lapply(prepared$groups, function(df) {
    values <- scd_group_phase_values(df, outcome_name, phase_name, prepared$phase_order)
    a <- values$baseline; b <- values$intervention
    if(any(!a %in% c(0, 1)) || any(!b %in% c(0, 1))) stop("IRD requires binary outcomes coded 0/1.")
    if(improvement == "decrease") {
      a <- 1 - a
      b <- 1 - b
    }
    p_a <- mean(a); p_b <- mean(b)
    data.frame(
      study_id = df[[studyID]][1L], case_id = df[[subjectID]][1L], effect_id = "IRD",
      metric = "improvement_rate_difference", yi = p_b - p_a,
      vi = p_a * (1 - p_a) / length(a) + p_b * (1 - p_b) / length(b),
      n_baseline = length(a), n_intervention = length(b), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

scd_level_slope_fit <- function(y, time, post, correlation) {
  start <- min(time[post == 1])
  time_centered <- time - start
  X <- cbind("(Intercept)" = 1, time = time_centered, level_change = post,
             slope_change = post * pmax(time_centered, 0))
  if(qr(X)$rank < ncol(X)) stop("Level/slope estimation requires a full-rank segmented time design.")
  if(nrow(X) <= ncol(X)) stop("Level/slope estimation requires residual degrees of freedom.")
  if(correlation == "independence") {
    fit <- stats::lm.fit(X, y)
    df_residual <- length(y) - ncol(X)
    sigma2 <- sum(fit$residuals^2) / df_residual
    vc <- sigma2 * solve(crossprod(X))
    return(list(beta = fit$coefficients, vcov = vc, rho = NA_real_, df = df_residual))
  }
  ols <- stats::lm.fit(X, y)
  rho <- scd_lag1(ols$residuals)
  if(!is.finite(rho)) rho <- 0
  rho <- max(min(rho, 0.95), -0.95)
  R <- rho^abs(outer(seq_along(y), seq_along(y), "-"))
  W <- solve(R)
  xtwx <- crossprod(X, W %*% X)
  beta <- solve(xtwx, crossprod(X, W %*% y))
  residual <- y - X %*% beta
  df_residual <- length(y) - ncol(X)
  sigma2 <- as.numeric(crossprod(residual, W %*% residual)) / df_residual
  beta <- as.numeric(beta)
  names(beta) <- colnames(X)
  vc <- sigma2 * solve(xtwx)
  dimnames(vc) <- list(colnames(X), colnames(X))
  list(beta = beta, vcov = vc, rho = rho, df = df_residual)
}

#' Segmented level-change and slope-change effects for single-case data
#'
#' Fits a segmented AB time-series model separately to each study-case series
#' and returns the immediate intervention level change and change in time slope,
#' with model-based variances and their covariance.
#'
#' @inheritParams bc_smd_computation
#' @param time_name Character string naming the ordered measurement-time column.
#' @param correlation Either `"independence"` for ordinary least squares or
#'   `"ar1"` for feasible generalized least squares with an estimated AR(1)
#'   residual correlation.
#' @return A data frame with two rows per study-case: `level_change` and
#'   `slope_change`. `cov_level_slope` is repeated on both rows to allow the two
#'   estimates to be retained as dependent effects in later synthesis.
#' @details This function supports a single transition from baseline to
#' intervention: all baseline times must precede all intervention times. The
#' AR(1) option estimates rho from ordinary least-squares residuals; its reported
#' variance treats that estimated rho as fixed and is therefore approximate.
#' @examples
#' dat <- data.frame(study = "S1", case = "A", time = 1:8,
#'                   phase = rep(c("A", "B"), each = 4),
#'                   outcome = c(1, 2, 2, 3, 5, 6, 7, 8))
#' level_slope_computation(dat, "study", "case", "outcome", "phase", "time")
#' @export
level_slope_computation <- function(data, studyID, subjectID, outcome_name, phase_name,
                                    time_name, phase_order = NULL,
                                    improvement = c("increase", "decrease"),
                                    correlation = c("independence", "ar1"),
                                    na_option = "listwise") {
  if(!identical(na_option, "listwise")) stop("Currently only na_option = 'listwise' is supported.")
  sign <- scd_direction_sign(improvement)
  correlation <- match.arg(correlation)
  prepared <- scd_validate_two_phase_data(data, studyID, subjectID, outcome_name,
                                          phase_name, phase_order, extra_columns = time_name)
  out <- lapply(prepared$groups, function(df) {
    time <- as.numeric(df[[time_name]])
    if(any(!is.finite(time))) stop("time_name must contain finite numeric values.")
    df <- df[order(time), , drop = FALSE]
    time <- as.numeric(df[[time_name]])
    post <- as.numeric(as.character(df[[phase_name]]) == prepared$phase_order[2L])
    if(max(time[post == 0]) >= min(time[post == 1])) {
      stop("Level/slope estimation requires all baseline times to precede intervention times.")
    }
    fit <- scd_level_slope_fit(as.numeric(df[[outcome_name]]), time, post, correlation)
    data.frame(
      study_id = rep(df[[studyID]][1L], 2L), case_id = rep(df[[subjectID]][1L], 2L),
      effect_id = c("level_change", "slope_change"),
      metric = c("level_change", "slope_change"),
      yi = sign * fit$beta[c("level_change", "slope_change")],
      vi = diag(fit$vcov)[c("level_change", "slope_change")],
      cov_level_slope = rep(fit$vcov["level_change", "slope_change"], 2L),
      residual_df = rep(fit$df, 2L), autocorrelation = rep(fit$rho, 2L),
      correlation = rep(correlation, 2L), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}
