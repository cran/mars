# Function to compute Tau-U and its phase-contrast variance approximation
Tau_U_with_theoretical_variance <- function(
  A_data,
  B_data,
  version = "revised",
  baseline_trend_adjust = TRUE
) {
  version <- match.arg(version, c("revised", "original"))
  if (!is.numeric(A_data) || !is.numeric(B_data)) {
    stop("Both A_data and B_data must be numeric vectors.")
  }
  if (!is.logical(baseline_trend_adjust) || length(baseline_trend_adjust) != 1L) {
    stop("baseline_trend_adjust must be TRUE or FALSE.")
  }

  m <- length(A_data)
  n <- length(B_data)

  # Compute pairwise comparisons
  Q_A <- sapply(A_data, function(j) (j > A_data) - (j < A_data))
  Q_P <- sapply(B_data, function(j) (j > A_data) - (j < A_data))

  baseline_trend <- if (isTRUE(baseline_trend_adjust)) sum(Q_A[upper.tri(Q_A)]) else 0
  numerator <- sum(Q_P) - baseline_trend

  if (version == "original" && isTRUE(baseline_trend_adjust)) {
    denominator <- (m * n + m * (m - 1) / 2)
  } else {
    denominator <- (m * n)
  }

  tau_u_value <- numerator / denominator

  # Signed-sum null variances for independent continuous observations from
  # a common distribution, including baseline trend when requested.
  var_Q_P <- (m * n * (m + n + 1)) / 3
  var_Q_A <- if (isTRUE(baseline_trend_adjust)) {
    (m * (m - 1) * (2 * m + 5)) / 18
  } else {
    0
  }
  if (version == "original") {
    denom <- denominator
  } else {
    denom <- m * n
  }
  theoretical_variance <- (var_Q_P + var_Q_A) / denom^2

  return(cbind.data.frame(Tau_U = tau_u_value, v3 = theoretical_variance))
}


theoretical_tau_u_variance <- function(
  m,
  n,
  version = "revised",
  baseline_trend_adjust = TRUE
) {
  version <- match.arg(version, c("revised", "original"))
  if (!is.numeric(m) || !is.numeric(n) || m <= 0 || n <= 0) {
    stop("Sample sizes m and n must be positive numbers.")
  }
  if (!is.logical(baseline_trend_adjust) || length(baseline_trend_adjust) != 1L) {
    stop("baseline_trend_adjust must be TRUE or FALSE.")
  }

  # Compute the null variance of the signed phase sum (2U - mn)
  var_P <- m * n * (m + n + 1) / 3

  # Compute the variance of Tau-U
  if (version == "original" && isTRUE(baseline_trend_adjust)) {
    denom <- m * n + m * (m - 1) / 2
  } else {
    denom <- m * n
  }

  var_tau_u <- var_P / denom^2
  return(var_tau_u)
}

tau_u_lag1_autocorrelation <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 3L || stats::var(x) == 0) {
    return(NA_real_)
  }
  rho <- suppressWarnings(stats::cor(x[-length(x)], x[-1L]))
  if (is.finite(rho)) rho else NA_real_
}

tau_u_autocorrelation_multiplier <- function(rho, total_n) {
  if (!is.finite(rho) || total_n < 2L) {
    return(1)
  }
  lags <- seq_len(total_n - 1L)
  multiplier <- 1 + 2 * sum((1 - lags / total_n) * rho^lags)
  max(multiplier, .Machine$double.eps)
}

tau_u_variance_multiplier <- function(
  m,
  n,
  correction,
  autocorrelation = NA_real_
) {
  correction <- match.arg(correction, c("none", "small_sample", "autocorrelation", "both"))
  multiplier <- 1
  total_n <- m + n

  if (correction %in% c("small_sample", "both") && total_n > 1L) {
    multiplier <- multiplier * total_n / (total_n - 1L)
  }

  if (correction %in% c("autocorrelation", "both")) {
    multiplier <- multiplier * tau_u_autocorrelation_multiplier(autocorrelation, total_n)
  }

  multiplier
}

# theoretical_tau_u_variance(m, n)

#------
#' @importFrom stats var
empirical_tau_u_variance <- function(
  A_data,
  B_data,
  version = "revised",
  baseline_trend_adjust = TRUE
) {
  version <- match.arg(version, c("revised", "original"))
  # Validate inputs
  if (!is.numeric(A_data) || !is.numeric(B_data)) {
    stop("Both A_data and B_data must be numeric vectors.")
  }
  if (!is.logical(baseline_trend_adjust) || length(baseline_trend_adjust) != 1L) {
    stop("baseline_trend_adjust must be TRUE or FALSE.")
  }
  if (length(A_data) < 3 || length(B_data) < 1) {
    stop("A_data must have at least 3 values, B_data at least 1.")
  }

  m <- length(A_data)
  n <- length(B_data)

  # Pairwise sign comparisons
  Q_A <- sapply(A_data, function(j) (j > A_data) - (j < A_data))
  Q_P <- sapply(B_data, function(j) (j > A_data) - (j < A_data))

  Q_A_upper <- as.vector(Q_A[upper.tri(Q_A)])
  Q_P_vec <- as.vector(Q_P)

  # Raw variances
  var_Q_A <- var(Q_A_upper, na.rm = TRUE)
  var_Q_P <- var(Q_P_vec, na.rm = TRUE)

  # Total variance of numerator
  num_var <- var_Q_P * (m * n)
  if (isTRUE(baseline_trend_adjust)) {
    num_var <- num_var + var_Q_A * (m * (m - 1) / 2)
  }

  # Denominator
  if (version == "original" && isTRUE(baseline_trend_adjust)) {
    denom <- m * n + m * (m - 1) / 2
  } else {
    denom <- m * n
  }

  tau_u_variance <- num_var / (denom^2)
  return(tau_u_variance)
}

#' Tau U effect size
#'
#' Tau U effect size and variance computation.
#' @param data Raw data to compute the effect sizes and variances from
#' @param studyID A character string representing the studyID
#' @param subjectID A character string representing the subjectID
#' @param outcome_name A character string representing the outcome name
#' @param phase_name A character string representing the phase name
#' @param phase_order Optional character vector of length 2 giving the baseline
#'   phase first and the comparison phase second. If `NULL`, factor levels are
#'   used when `phase_name` is a factor; otherwise the two unique phase labels
#'   are sorted alphabetically.
#' @param version Character string selecting the baseline-trend-corrected Tau-U
#'   denominator. `"revised"` uses \eqn{mn}{m * n}; `"original"` uses
#'   \eqn{mn+m(m-1)/2}{m*n + m*(m-1)/2}. When `baseline_trend_adjust = FALSE`, the
#'   unadjusted A-vs-B Tau always uses \eqn{mn}{m * n}.
#' @param baseline_trend_adjust Logical. If `TRUE`, subtracts the baseline
#'   trend component from the phase contrast. If `FALSE`, returns the
#'   unadjusted A-vs-B nonoverlap Tau.
#' @param variance_correction Character string selecting an optional
#'   multiplicative correction for the three variance approximations.
#'   `"none"` leaves `v1`, `v2`, and `v3` unchanged. `"small_sample"` applies
#'   a finite-sample multiplier, `"autocorrelation"` applies an AR(1)-style
#'   lag-1 autocorrelation multiplier, and `"both"` applies both corrections.
#' @param na_option Currently only `"listwise"` is supported. Rows are removed
#'   only when a value is missing in `studyID`, `subjectID`, `outcome_name`, or
#'   `phase_name`. Missing values in other columns are ignored. Retained rows
#'   preserve their original order.
#'
#' @return Returns a data frame that contains the studyID, subjectID,
#' and the Tau-U effect size and 3 different variance approximations:
#' `v1` is an empirical signed-comparison variance approximation under working
#' independence. `v2` is the theoretical null variance of the signed phase
#' component, omitting baseline trend variability. `v3` adds the baseline-trend
#' component when requested. The theoretical formulas assume independent,
#' continuous observations from a common distribution.
#' The output also includes the lag-1 autocorrelation estimate used by the
#' optional autocorrelation correction, the selected correction label, and the
#' final variance multiplier applied to `v1`, `v2`, and `v3`.
#' @details
#' Tau-U is computed by contrasting the first phase in `phase_order` with the
#' second. Supplying `phase_order` is recommended whenever the intended baseline
#' and intervention labels are known. Each study-subject combination must
#' contain observations from both phases. `baseline_trend_adjust = TRUE`
#' computes the baseline-trend-corrected Tau-U; `baseline_trend_adjust = FALSE`
#' computes the unadjusted A-vs-B nonoverlap Tau. For baseline-trend-corrected
#' Tau-U, the revised denominator uses \eqn{mn}{m * n}, while the original denominator
#' adds the baseline trend term \eqn{m(m-1)/2}.
#'
#' Let `m` be the number of baseline observations, `n` the number of comparison
#' observations, \eqn{Q_P} the vector of pairwise phase-contrast signs comparing
#' comparison observations to baseline observations, and \eqn{Q_A} the strictly
#' upper-triangular baseline self-comparison signs used for the baseline trend
#' adjustment. The Tau-U numerator is
#' \deqn{
#' N_U = \sum Q_P - I_{\mathrm{trend}} \sum Q_A,
#' }{
#' N_U = sum(Q_P) - I_trend * sum(Q_A),
#' }
#' where \eqn{I_{\mathrm{trend}}=1}{I_trend = 1} when `baseline_trend_adjust = TRUE` and `0` otherwise.
#' The reported Tau-U is
#' \deqn{
#' \tau_U = N_U / d,
#' }{
#' Tau_U = N_U / d,
#' }
#' where \eqn{d=mn}{d = m * n} for the revised version and for all unadjusted A-vs-B Tau
#' values. The original baseline-trend-corrected version instead uses
#' \eqn{d=mn+m(m-1)/2}{d = m*n + m*(m-1)/2}. The revised denominator keeps Tau-U on the
#' A-vs-B nonoverlap scale after removing baseline trend; the original
#' denominator normalizes by all pairwise comparisons entering the adjusted
#' numerator.
#'
#' With fixed phase sizes and a fixed adjustment choice, `v3` is the exact
#' variance of the stated statistic under the independent, continuous,
#' common-distribution null, before optional multipliers. Under that null,
#' `v2` is exact for the phase component \eqn{(\sum Q_P)/d}{sum(Q_P)/d} only; when adjustment is
#' enabled it omits uncertainty from baseline trend. Ties, phase differences,
#' temporal trends, and serial dependence depart from these assumptions; the
#' theoretical formulas do not include tie corrections. Data-dependent selection
#' of baseline adjustment requires a separate variance analysis.
#'
#' The empirical variance approximation `v1` is
#' \deqn{
#' \widehat{\mathrm{Var}}(\tau_U) =
#' \frac{\widehat{\mathrm{Var}}(Q_P) \, (m n) +
#' \widehat{\mathrm{Var}}(Q_A) \, m (m - 1) / 2}{d^2},
#' }{
#' Varhat(Tau_U) = [Varhat(Q_P) * (m n) + Varhat(Q_A) * m (m - 1) / 2] / d^2,
#' }
#' where \eqn{d=mn}{d = m * n} for the revised version and
#' \eqn{d=mn+m(m-1)/2}{d = m*n + m*(m-1)/2} for the original baseline-trend-corrected version.
#' When `baseline_trend_adjust = FALSE`, the \eqn{Q_A} term is omitted and
#' \eqn{d=mn}{d = m * n}. This is a working-independence approximation: it omits
#' covariance among comparisons sharing observations and between components.
#' Even independent observations produce dependent signs. For two phase signs
#' sharing a baseline observation, the covariance is 1/3 under the strict null.
#' Consequently, empirical sign dispersion times the comparison count need not
#' estimate the variance of the sum. `v1` already uses signed comparisons and
#' requires no count-to-sign scaling correction.
#'
#' The Mann-Whitney-style theoretical variance approximation `v2` is
#' \deqn{
#' \mathrm{Var}(\tau_U) =
#' \frac{m n (m + n + 1) / 3}{d^2},
#' }{
#' Var(Tau_U) = [m n (m + n + 1) / 3] / d^2,
#' }
#' using the same denominator `d`.
#'
#' The phase-contrast variance approximation `v3` adds the baseline-trend
#' component when `baseline_trend_adjust = TRUE`:
#' \deqn{
#' \mathrm{Var}_{\mathrm{pc}}(\tau_U) =
#' \frac{m n (m + n + 1) / 3 + m (m - 1) (2 m + 5) / 18}{d^2},
#' }{
#' Var_pc(Tau_U) = [m n (m + n + 1) / 3 + m (m - 1) (2 m + 5) / 18] / d^2,
#' }
#' again with \eqn{d=mn}{d = m * n} for the revised version and
#' \eqn{d=mn+m(m-1)/2}{d = m*n + m*(m-1)/2} for the original baseline-trend-corrected version.
#' When `baseline_trend_adjust = FALSE`, the baseline-trend component is omitted,
#' so `v2` and `v3` are identical before optional corrections.
#'
#' To derive the scale, write \eqn{P=\sum Q_P}{P = sum(Q_P)} and \eqn{Q=\sum Q_A}{Q = sum(Q_A)}.
#' Let `U` count cross-phase pairs with \eqn{B_j>A_i}, and `W` count baseline
#' pairs with \eqn{A_k>A_i} for \eqn{i<k} in chronological row order. Without ties,
#' \deqn{P = 2U - mn, \qquad Q = 2W - \binom{m}{2}.}
#' Under the strict null, each count indicator has variance 1/4. Cross-phase
#' indicators sharing one observation have covariance 1/12, giving
#' \deqn{\mathrm{Var}(U) = mn/4 + 2[m\binom{n}{2} + n\binom{m}{2}]/12
#' = mn(m+n+1)/12.}
#' For each baseline triple the three indicator covariances are
#' `1/12, -1/12, 1/12`, giving
#' \deqn{\mathrm{Var}(W) = \binom{m}{2}/4 + 2\binom{m}{3}/12
#' = m(m-1)(2m+5)/72.}
#' Disjoint comparisons are independent. Multiplication by two multiplies
#' variance by four, yielding signed-sum divisors 3 and 18 above.
#' In general the numerator variance is
#' \deqn{\mathrm{Var}(P-IQ) = \mathrm{Var}(P) + I\mathrm{Var}(Q)
#' - 2I\mathrm{Cov}(P,Q),}
#' where \eqn{I=I_{\mathrm{trend}}}{I = I_trend}. Conditional on the unordered baseline values and all
#' comparison values, `P` is fixed and equally likely baseline time orders give
#' conditional mean zero for `Q`. Thus \eqn{\mathrm{Cov}(P,Q)=0}{Cov(P,Q) = 0} under the strict null.
#' This argument does not establish exactness under the departures listed above.
#'
#' Two optional corrections can be applied to all three approximate variances.
#' The small-sample correction multiplies the variances by
#' \eqn{(m+n)/(m+n-1)}. This is a heuristic for Tau-U; it inflates `v3`
#' above its exact strict-null variance. The autocorrelation
#' correction estimates the lag-1 autocorrelation `rho` from the observed
#' within-case outcome sequence, in the order rows appear in `data`, and applies
#' the AR(1)-style design-effect multiplier
#' \deqn{
#' 1 + 2 \sum_{k = 1}^{m+n-1} (1 - k / (m+n)) \rho^k.
#' }{
#' 1 + 2 * sum((1 - k / (m+n)) * rho^k), k = 1, ..., m+n-1.
#' }
#' This finite-series factor describes a stationary AR(1) sample mean;
#' applying it to Tau-U is an approximation. Raw-outcome correlation can reflect
#' phase shifts or trends as well as serial dependence. It differs from the
#' infinite-series factor \eqn{(1+\rho)/(1-\rho)}{(1+rho)/(1-rho)} in short series.
#' Both optional multipliers are applied after the signed-scale base variances
#' and do not make the formulas exact for other data-generating processes.
#' Polynomial calibration is a separate methodological task; coefficients fitted
#' to a different base-variance scale require separate reanalysis and validation.
#' The package bounds this design-effect multiplier above zero before applying
#' it. If autocorrelation cannot be estimated, the autocorrelation multiplier is
#' set to 1 and `autocorrelation` is returned as `NA`. With
#' `variance_correction = "both"`, the final multiplier is the product of the
#' small-sample and autocorrelation multipliers:
#' \deqn{
#' \widehat{\mathrm{Var}}_{\mathrm{corrected}}(\tau_U)
#' = c \widehat{\mathrm{Var}}(\tau_U).
#' }{
#' Varhat_corrected(Tau_U) = c * Varhat(Tau_U).
#' }
#'
#' @examples
#' scd <- data.frame(
#'   study = "S1",
#'   subject = "P1",
#'   phase = rep(c("A", "B"), each = 4),
#'   outcome = c(2, 3, 3, 4, 5, 6, 6, 7)
#' )
#' tau_u_computation(
#'   scd,
#'   studyID = "study",
#'   subjectID = "subject",
#'   outcome_name = "outcome",
#'   phase_name = "phase",
#'   phase_order = c("A", "B")
#' )
#'
#' @export
tau_u_computation <- function(
  data,
  studyID,
  subjectID,
  outcome_name,
  phase_name,
  phase_order = NULL,
  version = c("revised", "original"),
  baseline_trend_adjust = TRUE,
  variance_correction = c("none", "small_sample", "autocorrelation", "both"),
  na_option = 'listwise'
) {
  version <- match.arg(version)
  variance_correction <- match.arg(variance_correction)
  if (!is.logical(baseline_trend_adjust) || length(baseline_trend_adjust) != 1L) {
    stop("baseline_trend_adjust must be TRUE or FALSE.")
  }

  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }
  needed_cols <- c(studyID, subjectID, outcome_name, phase_name)
  missing_cols <- needed_cols[!needed_cols %in% names(data)]
  if (length(missing_cols) > 0L) {
    stop(
      "The following columns are not present in data: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (na_option == 'listwise') {
    keep <- stats::complete.cases(data[, needed_cols, drop = FALSE])
    data <- data[keep, , drop = FALSE]
  } else {
    stop("Currently only na_option = 'listwise' is supported.")
  }

  phase_values <- data[[phase_name]]
  phase_labels <- unique(as.character(phase_values))
  if (length(phase_labels) < 2) {
    stop("There are less than 2 unique phases, please check your data.")
  }
  if (length(phase_labels) > 2) {
    stop("There are more than 2 unique phases, please check your data.")
  }

  if (is.null(phase_order)) {
    if (is.factor(phase_values)) {
      phase_order <- levels(phase_values)
      phase_order <- phase_order[phase_order %in% phase_labels]
    } else {
      phase_order <- sort(phase_labels)
    }
  }

  if (!is.character(phase_order) || length(phase_order) != 2L) {
    stop("phase_order must be a character vector of length 2.")
  }
  if (!setequal(phase_order, phase_labels)) {
    stop(
      "phase_order must match the two observed phase labels: ",
      paste(sort(phase_labels), collapse = ", ")
    )
  }

  group_labels <- paste(data[[studyID]], data[[subjectID]], sep = "||")
  split_groups <- split(data, group_labels, drop = TRUE)

  bad_groups <- vapply(
    split_groups,
    function(df) {
      observed <- unique(as.character(df[[phase_name]]))
      !setequal(observed, phase_order)
    },
    logical(1)
  )

  if (any(bad_groups)) {
    offenders <- names(split_groups)[bad_groups]
    offenders <- vapply(
      strsplit(offenders, "\\|\\|"),
      function(x) {
        paste0(studyID, "=", x[[1]], ", ", subjectID, "=", x[[2]])
      },
      character(1)
    )
    stop(
      "Each study-subject combination must contain both phases. Problematic rows: ",
      paste(offenders, collapse = "; ")
    )
  }

  results <- lapply(split_groups, function(df) {
    phase_split <- split(df[[outcome_name]], as.character(df[[phase_name]]))
    A_data <- unlist(phase_split[[phase_order[[1L]]]])
    B_data <- unlist(phase_split[[phase_order[[2L]]]])
    tau_part <- Tau_U_with_theoretical_variance(
      A_data,
      B_data,
      version = version,
      baseline_trend_adjust = baseline_trend_adjust
    )
    v1 <- tryCatch(
      empirical_tau_u_variance(
        A_data,
        B_data,
        version = version,
        baseline_trend_adjust = baseline_trend_adjust
      ),
      error = function(e) NA_real_
    )
    v2 <- theoretical_tau_u_variance(
      length(A_data),
      length(B_data),
      version = version,
      baseline_trend_adjust = baseline_trend_adjust
    )
    autocorrelation <- tau_u_lag1_autocorrelation(df[[outcome_name]])
    variance_multiplier <- tau_u_variance_multiplier(
      length(A_data),
      length(B_data),
      correction = variance_correction,
      autocorrelation = autocorrelation
    )

    data.frame(
      study_value = df[[studyID]][[1L]],
      subject_value = df[[subjectID]][[1L]],
      Tau_U = tau_part$Tau_U,
      v1 = v1 * variance_multiplier,
      v2 = v2 * variance_multiplier,
      v3 = tau_part$v3 * variance_multiplier,
      autocorrelation = autocorrelation,
      variance_correction = variance_correction,
      variance_multiplier = variance_multiplier,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, results)
  names(out)[1:2] <- c(studyID, subjectID)
  out
}
