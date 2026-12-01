#' Evaluate the multinomial likelihood for diagnostic score bins
#'
#' Evaluate the conditional log likelihood for the diseased and non-diseased
#' score counts at the cutoffs reported by each study.
#'
#' @param score_bins A data frame such as the `score_bins` component from
#'   [dta_threshold_effects()]. Required columns are `study_id`, `lower`,
#'   `upper`, `diseased`, and `non_diseased`. Each study's bins must form
#'   a contiguous partition from `-Inf` to `Inf`. Counts must be finite
#'   nonnegative integers, with a positive total in each stratum.
#' @param cdf Data frame with columns `study_id`, `threshold`, `diseased`,
#'   and `non_diseased`. Supply cumulative score probabilities at each
#'   study's reported cutoffs. Use `P(score < threshold)` for bins from
#'   `positive = "higher"` and `P(score <= threshold)` for bins from
#'   `positive = "lower"`. Probabilities must be in `[0, 1]` and
#'   nondecreasing in threshold within each study and stratum. Rows for
#'   additional cutoffs within the same study are allowed.
#'
#' @details
#' For each study, take differences between successive cumulative
#' probabilities at its reported cutoffs, with endpoints zero and one.
#' If the study omits a cutoff, the corresponding wider bin receives
#' the sum of the probabilities of its constituent intervals.
#'
#' Each stratum contributes a multinomial probability conditional on its
#' total. The log likelihood includes the multinomial coefficients and uses
#' the raw bin counts, including empty bins. Any adjustment columns in
#' `score_bins` are ignored. A positive count in a bin with probability
#' zero gives a log likelihood of `-Inf`. The supplied probabilities are
#' treated as fixed for this calculation.
#'
#' @return A list with the total `log_likelihood` and a `by_study` data
#'   frame with the two stratum contributions (`diseased` and
#'   `non_diseased`) and their sum (`log_likelihood`). Study order follows
#'   first appearance in `score_bins`.
#' @references
#' Jones, H. E., Gatsonis, C. A., Trikalinos, T. A., Welton, N. J., and
#' Ades, A. E. (2019). Quantifying how diagnostic test accuracy depends on
#' threshold in a meta-analysis. *Statistics in Medicine*, 38(24), 4789--4803.
#' \doi{10.1002/sim.8301}.
#' @seealso [dta_threshold_effects()]
#' @md
#' @keywords internal
dta_threshold_loglik <- function(score_bins, cdf) {
  strata <- c("diseased", "non_diseased")
  bin_ids <- dta_loglik_study_ids(score_bins, c("lower", "upper", strata), "score_bins")
  cdf_ids <- dta_loglik_study_ids(cdf, c("threshold", strata), "cdf")
  studies <- unique(bin_ids)
  if(any(!cdf_ids %in% studies))
    stop("cdf contains studies absent from score_bins.")
  real_vector <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x))
  if(!real_vector(score_bins$lower) || !real_vector(score_bins$upper) ||
     anyNA(score_bins$lower) || anyNA(score_bins$upper))
    stop("Bin bounds must be numeric and nonmissing.")
  counts <- lapply(strata, function(s) score_bins[[s]])
  if(!all(vapply(counts, function(x) real_vector(x) &&
                 all(is.finite(x) & x >= 0 & x == floor(x)), logical(1))))
    stop("Bin counts must be finite nonnegative integers.")
  probabilities <- lapply(strata, function(s) cdf[[s]])
  if(!real_vector(cdf$threshold) || any(!is.finite(cdf$threshold)))
    stop("cdf thresholds must be finite numeric values.")
  if(!all(vapply(probabilities, function(x) real_vector(x) &&
                 all(is.finite(x) & x >= 0 & x <= 1), logical(1))))
    stop("Cumulative probabilities must be finite and between zero and one.")

  bin_groups <- split(seq_along(bin_ids), factor(bin_ids, levels = studies))
  cdf_groups <- split(seq_along(cdf_ids), factor(cdf_ids, levels = studies))
  loglik <- vapply(studies, function(study) {
    b <- bin_groups[[study]]
    b <- b[order(score_bins$lower[b])]
    lower <- score_bins$lower[b]
    upper <- score_bins$upper[b]
    if(length(b) < 2L || lower[1L] != -Inf || upper[length(b)] != Inf ||
       any(lower >= upper) || any(upper[-length(b)] != lower[-1L]))
      stop("Bins must form a contiguous partition at one or more cutoffs in study '", study, "'.")
    total <- vapply(counts, function(x) sum(x[b]), numeric(1))
    if(any(!is.finite(total) | total <= 0))
      stop("Each stratum must have a positive finite total in study '", study, "'.")

    r <- cdf_groups[[study]]
    r <- r[order(cdf$threshold[r])]
    if(anyDuplicated(cdf$threshold[r]))
      stop("Duplicate cdf threshold in study '", study, "'.")
    at_cutoff <- match(lower[-1L], cdf$threshold[r])
    if(anyNA(at_cutoff))
      stop("Missing cumulative probabilities at a reported cutoff in study '", study, "'.")

    vapply(seq_along(strata), function(j) {
      cumulative <- probabilities[[j]][r]
      if(any(diff(cumulative) < 0))
        stop("Cumulative probabilities must be nondecreasing in study '", study,
             "' (", strata[j], ").")
      prob <- diff(c(0, cumulative[at_cutoff], 1))
      dta_log_multinomial(counts[[j]][b], prob)
    }, numeric(1))
  }, numeric(2))

  by_study <- data.frame(study_id = studies, diseased = loglik[1L, ],
                         non_diseased = loglik[2L, ], row.names = NULL)
  by_study$log_likelihood <- by_study$diseased + by_study$non_diseased
  list(log_likelihood = sum(by_study$log_likelihood), by_study = by_study)
}

dta_loglik_study_ids <- function(data, columns, label) {
  if(!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
     !all(c("study_id", columns) %in% names(data)))
    stop(label, " must be a nonempty data frame with columns ",
         paste(c("study_id", columns), collapse = ", "), ".")
  ids <- data$study_id
  if(!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
     any(!nzchar(trimws(as.character(ids)))))
    stop(label, " study IDs must be nonmissing and nonempty.")
  as.character(ids)
}

dta_log_multinomial <- function(counts, prob) {
  # Conditional binomial factors preserve the multinomial coefficient and
  # let dbinom evaluate large counts without coercing them to integers.
  remaining_n <- rev(cumsum(rev(counts)))
  remaining_p <- rev(cumsum(rev(prob)))
  conditional_p <- prob / ifelse(remaining_p > 0, remaining_p, 1)
  sum(stats::dbinom(counts, remaining_n, conditional_p, log = TRUE))
}
