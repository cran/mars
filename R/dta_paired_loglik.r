#' Evaluate the joint multinomial likelihood for paired diagnostic tests
#'
#' Evaluate the likelihood of the four joint test outcomes within each
#' reference-standard stratum.
#'
#' @param joint_counts A data frame such as the `joint_counts` component from
#'   [dta_paired_effects()]. Supply `study_id`, `stratum`, `pp`, `pn`, `np`,
#'   and `nn`, with one `"diseased"` and one `"non_diseased"` row per study.
#'   The letters indicate positive or negative results for test 1 and test 2,
#'   respectively. Each stratum needs a positive total and finite nonnegative
#'   integer counts.
#' @param probabilities A data frame with the same study, stratum, and cell
#'   columns. Each study and stratum must match exactly one count row.
#'   The four joint probabilities must be in `[0, 1]` and sum to one within
#'   `1e-8` per row. The calculation normalizes within this tolerance.
#'
#' @details
#' Conditional on the reference-standard totals, the likelihood is the
#' product of the two multinomial probabilities in each study. It includes
#' the multinomial coefficients and uses the raw counts. Any continuity
#' correction metadata is ignored. Empty cells are valid. A positive count
#' with zero probability gives a log likelihood of `-Inf`.
#'
#' @return A list with the total `log_likelihood` and a `by_study` data
#'   frame with the `diseased` and `non_diseased` log contributions and
#'   their sum (`log_likelihood`). Study order follows first appearance
#'   in `joint_counts`.
#' @references
#' Nikoloulopoulos, A. K. (2024). Joint meta-analysis of two diagnostic tests
#' accounting for within and between studies dependence.
#' *Statistical Methods in Medical Research*. \doi{10.1177/09622802241269645}
#' @seealso [dta_paired_effects()], [dta_threshold_loglik()]
#' @md
#' @keywords internal
dta_paired_loglik <- function(joint_counts, probabilities) {
  strata <- c("diseased", "non_diseased")
  cells <- c("pp", "pn", "np", "nn")
  columns <- c("stratum", cells)
  ids <- dta_loglik_study_ids(joint_counts, columns, "joint_counts")
  prob_ids <- dta_loglik_study_ids(probabilities, columns, "probabilities")
  studies <- unique(ids)

  row_key <- function(data, study_ids, label) {
    stratum <- data$stratum
    if(!is.atomic(stratum) || !is.null(dim(stratum)) || any(!stratum %in% strata))
      stop(label, " strata must be labeled 'diseased' and 'non_diseased'.")
    key <- 2 * (match(study_ids, studies) - 1L) + match(stratum, strata)
    if(anyNA(key) || anyDuplicated(key) || length(key) != 2 * length(studies))
      stop(label, " must have exactly one row per study and stratum in joint_counts.")
    key
  }
  count_key <- row_key(joint_counts, ids, "joint_counts")
  prob_key <- row_key(probabilities, prob_ids, "probabilities")

  read_cells <- function(data, label) {
    values <- lapply(cells, function(cell) data[[cell]])
    if(!all(vapply(values, function(x) is.numeric(x) && !is.complex(x) &&
                   is.null(dim(x)) && all(is.finite(x)), logical(1))))
      stop(label, " cells must be finite numeric values.")
    do.call(cbind, values)
  }
  counts <- read_cells(joint_counts, "joint_counts")
  if(any(counts < 0 | counts != floor(counts)))
    stop("Joint counts must be nonnegative integers.")
  totals <- rowSums(counts)
  if(any(!is.finite(totals) | totals <= 0))
    stop("Each stratum must have a positive finite count total.")

  prob <- read_cells(probabilities, "probabilities")
  if(any(prob < 0 | prob > 1) || any(abs(rowSums(prob) - 1) > 1e-8))
    stop("Joint probabilities must be between zero and one and sum to one in each row.")

  count_rows <- order(count_key)
  prob_rows <- match(count_key[count_rows], prob_key)
  loglik <- vapply(seq_along(count_rows), function(i)
    dta_log_multinomial(counts[count_rows[i], ], prob[prob_rows[i], ]), numeric(1))
  by_study <- data.frame(study_id = studies, diseased = loglik[seq(1L, length(loglik), by = 2L)],
                         non_diseased = loglik[seq(2L, length(loglik), by = 2L)])
  by_study$log_likelihood <- by_study$diseased + by_study$non_diseased
  list(log_likelihood = sum(by_study$log_likelihood), by_study = by_study)
}
