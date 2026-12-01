#' Prepare diagnostic effects at multiple thresholds
#'
#' Compute logit sensitivity and specificity and their sampling covariance
#' for one test measured at nested cutoffs on the same participants.
#'
#' @param data Data frame with one row per study and reported cutoff.
#'   Both reference-standard strata must be represented at each cutoff.
#' @param studyID,threshold Names of the study identifier and numeric cutoff
#'   columns. Use comparable cutoffs on the same scale across studies.
#' @param tp,fn,fp,tn Names of the true-positive, false-negative,
#'   false-positive, and true-negative count columns. Counts must be
#'   finite nonnegative integers, with constant positive stratum totals
#'   across cutoffs within each study.
#' @param positive Use `"higher"` for a positive result at or above the
#'   cutoff, or `"lower"` for a positive result at or below it.
#' @param zero_cell Use `"none"` (default) to require finite logits.
#'   With `"add_half"`, if a stratum has a zero marginal count at any
#'   cutoff, add 0.5 to each reconstructed score bin in that stratum.
#'
#' @details
#' Sort each study's cutoffs and reconstruct disjoint score bins by
#' differencing cumulative counts. Each logit is a function of these
#' multinomial bin counts. A joint delta approximation accounts for the
#' overlap between cutoffs within a stratum. Cross-stratum covariances
#' are zero conditional on the stratum totals. Empty bins alone do not
#' trigger a correction, and singular covariance blocks are retained.
#' A correction applies to the whole stratum, including cutoffs whose
#' logits were already finite.
#'
#' @return A list containing `effects` with raw marginal counts, logits
#'   (`yi`) and sampling variances (`vi`), `sampling_covariance` with one
#'   labeled matrix per study, `score_bins` with raw counts and per-bin
#'   adjustments in increasing score order, and `cutoffs` with the
#'   threshold and endpoint corresponding to each effect label. The
#'   list also records the positivity direction and correction policy.
#'   For `"higher"`, bins include their lower cutoff. For `"lower"`,
#'   bins include their upper cutoff.
#'   Studies follow first appearance in `data`. Within each study,
#'   effects and covariance blocks are ordered by ascending cutoff,
#'   sensitivity then specificity.
#' @seealso [mars_dta_thresholds()]
#' @md
#' @examples
#' counts <- data.frame(study_id = "s1", threshold = 1:2,
#'                      TP = c(40, 30), FN = c(10, 20),
#'                      FP = c(30, 10), TN = c(70, 90))
#' prepared <- dta_threshold_effects(counts)
#' prepared$score_bins
#' @export
dta_threshold_effects <- function(data, studyID = "study_id", threshold = "threshold",
                                  tp = "TP", fn = "FN", fp = "FP", tn = "TN",
                                  positive = c("higher", "lower"),
                                  zero_cell = c("none", "add_half")) {
  positive <- match.arg(positive)
  zero_cell <- match.arg(zero_cell)
  dta_threshold_prepare(data, studyID, threshold, tp, fn, fp, tn, positive, zero_cell,
                        gaussian = TRUE)
}

dta_threshold_prepare <- function(data, studyID, threshold, tp, fn, fp, tn,
                                   positive, zero_cell, gaussian) {
  if(!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
    stop("data must be a nonempty data frame with unique column names.")
  columns <- list(studyID, threshold, tp, fn, fp, tn)
  if(!all(vapply(columns, function(x) is.character(x) && length(x) == 1L &&
                 x %in% names(data), logical(1))) || anyDuplicated(unlist(columns)))
    stop("Supply six distinct column names for the study, threshold, and counts.")
  ids <- data[[studyID]]
  if(!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
     any(!nzchar(trimws(as.character(ids)))))
    stop("Study identifiers must be nonmissing and nonempty.")
  ids <- as.character(ids)
  numeric_column <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x)) && all(is.finite(x))
  }
  thresholds <- data[[threshold]]
  if(!numeric_column(thresholds)) stop("Thresholds must be finite numeric values.")

  cells <- lapply(columns[3:6], function(x) data[[x]])
  if(!all(vapply(cells, function(x) numeric_column(x) && all(x >= 0 & x == floor(x)), logical(1))))
    stop("Counts must be finite nonnegative integers.")
  counts <- do.call(cbind, lapply(cells, as.numeric))
  totals <- cbind(counts[, 1L] + counts[, 2L], counts[, 3L] + counts[, 4L])
  if(any(!is.finite(totals) | totals <= 0))
    stop("Both strata must have positive finite totals.")

  cutoffs <- sort(unique(thresholds))
  labels <- make.unique(as.character(cutoffs))
  endpoints <- c("sensitivity", "specificity")
  lookup <- data.frame(threshold = rep(cutoffs, each = 2L),
                       endpoint = rep(endpoints, length(cutoffs)),
                       effect_id = paste(rep(labels, each = 2L), endpoints, sep = ":"))
  studies <- unique(ids)
  groups <- split(seq_along(ids), factor(ids, levels = studies))
  results <- lapply(groups, function(rows) {
    study <- ids[rows[1L]]
    if(anyDuplicated(thresholds[rows]))
      stop("Each study may report a threshold only once. Duplicate in study '", study, "'.")
    rows <- rows[order(thresholds[rows])]
    n <- length(rows)
    if(any(totals[rows, , drop = FALSE] != rep(totals[rows[1L], ], each = n)))
      stop("Stratum totals must be constant across thresholds in study '", study, "'.")
    positives <- counts[rows, c(1L, 3L), drop = FALSE]
    negatives <- counts[rows, c(2L, 4L), drop = FALSE]
    changes <- diff(positives)
    if(positive == "higher") {
      bins <- rbind(negatives[1L, ], -changes, positives[n, ])
      success <- outer(seq_len(n + 1L), seq_len(n), ">")
    } else {
      bins <- rbind(positives[1L, ], changes, negatives[n, ])
      success <- outer(seq_len(n + 1L), seq_len(n), "<=")
    }
    if(any(bins < 0))
      stop("Positive counts must be nested across thresholds in study '", study, "'.")

    score_bins <- data.frame(study_id = study, bin = seq_len(n + 1L),
                             lower = c(-Inf, thresholds[rows]), upper = c(thresholds[rows], Inf),
                             diseased = bins[, 1L], non_diseased = bins[, 2L],
                             diseased_added = 0, non_diseased_added = 0)
    if(!gaussian) return(list(score_bins = score_bins))

    se <- dta_multinomial_logits(bins[, 1L], success, zero_cell, study, "diseased")
    sp <- dta_multinomial_logits(bins[, 2L], !success, zero_cell, study, "non_diseased")
    index <- match(thresholds[rows], cutoffs)
    effect_rows <- as.vector(rbind(2L * index - 1L, 2L * index))
    effects <- lookup[effect_rows, , drop = FALSE]
    V <- matrix(0, 2L * n, 2L * n, dimnames = list(effects$effect_id, effects$effect_id))
    se_rows <- 2L * seq_len(n) - 1L
    V[se_rows, se_rows] <- se$covariance
    V[se_rows + 1L, se_rows + 1L] <- sp$covariance
    effects$study_id <- study
    effects$events <- as.vector(rbind(se$events, sp$events))
    effects$failures <- as.vector(rbind(se$failures, sp$failures))
    effects$total <- as.vector(t(totals[rows, , drop = FALSE]))
    effects$corrected <- rep(c(se$added, sp$added) > 0, n)
    effects$yi <- as.vector(rbind(se$yi, sp$yi))
    effects$vi <- unname(diag(V))
    score_bins$diseased_added <- se$added
    score_bins$non_diseased_added <- sp$added
    list(effects = effects, covariance = V, score_bins = score_bins)
  })
  score_bins <- do.call(rbind, unname(lapply(results, "[[", "score_bins")))
  if(!gaussian)
    return(list(score_bins = score_bins, cutoffs = lookup, positive = positive, zero_cell = zero_cell))

  effects <- do.call(rbind, unname(lapply(results, "[[", "effects")))
  rownames(effects) <- NULL
  list(effects = effects,
       sampling_covariance = lapply(results, "[[", "covariance"),
       score_bins = score_bins,
       cutoffs = lookup, positive = positive, zero_cell = zero_cell)
}
