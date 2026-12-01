#' Prepare paired diagnostic effects and sampling covariance
#'
#' Compute logit sensitivity and specificity for two tests applied to the
#' same participants, with one threshold per test.
#'
#' @param data Data frame with two rows per study, one for each
#'   reference-standard stratum.
#' @param studyID,stratum Names of the study identifier and stratum columns.
#'   Strata must be labeled `"diseased"` and `"non_diseased"`.
#' @param pp,pn,np,nn Names of the joint count columns. The letters indicate
#'   positive (`p`) or negative (`n`) results in the order test 1, test 2.
#'   For example, `pn` counts participants positive on test 1 and negative
#'   on test 2. Counts must be finite nonnegative integers, and both strata
#'   must have positive totals.
#' @param tests Two distinct test labels, in the order used by the count
#'   columns.
#' @param zero_cell Use `"none"` (the default) to require finite logits. With
#'   `"add_half"`, add 0.5 to all four joint cells in a stratum when either
#'   test has a zero marginal success or failure count. Empty joint cells
#'   alone do not trigger a correction.
#'
#' @details
#' Both tests and the reference standard must be observed for the participants
#' represented in the counts. Sensitivity uses positive results in the
#' diseased stratum. Specificity uses negative results in the non-diseased
#' stratum.
#'
#' The covariance uses a multinomial delta approximation within each stratum.
#' For each test, the logit is the log success count minus the log failure
#' count. Its derivative with respect to a joint cell count is the reciprocal
#' success count for a success cell and the negative reciprocal failure count
#' for a failure cell. The cross-stratum sampling covariances are zero,
#' conditional on the stratum totals. Exact singularities, for example when
#' the tests always agree in a stratum, are retained.
#'
#' @return A list with `effects`, a data frame with four rows per study
#'   containing test and endpoint labels, raw marginal counts, correction
#'   flags, logits (`yi`), and variances (`vi`); `sampling_covariance`,
#'   a named list of 4-by-4 matrices with dimensions labeled by `effect_id`;
#'   `joint_counts`, the raw joint tables with the amount added per cell
#'   (`added`); and `zero_cell`, the selected correction policy. The effects
#'   and covariance matrices use the order sensitivity then specificity for
#'   test 1, followed by sensitivity then specificity for test 2. Study order
#'   follows first appearance in `data`. Use `study_id` and `effect_id`
#'   together to identify an effect across studies.
#'
#' @references
#' Nikoloulopoulos, A. K. (2024). Joint meta-analysis of two diagnostic tests
#' accounting for within and between studies dependence.
#' *Statistical Methods in Medical Research*.
#' \doi{10.1177/09622802241269645}
#'
#' @seealso [mars_dta_paired()], [compute_es_covariance()]
#' @md
#' @examples
#' joint <- data.frame(study_id = "s1", stratum = c("diseased", "non_diseased"),
#'                     pp = c(20, 4), pn = c(8, 6), np = c(7, 9), nn = c(5, 31))
#' dta_paired_effects(joint)$sampling_covariance
#' @export
dta_paired_effects <- function(data, studyID = "study_id", stratum = "stratum",
                               pp = "pp", pn = "pn", np = "np", nn = "nn",
                               tests = c("test1", "test2"),
                               zero_cell = c("none", "add_half")) {
  zero_cell <- match.arg(zero_cell)
  dta_validate_paired_tests(tests)

  raw <- dta_paired_counts(data, studyID, stratum, pp, pn, np, nn)
  studies <- unique(raw$study_id)
  counts <- as.matrix(raw[c("pp", "pn", "np", "nn")])
  totals <- rowSums(counts)

  endpoint <- rep(c("sensitivity", "specificity"), 2L)
  test <- rep(tests, each = 2L)
  effect_id <- paste(test, endpoint, sep = ":")
  positive <- cbind(c(TRUE, TRUE, FALSE, FALSE), c(TRUE, FALSE, TRUE, FALSE))
  results <- lapply(seq_along(studies), function(i) {
    rows <- 2L * i + c(-1L, 0L)
    se <- dta_multinomial_logits(counts[rows[1L], ], positive, zero_cell, studies[i], "diseased")
    sp <- dta_multinomial_logits(counts[rows[2L], ], !positive, zero_cell, studies[i], "non_diseased")
    V <- matrix(0, 4L, 4L, dimnames = list(effect_id, effect_id))
    V[c(1L, 3L), c(1L, 3L)] <- se$covariance
    V[c(2L, 4L), c(2L, 4L)] <- sp$covariance
    effects <- data.frame(study_id = studies[i], effect_id = effect_id, test = test,
                          endpoint = endpoint, events = as.vector(rbind(se$events, sp$events)),
                          failures = as.vector(rbind(se$failures, sp$failures)),
                          total = rep(totals[rows], 2L),
                          corrected = rep(c(se$added, sp$added) > 0, 2L),
                          yi = as.vector(rbind(se$yi, sp$yi)), vi = unname(diag(V)))
    joint <- data.frame(study_id = studies[i], stratum = raw$stratum[rows],
                        counts[rows, , drop = FALSE], added = c(se$added, sp$added),
                        row.names = NULL)
    list(effects = effects, covariance = V, joint = joint)
  })

  list(effects = do.call(rbind, lapply(results, "[[", "effects")),
       sampling_covariance = stats::setNames(lapply(results, "[[", "covariance"), studies),
       joint_counts = do.call(rbind, lapply(results, "[[", "joint")),
       zero_cell = zero_cell)
}

dta_validate_paired_tests <- function(tests) {
  if(!is.character(tests) || length(tests) != 2L || anyNA(tests) ||
     any(!nzchar(trimws(tests))) || anyDuplicated(tests))
    stop("tests must contain two distinct, nonempty test labels.")
}

dta_paired_counts <- function(data, studyID, stratum, pp, pn, np, nn) {
  if(!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
    stop("data must be a nonempty data frame with unique column names.")
  columns <- list(studyID, stratum, pp, pn, np, nn)
  if(!all(vapply(columns, function(x) is.character(x) && length(x) == 1L &&
                 x %in% names(data), logical(1))) || anyDuplicated(unlist(columns)))
    stop("Supply six distinct column names for studyID, stratum, pp, pn, np, and nn.")
  ids <- data[[studyID]]
  if(!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
     any(!nzchar(trimws(as.character(ids)))))
    stop("Study identifiers must be nonmissing and nonempty.")
  ids <- as.character(ids)
  strata <- data[[stratum]]
  if(!is.atomic(strata) || !is.null(dim(strata)) || anyNA(strata) ||
     any(!strata %in% c("diseased", "non_diseased")))
    stop("Strata must be labeled 'diseased' and 'non_diseased'.")
  strata <- as.character(strata)
  studies <- unique(ids)
  diseased <- which(strata == "diseased")
  non_diseased <- which(strata == "non_diseased")
  d_rows <- diseased[match(studies, ids[diseased])]
  n_rows <- non_diseased[match(studies, ids[non_diseased])]
  if(anyNA(c(d_rows, n_rows)) || length(diseased) != length(studies) ||
     length(non_diseased) != length(studies))
    stop("Each study must have exactly one diseased and one non_diseased row.")

  cells <- lapply(columns[3:6], function(x) data[[x]])
  valid_count <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
      all(is.finite(x) & x >= 0 & x == floor(x))
  }
  if(!all(vapply(cells, valid_count, logical(1))))
    stop("Joint counts must be finite nonnegative integers.")
  counts <- do.call(cbind, cells)
  colnames(counts) <- c("pp", "pn", "np", "nn")
  totals <- rowSums(counts)
  if(any(!is.finite(totals) | totals <= 0))
    stop("Both strata in each study must have positive finite totals.")

  rows <- as.vector(rbind(d_rows, n_rows))
  data.frame(study_id = ids[rows], stratum = strata[rows],
             counts[rows, , drop = FALSE], row.names = NULL)
}

dta_multinomial_logits <- function(counts, success, zero_cell, study, stratum) {
  events <- colSums(counts * success)
  failures <- colSums(counts * !success)
  added <- 0
  if(any(events == 0 | failures == 0)) {
    if(zero_cell == "none")
      stop("Zero marginal count in study '", study, "' (", stratum,
           "); use zero_cell = 'add_half' for a finite logit.")
    added <- .5
  }
  used_events <- events + colSums(success) * added
  used_failures <- failures + colSums(!success) * added
  gradient <- sweep(success, 2L, used_events, "/") -
    sweep(!success, 2L, used_failures, "/")
  # The multinomial centering term vanishes: each gradient's count-weighted
  # sum is zero. The remaining Gram matrix preserves exact dependence.
  covariance <- crossprod(sqrt(counts + added) * gradient)
  list(events = events, failures = failures, added = added,
       yi = log(used_events) - log(used_failures), covariance = covariance)
}
