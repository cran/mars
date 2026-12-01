#' Repeated-effects network meta-analysis from arm-level continuous data
#'
#' Fits a treatment-design network meta-analysis to arm-level continuous data
#' while constructing multi-arm, outcome, and repeated-time sampling covariance
#' internally, then uses the shared joint network likelihood.
#'
#' @param data Data frame with one row per study, treatment arm, outcome, and
#'   optional time combination.
#' @param study_id,treatment,mean,sd,n Character strings naming study,
#'   treatment, arm mean, arm standard deviation, and arm sample-size columns.
#' @param outcome,time Optional character strings identifying outcomes and
#'   follow-up occasions. Omit either when it is not present.
#' @param reference Optional reference treatment. Defaults to the first sorted
#'   treatment.
#' @param treatment_effects Whether treatment effects are common, outcome
#'   specific, time specific, or outcome-by-time specific.
#' @param outcome_correlation,time_correlation Correlation structures used to
#'   construct covariance among means from the same arm. `"independence"` and
#'   `"exchangeable"` are available for outcomes; `"independence"`,
#'   `"exchangeable"`, and `"ar1"` are available for time.
#' @param rho_outcome,rho_time Correlations for exchangeable or AR(1)
#'   structures. Values must be between minus one and one.
#' @param heterogeneity Either `"none"` for generalized least squares or
#'   `"common"` for a common contrast-level random-effects variance estimated
#'   by ML or REML.
#' @param estimation_method Either `"REML"` or `"ML"` when common
#'   heterogeneity is estimated.
#' @param ci_level Confidence level for coefficient intervals.
#'
#' @return An object of class `nma_repeated_mars` containing the derived
#'   contrast data, internally constructed study covariance blocks, coefficient
#'   summary, fitted covariance, and heterogeneity estimate.
#' @details The function currently supports arm-level continuous mean
#' differences. Multi-arm covariance is derived exactly under independent arms.
#' Outcome and time covariance are derived from the chosen correlation
#' assumptions; these assumptions are retained in the fitted object. For time
#' correlation `"ar1"`, equally spaced ordered occasions are assumed unless
#' `time` is numeric, in which case correlation is `rho_time` raised to the
#' absolute time distance. Heterogeneity uses coherent signed treatment contrasts.
#' @examples
#' dat <- data.frame(
#'   study = rep(c("S1", "S2", "S3"), each = 2),
#'   trt = rep(c("A", "B"), 3), mean = c(10, 12, 9, 11, 11, 14),
#'   sd = 2, n = 30
#' )
#' network_meta_repeated(dat, "study", "trt", "mean", "sd", "n")
#' @param measure `MD` uses independent arm-mean covariance; `SMD` uses
#'   [network_smd_data()] and the one-stage coherent engine.
#' @param standardizer SMD denominator definition passed to [network_smd_data()].
#' @param arm_observation_id Unique arm measurement ID column for SMD covariance.
#' @param correlations,overlap Named study matrices for SMD individual correlations
#'   and participant overlap; see [network_smd_data()].
#' @param assume_independent Explicit independent-measurement assumption for SMDs.
#' @param adjust `none`, `holm`, or `bonferroni` for all reported treatment
#'   pair/stratum p-values. Confidence intervals remain pointwise.
#' @references Higgins, J. P. T., Jackson, D., Barrett, J. K., Lu, G., Ades,
#'   A. E., and White, I. R. (2012). Consistency and inconsistency in network
#'   meta-analysis: concepts and models for multi-arm studies. Research Synthesis
#'   Methods, 3, 98--110. \doi{10.1002/jrsm.1044}.
#'
#'   White, I. R., Barrett, J. K., Jackson, D., and Higgins, J. P. T. (2012).
#'   Consistency and inconsistency in network meta-analysis: model estimation
#'   using multivariate meta-regression. Research Synthesis Methods, 3, 111--125.
#'   \doi{10.1002/jrsm.1045}.
#' @export
network_meta_repeated <- function(data, study_id, treatment, mean, sd, n,
                                  outcome = NULL, time = NULL, reference = NULL,
                                  treatment_effects = c("common", "by_outcome", "by_time", "by_outcome_time"),
                                  outcome_correlation = c("independence", "exchangeable"),
                                  time_correlation = c("independence", "exchangeable", "ar1"),
                                  rho_outcome = 0, rho_time = 0,
                                  heterogeneity = c("none", "common"),
                                  estimation_method = c("REML", "ML"), ci_level = 0.95,
                                  measure = c("MD", "SMD"), standardizer = "pair_pooled",
                                  arm_observation_id = NULL, correlations = NULL, overlap = NULL,
                                  assume_independent = FALSE, adjust = c("none", "holm", "bonferroni")) {
  adjust <- match.arg(adjust)
  measure <- match.arg(measure)
  if(measure == "SMD") {
    if(rho_outcome != 0 || rho_time != 0)
      stop("For SMDs supply named correlations matrices; rho_outcome/rho_time apply to MDs.")
    smd <- network_smd_data(data, study_id, treatment, mean, sd, n, outcome, time,
      arm_observation_id=arm_observation_id, standardizer=standardizer,
      correlations=correlations, overlap=overlap, assume_independent=assume_independent)
    fit <- network_meta_coherent(smd$data,"study_id","treatment_1","treatment_2","effect","variance",
      reference=reference, sampling_covariance=smd$sampling_covariance, observation_id="observation_id",
      outcome=if(is.null(outcome)) NULL else "outcome", time=if(is.null(time)) NULL else "time",
      treatment_effects=match.arg(treatment_effects), heterogeneity=match.arg(heterogeneity),
      estimation_method=match.arg(estimation_method),ci_level=ci_level,adjust=adjust)
    fit$effect_size_metadata <- smd$metadata
    return(fit)
  }
  treatment_effects <- match.arg(treatment_effects)
  outcome_correlation <- match.arg(outcome_correlation)
  time_correlation <- match.arg(time_correlation)
  heterogeneity <- match.arg(heterogeneity)
  estimation_method <- match.arg(estimation_method)
  needed <- c(study_id, treatment, mean, sd, n, outcome, time)
  needed <- unique(needed[!is.null(needed)])
  if(!is.data.frame(data) || length(setdiff(needed, names(data))) > 0L) {
    stop("data must contain all named arm-level columns.")
  }
  if(any(!is.finite(data[[mean]])) || any(!is.finite(data[[sd]])) || any(data[[sd]] < 0) ||
     any(!is.finite(data[[n]])) || any(data[[n]] <= 0)) {
    stop("mean and sd must be finite, sd non-negative, and n positive.")
  }
  if(!is.numeric(rho_outcome) || length(rho_outcome) != 1L || abs(rho_outcome) > 1 ||
     !is.numeric(rho_time) || length(rho_time) != 1L || abs(rho_time) > 1) {
    stop("rho_outcome and rho_time must be single values in [-1, 1].")
  }
  dat <- data
  dat$.nma_outcome <- if(is.null(outcome)) "overall" else as.character(dat[[outcome]])
  dat$.nma_time <- if(is.null(time)) "overall" else as.character(dat[[time]])
  dat$.nma_time_value <- if(is.null(time)) 0 else suppressWarnings(as.numeric(dat[[time]]))
  dat$.nma_study <- as.character(dat[[study_id]])
  dat$.nma_treatment <- as.character(dat[[treatment]])
  if(anyDuplicated(dat[, c(".nma_study", ".nma_treatment", ".nma_outcome", ".nma_time")])) {
    stop("Each study-treatment-outcome-time combination must appear once.")
  }
  treatments <- sort(unique(dat$.nma_treatment))
  if(is.null(reference)) reference <- treatments[1L]
  if(!reference %in% treatments) stop("reference treatment is not present in data.")
  basic <- setdiff(treatments, reference)

  blocks <- lapply(split(dat, dat$.nma_study, drop = TRUE), function(ss) {
    n_arm <- nrow(ss)
    Sigma <- matrix(0, n_arm, n_arm)
    for(i in seq_len(n_arm)) for(j in seq_len(n_arm)) {
      if(ss$.nma_treatment[i] != ss$.nma_treatment[j]) next
      r_out <- if(ss$.nma_outcome[i] == ss$.nma_outcome[j]) 1 else if(outcome_correlation == "exchangeable") rho_outcome else 0
      if(ss$.nma_time[i] == ss$.nma_time[j]) {
        r_time <- 1
      } else if(time_correlation == "exchangeable") {
        r_time <- rho_time
      } else if(time_correlation == "ar1") {
        distance <- if(all(is.finite(ss$.nma_time_value[c(i, j)]))) abs(ss$.nma_time_value[i] - ss$.nma_time_value[j]) else abs(i - j)
        r_time <- rho_time^distance
      } else r_time <- 0
      Sigma[i, j] <- r_out * r_time * ss[[sd]][i] / sqrt(ss[[n]][i]) * ss[[sd]][j] / sqrt(ss[[n]][j])
    }
    strata <- interaction(ss$.nma_outcome, ss$.nma_time, drop = TRUE, lex.order = TRUE)
    pair_rows <- lapply(split(seq_len(n_arm), strata), function(ii) {
      if(length(ii) < 2L) return(NULL)
      ref_arm <- ii[order(ss$.nma_treatment[ii])][1L]
      cbind(ref_arm, setdiff(ii, ref_arm))
    })
    pairs <- do.call(rbind, Filter(Negate(is.null), pair_rows))
    if(is.null(pairs) || nrow(pairs) == 0L) return(NULL)
    C <- matrix(0, nrow(pairs), n_arm)
    for(k in seq_len(nrow(pairs))) {
      C[k, pairs[k, 1L]] <- -1
      C[k, pairs[k, 2L]] <- 1
    }
    out <- data.frame(
      study_id = ss$.nma_study[1L], treatment_1 = ss$.nma_treatment[pairs[, 1L]],
      treatment_2 = ss$.nma_treatment[pairs[, 2L]], outcome_id = ss$.nma_outcome[pairs[, 1L]],
      time_id = ss$.nma_time[pairs[, 1L]], effect = as.numeric(C %*% ss[[mean]]),
      stringsAsFactors = FALSE
    )
    list(data = out, S = C %*% Sigma %*% t(C))
  })
  blocks <- Filter(Negate(is.null), blocks)
  if(length(blocks) == 0L) stop("No study contains at least two treatment arms for an outcome-time stratum.")
  contrast_data <- do.call(rbind, lapply(blocks, `[[`, "data"))
  S_blocks <- lapply(blocks, `[[`, "S")
  contrast_data$variance <- unlist(lapply(S_blocks, diag), use.names = FALSE)
  contrast_data$observation_id <- paste0("obs",seq_len(nrow(contrast_data)))
  for(s in names(S_blocks)) {
    ids <- contrast_data$observation_id[contrast_data$study_id==s]
    dimnames(S_blocks[[s]]) <- list(ids,ids)
  }
  fit <- network_meta_coherent(contrast_data,"study_id","treatment_1","treatment_2","effect","variance",
    reference=reference,sampling_covariance=S_blocks,observation_id="observation_id",
    outcome=if(is.null(outcome)) NULL else "outcome_id",time=if(is.null(time)) NULL else "time_id",
    treatment_effects=treatment_effects,heterogeneity=heterogeneity,estimation_method=estimation_method,ci_level=ci_level,adjust=adjust)
  fit$contrast_data <- contrast_data
  fit$sampling_covariance <- S_blocks
  fit$coefficients <- fit$fit_coefficients
  fit$varcov <- fit$fit$vcov
  fit$tau2 <- if(heterogeneity=="none") 0 else unname(fit$fit$variances["study"])
  fit$assumptions <- list(outcome_correlation=outcome_correlation,time_correlation=time_correlation,
    rho_outcome=rho_outcome,rho_time=rho_time,arms_independent=TRUE)
  class(fit) <- c("nma_coherent","nma_repeated_mars","nma_mars")
  fit

}
