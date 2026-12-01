#' Harmonized Standardized Mean Differences
#'
#' Computes traditional standardized mean differences (SMDs) and harmonized
#' standardized mean differences (HSMDs) by replacing observed group standard
#' deviations with common coefficient-of-variation benchmarks. Pooled summaries
#' are estimated with [mars::mars()], allowing the harmonized effect sizes to be
#' analyzed with univariate, multivariate, or multilevel model structures.
#'
#' @param data A data frame containing treatment and control summary statistics.
#' @param mT,sdT,nT Unquoted column names for treatment-group mean, standard
#'   deviation, and sample size. Observed values must be finite numeric values;
#'   sample sizes must be integers greater than 1 and SDs non-negative. Missing
#'   SDs are permitted when benchmarks can be estimated or supplied.
#' @param mC,sdC,nC Unquoted column names for control-group mean, standard
#'   deviation, and sample size.
#' @param study Optional unquoted column name identifying studies. If omitted, a
#'   sequential study identifier is created.
#' @param probs Numeric vector of coefficient-of-variation quantiles to use for
#'   harmonization. Defaults to `c(0.25, 0.50, 0.75)`. Values must be distinct
#'   and strictly between zero and one. Decimal percentage labels use `p`,
#'   so 0.251 generates columns such as `d25p1`.
#' @param measure Effect-size estimate used in the fitted `mars()` models, either
#'   `"d"` for Cohen's d or `"g"` for Hedges' g. Both estimates are returned.
#' @param structure Model structure passed to [mars()]. Use `"univariate"`,
#'   `"multivariate"`/`"UN"`/`"DIAG1"`/`"DIAG2"`, or `"multilevel"`.
#' @param formula Optional model formula for univariate or multilevel models.
#'   The left-hand side is replaced internally with each SMD/HSMD effect-size
#'   column, so callers may supply either a one-sided formula (for example
#'   `~ 1 + (1 | district/study)`) or a two-sided formula.
#' @param effectID Optional column identifying dependent effect sizes for
#'   multivariate models.
#' @param sample_size Optional sample-size column passed to [mars()] for
#'   multivariate SMD workflows.
#' @param varcov_type Within-study variance-covariance type passed to [mars()].
#'   Defaults to `"univariate"`, `"outcome"`, or `"multilevel"` depending on
#'   `structure`. Supported choices are `univariate`, `multilevel`, `outcome`
#'   (or `smd_outcome`), and the SMD shared-control types `control`,
#'   `smd_control`, and `smd_shared_control`. Outcome covariance requires one
#'   common `r2do` correlation per dependent study and equal arm sample sizes
#'   across its outcomes; singleton studies need no correlation. Both covariance
#'   axes are adjusted when `measure = "g"`.
#' @param variance Optional variance column used when the selected
#'   `varcov_type` requires an explicit variance argument.
#' @param cv_by Optional unquoted column used to compute coefficient-of-variation
#'   benchmarks within subgroups, such as outcomes or domains. Group IDs cannot
#'   be missing. One or several quantiles may be requested.
#' @param cv_benchmarks Optional named list with elements `treatment` and
#'   `control`, each a positive finite numeric vector aligned with `probs`.
#'   With `cv_by`, provide matrices/data frames whose row names identify groups
#'   and whose columns follow `probs` in the supplied order.
#' @param estimation_method Estimation method passed to [mars()], either
#'   `"REML"` or `"MLE"`.
#' @param ... Additional arguments passed to [mars()] by `hsmd()`, such as
#'   `missing`, `robustID`, `multivariate_covs`, `tau2`, or optimizer controls;
#'   or to downstream print methods by `print.hsmd()`.
#'
#' @returns A list with class `"hsmd"` containing:
#' \describe{
#'   \item{summary}{Coefficient estimates, uncertainty and actual analysis counts.
#'     `tau2` and `I2` are populated only for univariate models.}
#'   \item{heterogeneity}{Separate named variance components for each model,
#'     without truncating or assigning components to regression coefficients.}
#'   \item{cv_benchmarks}{Treatment and control CV benchmarks used.}
#'   \item{inference}{A reminder of the conditional sensitivity interpretation.}
#'   \item{effect_sizes}{Data frame of study-level effect sizes and variances.}
#'   \item{data}{Original input data with added coefficient-of-variation and
#'     harmonized SD columns. Internal `nt`/`nc` columns always reflect the
#'     explicitly selected sample-size columns.}
#'   \item{models}{Named list of fitted `mars` model objects.}
#'   \item{quantiles}{Named numeric vector of the requested harmonization
#'     quantiles.}
#' }
#'
#' @details
#' HSMD is a sensitivity analysis of standardizer variability. CVs use
#' \eqn{s/|m|}; harmonized SDs use \eqn{|m|\times CV_q}. Means must be nonzero
#' and the outcome needs a meaningful ratio-scale origin. No fixed numerical
#' floor is used, so positive changes of measurement units preserve the results.
#' Negative means trigger a scale-suitability warning. A shift of origin can
#' change HSMD, even when it leaves conventional SMD unchanged.
#'
#' Conventional d uses the pooled SD and the large-sample variance
#' \eqn{1/n_T+1/n_C+d^2/[2(n_T+n_C)]}. The approximate correction is
#' \eqn{J=1-3/[4(n_T+n_C-2)-1]}, with \eqn{g=Jd} and \eqn{v_g=J^2v_d}.
#' These conventions are also applied to harmonized effects as sensitivity
#' calculations; they do not propagate uncertainty in estimated CV benchmarks.
#' They should not be interpreted as unconditional inference for an independently
#' validated new effect-size estimator.
#'
#' Each model receives only its required analysis columns. A missing original
#' SD does not exclude a computable harmonized effect, and unrelated missing
#' columns do not affect fitting. Required moderators still follow the selected
#' `missing` policy. Compare `n_effects` and `n_studies` before comparing models:
#' changes in the study set can accompany changes in the standardizer. At least
#' two usable effects are required per fit; use `hsmd_effect_sizes()` to inspect
#' effects when a model cannot be fitted. `avwW` uses the fitted covariance
#' diagonals. Full covariance and heterogeneity information remains in `models`.
#'
#' @references
#' Jung, J. and Aloe, A. M. (2025). Standardized Mean Differences: Not So
#' Standard After All. Campbell Systematic Reviews, 21, e70056.
#' \doi{10.1002/cl2.70056}.
#'
#' @examples
#' ex1 <- hsmd(
#'   data = hsmd_example_1,
#'   mT = mT, sdT = sdT, nT = nT,
#'   mC = mC, sdC = sdC, nC = nC,
#'   study = Study
#' )
#' ex1$summary
#'
#' ex2 <- hsmd(
#'   data = hsmd_example_2,
#'   mT = mT, sdT = sdT, nT = nT,
#'   mC = mC, sdC = sdC, nC = nC,
#'   study = Study
#' )
#' head(ex2$effect_sizes)
#'
#' @export
hsmd <- function(data, mT, sdT, nT, mC, sdC, nC, study = NULL,
                 probs = c(0.25, 0.50, 0.75),
                 measure = c("d", "g"),
                 structure = "univariate",
                 formula = NULL,
                 effectID = NULL,
                 sample_size = NULL,
                 varcov_type = NULL,
                 variance = NULL,
                 cv_by = NULL,
                 cv_benchmarks = NULL,
                 estimation_method = "REML",
                 ...) {
  stopifnot(is.data.frame(data))
  measure <- match.arg(measure)

  cols <- hsmd_required_columns(
    data = data,
    columns = list(
      mT = substitute(mT),
      sdT = substitute(sdT),
      nT = substitute(nT),
      mC = substitute(mC),
      sdC = substitute(sdC),
      nC = substitute(nC)
    )
  )

  study_name <- hsmd_optional_column(data, substitute(study), "study")
  if(is.null(study_name)) {
    study_name <- ".hsmd_study"
    while(study_name %in% names(data)) {
      study_name <- paste0(".", study_name)
    }
    data[[study_name]] <- seq_len(nrow(data))
  }

  cv_by_name <- hsmd_optional_column(data, substitute(cv_by), "cv_by")
  effect_name <- hsmd_optional_column(data, substitute(effectID), "effectID")
  sample_size_name <- hsmd_optional_column(data, substitute(sample_size), "sample_size")
  variance_name <- hsmd_optional_column(data, substitute(variance), "variance")

  prepared <- hsmd_effect_sizes(
    data = data,
    mT = cols$mT, sdT = cols$sdT, nT = cols$nT,
    mC = cols$mC, sdC = cols$sdC, nC = cols$nC,
    probs = probs,
    cv_by = cv_by_name,
    cv_benchmarks = cv_benchmarks
  )

  working <- prepared$data
  model_specs <- hsmd_model_specs(prepared$prob_names, measure = measure)
  model_list <- list()
  summary_rows <- list()
  heterogeneity_rows <- list()

  for(spec in model_specs) {
    fit_i <- hsmd_fit_mars(
      data = working,
      yi = spec$effect,
      vi = spec$variance,
      study = study_name,
      structure = structure,
      formula = formula,
      effectID = effect_name,
      sample_size = sample_size_name,
      varcov_type = varcov_type,
      variance = variance_name,
      estimation_method = estimation_method,
      ...
    )
    sum_i <- hsmd_model_summary(
      label = spec$label,
      fit = fit_i,
      avwW = hsmd_avewithin(unlist(lapply(fit_i$Ss, function(z) if(is.matrix(z)) diag(z) else z)))
    )
    heterogeneity_rows[[spec$label]] <- hsmd_heterogeneity(spec$label, fit_i)
    model_list[[spec$label]] <- sum_i$model
    sum_i$model <- NULL
    summary_rows[[length(summary_rows) + 1L]] <- sum_i
  }

  summary_df <- do.call(rbind, lapply(summary_rows, as.data.frame, stringsAsFactors = FALSE))
  rownames(summary_df) <- NULL
  numeric_cols <- setdiff(names(summary_df), c("method", "component"))
  summary_df[numeric_cols] <- lapply(summary_df[numeric_cols], as.numeric)

  out <- list(
    summary = summary_df,
    heterogeneity = do.call(rbind, heterogeneity_rows),
    cv_benchmarks = prepared$cv_benchmarks,
    inference = "Sensitivity analysis conditional on the selected CV benchmarks; benchmark uncertainty is not propagated.",
    effect_sizes = prepared$effect_sizes,
    data = working,
    models = model_list,
    quantiles = stats::setNames(prepared$probs, prepared$prob_names),
    measure = measure,
    structure = structure
  )
  class(out) <- "hsmd"
  out
}

#' Compute HSMD effect-size columns
#'
#' @inheritParams hsmd
#' @returns A list with prepared `data`, `effect_sizes`, `probs`, `prob_names`,
#'   and coefficient-of-variation benchmarks.
#' @examples
#' hsmd_cols <- hsmd_effect_sizes(
#'   hsmd_example_1,
#'   mT = mT,
#'   sdT = sdT,
#'   nT = nT,
#'   mC = mC,
#'   sdC = sdC,
#'   nC = nC
#' )
#' names(hsmd_cols$effect_sizes)
#'
#' @export
hsmd_effect_sizes <- function(data, mT, sdT, nT, mC, sdC, nC,
                              probs = c(0.25, 0.50, 0.75),
                              cv_by = NULL,
                              cv_benchmarks = NULL) {
  stopifnot(is.data.frame(data))

  cols <- list(
    mT = hsmd_effect_column(data, substitute(mT), mT, "mT"),
    sdT = hsmd_effect_column(data, substitute(sdT), sdT, "sdT"),
    nT = hsmd_effect_column(data, substitute(nT), nT, "nT"),
    mC = hsmd_effect_column(data, substitute(mC), mC, "mC"),
    sdC = hsmd_effect_column(data, substitute(sdC), sdC, "sdC"),
    nC = hsmd_effect_column(data, substitute(nC), nC, "nC")
  )
  cv_by <- hsmd_effect_column(data, substitute(cv_by), cv_by, "cv_by", required = FALSE)

  if(!is.null(cv_by) && anyNA(data[[cv_by]])) stop("`cv_by` group IDs must not be missing.")
  probs <- hsmd_validate_probs(probs)
  prob_names <- hsmd_prob_labels(probs)
  working <- data

  values <- lapply(names(cols), function(nm) {
    x <- working[[cols[[nm]]]]
    if(!is.numeric(x) || is.factor(x) || any(!is.finite(x) & !is.na(x)))
      stop("`", nm, "` must be numeric with finite observed values (NA is allowed).")
    if(nm %in% c("nT", "nC") && any(x <= 1 | x != floor(x), na.rm = TRUE))
      stop("Sample sizes must be integers greater than 1.")
    if(nm %in% c("sdT", "sdC") && any(x < 0, na.rm = TRUE))
      stop("Standard deviations must be non-negative.")
    x
  })
  names(values) <- names(cols)
  mT_vals <- values$mT; sdT_vals <- values$sdT; nT_vals <- values$nT
  mC_vals <- values$mC; sdC_vals <- values$sdC; nC_vals <- values$nC
  if(any(c(mT_vals, mC_vals) == 0, na.rm = TRUE))
    stop("HSMD requires nonzero group means on a meaningful ratio scale; zero-mean CVs are undefined.")
  if(any(c(mT_vals, mC_vals) < 0, na.rm = TRUE))
    warning("Negative means: verify a meaningful ratio-scale origin before interpreting CV-based sensitivity results.")

  working$cv_treatment <- hsmd_coefv(mean = mT_vals, sd = sdT_vals)
  working$cv_control <- hsmd_coefv(mean = mC_vals, sd = sdC_vals)
  working$nt <- nT_vals
  working$nc <- nC_vals

  benchmarks <- hsmd_cv_benchmarks(
    data = working,
    probs = probs,
    cv_by = cv_by,
    cv_benchmarks = cv_benchmarks
  )

  smd_df <- hsmd_smd(
    mT = mT_vals, vT = sdT_vals^2, nT = nT_vals,
    mC = mC_vals, vC = sdC_vals^2, nC = nC_vals
  )
  names(smd_df) <- c("d", "vd", "g", "vg")
  working[names(smd_df)] <- smd_df
  effect_tables <- list(SMD = smd_df)

  for(i in seq_along(probs)) {
    suffix <- prob_names[[i]]
    cv_t <- hsmd_benchmark_values(benchmarks$treatment, i, working, cv_by)
    cv_c <- hsmd_benchmark_values(benchmarks$control, i, working, cv_by)

    working[[paste0("sd_treatment_", suffix)]] <- hsmd_newsd(mT_vals, cv_t)
    working[[paste0("sd_control_", suffix)]] <- hsmd_newsd(mC_vals, cv_c)

    es_i <- hsmd_smd(
      mT = mT_vals,
      vT = working[[paste0("sd_treatment_", suffix)]]^2,
      nT = nT_vals,
      mC = mC_vals,
      vC = working[[paste0("sd_control_", suffix)]]^2,
      nC = nC_vals
    )
    names(es_i) <- paste0(c("d", "vd", "g", "vg"), suffix)
    working[names(es_i)] <- es_i
    effect_tables[[paste0("HSMD_", suffix)]] <- es_i
  }

  list(
    data = working,
    effect_sizes = do.call(cbind, unname(effect_tables)),
    probs = probs,
    prob_names = prob_names,
    cv_benchmarks = benchmarks
  )
}

hsmd_smd <- function(mT, vT, nT, mC, vC, nC) {
  d <- (mT - mC) / sqrt((vT * (nT - 1) + vC * (nC - 1)) / (nT + nC - 2))
  if(any(!is.finite(d) & !is.na(mT) & !is.na(mC) & !is.na(vT) & !is.na(vC) & !is.na(nT) & !is.na(nC)))
    stop("Effect-size standardizers must be positive and yield finite effects.")
  vd <- ((nT + nC) / (nT * nC)) + ((d^2) / (2 * (nT + nC)))
  J <- 1 - (3 / (4 * (nT + nC - 2) - 1))
  g <- J * d
  vg <- J^2 * vd
  known <- !is.na(d)
  if(any(!is.finite(vd[known]) | !is.finite(vg[known]) | vd[known] <= 0 | vg[known] <= 0))
    stop("Calculated sampling variances must be finite and positive.")

  data.frame(d = d, vd = vd, g = g, vg = vg)
}

hsmd_coefv <- function(mean, sd) {
  value <- sd / abs(mean)
  if(any(!is.finite(value) & !is.na(sd) & !is.na(mean)))
    stop("CV calculation overflowed or has an undefined denominator.")
  value
}

hsmd_newsd <- function(means, cv_common) {
  abs(means) * cv_common
}

hsmd_prob_labels <- function(probs) {
  labels <- vapply(probs * 100, function(x) format(x, digits = 15, scientific = FALSE, trim = TRUE), character(1))
  labels <- gsub(".", "p", labels, fixed = TRUE)
  if(anyDuplicated(labels)) stop("Requested probabilities cannot be represented by distinct labels.")
  labels
}

hsmd_avewithin <- function(s2) {
  s2 <- s2[is.finite(s2) & s2 > 0]
  if(length(s2) < 2L) {
    return(NA_real_)
  }
  w <- 1 / s2
  k <- length(s2)
  (sum(w * (k - 1))) / (sum(w)^2 - sum(w^2))
}

hsmd_required_columns <- function(data, columns) {
  out <- lapply(names(columns), function(nm) {
    col <- hsmd_column_name(columns[[nm]])
    if(!col %in% names(data)) {
      stop("Missing required columns in `data`: ", nm)
    }
    col
  })
  stats::setNames(out, names(columns))
}

hsmd_optional_column <- function(data, expr, arg_name) {
  if(identical(expr, quote(NULL)) || missing(expr)) {
    return(NULL)
  }
  col <- hsmd_column_name(expr)
  if(!col %in% names(data)) {
    stop("`", arg_name, "` must be a column in `data` when supplied.")
  }
  col
}

hsmd_column_name <- function(expr) {
  if(is.character(expr)) {
    return(expr[[1]])
  }
  deparse(expr)
}

hsmd_effect_column <- function(data, expr, value, arg_name, required = TRUE) {
  if(identical(expr, quote(NULL))) {
    if(required) {
      stop("`", arg_name, "` must be supplied.")
    }
    return(NULL)
  }
  if(is.symbol(expr)) {
    name <- deparse(expr)
    if(name %in% names(data)) {
      return(name)
    }
  }
  if(is.null(value) && !required) {
    return(NULL)
  }
  if(is.character(value) && length(value) == 1 && value %in% names(data)) {
    return(value)
  }
  stop("`", arg_name, "` must identify a single column in `data`.")
}

hsmd_validate_probs <- function(probs) {
  if(!is.numeric(probs) || anyDuplicated(probs)) stop("`probs` must be numeric and distinct.")
  if(length(probs) == 0 || any(!is.finite(probs)) || any(probs <= 0) || any(probs >= 1)) {
    stop("`probs` must contain finite probabilities strictly between 0 and 1.")
  }
  probs
}

hsmd_cv_benchmarks <- function(data, probs, cv_by = NULL, cv_benchmarks = NULL) {
  if(!is.null(cv_benchmarks)) {
    if(!is.list(cv_benchmarks) ||
       is.null(cv_benchmarks$treatment) ||
       is.null(cv_benchmarks$control)) {
      stop("`cv_benchmarks` must be a list with `treatment` and `control` elements.")
    }
    treatment <- hsmd_validate_benchmark(cv_benchmarks$treatment, probs, cv_by, data)
    control <- hsmd_validate_benchmark(cv_benchmarks$control, probs, cv_by, data)
    return(list(treatment = treatment, control = control))
  }

  if(is.null(cv_by)) {
    return(list(
      treatment = hsmd_cv_quantile(data$cv_treatment, probs),
      control = hsmd_cv_quantile(data$cv_control, probs)
    ))
  }

  groups <- unique(as.character(data[[cv_by]]))
  groups <- groups[!is.na(groups)]
  list(
    treatment = hsmd_group_quantiles(data$cv_treatment, data[[cv_by]], groups, probs),
    control = hsmd_group_quantiles(data$cv_control, data[[cv_by]], groups, probs)
  )
}

hsmd_validate_benchmark <- function(x, probs, cv_by, data) {
  if(is.null(cv_by)) {
    if(!is.numeric(x)) stop("CV benchmarks must be numeric.")
    if(length(x) != length(probs) || any(!is.finite(x)) || any(x <= 0)) {
      stop("Ungrouped CV benchmarks must be positive numeric vectors aligned with `probs`.")
    }
    return(x)
  }

  if(!is.matrix(x) && !is.data.frame(x)) {
    stop("Grouped CV benchmarks must be a matrix or data frame with one row per `cv_by` group.")
  }
  x <- as.data.frame(x)
  groups <- unique(as.character(data[[cv_by]]))
  groups <- groups[!is.na(groups)]
  if(is.null(rownames(x)) || any(!groups %in% rownames(x))) {
    stop("Grouped CV benchmarks must have row names matching all `cv_by` groups.")
  }
  if(ncol(x) != length(probs)) {
    stop("Grouped CV benchmarks must have one column per requested probability.")
  }
  if(!all(vapply(x, is.numeric, logical(1)))) stop("CV benchmarks must be numeric.")
  x <- as.matrix(x[groups, , drop = FALSE])
  storage.mode(x) <- "numeric"
  if(any(!is.finite(x)) || any(x <= 0)) {
    stop("CV benchmarks must be positive finite values.")
  }
  x
}

hsmd_cv_quantile <- function(values, probs) {
  values <- values[!is.na(values)]
  if(!length(values) || any(!is.finite(values))) stop("Each benchmark group needs finite observed CVs, or supplied benchmarks.")
  out <- stats::quantile(values, probs, names = FALSE)
  if(any(!is.finite(out) | out <= 0)) stop("Estimated CV benchmarks must be finite and strictly positive.")
  out
}

hsmd_group_quantiles <- function(values, groups, group_levels, probs) {
  if(anyNA(groups)) stop("`cv_by` group IDs must not be missing.")
  out <- lapply(group_levels, function(g) hsmd_cv_quantile(values[as.character(groups) == g], probs))
  matrix(unlist(out), nrow = length(group_levels), ncol = length(probs), byrow = TRUE,
         dimnames = list(group_levels, NULL))
}

hsmd_benchmark_values <- function(benchmarks, index, data, cv_by) {
  if(is.null(cv_by)) {
    return(rep(benchmarks[[index]], nrow(data)))
  }
  groups <- as.character(data[[cv_by]])
  as.numeric(benchmarks[groups, index])
}

hsmd_model_specs <- function(prob_names, measure) {
  base <- list(list(
    label = "SMD",
    effect = measure,
    variance = paste0("v", measure)
  ))
  hsmd <- lapply(prob_names, function(suffix) {
    list(
      label = paste0("HSMD_", suffix),
      effect = paste0(measure, suffix),
      variance = paste0("v", measure, suffix)
    )
  })
  c(base, hsmd)
}

hsmd_fit_mars <- function(data, yi, vi, study, structure, formula = NULL,
                          effectID = NULL, sample_size = NULL,
                          varcov_type = NULL, variance = NULL,
                          estimation_method = "REML", ...) {
  requested_structure <- as.character(structure[[1]])
  structure <- hsmd_normalize_structure(requested_structure)
  mars_structure <- if(structure == "multivariate") {
    if(identical(requested_structure, "multivariate")) "UN" else requested_structure
  } else {
    structure
  }
  fit_data <- data
  if(is.null(varcov_type)) {
    varcov_type <- switch(structure,
                          univariate = "univariate",
                          multilevel = "multilevel",
                          multivariate = "outcome")
  }
  if(is.null(variance) || identical(varcov_type, "univariate") || identical(varcov_type, "multilevel")) {
    variance <- vi
  }

  extras <- list(...)
  supported <- c("univariate", "multilevel", "outcome", "smd_outcome", "control", "smd_control", "smd_shared_control")
  if(!varcov_type %in% supported) stop("HSMD requires an SMD-compatible sampling covariance type.")
  covariance_columns <- if(varcov_type %in% c("outcome", "smd_outcome")) c("nt", "nc", "r2do") else
    if(varcov_type %in% c("control", "smd_control", "smd_shared_control"))
      c("nt", "nc", intersect(names(data), c("control_id", "control", "comparator", "arm_c", "group_c", "ctrl", "control_group", "comparator_id"))) else character()
  # Singleton outcome blocks do not require an outcome correlation.
  if(!"r2do" %in% names(data)) covariance_columns <- setdiff(covariance_columns, "r2do")
  formula_vars <- function(x) {
    if(inherits(x, "formula")) return(all.vars(if(length(x) == 3L) x[[3]] else x[[2]]))
    if(is.list(x)) return(unique(unlist(lapply(x, formula_vars))))
    character()
  }
  needed <- unique(c(yi, variance, study, effectID, sample_size, covariance_columns,
                     formula_vars(formula), formula_vars(extras$multivariate_covs),
                     formula_vars(extras$scale_formula), extras$robustID))
  absent <- setdiff(needed, names(data))
  if(length(absent)) stop("Missing model columns: ", paste(absent, collapse = ", "))
  fit_data <- data[, needed, drop = FALSE]
  vv <- fit_data[[variance]]
  if(!is.numeric(vv) || any((!is.finite(vv) | vv <= 0) & !is.na(vv)))
    stop("Model sampling variances must be numeric, finite and positive when observed.")
  # Covariance helpers use this private scale to transform both axes from d to g.
  fit_data$.mars_smd_correction <- if(startsWith(yi, "g")) 1 - 3/(4*(data$nt + data$nc - 2)-1) else 1
  usable <- is.finite(fit_data[[yi]]) & is.finite(fit_data[[variance]]) & fit_data[[variance]] > 0 & !is.na(fit_data[[study]])
  fit_data <- fit_data[usable, , drop = FALSE]
  if(varcov_type %in% c("outcome", "smd_outcome") && "r2do" %in% names(fit_data)) {
    singleton <- stats::ave(seq_len(nrow(fit_data)), fit_data[[study]], FUN = length) == 1L
    fit_data$r2do[singleton & is.na(fit_data$r2do)] <- 0
    if(anyNA(fit_data$r2do)) stop("Dependent outcome blocks require observed r2do correlations.")
  }
  if(nrow(fit_data) < 2L) stop("Insufficient usable observations for model ", yi, ". Use hsmd_effect_sizes() to inspect available effects.")

  if(structure %in% c("univariate", "multilevel")) {
    if(structure == "multilevel" && is.null(formula)) {
      stop("`formula` must be supplied when `structure = \"multilevel\"`.")
    }
    fit_formula <- hsmd_response_formula(formula, yi)
    return(mars(
      data = fit_data,
      formula = fit_formula,
      studyID = study,
      variance = variance,
      varcov_type = varcov_type,
      structure = mars_structure,
      estimation_method = estimation_method,
      ...
    ))
  }

  if(is.null(effectID)) {
    stop("`effectID` must be supplied for multivariate HSMD models.")
  }
  mars(
    data = fit_data,
    studyID = study,
    effectID = effectID,
    sample_size = sample_size,
    effectsize_type = "smd",
    effectsize_name = yi,
    variance = variance,
    varcov_type = varcov_type,
    structure = mars_structure,
    estimation_method = estimation_method,
    ...
  )
}

hsmd_normalize_structure <- function(structure) {
  structure <- as.character(structure[[1]])
  if(structure %in% c("univariate", "multilevel")) {
    return(structure)
  }
  if(!structure %in% c("multivariate", "UN", "DIAG1", "DIAG2")) stop("Unsupported HSMD structure: ", structure)
  "multivariate"
}

hsmd_response_formula <- function(formula, response) {
  if(is.null(formula)) {
    return(stats::as.formula(paste(response, "~ 1")))
  }
  if(!inherits(formula, "formula")) {
    stop("`formula` must be a formula.")
  }
  rhs <- if(length(formula) == 2L) {
    deparse(formula[[2]])
  } else {
    deparse(formula[[3]])
  }
  rhs <- paste(rhs, collapse = " ")
  stats::as.formula(paste(response, "~", rhs), env = environment(formula))
}

hsmd_model_summary <- function(label, fit, avwW) {
  fit_sum <- summary(fit)
  beta_rows <- fit_sum$beta
  n_beta <- nrow(beta_rows)
  simple <- identical(fit$structure, "univariate")
  tau2_val <- if(simple) rep(as.numeric(fit$est_values$Tau)[1], n_beta) else rep(NA_real_, n_beta)
  i2_val <- if(simple && length(fit$I2_between) == 1L) rep(fit$I2_between, n_beta) else rep(NA_real_, n_beta)

  component <- if("attribute" %in% names(beta_rows)) {
    as.character(beta_rows$attribute)
  } else {
    rownames(beta_rows)
  }

  c(as.list(data.frame(
    method = rep(label, n_beta),
    component = component,
    est = unname(beta_rows$estimate),
    se = unname(beta_rows$SE),
    ci.lb = unname(beta_rows$lower),
    ci.ub = unname(beta_rows$upper),
    tau2 = tau2_val,
    avwW = rep(avwW, n_beta),
    I2 = i2_val,
    n_effects = rep(length(fit$residuals), n_beta),
    n_studies = rep(length(fit$Ss), n_beta),
    stringsAsFactors = FALSE
  )), list(model = fit))
}

hsmd_heterogeneity <- function(label, fit) {
  tau <- fit$est_values$Tau
  values <- if(is.matrix(tau)) diag(tau) else as.numeric(tau)
  component <- if(identical(fit$structure, "multilevel")) fit$random_names else
    if(is.matrix(tau)) rownames(tau) else names(tau)
  if(is.null(component) && !identical(fit$structure, "multilevel") &&
     length(fit$effect_id) == 1L && fit$effect_id %in% names(fit$data)) {
    ids <- levels(factor(fit$data[[fit$effect_id]]))
    if(length(ids) == length(values)) component <- ids
  }
  if(is.null(component) || length(component) != length(values)) {
    component <- if(length(values) == 1L) "between-study" else paste0("component_", seq_along(values))
  }
  data.frame(method = label, component = component, tau2 = values, row.names = NULL)
}

#' @rdname hsmd
#' @param x An object of class `"hsmd"`.
#' @param digits Number of digits used when printing numeric results.
#' @param ... Additional arguments passed to downstream print methods.
#' @export
print.hsmd <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  out <- x$summary
  numeric_cols <- vapply(out, is.numeric, logical(1))
  out[numeric_cols] <- lapply(out[numeric_cols], round, digits = digits)
  print(out, row.names = FALSE)
  if(!identical(x$structure, "univariate")) print(x$heterogeneity, row.names = FALSE)
  cat(x$inference, "\n")
  invisible(x)
}

#' Summarize fitted SMD and HSMD models
#' @param object A fitted `hsmd` object.
#' @param ... Arguments passed to each underlying [summary.mars()] method.
#' @details Inference remains conditional on the CV benchmarks. Options are
#' checked separately for each fitted model; no resampling or refitting occurs.
#' @return A named list of model summaries with a benchmark-uncertainty note.
#' @export
summary.hsmd <- function(object, ...) {
  out <- lapply(object$models, function(model) summary(model, ...))
  attr(out,"inference_note") <- object$inference
  out
}
