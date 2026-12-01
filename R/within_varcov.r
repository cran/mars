
within_varcov <- function(data, N, effect_name, study, type,
                          variance = NULL, ...) {
  N_col <- NULL
  fisher_z_cor <- type %in% c(
    "fisher_z", "z_cor", "fisher_z_cor",
    "fisher_z_simple", "z_simple",
    "fisher_z_weighted", "z_weighted",
    "fisher_z_average", "z_average"
  )
  type <- metric_normalize_varcov_type(type)

  # Allow N to be passed either as a numeric vector or as a column name.
  if(is.character(N) && length(N) == 1 && N %in% names(data)) {
    N_col <- N
    N <- data[[N]]
  }

  non_correlation_types <- c(
    "outcome", "time", "control", "smd_control", "smd_shared_control",
    "mean_diff", "raw_mean_diff", "md",
    "log_response_ratio", "response_ratio", "rom", "lnrr_continuous",
    "standardized_mean_change", "smc", "pre_post_smd", "repeated_measures_smd",
    "log_rr", "rr", "relative_risk", "risk_ratio",
    "log_or", "or", "log_odds_ratio",
    "log_rate_ratio", "rate_ratio", "incidence_rate_ratio",
    "rate_difference", "incidence_rate_difference",
    "log_hr", "hr", "hazard_ratio",
    "proportion", "prop",
    "logit_proportion", "logit_prop",
    "arcsine_proportion", "arcsine_prop",
    "freeman_tukey_proportion", "freeman_tukey_prop", "pft",
    "proportion_diff", "prop_diff", "risk_difference",
    "partial_cor", "partial_correlation", "partial_r",
    "partial_fisher_z", "partial_z",
    "reliability", "cronbach_alpha", "alpha", "log_reliability",
    "multilevel", "univariate"
  )

  if(!type %in% non_correlation_types) {
    data_list <- split(data, f = data[[study]])
    identified_pairs <- all(c("Variable1","Variable2") %in% names(data))
    if(identified_pairs) {
      corr_vars <- unique(c(as.character(data$Variable1),as.character(data$Variable2)))
      all_pairs <- utils::combn(corr_vars,2)
      pair_key <- function(a,b) paste(pmin(a,b),pmax(a,b),sep="\r")
      pair_positions <- lapply(data_list,function(ss) match(
        pair_key(ss$Variable1,ss$Variable2),pair_key(all_pairs[1,],all_pairs[2,])))
    }
    N_split <- if(length(N) == nrow(data)) split(as.numeric(N), f = data[[study]]) else NULL
    cor_matrix <- lapply(seq_along(data_list), function(xx) {
      cor_vals <- as.numeric(data_list[[xx]][[effect_name]])
      if(fisher_z_cor) {
        cor_vals <- tanh(cor_vals)
      }
      if(identified_pairs) {
        full <- rep(NA_real_,ncol(all_pairs))
        if(anyDuplicated(pair_positions[[xx]])) stop("Duplicate variable pair within study.")
        full[pair_positions[[xx]]] <- cor_vals
        lower_vector_to_symmetric(full)
      } else lower_vector_to_symmetric(cor_vals)
    })
    for(xx in seq_along(cor_matrix)) {
      diag(cor_matrix[[xx]]) <- 1
    }

    # Correlation-matrix covariance formulas operate at the study level, so
    # long-form replicated sample sizes must be collapsed to one value per block.
    if(length(N) == nrow(data)) {
      N <- vapply(seq_along(data_list), function(ii) {
        ss <- data_list[[ii]]
        if(!is.null(N_col) && N_col %in% names(ss)) {
          n_i <- unique(ss[[N_col]])
        } else {
          n_i <- unique(N_split[[ii]])
        }
        n_i <- n_i[is.finite(n_i)]
        if(length(n_i) == 0) {
          NA_real_
        } else {
          if(length(n_i)!=1L) stop("Correlation covariance requires one sample size per study.")
          n_i[[1]]
        }
      }, numeric(1))
    } else if(length(N) != length(data_list)) {
      stop("Supply one sample size per study, or a sample-size column.")
    }
  }

  S <- switch(type,
        simple = olkin_simple(cor_matrix, N),
        weighted = olkin_weighted(cor_matrix, N),
        average = olkin_average(cor_matrix, N),
        outcome = smd_outcome(data, effect_name, study, variance = variance),
        time = smd_time(data),
        control = smd_control(data, effect_name = effect_name, study = study, variance = variance),
        smd_control = smd_control(data, effect_name = effect_name, study = study, variance = variance),
        smd_shared_control = smd_control(data, effect_name = effect_name, study = study, variance = variance),
        mean_diff = mean_diff_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        raw_mean_diff = mean_diff_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        md = mean_diff_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        log_response_ratio = response_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        response_ratio = response_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        rom = response_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        lnrr_continuous = response_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        standardized_mean_change = standardized_mean_change_varcov(data, effect_name = effect_name, study = study, variance = variance),
        smc = standardized_mean_change_varcov(data, effect_name = effect_name, study = study, variance = variance),
        pre_post_smd = standardized_mean_change_varcov(data, effect_name = effect_name, study = study, variance = variance),
        repeated_measures_smd = standardized_mean_change_varcov(data, effect_name = effect_name, study = study, variance = variance),
        log_rr = rr_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        rr = rr_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        relative_risk = rr_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        risk_ratio = rr_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        log_or = or_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        or = or_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        log_odds_ratio = or_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        log_rate_ratio = rate_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        rate_ratio = rate_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        incidence_rate_ratio = rate_ratio_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        rate_difference = rate_difference_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        incidence_rate_difference = rate_difference_shared_control(data, effect_name = effect_name, study = study, variance = variance),
        log_hr = diagonal_metric_varcov(data, study = study, metric = "log_hr", effect_name = effect_name, variance = variance),
        hr = diagonal_metric_varcov(data, study = study, metric = "log_hr", effect_name = effect_name, variance = variance),
        hazard_ratio = diagonal_metric_varcov(data, study = study, metric = "log_hr", effect_name = effect_name, variance = variance),
        proportion = proportion_varcov(data, study = study, variance = variance, metric = "proportion"),
        prop = proportion_varcov(data, study = study, variance = variance, metric = "proportion"),
        logit_proportion = proportion_varcov(data, study = study, variance = variance, metric = "logit_proportion"),
        logit_prop = proportion_varcov(data, study = study, variance = variance, metric = "logit_proportion"),
        arcsine_proportion = proportion_varcov(data, study = study, variance = variance, metric = "arcsine_proportion"),
        arcsine_prop = proportion_varcov(data, study = study, variance = variance, metric = "arcsine_proportion"),
        freeman_tukey_proportion = proportion_varcov(data, study = study, variance = variance, metric = "freeman_tukey_proportion"),
        freeman_tukey_prop = proportion_varcov(data, study = study, variance = variance, metric = "freeman_tukey_proportion"),
        pft = proportion_varcov(data, study = study, variance = variance, metric = "freeman_tukey_proportion"),
        proportion_diff = proportion_diff_varcov(data, effect_name = effect_name, study = study, variance = variance),
        prop_diff = proportion_diff_varcov(data, effect_name = effect_name, study = study, variance = variance),
        risk_difference = proportion_diff_varcov(data, effect_name = effect_name, study = study, variance = variance),
        partial_cor = diagonal_metric_varcov(data, study = study, metric = "partial_cor", effect_name = effect_name, variance = variance),
        partial_correlation = diagonal_metric_varcov(data, study = study, metric = "partial_cor", effect_name = effect_name, variance = variance),
        partial_r = diagonal_metric_varcov(data, study = study, metric = "partial_cor", effect_name = effect_name, variance = variance),
        partial_fisher_z = diagonal_metric_varcov(data, study = study, metric = "partial_fisher_z", effect_name = effect_name, variance = variance),
        partial_z = diagonal_metric_varcov(data, study = study, metric = "partial_fisher_z", effect_name = effect_name, variance = variance),
        reliability = diagonal_metric_varcov(data, study = study, metric = "reliability", effect_name = effect_name, variance = variance),
        cronbach_alpha = diagonal_metric_varcov(data, study = study, metric = "reliability", effect_name = effect_name, variance = variance),
        alpha = diagonal_metric_varcov(data, study = study, metric = "reliability", effect_name = effect_name, variance = variance),
        log_reliability = diagonal_metric_varcov(data, study = study, metric = "log_reliability", effect_name = effect_name, variance = variance),
        multilevel = multilevel_var(data,
                                    variance,
                                    study),
        univariate = univariate_var(data,
                                    variance,
                                    study)
        )

  if(!type %in% non_correlation_types && identified_pairs) {
    S <- lapply(seq_along(S),function(ii)
      S[[ii]][pair_positions[[ii]],pair_positions[[ii]],drop=FALSE])
  }
  if(fisher_z_cor && !is.null(S)) {
    data_list <- split(data, f = data[[study]])
    S <- lapply(seq_along(S), function(ii) {
      r_vals <- tanh(as.numeric(data_list[[ii]][[effect_name]]))
      jac <- diag(1 / pmax(1 - r_vals^2, 1e-10), nrow = length(r_vals))
      metric_force_psd(jac %*% S[[ii]] %*% jac)
    })
  }

  S
}

metric_normalize_varcov_type <- function(type) {
  aliases <- c(
    cor_simple = "simple",
    cor_weighted = "weighted",
    cor_average = "average",
    smd_outcome = "outcome",
    fisher_z = "simple",
    z_cor = "simple",
    fisher_z_cor = "simple",
    fisher_z_simple = "simple",
    z_simple = "simple",
    fisher_z_weighted = "weighted",
    z_weighted = "weighted",
    fisher_z_average = "average",
    z_average = "average"
  )
  if(type %in% names(aliases)) {
    unname(aliases[[type]])
  } else {
    type
  }
}

univariate_var <- function(data, variance, study) {
  S_list <- split(data[c(variance, study)], f = data[study])
  lapply(seq_along(S_list), function(xx)
    S_list[[xx]][[variance]])
}

multilevel_var <- function(data, variance,
                           study) {
  S_list <- split(data[c(variance, study)], f = data[study])

  lapply(seq_along(S_list), function(xx) {
    vals <- S_list[[xx]][[variance]]
    if(length(vals) == 1) {
      matrix(vals, nrow = 1, ncol = 1)
    } else {
      diag(vals)
    }
  })
}

olkin_simple <- function(data, N) {
  olkin_siotani(data, N, type = 'simple')
}

olkin_weighted <- function(data, N) {
  olkin_siotani(data, N, type = 'weighted')
}

olkin_average <- function(data, N) {
  olkin_siotani(data, N, type = 'average')
}

smd_time <- function(data) {
  stop("smd_time is unimplemented; use network_smd_data() with time and correlations.")
}

smd_outcome <- function(data, effect_name, study, variance = NULL) {
  WithinVarCov(data, effect_name, study, variance = variance)
}

smd_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "smd",
    effect_name = effect_name,
    variance = variance
  )
}

mean_diff_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "mean_diff",
    effect_name = effect_name,
    variance = variance
  )
}

response_ratio_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "log_response_ratio",
    effect_name = effect_name,
    variance = variance
  )
}

rr_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "log_rr",
    effect_name = effect_name,
    variance = variance
  )
}

or_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "log_or",
    effect_name = effect_name,
    variance = variance
  )
}

rate_ratio_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "log_rate_ratio",
    effect_name = effect_name,
    variance = variance
  )
}

rate_difference_shared_control <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "rate_difference",
    effect_name = effect_name,
    variance = variance
  )
}

proportion_varcov <- function(data, study, variance = NULL, metric = "proportion") {
  split_dat <- split(data, f = data[[study]])
  lapply(split_dat, function(ss) {
    vv <- metric_variance_vector(
      ss = ss,
      metric = metric,
      effect_name = NULL,
      variance = variance
    )
    metric_force_psd(diag(vv, nrow = length(vv)))
  })
}

proportion_diff_varcov <- function(data, effect_name, study, variance = NULL) {
  shared_control_varcov(
    data = data,
    study = study,
    metric = "proportion_diff",
    effect_name = effect_name,
    variance = variance
  )
}

standardized_mean_change_varcov <- function(data, effect_name, study, variance = NULL) {
  split_dat <- split(data, f = data[[study]])
  lapply(split_dat, function(ss) {
    vv <- metric_variance_vector(
      ss = ss,
      metric = "standardized_mean_change",
      effect_name = effect_name,
      variance = variance
    )
    mat <- diag(vv, nrow = length(vv))
    if(length(vv) > 1L) {
      sample_id <- metric_pick_group_id(ss)
      rho <- metric_pick_effect_correlation(ss)
      for(i in seq_len(length(vv) - 1L)) {
        for(j in (i + 1L):length(vv)) {
          if(sample_id[[i]] == sample_id[[j]] && is.finite(rho)) {
            mat[i, j] <- rho * sqrt(vv[[i]] * vv[[j]])
            mat[j, i] <- mat[i, j]
          }
        }
      }
    }
    metric_force_psd(mat)
  })
}

diagonal_metric_varcov <- function(data, study, metric, effect_name = NULL, variance = NULL) {
  split_dat <- split(data, f = data[[study]])
  lapply(split_dat, function(ss) {
    vv <- metric_variance_vector(
      ss = ss,
      metric = metric,
      effect_name = effect_name,
      variance = variance
    )
    metric_force_psd(diag(vv, nrow = length(vv)))
  })
}

shared_control_varcov <- function(data, study, metric, effect_name = NULL, variance = NULL) {
  split_dat <- split(data, f = data[[study]])
  lapply(split_dat, function(ss) {
    n <- nrow(ss)
    vv <- metric_variance_vector(
      ss = ss,
      metric = metric,
      effect_name = effect_name,
      variance = variance
    )

    if(n == 1) {
      return(matrix(vv, nrow = 1, ncol = 1))
    }

    mat <- diag(vv, nrow = n)
    control_id <- metric_shared_control_id(ss)

    for(i in seq_len(n - 1)) {
      for(j in (i + 1):n) {
        if(control_id[[i]] != control_id[[j]]) {
          next
        }
        cij <- metric_pair_covariance(
          ss = ss,
          i = i,
          j = j,
          metric = metric,
          effect_name = effect_name
        )
        if(is.finite(cij)) {
          mat[i, j] <- cij
          mat[j, i] <- cij
        }
      }
    }

    metric_force_psd(mat)
  })
}

metric_shared_control_id <- function(ss) {
  id_col <- metric_pick_col(ss, c(
    "control_id", "control", "comparator", "arm_c",
    "group_c", "ctrl", "control_group", "comparator_id"
  ))
  if(!is.null(id_col)) {
    return(as.character(ss[[id_col]]))
  }
  rep("shared_control", nrow(ss))
}

metric_variance_vector <- function(ss, metric, effect_name = NULL, variance = NULL) {
  if(!is.null(variance) && variance %in% names(ss)) {
    vv <- as.numeric(ss[[variance]])
    if(all(is.finite(vv)) && all(vv > 0)) {
      return(vv)
    }
  }
  se_var <- metric_se_variance(ss)
  if(!is.null(se_var) && metric %in% c("log_hr")) {
    return(se_var)
  }

  if(metric == "smd") {
    counts <- metric_extract_smd_counts(ss)
    d <- as.numeric(ss[[effect_name]])
    vv <- (1 / counts$nt) + (1 / counts$nc) + (d^2 / (2 * pmax(counts$nt + counts$nc, 2)))
    return(pmax(vv, 1e-10))
  }

  if(metric == "mean_diff") {
    cont <- metric_extract_continuous_groups(ss, require_means = FALSE)
    vv <- (cont$sdt^2 / cont$nt) + (cont$sdc^2 / cont$nc)
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_response_ratio") {
    cont <- metric_extract_continuous_groups(ss, require_means = TRUE)
    vv <- (cont$sdt^2 / (cont$nt * cont$mt^2)) +
      (cont$sdc^2 / (cont$nc * cont$mc^2))
    return(pmax(vv, 1e-10))
  }

  if(metric == "standardized_mean_change") {
    smc <- metric_extract_prepost_inputs(ss)
    d <- as.numeric(ss[[effect_name]])
    vv <- (2 * (1 - smc$r) / smc$n) + (d^2 / (2 * smc$n))
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_rr") {
    counts <- metric_extract_binary_counts(ss)
    vv <- (1 / counts$at) - (1 / counts$nt) + (1 / counts$ac) - (1 / counts$nc)
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_or") {
    counts <- metric_extract_binary_counts(ss)
    bt <- pmax(counts$nt - counts$at, 0.5)
    bc <- pmax(counts$nc - counts$ac, 0.5)
    vv <- (1 / counts$at) + (1 / bt) + (1 / counts$ac) + (1 / bc)
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_rate_ratio") {
    counts <- metric_extract_rate_counts(ss)
    vv <- (1 / counts$at) + (1 / counts$ac)
    return(pmax(vv, 1e-10))
  }

  if(metric == "rate_difference") {
    counts <- metric_extract_rate_counts(ss)
    rate_t <- counts$at / counts$tt
    rate_c <- counts$ac / counts$tc
    vv <- (rate_t / counts$tt) + (rate_c / counts$tc)
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_hr") {
    stop("Log hazard-ratio varcov requires a variance column or standard-error column (e.g., vi or sei).")
  }

  if(metric == "proportion") {
    single <- metric_extract_single_proportion(ss)
    pp <- single$events / single$n
    vv <- pp * (1 - pp) / single$n
    return(pmax(vv, 1e-10))
  }

  if(metric == "logit_proportion") {
    single <- metric_extract_single_proportion(ss)
    vv <- (1 / single$events) + (1 / pmax(single$n - single$events, 0.5))
    return(pmax(vv, 1e-10))
  }

  if(metric == "arcsine_proportion") {
    single <- metric_extract_single_proportion(ss)
    vv <- 1 / (4 * single$n)
    return(pmax(vv, 1e-10))
  }

  if(metric == "freeman_tukey_proportion") {
    single <- metric_extract_single_proportion(ss)
    vv <- 1 / (4 * single$n + 2)
    return(pmax(vv, 1e-10))
  }

  if(metric == "proportion_diff") {
    counts <- metric_extract_binary_counts(ss)
    pt <- counts$at / counts$nt
    pc <- counts$ac / counts$nc
    vv <- pt * (1 - pt) / counts$nt + pc * (1 - pc) / counts$nc
    return(pmax(vv, 1e-10))
  }

  if(metric == "partial_cor") {
    partial <- metric_extract_partial_correlation_inputs(ss, effect_name = effect_name)
    vv <- ((1 - partial$r^2)^2) / partial$df
    return(pmax(vv, 1e-10))
  }

  if(metric == "partial_fisher_z") {
    partial <- metric_extract_partial_correlation_inputs(ss, effect_name = effect_name)
    vv <- 1 / partial$df
    return(pmax(vv, 1e-10))
  }

  if(metric == "reliability") {
    rel <- metric_extract_reliability_inputs(ss, effect_name = effect_name)
    vt <- 2 * rel$items / ((rel$items - 1) * rel$df)
    vv <- ((1 - rel$alpha)^2) * vt
    return(pmax(vv, 1e-10))
  }

  if(metric == "log_reliability") {
    rel <- metric_extract_reliability_inputs(ss, effect_name = effect_name)
    vv <- 2 * rel$items / ((rel$items - 1) * rel$df)
    return(pmax(vv, 1e-10))
  }

  stop("Unsupported metric for within-study variance computation: ", metric)
}

metric_pair_covariance <- function(ss, i, j, metric, effect_name = NULL) {
  if(metric == "smd") {
    counts <- metric_extract_smd_counts(ss)
    correction <- smd_covariance_correction(ss)
    d <- as.numeric(ss[[effect_name]])/correction
    nc_bar <- mean(c(counts$nc[i], counts$nc[j]), na.rm = TRUE)
    return(correction[i]*correction[j]*((1 / pmax(nc_bar, 1)) + ((d[i] * d[j]) / (2 * pmax(nc_bar, 2)))))
  }

  if(metric == "mean_diff") {
    cont <- metric_extract_continuous_groups(ss, require_means = FALSE)
    c_i <- cont$sdc[i]^2 / cont$nc[i]
    c_j <- cont$sdc[j]^2 / cont$nc[j]
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  if(metric == "log_response_ratio") {
    cont <- metric_extract_continuous_groups(ss, require_means = TRUE)
    c_i <- cont$sdc[i]^2 / (cont$nc[i] * cont$mc[i]^2)
    c_j <- cont$sdc[j]^2 / (cont$nc[j] * cont$mc[j]^2)
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  if(metric == "log_rate_ratio") {
    counts <- metric_extract_rate_counts(ss)
    c_i <- 1 / counts$ac[i]
    c_j <- 1 / counts$ac[j]
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  if(metric == "rate_difference") {
    counts <- metric_extract_rate_counts(ss)
    rate_c_i <- counts$ac[i] / counts$tc[i]
    rate_c_j <- counts$ac[j] / counts$tc[j]
    c_i <- rate_c_i / counts$tc[i]
    c_j <- rate_c_j / counts$tc[j]
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  counts <- metric_extract_binary_counts(ss)
  if(metric == "log_rr") {
    c_i <- (1 / counts$ac[i]) - (1 / counts$nc[i])
    c_j <- (1 / counts$ac[j]) - (1 / counts$nc[j])
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  if(metric == "log_or") {
    d_i <- pmax(counts$nc[i] - counts$ac[i], 0.5)
    d_j <- pmax(counts$nc[j] - counts$ac[j], 0.5)
    c_i <- (1 / counts$ac[i]) + (1 / d_i)
    c_j <- (1 / counts$ac[j]) + (1 / d_j)
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  if(metric == "proportion_diff") {
    pc_i <- counts$ac[i] / counts$nc[i]
    pc_j <- counts$ac[j] / counts$nc[j]
    c_i <- pc_i * (1 - pc_i) / counts$nc[i]
    c_j <- pc_j * (1 - pc_j) / counts$nc[j]
    return(mean(c(c_i, c_j), na.rm = TRUE))
  }

  0
}

metric_pick_group_id <- function(ss) {
  id_col <- metric_pick_col(ss, c(
    "sample_id", "sample", "group_id", "arm_id", "cohort_id",
    "participant_group", "measure_id"
  ))
  if(!is.null(id_col)) {
    return(as.character(ss[[id_col]]))
  }
  rep("shared_sample", nrow(ss))
}

metric_pick_effect_correlation <- function(ss) {
  rho_col <- metric_pick_col(ss, c(
    "r2do", "rho", "r_effects", "r_between", "r_outcome",
    "within_effect_r", "effect_correlation"
  ))
  if(is.null(rho_col)) {
    return(NA_real_)
  }
  rho <- as.numeric(stats::na.omit(ss[[rho_col]]))
  if(length(rho) == 0L) {
    NA_real_
  } else {
    max(min(rho[[1]], 0.999), -0.999)
  }
}

metric_se_variance <- function(ss) {
  se_col <- metric_pick_col(ss, c("sei", "se", "stderr", "std_error"))
  if(is.null(se_col)) {
    return(NULL)
  }
  se <- as.numeric(ss[[se_col]])
  if(any(!is.finite(se)) || any(se <= 0)) {
    return(NULL)
  }
  se^2
}

metric_extract_smd_counts <- function(ss) {
  nt_col <- metric_pick_col(ss, c("nt", "n_t", "n1i", "n_treat", "total_t"))
  nc_col <- metric_pick_col(ss, c("nc", "n_c", "n2i", "n_ctrl", "total_c"))
  if(is.null(nt_col) || is.null(nc_col)) {
    stop("SMD shared-control varcov requires treatment and control sample-size columns (e.g., nt and nc).")
  }

  nt <- as.numeric(ss[[nt_col]])
  nc <- as.numeric(ss[[nc_col]])
  if(any(!is.finite(nt)) || any(!is.finite(nc)) || any(nt <= 0) || any(nc <= 0)) {
    stop("SMD sample-size columns must be finite and positive.")
  }
  list(nt = nt, nc = nc)
}

metric_extract_continuous_groups <- function(ss, require_means = TRUE) {
  mt_col <- metric_pick_col(ss, c("mt", "m_t", "mean_t", "m1i", "mean_treat", "tmean"))
  mc_col <- metric_pick_col(ss, c("mc", "m_c", "mean_c", "m2i", "mean_ctrl", "cmean"))
  sdt_col <- metric_pick_col(ss, c("sdt", "sd_t", "sd1i", "sd_treat", "tsd"))
  sdc_col <- metric_pick_col(ss, c("sdc", "sd_c", "sd2i", "sd_ctrl", "csd"))
  nt_col <- metric_pick_col(ss, c("nt", "n_t", "n1i", "n_treat", "total_t"))
  nc_col <- metric_pick_col(ss, c("nc", "n_c", "n2i", "n_ctrl", "total_c"))

  if((require_means && (is.null(mt_col) || is.null(mc_col))) ||
     is.null(sdt_col) || is.null(sdc_col) || is.null(nt_col) || is.null(nc_col)) {
    stop("Continuous shared-control varcov requires treatment/control means, SDs, and sample sizes.")
  }

  out <- list(
    mt = if(!is.null(mt_col)) as.numeric(ss[[mt_col]]) else rep(NA_real_, nrow(ss)),
    mc = if(!is.null(mc_col)) as.numeric(ss[[mc_col]]) else rep(NA_real_, nrow(ss)),
    sdt = as.numeric(ss[[sdt_col]]),
    sdc = as.numeric(ss[[sdc_col]]),
    nt = as.numeric(ss[[nt_col]]),
    nc = as.numeric(ss[[nc_col]])
  )

  check_vals <- c(out$sdt, out$sdc, out$nt, out$nc)
  if(require_means) {
    check_vals <- c(check_vals, out$mt, out$mc)
  }
  if(any(!is.finite(check_vals)) || any(out$sdt <= 0) || any(out$sdc <= 0) ||
     any(out$nt <= 0) || any(out$nc <= 0)) {
    stop("Continuous shared-control columns must be finite, with positive SDs and sample sizes.")
  }
  if(require_means && (any(out$mt == 0) || any(out$mc == 0))) {
    stop("Response-ratio varcov requires nonzero treatment and control means.")
  }

  out
}

metric_extract_binary_counts <- function(ss) {
  at_col <- metric_pick_col(ss, c("ai", "tpos", "event_t", "events_t", "rt", "x_treat"))
  ac_col <- metric_pick_col(ss, c("ci", "cpos", "event_c", "events_c", "rc", "x_ctrl"))
  nt_col <- metric_pick_col(ss, c("n_t", "nt", "n1i", "n_treat", "total_t"))
  nc_col <- metric_pick_col(ss, c("n_c", "nc", "n2i", "n_ctrl", "total_c"))

  if(is.null(nt_col) && all(c("tpos", "tneg") %in% names(ss))) {
    ss[[".nt_internal"]] <- as.numeric(ss[["tpos"]]) + as.numeric(ss[["tneg"]])
    nt_col <- ".nt_internal"
  }
  if(is.null(nc_col) && all(c("cpos", "cneg") %in% names(ss))) {
    ss[[".nc_internal"]] <- as.numeric(ss[["cpos"]]) + as.numeric(ss[["cneg"]])
    nc_col <- ".nc_internal"
  }

  if(is.null(at_col) || is.null(ac_col) || is.null(nt_col) || is.null(nc_col)) {
    stop("Binary metric varcov requires event and sample-size columns for treatment and control groups.")
  }

  at <- as.numeric(ss[[at_col]])
  ac <- as.numeric(ss[[ac_col]])
  nt <- as.numeric(ss[[nt_col]])
  nc <- as.numeric(ss[[nc_col]])

  if(any(!is.finite(at)) || any(!is.finite(ac)) || any(!is.finite(nt)) || any(!is.finite(nc))) {
    stop("Binary count columns must be finite.")
  }
  if(any(nt <= 0) || any(nc <= 0)) {
    stop("Binary sample-size columns must be positive.")
  }

  at <- pmin(pmax(at, 0.5), pmax(nt - 0.5, 0.5))
  ac <- pmin(pmax(ac, 0.5), pmax(nc - 0.5, 0.5))

  list(at = at, ac = ac, nt = nt, nc = nc)
}

metric_extract_rate_counts <- function(ss) {
  at_col <- metric_pick_col(ss, c("ai", "tpos", "event_t", "events_t", "events_treat", "rt"))
  ac_col <- metric_pick_col(ss, c("ci", "cpos", "event_c", "events_c", "events_ctrl", "rc"))
  tt_col <- metric_pick_col(ss, c("time_t", "person_time_t", "pt_t", "exposure_t", "t_time"))
  tc_col <- metric_pick_col(ss, c("time_c", "person_time_c", "pt_c", "exposure_c", "c_time"))

  if(is.null(at_col) || is.null(ac_col) || is.null(tt_col) || is.null(tc_col)) {
    stop("Rate metric varcov requires treatment/control event counts and person-time columns.")
  }

  at <- pmax(as.numeric(ss[[at_col]]), 0.5)
  ac <- pmax(as.numeric(ss[[ac_col]]), 0.5)
  tt <- as.numeric(ss[[tt_col]])
  tc <- as.numeric(ss[[tc_col]])

  if(any(!is.finite(at)) || any(!is.finite(ac)) || any(!is.finite(tt)) ||
     any(!is.finite(tc)) || any(tt <= 0) || any(tc <= 0)) {
    stop("Rate metric columns must be finite, with positive person-time values.")
  }

  list(at = at, ac = ac, tt = tt, tc = tc)
}

metric_extract_single_proportion <- function(ss) {
  events_col <- metric_pick_col(ss, c("events", "event", "xi", "x", "cases", "pos"))
  n_col <- metric_pick_col(ss, c("n", "ni", "N", "total", "sample_size"))
  if(is.null(events_col) || is.null(n_col)) {
    stop("Proportion varcov requires single-arm events and total columns (e.g., events and n).")
  }

  events <- as.numeric(ss[[events_col]])
  n <- as.numeric(ss[[n_col]])
  if(any(!is.finite(events)) || any(!is.finite(n)) || any(n <= 0)) {
    stop("Proportion columns must be finite and totals must be positive.")
  }
  events <- pmin(pmax(events, 0.5), pmax(n - 0.5, 0.5))
  list(events = events, n = n)
}

metric_extract_prepost_inputs <- function(ss) {
  n_col <- metric_pick_col(ss, c("n", "ni", "N", "sample_size", "total"))
  r_col <- metric_pick_col(ss, c("r_pre_post", "r_prepost", "pre_post_r", "rho_pre_post", "r_change", "ri", "r"))

  if(is.null(n_col) || is.null(r_col)) {
    stop("Standardized mean-change varcov requires sample size and pre-post correlation columns.")
  }

  n <- as.numeric(ss[[n_col]])
  r <- as.numeric(ss[[r_col]])
  if(any(!is.finite(n)) || any(!is.finite(r)) || any(n <= 1)) {
    stop("Standardized mean-change sample sizes and pre-post correlations must be finite.")
  }

  list(n = n, r = pmax(pmin(r, 0.999), -0.999))
}

metric_extract_partial_correlation_inputs <- function(ss, effect_name) {
  n_col <- metric_pick_col(ss, c("n", "ni", "N", "sample_size", "total"))
  p_col <- metric_pick_col(ss, c("p", "covariates", "controls", "num_covariates", "q"))
  df_col <- metric_pick_col(ss, c("df", "df_residual", "residual_df"))

  if(is.null(n_col) && is.null(df_col)) {
    stop("Partial-correlation varcov requires sample size or residual degrees of freedom.")
  }

  r <- as.numeric(ss[[effect_name]])
  n <- if(!is.null(n_col)) as.numeric(ss[[n_col]]) else rep(NA_real_, nrow(ss))
  p <- if(!is.null(p_col)) as.numeric(ss[[p_col]]) else rep(0, nrow(ss))
  df <- if(!is.null(df_col)) as.numeric(ss[[df_col]]) else n - p - 3

  if(any(!is.finite(r)) || any(!is.finite(df)) || any(df <= 0)) {
    stop("Partial-correlation inputs must be finite and imply positive degrees of freedom.")
  }

  list(r = pmax(pmin(r, 0.999), -0.999), df = df)
}

metric_extract_reliability_inputs <- function(ss, effect_name) {
  n_col <- metric_pick_col(ss, c("n", "ni", "N", "sample_size", "total"))
  k_col <- metric_pick_col(ss, c("items", "k", "n_items", "num_items", "scale_items"))

  if(is.null(n_col) || is.null(k_col)) {
    stop("Reliability varcov requires sample-size and number-of-items columns.")
  }

  alpha <- as.numeric(ss[[effect_name]])
  n <- as.numeric(ss[[n_col]])
  items <- as.numeric(ss[[k_col]])
  if(any(!is.finite(alpha)) || any(!is.finite(n)) || any(!is.finite(items)) ||
     any(n <= 2) || any(items <= 1)) {
    stop("Reliability inputs must be finite, with n > 2 and items > 1.")
  }

  list(alpha = pmax(pmin(alpha, 0.999), -0.999), items = items, df = n - 2)
}

metric_pick_col <- function(data, candidates) {
  hit <- intersect(candidates, names(data))
  if(length(hit) == 0) {
    return(NULL)
  }
  hit[1]
}

metric_force_psd <- function(mat) {
  mat <- (mat + t(mat)) / 2
  eig <- eigen(mat, symmetric = TRUE, only.values = TRUE)$values
  min_eig <- min(eig)
  if(!is.finite(min_eig)) {
    return(mat)
  }
  if(min_eig < 1e-10) {
    diag(mat) <- diag(mat) + abs(min_eig) + 1e-8
  }
  mat
}

datPairs <-  function(data, effect_name) {
  allPair <- combn(data[[effect_name]],2)
  allPairData <- data.frame(cbind(t(allPair),
                                  rep(data[['nt']][1], length(allPair[1,])),
                                  rep(data[['nc']][1], length(allPair[1,])),
                                  rep(data[['r2do']][1], length(allPair[1,]))))
  names(allPairData) <- c('dt', 'dc', 'nt', 'nc', 'r2do')
  return(allPairData)
}

#----- multiple ds outco ----------------------
varD <- function(data, effect_name) { # variance within
  myvar <- ( (1/data['nc']) + (1/data[,'nt'])) +
    data[[effect_name]]^2 / (2*( (data['nc']) + (data['nt'])))
  return(as.numeric(myvar))
}

dCov2Out <- function(data){ # covariance within
  mycov <- (( (1/data['nc']) + (1/data['nt'])) * data['r2do'] ) +
    ( (.5 *data['dt'] * data['dc'] * data['r2do']^2 ) /
        sum(data['nc'], data['nt']) )
  return(as.numeric(mycov))
}

WithinVarCov <- function(data, effect_name, study, variance = NULL) {
  lapply(split(data, data[[study]]), function(ss) {
    n <- nrow(ss)
    counts <- metric_extract_smd_counts(ss)
    correction <- smd_covariance_correction(ss)
    d <- ss[[effect_name]] / correction
    v <- correction^2 * (1/counts$nt + 1/counts$nc + d^2/(2*(counts$nt + counts$nc)))
    if(!is.null(variance)) {
      if(!variance %in% names(ss)) stop("Missing sampling variance column: ", variance)
      v <- ss[[variance]]
    }
    if(!is.numeric(v) || any(!is.finite(v) | v <= 0)) stop("SMD sampling variances must be finite and positive.")
    out <- diag(v, nrow = n)
    if(n == 1L) return(out)
    if(length(unique(counts$nt)) != 1L || length(unique(counts$nc)) != 1L)
      stop("Outcome covariance requires equal treatment/control sample sizes across outcomes within each study; unequal overlap is unsupported.")
    if(!"r2do" %in% names(ss) || !is.numeric(ss$r2do) || any(!is.finite(ss$r2do)) ||
       length(unique(ss$r2do)) != 1L || abs(ss$r2do[1]) > 1)
      stop("Outcome covariance requires one finite within-study r2do correlation in [-1, 1].")
    r <- ss$r2do[1]
    for(i in seq_len(n-1L)) for(j in (i+1L):n) {
      out[i,j] <- out[j,i] <- correction[i]*correction[j] *
        ((1/counts$nt[i] + 1/counts$nc[i])*r + d[i]*d[j]*r^2/(2*(counts$nt[i]+counts$nc[i])))
    }
    if(inherits(try(chol(out), silent = TRUE), "try-error"))
      stop("Outcome sampling covariance is not positive definite; check variances and outcome correlations.")
    out
  })
}

smd_covariance_correction <- function(data) {
  x <- data$.mars_smd_correction
  if(is.null(x)) return(rep(1, nrow(data)))
  if(!is.numeric(x) || length(x) != nrow(data) || any(!is.finite(x) | x <= 0))
    stop("SMD covariance corrections must be finite and positive.")
  x
}
