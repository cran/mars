#' Joint coherent network meta-analysis
#'
#' All interfaces estimate basic treatment effects jointly under coherence.
#' Standard, multivariate, and multilevel interfaces differ in their random-effect
#' covariance specifications. Sampling covariance is separate from heterogeneity.
#' Incoherence denotes disagreement between evidence sources;
#' transitivity requires substantive assessment of effect modifiers.
#'
#' @inheritParams network_meta_coherent
#' @param model_type `coherent` (standard NMA), `multivariate` (joint basic-effect
#'   covariance), `multilevel` (signed treatment deviations at grouping levels), or
#'   `wls` (zero-heterogeneity GLS).
#' @param nested_levels Ordered grouping columns nested within study. IDs are
#'   combined with their parents. Use `random_levels` for crossed groups instead.
#' @param moderators Numeric column names or a one-sided formula without an
#'   intercept; categorical variables are expanded by model.matrix. Covariates
#'   interact with basic treatment effects. Effects are reported at covariate zero.
#' @param adjust Multiplicity adjustment for total treatment-effect p-values:
#'   `"none"` (default), `"holm"`, or `"bonferroni"`. All unique treatment pairs
#'   in `effects`, across all reported outcome/time strata, form one family.
#' @details
#' Printing includes network counts, model settings and sampling-only residual
#' Q/I-squared summaries. See [network_model_summary] for their definitions.
#'
#' Multiplicity adjustment is performed after fitting using [stats::p.adjust()].
#' Each two-sided p-value tests a total network treatment contrast against zero,
#' using the fitted standard error and the model's normal or CR1 t reference
#' distribution. Contrasts with moderators are evaluated at covariate zero.
#' Holm and Bonferroni control family-wise error when the individual tests are
#' valid; they accommodate dependence among treatment comparisons. The family
#' includes indirectly estimated pairs and is independent of the network reference.
#' Its size is the number of rows in `effects`; nonestimable p-values remain NA
#' and their hypotheses are retained in the family size.
#'
#' `effects$total_p_value` contains raw p-values and
#' `effects$total_p_adjusted` contains adjusted p-values. `adjustment` records
#' the method, family description and size. Estimates, standard errors and
#' heterogeneity are unchanged. All existing confidence intervals remain
#' pointwise at `ci_level`: Holm or Bonferroni p-value adjustment does not turn
#' them into simultaneous intervals. Adjusted p-values can therefore disagree
#' with whether a pointwise interval excludes zero. Adjustment does not cover
#' moderator-coefficient tests, direct/indirect tests or incoherence diagnostics.
#' @param ... Reserved for future arguments; unknown arguments are rejected.
#' @return An `nma_coherent` / `nma_mars` object with a shared result structure.
#' @references
#' Lu, G., and Ades, A. E. (2004). Combination of direct and indirect evidence
#' in mixed treatment comparisons. *Statistics in Medicine*, 23(20), 3105--3124.
#' \doi{10.1002/sim.1875}.
#'
#' Higgins, J. P. T., Jackson, D., Barrett, J. K., Lu, G., Ades,
#'   A. E., and White, I. R. (2012). Consistency and inconsistency in network
#'   meta-analysis: concepts and models for multi-arm studies. Research Synthesis
#'   Methods, 3, 98--110. \doi{10.1002/jrsm.1044}.
#'
#'   White, I. R., Barrett, J. K., Jackson, D., and Higgins, J. P. T. (2012).
#'   Consistency and inconsistency in network meta-analysis: model estimation
#'   using multivariate meta-regression. Research Synthesis Methods, 3, 111--125.
#'   \doi{10.1002/jrsm.1045}.
#'
#' White, I. R. (2015). Network meta-analysis.
#' *The Stata Journal*, 15(4), 951--985. \doi{10.1177/1536867X1501500403}.
#'
#' @examples
#' d <- data.frame(study=1:6, a=c("A","A","B","A","A","B"),
#'                 b=c("B","C","C","B","C","C"),
#'                 effect=c(.2,.5,.3,.3,.6,.2), variance=.04)
#' network_meta(d,"study","a","b","effect","variance",reference="A")
#' @export
network_meta <- function(data, study_id, treatment_1, treatment_2, effect, variance,
                         reference=NULL,
                         model_type=c("coherent","multivariate","multilevel","wls"),
                         heterogeneity=NULL, nested_levels=NULL, moderators=NULL,
                         estimation_method="REML", tau2=NULL, control=list(),
                         ci_level=.95, sampling_covariance=NULL, observation_id=NULL,
                         covariance_repair=c("error","roundoff"), outcome=NULL,time=NULL,
                         treatment_effects="common",random_levels=NULL,
                         inference="model",diagnostics=TRUE,assume_independent=FALSE,
                         adjust=c("none","holm","bonferroni"),...) {
  model_type <- match.arg(model_type)
  adjust <- match.arg(adjust)
  if(is.null(sampling_covariance)) sampling_covariance <- attr(data,"sampling_covariance")
  if(length(list(...))) stop("Unknown network arguments: ",paste(names(list(...)),collapse=", "))
  if(is.null(heterogeneity)) heterogeneity <- if(model_type=="wls" || model_type=="coherent") "none" else
    if(model_type=="multivariate") "unstructured" else "common"
  if(model_type=="wls" && heterogeneity!="none") stop("wls requires heterogeneity='none'.")
  if(model_type=="coherent" && heterogeneity=="unstructured")
    stop("Use model_type='multivariate' for unstructured heterogeneity.")
  if(model_type=="multilevel" && heterogeneity=="unstructured")
    stop("Multilevel grouping uses common signed treatment variance per level.")
  if(length(nested_levels)) {
    if(model_type!="multilevel" || length(random_levels))
      stop("nested_levels requires multilevel; choose nested_levels or random_levels.")
    if(anyDuplicated(nested_levels) || any(!nested_levels %in% names(data))) stop("Invalid nested_levels columns.")
    if(study_id %in% nested_levels || "study" %in% nested_levels) stop("Nested groups must differ from study.")
    parent <- as.character(data[[study_id]])
    for(j in seq_along(nested_levels)) {
      if(anyNA(data[[nested_levels[j]]])) stop("Missing nested grouping IDs.")
      nm <- paste0(".nma_group_",j)
      if(nm %in% names(data)) stop("Reserved grouping column already exists: ",nm)
      data[[nm]] <- as.character(interaction(parent,data[[nested_levels[j]]],drop=TRUE))
      parent <- data[[nm]]; random_levels <- c(random_levels,nm)
    }
  }
  if(length(random_levels) && model_type!="multilevel") stop("random_levels requires model_type='multilevel'.")
  grouping_labels <- stats::setNames(if(length(nested_levels)) c("study",nested_levels) else c("study",random_levels),
    c("study",random_levels))
  if(!is.matrix(tau2) && !is.null(names(tau2)) && setequal(names(tau2),unname(grouping_labels)))
    names(tau2) <- names(grouping_labels)[match(names(tau2),grouping_labels)]
  if(inherits(moderators,"formula")) {
    if(length(moderators)!=2L) stop("Moderator formula must be one-sided.")
    frozen <- attr(moderators,"mars_resample_design",exact=TRUE)
    mf <- stats::model.frame(if(is.null(frozen)) moderators else frozen$terms,data,
      na.action=stats::na.fail,xlev=if(is.null(frozen)) NULL else frozen$xlevels)
    mm <- if(is.null(frozen)) stats::model.matrix(moderators,mf) else rs_design_matrix(frozen,data)
    training_contrasts <- attr(mm,"contrasts")
    mm <- mm[,colnames(mm)!="(Intercept)",drop=FALSE]
    if(!ncol(mm)) stop("Moderator formula contains no covariates.")
    covariates <- colnames(mm)
    names_new <- paste0(".nma_cov_",seq_len(ncol(mm)))
    if(any(names_new %in% names(data))) stop("Reserved moderator columns already exist.")
    for(j in seq_len(ncol(mm))) data[[names_new[j]]] <- mm[,j]
    moderator_design <- list(terms=attr(mf,"terms"),xlevels=stats::.getXlevels(attr(mf,"terms"),mf),
      contrasts=training_contrasts,columns=colnames(mm),generated=names_new)
    moderators <- names_new
  } else covariates <- moderators
  out <- network_meta_coherent(data,study_id,treatment_1,treatment_2,effect,variance,
    reference=reference,heterogeneity=heterogeneity,sampling_covariance=sampling_covariance,
    observation_id=observation_id,covariance_repair=covariance_repair,outcome=outcome,time=time,
    treatment_effects=treatment_effects,moderators=moderators,random_levels=random_levels,
    tau2=tau2,estimation_method=estimation_method,inference=inference,diagnostics=diagnostics,
    ci_level=ci_level,control=control,assume_independent=assume_independent,adjust=adjust)
  out$model_type <- model_type
  out$nested_levels <- nested_levels
  out$grouping_labels <- grouping_labels
  out$covariance_spec$grouping <- unname(grouping_labels)
  out$heterogeneity_summary$tau2$component <- unname(grouping_labels[out$heterogeneity_summary$tau2$component])
  out$moderator_labels <- covariates
  if(exists("moderator_design",inherits=FALSE)) for(j in rev(seq_along(moderator_design$generated)))
    out$fit_coefficients$term <- gsub(moderator_design$generated[j],covariates[j],out$fit_coefficients$term,fixed=TRUE)
  if(exists("moderator_design",inherits=FALSE)) out$moderator_design <- moderator_design
  if(exists("moderator_design",inherits=FALSE)) {
    is_moderator <- out$coefficient_map$role == "moderator"
    out$coefficient_map$moderator[is_moderator] <- covariates[
      match(out$coefficient_map$moderator[is_moderator], moderator_design$generated)]
  }
  out$coefficient_map$term <- out$fit_coefficients$term
  out$implementation <- "Joint treatment-effect likelihood under coherence"
  out$call <- match.call()
  out
}

nma_edge_label <- function(t1, t2) {
  lo <- pmin(t1, t2)
  hi <- pmax(t1, t2)
  paste0(lo, " vs ", hi)
}

nma_design_matrix <- function(dat, basic) {
  X <- matrix(0, nrow = nrow(dat), ncol = length(basic))
  colnames(X) <- basic

  for(jj in seq_along(basic)) {
    trt <- basic[jj]
    X[, jj] <- as.numeric(dat$treatment_2 == trt) - as.numeric(dat$treatment_1 == trt)
  }
  X
}

nma_pack_total_effects <- function(basic_effects, cov_basic, treatments, reference, xtwx = NULL) {
  basic <- setdiff(treatments, reference)
  k <- length(treatments)
  league <- matrix(0, nrow = k, ncol = k)
  league_se <- matrix(0, nrow = k, ncol = k)
  rownames(league) <- colnames(league) <- treatments
  rownames(league_se) <- colnames(league_se) <- treatments

  for(ii in seq_len(k)) {
    for(jj in seq_len(k)) {
      league[ii, jj] <- basic_effects[treatments[jj]] - basic_effects[treatments[ii]]
    }
  }

  comb <- t(utils::combn(treatments, 2))
  total_df <- vector("list", nrow(comb))
  for(ii in seq_len(nrow(comb))) {
    t1 <- comb[ii, 1]
    t2 <- comb[ii, 2]
    c1 <- if(t1 == reference) NA_integer_ else match(t1, basic)
    c2 <- if(t2 == reference) NA_integer_ else match(t2, basic)

    var_t <- 0
    if(!is.na(c1)) var_t <- var_t + cov_basic[c1, c1]
    if(!is.na(c2)) var_t <- var_t + cov_basic[c2, c2]
    if(!is.na(c1) && !is.na(c2)) var_t <- var_t - 2 * cov_basic[c1, c2]

    se_ii <- sqrt(pmax(var_t, 0))
    league_se[t1, t2] <- se_ii
    league_se[t2, t1] <- se_ii
    total_df[[ii]] <- data.frame(
      treatment_1 = t1,
      treatment_2 = t2,
      total = league[t1, t2],
      total_se = se_ii,
      stringsAsFactors = FALSE
    )
  }

  list(
    basic_effects = basic_effects,
    cov_basic = cov_basic,
    league_table = league,
    league_se_table = league_se,
    total_df = do.call(rbind, total_df),
    xtwx = xtwx
  )
}

nma_safe_inverse <- function(M) {
  if(is.null(M) || !is.matrix(M) || nrow(M) == 0L || ncol(M) == 0L) {
    return(matrix(0, 0L, 0L))
  }
  nma_solve_symmetric_matrix(M, tol = 1e+4 * .Machine$double.eps)$cov
}

nma_fixed_effect_diagnostics <- function(dat, treatments, reference,
                                        precomputed_xtwx = NULL,
                                        weight_matrix = NULL, control = list()) {
  basic <- setdiff(treatments, reference)
  if(length(basic) == 0L) {
    return(list(
      rank = 0L,
      ncol = 0L,
      condition_number = NA_real_,
      singular = TRUE,
      info_condition_number = NA_real_,
      near_singular = TRUE,
      recommendation = "No estimable fixed effects (single treatment network)."
    ))
  }
  X <- nma_design_matrix(dat, basic = basic)
  XtWX <- precomputed_xtwx
  if(is.null(XtWX)) {
    XtWX <- tryCatch(crossprod(X, X * (1 / dat$variance)), error = function(e) NULL)
  }
  if(is.null(XtWX) || anyNA(XtWX)) {
    return(list(
      rank = NA_integer_,
      ncol = length(basic),
      condition_number = NA_real_,
      singular = TRUE
    ))
  }
  qr_rank <- tryCatch(qr(XtWX)$rank, error = function(e) NA_integer_)
  s <- tryCatch(svd(XtWX, nu = 0L, nv = 0L)$d, error = function(e) NULL)
  cond_num <- if(is.null(s) || length(s) == 0L || min(s) <= 0) {
    NA_real_
  } else {
    max(s) / min(s)
  }
  info_cond <- nma_matrix_condition(weight_matrix)
  near_singular <- FALSE
  threshold <- tryCatch(as.numeric(control$singular_threshold), error = function(e) 1e8)
  if(length(threshold) != 1L || !is.finite(threshold) || threshold <= 0) {
    threshold <- 1e8
  }
  if(is.finite(cond_num) && cond_num > threshold) {
    near_singular <- TRUE
  }
  if(is.finite(info_cond) && info_cond > threshold) {
    near_singular <- TRUE
  }
  singular <- !is.finite(qr_rank) || qr_rank < ncol(XtWX)
  recommendation <- if(singular || near_singular) {
    "Fixed-effect information matrix is rank-deficient/ill-conditioned; consider simplifying contrasts, merging sparse levels, or adding regularization."
  } else {
    "No major fixed-effect rank/conditioning issues detected."
  }
  list(
    rank = as.integer(qr_rank),
    ncol = as.integer(ncol(XtWX)),
    condition_number = cond_num,
    info_condition_number = info_cond,
    singular = singular,
    near_singular = near_singular,
    recommendation = recommendation
  )
}

nma_matrix_condition <- function(M) {
  if(is.null(M) || !is.matrix(M)) {
    return(NA_real_)
  }
  if(nrow(M) != ncol(M) || nrow(M) == 0L) {
    return(NA_real_)
  }
  s <- tryCatch(svd(M, nu = 0L, nv = 0L)$d, error = function(e) NULL)
  if(is.null(s) || length(s) == 0L) {
    return(NA_real_)
  }
  mn <- min(s)
  mx <- max(s)
  if(!is.finite(mx) || !is.finite(mn) || mn <= 0) {
    return(NA_real_)
  }
  mx / mn
}

nma_solve_symmetric_matrix <- function(M, tol = .Machine$double.eps * 100) {
  if(!is.matrix(M) || nrow(M) == 0L || ncol(M) == 0L) {
    return(list(
      cov = matrix(0, 0L, 0L),
      solver = function(a, b) numeric(0L),
      condition_number = NA_real_,
      warning = FALSE
    ))
  }

  direct_ok <- TRUE
  direct_inv <- tryCatch({
    solve(M)
  }, error = function(e) {
    direct_ok <<- FALSE
    matrix(NA_real_, nrow = nrow(M), ncol = ncol(M))
  })

  if(!all(is.finite(direct_inv))) {
    direct_ok <- FALSE
    eig <- tryCatch(eigen(M, symmetric = TRUE), error = function(e) NULL)
    if(is.null(eig) || length(eig$values) == 0L) {
      direct_inv <- matrix(0, nrow = nrow(M), ncol = ncol(M))
    } else {
      scale <- max(abs(eig$values))
      keep <- eig$values > (scale * tol)
      if(!any(keep)) {
        direct_inv <- matrix(0, nrow = nrow(M), ncol = ncol(M))
      } else {
        direct_inv <- eig$vectors[, keep, drop = FALSE] %*%
          diag(1 / eig$values[keep], nrow = sum(keep)) %*%
          t(eig$vectors[, keep, drop = FALSE])
      }
    }
  }

  list(
    cov = direct_inv,
    solver = function(a, b) {
      if(!is.numeric(b) || length(b) == 0L) {
        return(numeric(0L))
      }
      as.numeric(direct_inv %*% b)
    },
    condition_number = nma_matrix_condition(M),
    warning = !direct_ok
  )
}

nma_merge_effects <- function(direct, total, dat, treatments,
                              ci_crit = stats::qnorm(0.975), ci_level = 0.95) {
  edge_map <- stats::setNames(direct$direct, direct$edge)
  edge_se_map <- stats::setNames(direct$direct_se, direct$edge)
  edge_obs_map <- stats::setNames(direct$direct_observed, direct$edge)
  edge_obs_se_map <- stats::setNames(direct$direct_observed_se, direct$edge)
  edge_n_studies_map <- stats::setNames(direct$direct_n_studies, direct$edge)
  edge_n_effects_map <- stats::setNames(direct$direct_n_effects, direct$edge)
  edge_idx <- split(seq_len(nrow(dat)), dat$edge)
  edge_study_map <- lapply(edge_idx, function(idx) as.character(unique(dat$study_id[idx])))

  out <- total$total_df
  out$edge <- nma_edge_label(out$treatment_1, out$treatment_2)
  out$direct <- unname(edge_map[out$edge])
  out$direct_se <- unname(edge_se_map[out$edge])
  out$direct_observed <- unname(edge_obs_map[out$edge])
  out$direct_observed_se <- unname(edge_obs_se_map[out$edge])
  out$direct_n_studies <- unname(edge_n_studies_map[out$edge])
  out$direct_n_effects <- unname(edge_n_effects_map[out$edge])

  indirect_info <- vapply(seq_len(nrow(out)), function(ii) {
    nma_indirect_evidence_counts_cached(
      t1 = out$treatment_1[ii],
      t2 = out$treatment_2[ii],
      treatments = treatments,
      edge_idx = edge_idx,
      study_id = dat$study_id
    )
  }, FUN.VALUE = vector("numeric", 3))
  out$indirect_n_paths <- as.integer(indirect_info["indirect_n_paths", ])
  out$indirect_n_studies <- as.integer(indirect_info["indirect_n_studies", ])
  out$indirect_n_effects <- as.integer(indirect_info["indirect_n_effects", ])

  out$indirect <- NA_real_
  out$indirect_se <- NA_real_

  has_indirect <- out$indirect_n_paths > 0
  indirect_only <- has_indirect & is.na(out$direct)
  mixed <- has_indirect & !is.na(out$direct)

  out$indirect[indirect_only] <- out$total[indirect_only]
  out$indirect_se[indirect_only] <- out$total_se[indirect_only]

  out$indirect[mixed] <- out$total[mixed] - out$direct[mixed]
  out$indirect_se[mixed] <- sqrt(pmax(out$total_se[mixed]^2 + out$direct_se[mixed]^2, 0))

  out$total_n_studies <- vapply(seq_len(nrow(out)), function(ii) {
    e <- out$edge[ii]
    direct_studies <- edge_study_map[[e]]
    if(is.null(direct_studies)) {
      direct_studies <- character(0)
    }
    indirect_study_set <- nma_indirect_study_set_cached(
      t1 = out$treatment_1[ii],
      t2 = out$treatment_2[ii],
      treatments = treatments,
      edge_idx = edge_idx,
      study_id = dat$study_id
    )
    length(unique(c(direct_studies, indirect_study_set)))
  }, integer(1))

  out$total_n_effects <- as.integer(
    rowSums(cbind(
      ifelse(is.na(out$direct_n_effects), 0, out$direct_n_effects),
      ifelse(is.na(out$indirect_n_effects), 0, out$indirect_n_effects)
    ))
  )

  out <- nma_add_ci_columns(
    out,
    estimate = "direct",
    se = "direct_se",
    ci_crit = ci_crit,
    level = ci_level
  )
  out <- nma_add_ci_columns(
    out,
    estimate = "direct_observed",
    se = "direct_observed_se",
    ci_crit = ci_crit,
    level = ci_level
  )
  out <- nma_add_ci_columns(
    out,
    estimate = "indirect",
    se = "indirect_se",
    ci_crit = ci_crit,
    level = ci_level
  )
  out <- nma_add_ci_columns(
    out,
    estimate = "total",
    se = "total_se",
    ci_crit = ci_crit,
    df_col = if("total_df" %in% names(out)) "total_df" else NULL,
    level = ci_level
  )

  out <- out[, c(
    "treatment_1", "treatment_2",
    "direct", "direct_se", "direct_n_studies", "direct_n_effects",
    "direct_observed", "direct_observed_se",
    "indirect", "indirect_se", "indirect_n_paths", "indirect_n_studies", "indirect_n_effects",
    "total", "total_se", if("total_df" %in% names(out)) "total_df", "total_n_studies", "total_n_effects",
    "direct_ci_lower", "direct_ci_upper",
    "direct_observed_ci_lower", "direct_observed_ci_upper",
    "indirect_ci_lower", "indirect_ci_upper",
    "total_ci_lower", "total_ci_upper"
  )]
  out
}

nma_indirect_study_set_cached <- function(t1, t2, treatments, edge_idx, study_id) {
  mediators <- setdiff(treatments, c(t1, t2))
  idx_union <- integer(0)

  for(mm in mediators) {
    e1 <- nma_edge_label(t1, mm)
    e2 <- nma_edge_label(mm, t2)
    idx1 <- edge_idx[[e1]]
    idx2 <- edge_idx[[e2]]
    if(length(idx1) > 0 && length(idx2) > 0) {
      idx_union <- c(idx_union, idx1, idx2)
    }
  }

  if(length(idx_union) == 0L) {
    return(character(0))
  }
  studies <- as.character(study_id[unique(idx_union)])
  unique(studies)
}

nma_indirect_evidence_counts_cached <- function(t1, t2, treatments, edge_idx, study_id) {
  mediators <- setdiff(treatments, c(t1, t2))
  n_paths <- 0L
  idx_union <- integer(0)

  for(mm in mediators) {
    e1 <- nma_edge_label(t1, mm)
    e2 <- nma_edge_label(mm, t2)
    idx1 <- edge_idx[[e1]]
    idx2 <- edge_idx[[e2]]
    if(length(idx1) > 0 && length(idx2) > 0) {
      n_paths <- n_paths + 1L
      idx_union <- c(idx_union, idx1, idx2)
    }
  }

  idx_union <- unique(idx_union)
  if(length(idx_union) == 0L) {
    return(c(
      indirect_n_paths = 0L,
      indirect_n_studies = 0L,
      indirect_n_effects = 0L
    ))
  }
  studies <- as.character(study_id[idx_union])
  c(
    indirect_n_paths = n_paths,
    indirect_n_studies = as.integer(length(unique(studies))),
    indirect_n_effects = as.integer(length(idx_union))
  )
}

nma_add_ci_columns <- function(df, estimate, se, ci_crit, df_col = NULL, level = 0.95) {
  est <- df[[estimate]]
  sd <- df[[se]]
  lower <- rep(NA_real_, nrow(df))
  upper <- rep(NA_real_, nrow(df))
  ok <- is.finite(est) & is.finite(sd) & sd > 0
  critical <- rep(ci_crit, nrow(df))
  if(!is.null(df_col) && df_col %in% names(df)) {
    dfs <- as.numeric(df[[df_col]])
    use_t <- is.finite(dfs) & dfs > 0
    critical[use_t] <- stats::qt((1 + level) / 2, df = dfs[use_t])
  }
  lower[ok] <- est[ok] - critical[ok] * sd[ok]
  upper[ok] <- est[ok] + critical[ok] * sd[ok]
  df[[paste0(estimate, "_ci_lower")]] <- lower
  df[[paste0(estimate, "_ci_upper")]] <- upper
  df
}

nma_indirect_study_set <- function(dat, t1, t2, treatments) {
  mediators <- setdiff(treatments, c(t1, t2))
  studies <- character(0)

  for(mm in mediators) {
    e1 <- nma_edge_label(t1, mm)
    e2 <- nma_edge_label(mm, t2)
    idx1 <- which(dat$edge == e1)
    idx2 <- which(dat$edge == e2)
    if(length(idx1) > 0 && length(idx2) > 0) {
      studies <- c(studies, as.character(dat$study_id[idx1]), as.character(dat$study_id[idx2]))
    }
  }

  unique(studies)
}

nma_indirect_evidence_counts <- function(dat, t1, t2, treatments) {
  mediators <- setdiff(treatments, c(t1, t2))
  n_paths <- 0L
  idx_union <- integer(0)

  for(mm in mediators) {
    e1 <- nma_edge_label(t1, mm)
    e2 <- nma_edge_label(mm, t2)
    idx1 <- which(dat$edge == e1)
    idx2 <- which(dat$edge == e2)
    if(length(idx1) > 0 && length(idx2) > 0) {
      n_paths <- n_paths + 1L
      idx_union <- c(idx_union, idx1, idx2)
    }
  }

  idx_union <- unique(idx_union)
  studies <- if(length(idx_union) > 0) unique(dat$study_id[idx_union]) else character(0)

  c(
    indirect_n_paths = as.integer(n_paths),
    indirect_n_studies = as.integer(length(studies)),
    indirect_n_effects = as.integer(length(idx_union))
  )
}

nma_evidence_summary <- function(effects) {
  list(
    n_comparisons_total = nrow(effects),
    n_comparisons_with_direct = sum(!is.na(effects$direct)),
    n_comparisons_with_indirect = sum(!is.na(effects$indirect)),
    n_comparisons_indirect_only = sum(is.na(effects$direct) & !is.na(effects$indirect)),
    n_direct_effects = sum(effects$direct_n_effects, na.rm = TRUE),
    n_indirect_effects = sum(effects$indirect_n_effects, na.rm = TRUE)
  )
}

nma_incoherence_assessment <- function(effects) {
  out <- effects[, c("treatment_1", "treatment_2", "direct", "direct_se", "indirect", "indirect_se")]
  out$incoherence_factor <- out$direct - out$indirect
  out$if_se <- sqrt(pmax(out$direct_se^2 + out$indirect_se^2, 0))

  valid <- is.finite(out$incoherence_factor) & is.finite(out$if_se) & out$if_se > 0
  out$z <- NA_real_
  out$p_value <- NA_real_
  out$ci_lower <- NA_real_
  out$ci_upper <- NA_real_
  if(any(valid)) {
    z <- out$incoherence_factor[valid] / out$if_se[valid]
    out$z[valid] <- z
    out$p_value[valid] <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    zcrit <- stats::qnorm(0.975)
    out$ci_lower[valid] <- out$incoherence_factor[valid] - zcrit * out$if_se[valid]
    out$ci_upper[valid] <- out$incoherence_factor[valid] + zcrit * out$if_se[valid]
  }
  out <- out[, c(
    "treatment_1", "treatment_2",
    "incoherence_factor", "if_se", "z", "p_value", "ci_lower", "ci_upper"
  )]

  z_valid <- out$z[is.finite(out$z)]
  q_if <- if(length(z_valid) > 0) sum(z_valid^2) else NA_real_
  df_if <- length(z_valid)
  p_if <- if(is.finite(q_if) && df_if > 0) stats::pchisq(q_if, df = df_if, lower.tail = FALSE) else NA_real_

  list(
    per_comparison = out,
    global = data.frame(
      Q_incoherence = q_if,
      df = df_if,
      p_value = p_if,
      stringsAsFactors = FALSE
    )
  )
}

nma_node_splitting_assessment <- function(effects) {
  split_tbl <- effects[, c("treatment_1", "treatment_2", "direct", "direct_se", "indirect", "indirect_se")]
  split_tbl$direct_indirect_diff <- split_tbl$direct - split_tbl$indirect
  split_tbl$diff_se <- sqrt(pmax(split_tbl$direct_se^2 + split_tbl$indirect_se^2, 0))

  ok <- is.finite(split_tbl$direct_indirect_diff) & is.finite(split_tbl$diff_se) & split_tbl$diff_se > 0
  split_tbl$z <- NA_real_
  split_tbl$p_value <- NA_real_
  split_tbl$ci_lower <- NA_real_
  split_tbl$ci_upper <- NA_real_
  if(any(ok)) {
    z <- split_tbl$direct_indirect_diff[ok] / split_tbl$diff_se[ok]
    split_tbl$z[ok] <- z
    split_tbl$p_value[ok] <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    zcrit <- stats::qnorm(0.975)
    split_tbl$ci_lower[ok] <- split_tbl$direct_indirect_diff[ok] - zcrit * split_tbl$diff_se[ok]
    split_tbl$ci_upper[ok] <- split_tbl$direct_indirect_diff[ok] + zcrit * split_tbl$diff_se[ok]
  }

  split_tbl <- split_tbl[, c(
    "treatment_1", "treatment_2",
    "direct", "indirect",
    "direct_indirect_diff", "diff_se", "z", "p_value", "ci_lower", "ci_upper"
  )]

  list(
    per_comparison = split_tbl,
    global = {
      zv <- split_tbl$z[is.finite(split_tbl$z)]
      q <- if(length(zv) > 0) sum(zv^2) else NA_real_
      df <- length(zv)
      p <- if(is.finite(q) && df > 0) stats::pchisq(q, df = df, lower.tail = FALSE) else NA_real_
      data.frame(Q_node_split = q, df = df, p_value = p, stringsAsFactors = FALSE)
    }
  )
}

nma_design_label <- function(dat) {
  study_trts <- split(seq_len(nrow(dat)), dat$study_id)
  trt_by_study <- lapply(study_trts, function(idx) {
    paste(sort(unique(c(dat$treatment_1[idx], dat$treatment_2[idx]))), collapse = " + ")
  })
  unname(unlist(trt_by_study[as.character(dat$study_id)]))
}

nma_total_prediction_for_rows <- function(dat, total) {
  lt <- total$league_table
  pred <- rep(NA_real_, nrow(dat))
  for(ii in seq_len(nrow(dat))) {
    t1 <- dat$treatment_1[ii]
    t2 <- dat$treatment_2[ii]
    if(t1 %in% rownames(lt) && t2 %in% colnames(lt)) {
      pred[ii] <- lt[t1, t2]
    }
  }
  pred
}

nma_q_stat <- function(residual, variance) {
  ok <- is.finite(residual) & is.finite(variance) & variance > 0
  if(!any(ok)) {
    return(NA_real_)
  }
  sum((residual[ok]^2) / variance[ok])
}

nma_design_incoherence <- function(dat, total) {
  if(is.null(dat) || nrow(dat) == 0L || is.null(total) || is.null(total$league_table)) {
    empty_decomp <- data.frame(component = character(0), Q = numeric(0),
                               df = integer(0), p_value = numeric(0),
                               stringsAsFactors = FALSE)
    return(list(Q_decomp = empty_decomp, by_design = empty_decomp,
                detach = empty_decomp, heat_matrix = matrix(0, 0, 0)))
  }

  dat$design <- nma_design_label(dat)
  pred <- nma_total_prediction_for_rows(dat, total)
  residual <- dat$effect - pred
  q_total <- nma_q_stat(residual, dat$variance)
  p_network <- length(setdiff(colnames(total$league_table), NULL)) - 1L
  df_total <- max(sum(is.finite(residual) & is.finite(dat$variance) & dat$variance > 0) - p_network, 0L)

  within_rows <- lapply(split(seq_len(nrow(dat)), dat$design), function(idx) {
    ss <- dat[idx, , drop = FALSE]
    edge_idx <- split(seq_len(nrow(ss)), ss$edge)
    q_design <- 0
    df_design <- 0L
    for(edge in names(edge_idx)) {
      jj <- edge_idx[[edge]]
      yy <- ss$effect[jj]
      vv <- ss$variance[jj]
      ok <- is.finite(yy) & is.finite(vv) & vv > 0
      if(sum(ok) < 2L) {
        next
      }
      ww <- 1 / vv[ok]
      mean_edge <- sum(ww * yy[ok]) / sum(ww)
      q_design <- q_design + sum(ww * (yy[ok] - mean_edge)^2)
      df_design <- df_design + sum(ok) - 1L
    }
    data.frame(
      design = ss$design[1L],
      n_studies = length(unique(as.character(ss$study_id))),
      n_effects = nrow(ss),
      Q_within = q_design,
      df = df_design,
      p_value = if(df_design > 0L) stats::pchisq(q_design, df = df_design, lower.tail = FALSE) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  by_design <- do.call(rbind, within_rows)
  q_within <- sum(by_design$Q_within, na.rm = TRUE)
  df_within <- sum(by_design$df, na.rm = TRUE)
  q_between <- if(is.finite(q_total)) max(q_total - q_within, 0) else NA_real_
  df_between <- max(df_total - df_within, 0L)

  Q_decomp <- data.frame(
    component = c("whole_network", "within_designs", "between_designs"),
    Q = c(q_total, q_within, q_between),
    df = c(df_total, df_within, df_between),
    p_value = c(
      if(df_total > 0L && is.finite(q_total)) stats::pchisq(q_total, df_total, lower.tail = FALSE) else NA_real_,
      if(df_within > 0L && is.finite(q_within)) stats::pchisq(q_within, df_within, lower.tail = FALSE) else NA_real_,
      if(df_between > 0L && is.finite(q_between)) stats::pchisq(q_between, df_between, lower.tail = FALSE) else NA_real_
    ),
    stringsAsFactors = FALSE
  )

  detach <- lapply(unique(dat$design), function(des) {
    keep <- dat$design != des
    if(sum(keep) <= p_network) {
      return(data.frame(
        detached_design = des,
        Q_without_design = NA_real_,
        df = NA_integer_,
        p_value = NA_real_,
        delta_Q_between = NA_real_,
        stringsAsFactors = FALSE
      ))
    }
    q_det <- nma_q_stat(residual[keep], dat$variance[keep])
    df_det <- max(sum(keep & is.finite(residual) & is.finite(dat$variance) & dat$variance > 0) - p_network, 0L)
    data.frame(
      detached_design = des,
      Q_without_design = q_det,
      df = df_det,
      p_value = if(df_det > 0L && is.finite(q_det)) stats::pchisq(q_det, df_det, lower.tail = FALSE) else NA_real_,
      delta_Q_between = if(is.finite(q_total) && is.finite(q_det)) q_total - q_det else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  detach <- do.call(rbind, detach)

  designs <- unique(dat$design)
  edges <- unique(dat$edge)
  heat <- matrix(0, nrow = length(designs), ncol = length(edges), dimnames = list(designs, edges))
  for(ii in seq_len(nrow(dat))) {
    if(is.finite(residual[ii]) && is.finite(dat$variance[ii]) && dat$variance[ii] > 0) {
      heat[dat$design[ii], dat$edge[ii]] <- heat[dat$design[ii], dat$edge[ii]] +
        (residual[ii]^2) / dat$variance[ii]
    }
  }

  list(
    Q_decomp = Q_decomp,
    by_design = by_design,
    detach = detach,
    heat_matrix = heat
  )
}

nma_contribution_matrix <- function(direct, treatments, reference, control = list()) {
  direct <- direct[is.finite(direct$direct_se) & direct$direct_se > 0, , drop = FALSE]
  if(nrow(direct) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }

  basic <- setdiff(treatments, reference)
  p <- length(basic)
  if(p == 0) {
    out <- matrix(100, nrow = 1, ncol = 1)
    rownames(out) <- direct$edge[1]
    colnames(out) <- direct$edge[1]
    return(out)
  }

  split_edge <- strsplit(direct$edge, " vs ", fixed = TRUE)
  t1 <- vapply(split_edge, `[`, character(1), 1)
  t2 <- vapply(split_edge, `[`, character(1), 2)

  A <- matrix(0, nrow = nrow(direct), ncol = p)
  colnames(A) <- basic
  for(ii in seq_len(nrow(direct))) {
    i1 <- match(t1[ii], basic)
    i2 <- match(t2[ii], basic)
    if(!is.na(i1)) A[ii, i1] <- -1
    if(!is.na(i2)) A[ii, i2] <- 1
  }

  w <- 1 / (direct$direct_se^2)
  use_sparse <- isTRUE(control$use_sparse)
  if(use_sparse) {
    As <- Matrix::Matrix(A, sparse = TRUE)
    XtWX <- as.matrix(Matrix::crossprod(As, As * w))
  } else {
    XtWX <- crossprod(A, A * w)
  }
  XtWX_inv <- tryCatch(solve(XtWX), error = function(e) {
    ee <- eigen(XtWX, symmetric = TRUE)
    val <- ee$values
    vec <- ee$vectors
    keep <- val > (max(val) * .Machine$double.eps * 100)
    if(!any(keep)) {
      matrix(0, nrow = nrow(XtWX), ncol = ncol(XtWX))
    } else {
      vec[, keep, drop = FALSE] %*%
        diag(1 / val[keep], nrow = sum(keep)) %*%
        t(vec[, keep, drop = FALSE])
    }
  })
  if(use_sparse) {
    As <- Matrix::Matrix(A, sparse = TRUE)
    H <- XtWX_inv %*% as.matrix(Matrix::crossprod(As, Matrix::Diagonal(x = w)))
  } else {
    H <- XtWX_inv %*% crossprod(A, diag(w, nrow = length(w)))
  }

  comb <- t(utils::combn(treatments, 2))
  comp_names <- apply(comb, 1, function(x) paste0(x[1], " vs ", x[2]))
  contrib <- matrix(NA_real_, nrow = nrow(comb), ncol = nrow(direct))
  rownames(contrib) <- comp_names
  colnames(contrib) <- direct$edge

  row_fn <- function(ii) {
    cvec <- numeric(p)
    j1 <- match(comb[ii, 1], basic)
    j2 <- match(comb[ii, 2], basic)
    if(!is.na(j1)) cvec[j1] <- -1
    if(!is.na(j2)) cvec[j2] <- 1

    g <- as.numeric(cvec %*% H)
    info <- (g^2) * w
    s_info <- sum(info)
    if(is.finite(s_info) && s_info > 0) {
      100 * info / s_info
    } else {
      rep(NA_real_, ncol(contrib))
    }
  }

  workers <- tryCatch(as.integer(control$parallel), error = function(e) 1L)
  if(!is.finite(workers) || workers < 1L) {
    workers <- 1L
  }
  if(workers > 1L && nrow(comb) > 1L && .Platform$OS.type == "unix") {
    rows <- parallel::mclapply(seq_len(nrow(comb)), row_fn, mc.cores = workers)
    for(ii in seq_len(nrow(comb))) {
      contrib[ii, ] <- as.numeric(rows[[ii]])
    }
  } else {
    for(ii in seq_len(nrow(comb))) {
      contrib[ii, ] <- as.numeric(row_fn(ii))
    }
  }
  contrib
}

nma_contribution_decomposition <- function(direct, effects, dat, treatments, reference,
                                           control = list(), contribution_matrix = NULL) {
  contrib <- contribution_matrix
  if(is.null(contrib)) {
    contrib <- nma_contribution_matrix(
      direct = direct,
      treatments = treatments,
      reference = reference,
      control = control
    )
  }
  if(nrow(contrib) == 0 || ncol(contrib) == 0) {
    return(list(
      by_edge = contrib,
      by_edge_block = data.frame(
        treatment_1 = character(0),
        treatment_2 = character(0),
        source_edge = character(0),
        effect_percentage = numeric(0),
        stringsAsFactors = FALSE
      ),
      by_study = data.frame(
        treatment_1 = character(0),
        treatment_2 = character(0),
        source_edge = character(0),
        study = character(0),
        effect_percentage = numeric(0),
        source_effective_information = numeric(0),
        weighted_effective_information = numeric(0),
        stringsAsFactors = FALSE
      ),
      study_summary = data.frame(
        treatment_1 = character(0),
        treatment_2 = character(0),
        study = character(0),
        total_study_percentage = numeric(0),
        weighted_effective_information = numeric(0),
        stringsAsFactors = FALSE
      ),
      effective_information = list(
        by_edge = data.frame(
          source_edge = character(0),
          n_studies = integer(0),
          n_effects = integer(0),
          sum_inverse_variance = numeric(0),
          effective_information = numeric(0),
          stringsAsFactors = FALSE
        ),
        by_edge_study = data.frame(
          source_edge = character(0),
          study = character(0),
          n_effects = integer(0),
          sum_inverse_variance = numeric(0),
          effective_information = numeric(0),
          stringsAsFactors = FALSE
        ),
        by_comparison = data.frame(
          treatment_1 = character(0),
          treatment_2 = character(0),
          weighted_effective_information = numeric(0),
          stringsAsFactors = FALSE
        )
      ),
      by_comparison_summary = data.frame(
        treatment_1 = character(0),
        treatment_2 = character(0),
        weighted_effective_information = numeric(0),
        stringsAsFactors = FALSE
      )
    ))
  }

  edge_idx <- split(seq_len(nrow(dat)), dat$edge)
  edge_effective <- lapply(names(edge_idx), function(edge) {
    idx <- edge_idx[[edge]]
    wi <- 1 / dat$variance[idx]
    wi <- wi[is.finite(wi) & wi > 0]
    sum_w <- sum(wi)
    sum_w2 <- sum(wi^2)
    eff <- if(is.finite(sum_w) && is.finite(sum_w2) && sum_w2 > 0) (sum_w^2) / sum_w2 else NA_real_
    data.frame(
      source_edge = edge,
      n_studies = length(unique(as.character(dat$study_id[idx]))),
      n_effects = length(idx),
      sum_inverse_variance = sum_w,
      effective_information = eff,
      stringsAsFactors = FALSE
    )
  })
  edge_effective <- do.call(rbind, edge_effective)
  edge_study_effective <- lapply(names(edge_idx), function(edge) {
    idx <- edge_idx[[edge]]
    studies <- as.character(dat$study_id[idx])
    wi <- 1 / dat$variance[idx]
    keep <- is.finite(wi) & wi > 0 & !is.na(studies)
    studies <- studies[keep]
    wi <- wi[keep]
    if(length(wi) == 0L) {
      return(NULL)
    }
    sp <- split(wi, studies)
    do.call(rbind, lapply(names(sp), function(st) {
      ws <- sp[[st]]
      sw <- sum(ws)
      sw2 <- sum(ws^2)
      eff <- if(is.finite(sw) && is.finite(sw2) && sw2 > 0) (sw^2) / sw2 else NA_real_
      data.frame(
        source_edge = edge,
        study = st,
        n_effects = length(ws),
        sum_inverse_variance = sw,
        effective_information = eff,
        stringsAsFactors = FALSE
      )
    }))
  })
  edge_study_effective <- edge_study_effective[!vapply(edge_study_effective, is.null, logical(1))]
  edge_study_effective <- if(length(edge_study_effective) == 0L) {
    data.frame(
      source_edge = character(0),
      study = character(0),
      n_effects = integer(0),
      sum_inverse_variance = numeric(0),
      effective_information = numeric(0),
      stringsAsFactors = FALSE
    )
  } else {
    do.call(rbind, edge_study_effective)
  }

  by_edge_block <- lapply(seq_len(nrow(contrib)), function(ii) {
    trt_pair <- strsplit(rownames(contrib)[ii], " vs ", fixed = TRUE)[[1L]]
    data.frame(
      treatment_1 = trt_pair[1L],
      treatment_2 = trt_pair[2L],
      source_edge = colnames(contrib),
      effect_percentage = as.numeric(contrib[ii, ]),
      stringsAsFactors = FALSE
    )
  })
  by_edge_block <- do.call(rbind, by_edge_block)
  by_edge_block <- by_edge_block[is.finite(by_edge_block$effect_percentage), , drop = FALSE]
  by_edge_block <- merge(by_edge_block, edge_effective, by = "source_edge", all.x = TRUE)
  by_edge_block$weighted_effective_information <- by_edge_block$effect_percentage * by_edge_block$effective_information / 100

  by_study <- lapply(seq_len(nrow(contrib)), function(ii) {
    trt_pair <- strsplit(rownames(contrib)[ii], " vs ", fixed = TRUE)[[1L]]
    trt1 <- trt_pair[1L]
    trt2 <- trt_pair[2L]
    comp_weight <- contrib[ii, , drop = FALSE]
    comp_rows <- list()
    for(edge in names(comp_weight)) {
      w_edge <- comp_weight[[edge]]
      if(!is.finite(w_edge) || w_edge <= 0) {
        next
      }
      idx <- edge_idx[[edge]]
      if(length(idx) == 0L) next
      wi <- 1 / dat$variance[idx]
      studies <- as.character(dat$study_id[idx])
      study_weights <- tapply(wi, studies, sum, na.rm = TRUE)
      total_w <- sum(study_weights, na.rm = TRUE)
      if(!is.finite(total_w) || total_w <= 0) next
      study_share <- (study_weights / total_w) * w_edge
      for(st in names(study_share)) {
        comp_rows[[length(comp_rows) + 1L]] <- data.frame(
          treatment_1 = trt1,
          treatment_2 = trt2,
          source_edge = edge,
          study = st,
          effect_percentage = as.numeric(study_share[[st]]),
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, comp_rows)
  })
  by_study <- by_study[!vapply(by_study, is.null, logical(1))]
  by_study <- if(length(by_study) == 0L) {
    by_study <- data.frame(
      treatment_1 = character(0),
      treatment_2 = character(0),
      source_edge = character(0),
      study = character(0),
      effect_percentage = numeric(0),
      stringsAsFactors = FALSE
    )
  } else {
    do.call(rbind, by_study)
  }
  if(nrow(by_study) == 0L) {
    by_comparison_summary <- unique(by_edge_block[, c("treatment_1", "treatment_2"), drop = FALSE])
    by_comparison_summary$weighted_effective_information <- NA_real_
    return(list(
      by_edge = contrib,
      by_edge_block = by_edge_block,
      by_study = by_study,
      study_summary = data.frame(
        treatment_1 = character(0),
        treatment_2 = character(0),
        study = character(0),
        total_study_percentage = numeric(0),
        weighted_effective_information = numeric(0),
        stringsAsFactors = FALSE
      ),
      effective_information = list(
        by_edge = edge_effective,
        by_edge_study = edge_study_effective,
        by_comparison = by_comparison_summary
      ),
      by_comparison_summary = by_comparison_summary
    ))
  }
  by_study$effect_percentage <- as.numeric(by_study$effect_percentage)
  by_study <- merge(
    by_study,
    edge_study_effective[, c("source_edge", "study", "effective_information"), drop = FALSE],
    by = c("source_edge", "study"),
    all.x = TRUE
  )
  names(by_study)[names(by_study) == "effective_information"] <- "source_effective_information"
  by_study$weighted_effective_information <- by_study$effect_percentage * by_study$source_effective_information / 100
  by_study <- by_study[order(by_study$treatment_1, by_study$treatment_2, -by_study$effect_percentage), , drop = FALSE]

  by_study_summary <- stats::aggregate(
    cbind(effect_percentage, weighted_effective_information) ~ treatment_1 + treatment_2 + study,
    data = by_study,
    FUN = sum
  )
  names(by_study_summary)[names(by_study_summary) == "effect_percentage"] <- "total_study_percentage"
  by_comparison_summary <- stats::aggregate(
    weighted_effective_information ~ treatment_1 + treatment_2,
    data = by_study,
    FUN = sum
  )

  list(
    by_edge = contrib,
    by_edge_block = by_edge_block,
    by_study = by_study,
    study_summary = by_study_summary,
    effective_information = list(
      by_edge = edge_effective,
      by_edge_study = edge_study_effective,
      by_comparison = by_comparison_summary
    ),
    by_comparison_summary = by_comparison_summary
  )
}

nma_prediction_design <- function(fit_obj, newdata, treatment_1 = "treatment_1", treatment_2 = "treatment_2") {
  if(!inherits(fit_obj, "nma_mars")) {
    stop("fit_obj must be a fitted object returned by network_meta()")
  }
  if(!is.data.frame(newdata)) {
    stop("newdata must be a data frame")
  }
  if(!(treatment_1 %in% names(newdata)) || !(treatment_2 %in% names(newdata))) {
    stop("newdata must include treatment_1 and treatment_2 columns")
  }

  term_names <- if(!is.null(fit_obj$fit_coefficients$term)) {
    fit_obj$fit_coefficients$term
  } else {
    colnames(fit_obj$fit$design_matrix)
  }
  if(length(term_names) == 0L) {
    return(matrix(0, nrow = nrow(newdata), ncol = 0))
  }
  term_names <- unique(term_names)

  d_terms <- term_names[startsWith(term_names, "d_")]
  fixed_terms <- setdiff(term_names, d_terms)

  design <- matrix(0, nrow = nrow(newdata), ncol = length(term_names))
  colnames(design) <- term_names
  trt1 <- as.character(newdata[[treatment_1]])
  trt2 <- as.character(newdata[[treatment_2]])

  if(length(d_terms) > 0L) {
    for(ii in seq_along(d_terms)) {
      trt <- sub("^d_", "", d_terms[ii])
      design[, d_terms[ii]] <- as.numeric(trt2 == trt) - as.numeric(trt1 == trt)
    }
  }

  if(length(fixed_terms) > 0L) {
    fixed_formula <- stats::as.formula(paste0("~ -1 + ", paste(fixed_terms, collapse = " + ")))
    fixed_data <- newdata
    for(fx in fixed_terms) {
      if(!fx %in% names(fixed_data)) {
        fixed_data[[fx]] <- NA_real_
      }
    }
    mm <- tryCatch(stats::model.matrix(fixed_formula, fixed_data), error = function(e) NULL)
    if(is.null(mm)) {
      stop("Could not construct fixed-effect model matrix from fitted terms: ", paste(fixed_terms, collapse = ", "))
    }
    if(nrow(mm) != nrow(newdata)) {
      stop("newdata must provide finite values for all fitted moderator/fixed-effect terms.")
    }
    keep_terms <- intersect(colnames(mm), fixed_terms)
    if(length(keep_terms) == 0L) {
      stop("newdata must provide finite values for all fitted moderator/fixed-effect terms.")
    }
    mm <- as.matrix(mm[, keep_terms, drop = FALSE])
    for(j in seq_len(ncol(mm))) {
      cn <- colnames(mm)[j]
      if(cn %in% colnames(design)) {
        design[, cn] <- mm[, j]
      }
    }
  }

  design <- design[, term_names, drop = FALSE]
  if(any(!is.finite(design))) {
    stop("newdata must provide finite values for all fitted moderator/fixed-effect terms.")
  }
  design
}

#' Predict treatment contrasts from a fitted network_meta model
#'
#' @param object A fitted \code{nma_mars} object.
#' @param newdata Data frame containing \code{treatment_1} and \code{treatment_2}
#'   columns for contrasts to predict.
#' @param se.fit Logical; if TRUE, returns an approximate prediction standard error.
#' @param interval Type of interval; one of \code{"none"}, \code{"confidence"},
#'   or \code{"prediction"}. Prediction intervals add the fitted model's
#'   between-study variance estimate to the contrast variance.
#' @param level Confidence level for intervals.
#' @param treatment_1,treatment_2 Column names used in \code{newdata}.
#' @param ... Unused.
#'
#' @return Data frame with predicted contrast estimates and optional uncertainty.
#' @examples
#' \donttest{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' predict(
#'   nma_fit,
#'   data.frame(treatment_1 = "A", treatment_2 = "C"),
#'   interval = "confidence"
#' )
#' }
#'
#' @export
predict.nma_mars <- function(object, newdata,
                             se.fit = FALSE,
                             interval = c("none", "confidence", "prediction"),
                             level = 0.95,
                             treatment_1 = "treatment_1",
                             treatment_2 = "treatment_2",
                             ...) {
  interval <- match.arg(interval)
  if(!inherits(object, "nma_mars")) {
    stop("object must be a fitted object returned by network_meta().")
  }
  if(!is.data.frame(newdata)) {
    stop("newdata must be a data frame")
  }

  X <- nma_prediction_design(fit_obj = object, newdata = newdata, treatment_1 = treatment_1, treatment_2 = treatment_2)
  beta <- if(!is.null(object$fit_coefficients) && nrow(object$fit_coefficients) > 0L) {
    stats::setNames(object$fit_coefficients$estimate, object$fit_coefficients$term)
  } else {
    NULL
  }
  if(is.null(beta)) {
    stop("No fixed effect coefficients available for prediction.")
  }
  beta <- beta[colnames(X)]
  beta[!is.finite(beta)] <- 0
  est <- as.numeric(X %*% as.numeric(beta))

  se <- rep(NA_real_, nrow(newdata))
  pred_df <- rep(Inf, nrow(newdata))
  if(isTRUE(se.fit)) {
    robust <- object$fit$robust
    vc <- if(!is.null(robust[["vcov"]])) robust[["vcov"]] else object$fit$varcov_beta
    if(!is.null(vc) && all(dim(vc) == c(ncol(X), ncol(X)))) {
      se <- sqrt(pmax(diag(X %*% vc %*% t(X)), 0))
      if(!is.null(robust[["internals"]])) {
        pred_df <- robust_df_for_contrasts(
          robust$internals, X, method = robust$inference,
          n_clusters = robust$n_clusters, n_coefficients = robust$n_coefficients
        )
      }
    }
  }

  out <- data.frame(
    treatment_1 = as.character(newdata[[treatment_1]]),
    treatment_2 = as.character(newdata[[treatment_2]]),
    estimate = est,
    se = se,
    df = pred_df,
    stringsAsFactors = FALSE
  )

  if(interval != "none" && isTRUE(se.fit)) {
    z <- ifelse(is.infinite(pred_df), stats::qnorm((1 + level) / 2),
                stats::qt((1 + level) / 2, df = pred_df))
    interval_se <- se
    if(interval == "prediction") {
      tau2 <- nma_prediction_tau2(object)
      interval_se <- sqrt(pmax(se^2 + tau2, 0))
      out$prediction_se <- interval_se
      out$tau2_prediction <- tau2
    }
    out$lower <- est - z * interval_se
    out$upper <- est + z * interval_se
  }
  out
}

nma_prediction_tau2 <- function(object) {
  tau_tbl <- object$heterogeneity_summary$tau2
  if(is.null(tau_tbl) || !is.data.frame(tau_tbl) || !("tau2" %in% names(tau_tbl))) {
    return(0)
  }
  tau2 <- as.numeric(tau_tbl$tau2)
  tau2 <- tau2[is.finite(tau2) & tau2 >= 0]
  if(length(tau2) == 0L) {
    return(0)
  }
  mean(tau2)
}

#' Prediction intervals for all network treatment contrasts
#'
#' @param object A fitted \code{nma_mars} object; for `summary()`, a prediction-interval result.
#' @param level Prediction interval level.
#'
#' @return A data frame with total network effects, standard errors, the
#'   between-study variance used for prediction, and prediction interval bounds.
#'   It inherits from `nma_prediction_intervals` and `data.frame`. The default
#'   printout shows the contrast, mean-effect SE, prediction SE and interval.
#'   Shared prediction targets, prediction variances and degrees of freedom are
#'   printed once above the rows; varying values remain in columns. All original
#'   columns and full precision are retained. `print(x, detailed=TRUE)` shows
#'   every stored column, including alternate names for interval bounds.
#'   The same display applies to coherent-model `predict(..., interval="prediction")`.
#' @param x A prediction-interval result.
#' @param digits Number of decimal places, from 1 to 22.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param detailed Show all stored columns instead of the compact display.
#' @param row.names Display data-frame row names; default `FALSE`.
#' @param ... Additional arguments forwarded to [print.data.frame()].
#' @details `tau2_prediction` is the variance added for the selected new random
#'   units. It can vary by contrast or stratum, particularly with unstructured
#'   heterogeneity. It is collapsed only when exactly equal in every row, before
#'   display rounding. Prediction intervals describe true effects in new random
#'   units, not individual patient outcomes. `summary(x, digits=)` records display
#'   precision without modifying numerical results.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_prediction_intervals(nma_fit)
#' }
#'
#' @export
network_prediction_intervals <- function(object, level = 0.95) {
  if(inherits(object, "nma_coherent")) {
    ans <- stats::predict(object, object$effects, se.fit=TRUE, interval="prediction", level=level)
    ans$prediction_lower <- ans$lower; ans$prediction_upper <- ans$upper
    return(ans)
  }
  if(!inherits(object, "nma_mars")) {
    stop("object must be a fitted object returned by network_meta().")
  }
  if(!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
     level <= 0 || level >= 1) {
    stop("level must be a numeric value in (0, 1).")
  }
  effects <- object$effects[, c("treatment_1", "treatment_2", "total", "total_se"), drop = FALSE]
  tau2 <- nma_prediction_tau2(object)
  if("total_df" %in% names(object$effects)) effects$total_df <- object$effects$total_df
  z <- if("total_df" %in% names(effects)) {
    ifelse(is.infinite(effects$total_df), stats::qnorm((1 + level) / 2),
           stats::qt((1 + level) / 2, df = effects$total_df))
  } else {
    stats::qnorm((1 + level) / 2)
  }
  effects$tau2_prediction <- tau2
  effects$prediction_se <- sqrt(pmax(effects$total_se^2 + tau2, 0))
  effects$prediction_lower <- effects$total - z * effects$prediction_se
  effects$prediction_upper <- effects$total + z * effects$prediction_se
  nma_prediction_result(effects,level)
}


nma_prediction_result <- function(x,level,identifiers=character(),
                                  contrast_cols=c("treatment_1","treatment_2")) {
  class(x) <- c("nma_prediction_intervals","data.frame")
  attr(x,"interval_level") <- level
  attr(x,"identifier_cols") <- unique(identifiers)
  attr(x,"contrast_cols") <- contrast_cols
  x
}

#' @rdname network_prediction_intervals
#' @export
print.nma_prediction_intervals <- function(x,...,digits=getOption("digits"),
                                          detailed=FALSE,row.names=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits",exact=TRUE)))
    digits <- attr(x,"display_digits",exact=TRUE)
  if(missing(detailed) && !is.null(attr(x,"display_detailed",exact=TRUE)))
    detailed <- attr(x,"display_detailed",exact=TRUE)
  digits <- nma_validate_digits(digits)
  detailed <- nma_validate_design_detail(detailed)
  shown <- x; class(shown) <- "data.frame"
  level <- attr(x,"interval_level",exact=TRUE)
  cat("Network prediction intervals",
      if(!is.null(level)) paste0(" (",100*level,"%)") else "", "\n",
      "Question: What true treatment effect could occur in new random units?\n",
      "Prediction intervals are descriptive; no additional null-hypothesis test.\n",sep="")
  if(!detailed) {
    aliases <- c(total="estimate",total_se="se",total_df="df")
    for(nm in names(aliases)) if(nm %in% names(shown) && !aliases[[nm]] %in% names(shown))
      names(shown)[names(shown)==nm] <- aliases[[nm]]
    if(!"lower" %in% names(shown)) shown$lower <- shown$prediction_lower
    if(!"upper" %in% names(shown)) shown$upper <- shown$prediction_upper
    for(nm in intersect(c("prediction_target","tau2_prediction","df"),names(shown))) {
      value <- shown[[nm]]
      if(length(value)>0L && length(unique(value))==1L) {
        label <- switch(nm,prediction_target="Prediction target",tau2_prediction="Added prediction variance (tau2_prediction)",df="Degrees of freedom")
        text <- if(is.numeric(value)) nma_format_numeric(value[1],digits) else as.character(value[1])
        cat(label,": ",text,"\n",sep="")
        shown[[nm]] <- NULL
      }
    }
    pair <- attr(x,"contrast_cols",exact=TRUE)
    if(is.null(pair)) pair <- c("treatment_1","treatment_2")
    ids <- attr(x,"identifier_cols",exact=TRUE)
    columns <- intersect(unique(c(pair,ids,"estimate","se","prediction_se","lower","upper",
                                   "prediction_target","tau2_prediction","df")),names(shown))
    shown <- shown[,columns,drop=FALSE]
    if(all(pair %in% names(shown))) {
      contrast <- paste(shown[[pair[2]]],shown[[pair[1]]],sep=" - ")
      shown <- cbind(data.frame(contrast=contrast),shown[,setdiff(names(shown),pair),drop=FALSE])
    }
    cat("se = uncertainty in the average effect; prediction_se includes added variance.\n",
        "lower/upper = prediction limits.\n",sep="")
  }
  cat("\n")
  print(nma_format_output_table(shown,digits,preserve=attr(x,"identifier_cols",exact=TRUE)),
        ...,row.names=row.names)
  invisible(x)
}

#' @rdname network_prediction_intervals
#' @export
summary.nma_prediction_intervals <- function(object,...,digits=getOption("digits"),detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

nma_format_number <- function(x, digits = 2) {
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out[!ok] <- NA_character_
  out
}

#' Create a formatted league table from a fitted network meta-analysis
#'
#' @param object A fitted \code{nma_mars} object.
#' @param seq Optional treatment order for rows and columns.
#' @param ci Logical; if \code{TRUE}, include confidence limits in each cell.
#' @param backtransf Logical; if \code{TRUE}, exponentiate estimates and
#'   intervals, useful for log odds ratios, log risk ratios, and log hazard
#'   ratios.
#' @param digits Number of decimal places.
#' @param text_NA Text used for unavailable cells.
#' @param bracket Length-two character vector used around confidence intervals.
#' @param separator Separator placed between lower and upper confidence limits.
#'
#' @return A character matrix with one row and column per treatment. For a
#'   coherent model with multiple strata, a named list of such matrices.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_league_table(nma_fit)
#' }
#'
#' @export
network_league_table <- function(object,
                                 seq = NULL,
                                 ci = TRUE,
                                 backtransf = FALSE,
                                 digits = 2,
                                 text_NA = ".",
                                 bracket = c("[", "]"),
                                 separator = ", ") {
  if(inherits(object,"nma_coherent") && length(object$league_tables)>1L) {
    return(lapply(object$league_tables,function(tab) {
      x <- object
      for(nm in names(tab)) x[[nm]] <- tab[[nm]]
      class(x) <- "nma_mars"
      network_league_table(x,seq,ci,backtransf,digits,text_NA,bracket,separator)
    }))
  }
  if(!inherits(object, "nma_mars")) {
    stop("object must be a fitted object returned by network_meta().")
  }
  trts <- object$treatments
  if(is.null(seq)) {
    seq <- trts
  }
  if(!all(seq %in% trts)) {
    stop("seq must contain only treatments in object$treatments.")
  }
  est <- object$league_table[seq, seq, drop = FALSE]
  lower <- object$league_table_ci_lower[seq, seq, drop = FALSE]
  upper <- object$league_table_ci_upper[seq, seq, drop = FALSE]
  if(isTRUE(backtransf)) {
    est <- exp(est)
    lower <- exp(lower)
    upper <- exp(upper)
  }

  out <- matrix(text_NA, nrow = length(seq), ncol = length(seq), dimnames = list(seq, seq))
  for(ii in seq_along(seq)) {
    for(jj in seq_along(seq)) {
      if(ii == jj) {
        out[ii, jj] <- "-"
      } else if(is.finite(est[ii, jj])) {
        val <- nma_format_number(est[ii, jj], digits = digits)
        if(isTRUE(ci) && is.finite(lower[ii, jj]) && is.finite(upper[ii, jj])) {
          val <- paste0(
            val, " ",
            bracket[1L],
            nma_format_number(lower[ii, jj], digits = digits),
            separator,
            nma_format_number(upper[ii, jj], digits = digits),
            bracket[2L]
          )
        }
        out[ii, jj] <- val
      }
    }
  }
  out
}

nma_get_model_data <- function(object) {
  dat <- object$fit$data
  if(is.null(dat) && !is.null(object$fit$fit)) {
    dat <- object$fit$fit$data
  }
  dat
}

nma_bias_covariance <- function(object, n) {
  f<-object$fit
  V<-if(!is.null(f$V)) f$V else if(!is.null(f$invPsi)) solve(as.matrix(f$invPsi)) else f$sampling_covariance
  if(is.null(V)) stop("Network bias analysis requires the fitted covariance.")
  V<-as.matrix(V)
  if(!identical(dim(V),c(n,n)) || any(!is.finite(V)) || !isSymmetric(V,tol=1e-10))
    stop("Network covariance does not match fitted data.")
  if(is.null(tryCatch(chol(V),error=function(e) NULL))) stop("Network covariance must be positive definite.")
  V
}

nma_bias_mean_design <- function(object, dat, center) {
  if(center=="network") return(as.matrix(object$fit$design_matrix))
  strata<-dat[,c("treatment_1","treatment_2"),drop=FALSE]
  source<-dat
  if(!is.null(object$refit_args$data)) {
    source<-object$refit_args$data
    ids<-nma_observation_ids(source,object$refit_args$observation_id)
    ix<-match(dat$.observation_id,ids)
    if(anyNA(ix)) stop("Network stratum metadata do not match observation IDs.")
    source<-source[ix,,drop=FALSE]
    fields<-unique(c(object$refit_args$outcome,object$refit_args$time))
    if(length(fields)) strata<-cbind(strata,source[,fields,drop=FALSE])
  }
  group<-do.call(interaction,c(strata,list(drop=TRUE)))
  X<-model.matrix(~0+group)
  mods<-object$moderators
  if(length(mods)) {
    if(!all(mods %in% names(source))) stop("Network moderator metadata are unavailable for direct centering.")
    M<-model.matrix(~.,source[,mods,drop=FALSE])
    X<-cbind(X,M[,colnames(M)!="(Intercept)",drop=FALSE])
  }
  X
}

nma_network_center_by_edge <- function(object, dat, center = c("network", "direct")) {
  center<-match.arg(center)
  X<-nma_bias_mean_design(object,dat,center)
  if(center=="network") return(as.numeric(X %*% object$fit$beta_r))
  W<-solve(nma_bias_covariance(object,nrow(dat)))
  as.numeric(X %*% solve(crossprod(X,W%*%X),crossprod(X,W%*%dat$effect)))
}

nma_funnel_data <- function(object, center = c("network", "direct"), comparison_adjusted = TRUE) {
  center <- match.arg(center)
  dat <- nma_get_model_data(object)
  if(is.null(dat) || nrow(dat) == 0L) {
    stop("object does not contain fitted contrast-level data.")
  }
  out <- data.frame(
    study = as.character(dat$study_id),
    treatment_1 = as.character(dat$treatment_1),
    treatment_2 = as.character(dat$treatment_2),
    comparison = nma_edge_label(dat$treatment_1, dat$treatment_2),
    effect = as.numeric(dat$effect),
    variance = as.numeric(dat$variance),
    stringsAsFactors = FALSE
  )
  out$se <- sqrt(pmax(out$variance, 0))
  out$center <- if(isTRUE(comparison_adjusted)) {
    nma_network_center_by_edge(object, dat, center = center)
  } else {
    0
  }
  out$adjusted_effect <- out$effect - out$center
  out$precision <- 1 / out$se
  out
}

#' Comparison-adjusted funnel plot for network meta-analysis
#'
#' @param object A fitted \code{nma_mars} object.
#' @param center Center each direct comparison around \code{"network"} total
#'   estimates or \code{"direct"} direct estimates.
#' @param comparison_adjusted Logical; if \code{TRUE}, subtract the chosen
#'   comparison-specific center before plotting.
#' @param level Sampling-guide level in (0,1). Guides are plus/minus the normal
#'   quantile times sampling SE; they omit heterogeneity and center uncertainty.
#' @param xlab,ylab,main Plot labels.
#' @param pch,col Point symbol and color.
#' @param trim_fill Must be FALSE. Ordinary trim-and-fill is unsupported for
#'   dependent network contrasts; use comparison-adjusted funnels and [network_bias_test()].
#' @param ... Additional arguments passed to \code{\link[graphics]{plot}}.
#'
#' @details Guides are descriptive sampling-SE lines, not simultaneous intervals
#'   or a test for missing evidence. Network centers use row-specific fitted
#'   predictions; direct centers use comparison/outcome/time strata and moderators.
#'   Prespecify meaningful contrast directions and assess effect-measure suitability.
#' @return Invisibly returns effects, sampling SEs, chosen centers and adjusted effects.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_funnel_plot(nma_fit)
#' }
#'
#' @export
network_funnel_plot <- function(object,
                                center = c("network", "direct"),
                                comparison_adjusted = TRUE,
                                level = 0.95,
                                xlab = NULL,
                                ylab = "Standard error",
                                main = "Comparison-adjusted funnel plot",
                                pch = 19,
                                col = "gray30",
                                trim_fill = FALSE,
                                ...) {
  if(!inherits(object, "nma_mars")) {
    stop("object must be a fitted object returned by network_meta().")
  }
  pb_flag(trim_fill,"trim_fill")
  if(trim_fill) stop("Trim-and-fill is unsupported for network models; use network_bias_test and comparison-adjusted funnels")
  pb_flag(comparison_adjusted,"comparison_adjusted")
  pb_scalar(level,"level",0,1,strict=TRUE)
  dat <- nma_funnel_data(object, center = center, comparison_adjusted = comparison_adjusted)
  x <- dat$adjusted_effect
  y <- dat$se
  if(is.null(xlab)) {
    xlab <- if(isTRUE(comparison_adjusted)) "Comparison-adjusted effect" else "Effect"
  }
  graphics::plot(x, y, xlab = xlab, ylab = ylab, main = main, pch = pch, col = col, ...)
  graphics::abline(v = 0, lty = 2, col = "gray50")
  ok <- is.finite(y)
  if(any(ok)) {
    se_grid <- seq(0, max(y[ok], na.rm = TRUE), length.out = 100L)
    z <- stats::qnorm((1 + level) / 2)
    graphics::lines(z * se_grid, se_grid, lty = 3, col = "gray60")
    graphics::lines(-z * se_grid, se_grid, lty = 3, col = "gray60")
  }
  invisible(dat)
}

#' Small-study asymmetry test for network meta-analysis
#'
#' Fits effects jointly on sampling SE and the network mean design (or direct
#' comparison/outcome/time strata). Uses fitted total covariance for GLS and
#' study-cluster CR1 covariance with G-1 t inference. The comparison-based intercept row
#' is the sampling-SE coefficient, equivalent to an asymmetry intercept on the
#' standardized scale. Comparison centers are estimated jointly, not treated
#' as known offsets. Parent covariance is held fixed. More studies than fitted
#' regression parameters are required. Cross-study covariance is unsupported.
#' A shared asymmetry slope requires prespecified meaningful contrast directions.
#' Effect-SE coupling can produce artefactual asymmetry for some effect measures.
#' Fewer than ten independent studies and little SE variation are flagged in
#' diagnostics; ten is a rule of thumb, not a reliability guarantee. Asymmetry
#' does not establish publication bias, and nonsignificance does not exclude it.
#'
#' @param object A fitted \code{nma_mars} object.
#' @param center Centering method for comparison adjustment; \code{"network"}
#'   uses the fitted network mean design; \code{"direct"} uses comparison and stratum means.
#' @param comparison_adjusted Logical; if \code{TRUE}, jointly estimate the chosen
#'   mean design with the asymmetry coefficient. Otherwise fit a common mean.
#'
#' @return A list with GLS coefficients, study-cluster CR1 covariance, G-1
#'   degrees of freedom, sampling-SE asymmetry coefficient in intercept, fitted
#'   design/data, conditional_covariance=TRUE and interpretation diagnostics.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' network_bias_test(nma_fit)
#' }
#'
#' @export
network_bias_test <- function(object,
                              center = c("network", "direct"),
                              comparison_adjusted = TRUE) {
  if(!inherits(object,"nma_mars")) stop("object must be a fitted nma_mars object.")
  center<-match.arg(center)
  pb_flag(comparison_adjusted,"comparison_adjusted")
  raw<-nma_get_model_data(object)
  dat<-nma_funnel_data(object,center,comparison_adjusted)
  if(any(!is.finite(dat$effect)) || any(!is.finite(dat$se)) || any(dat$se<=0))
    stop("Network bias data must have finite effects and positive sampling SEs.")
  n<-nrow(dat)
  V<-nma_bias_covariance(object,n)
  group<-as.character(dat$study)
  if(any(V[outer(group,group,"!=")]!=0)) stop("Cross-study covariance is unsupported.")
  means<-if(comparison_adjusted) nma_bias_mean_design(object,raw,center) else matrix(1,n,1)
  X<-cbind("(Intercept)"=dat$se,means)
  if(nrow(X)!=n || qr(X)$rank<ncol(X)) stop("Network asymmetry and mean design are not jointly estimable.")
  W<-solve(V);bread<-solve(crossprod(X,W%*%X))
  beta<-as.numeric(bread%*%crossprod(X,W%*%dat$effect))
  residual<-dat$effect-as.numeric(X%*%beta)
  ix<-split(seq_len(n),group);G<-length(ix);k<-ncol(X)
  if(G<=k || n<=k) stop("Network cluster inference requires more studies than regression parameters.")
  scores<-vapply(ix,function(i)as.numeric(crossprod(X[i,,drop=FALSE],W[i,i,drop=FALSE]%*%residual[i])),numeric(k))
  cov_beta<-bread%*%tcrossprod(scores)%*%bread*G/(G-1)
  se<-sqrt(pmax(diag(cov_beta),0));stat<-beta/se
  terms<-c("(Intercept)",paste0("mean_",seq_len(ncol(means))))
  tbl<-data.frame(term=terms,estimate=beta,std_error=se,t_value=stat,
                   p_value=2*stats::pt(abs(stat),df=G-1,lower.tail=FALSE))
  list(method="GLS asymmetry regression with jointly estimated means and study-cluster CR1 inference",
       data=dat,model=list(design=X,coefficients=beta,residuals=residual,covariance=V),
       coefficients=nma_output_table(tbl),intercept=nma_output_table(tbl[1,,drop=FALSE]),vcov=cov_beta,df=G-1,
       n_clusters=G,conditional_covariance=TRUE,
       diagnostics=list(few_studies=G<10L,limited_se_variation=stats::sd(dat$se)/mean(dat$se)<1e-3,
         interpretation="Prespecify contrast direction and assess effect-measure suitability; asymmetry does not establish publication bias."))
}

#' Convert arm-level study data to contrast-level network meta-analysis data
#'
#' @param data Arm-level data frame.
#' @param study_id,treatment Column names for study and treatment labels.
#' @param event,n Column names for binary events and sample sizes.
#' @param mean,sd Column names for continuous means and standard deviations.
#' @param effect_measure One of \code{"OR"}, \code{"RR"}, \code{"RD"}, or
#'   \code{"MD"}.
#' @param continuity Continuity correction for binary log odds/risk ratios with
#'   zero cells.
#'
#' @details Returns a nonredundant baseline contrast basis. The study covariance
#'   blocks are stored in the sampling_covariance attribute and used automatically
#'   by [network_meta()]. Subset/reorder covariance together with observations.
#' @return A contrast-level data frame with observation IDs and columns \code{study},
#'   \code{treatment_1}, \code{treatment_2}, \code{effect}, and \code{variance}.
#'
#' @examples
#' arm_dat <- data.frame(
#'   study = c("S1", "S1", "S2", "S2"),
#'   treatment = c("A", "B", "A", "C"),
#'   events = c(10, 14, 12, 9),
#'   n = c(100, 100, 90, 95)
#' )
#' network_pairwise_data(
#'   arm_dat,
#'   study_id = "study",
#'   treatment = "treatment",
#'   event = "events",
#'   n = "n",
#'   effect_measure = "OR"
#' )
#'
#' @export
network_pairwise_data <- function(data,study_id,treatment,event=NULL,n=NULL,mean=NULL,sd=NULL,
                                  effect_measure=c("OR","RR","RD","MD"),continuity=.5) {
  effect_measure<-match.arg(effect_measure)
  measure<-switch(effect_measure,OR="logOR",RR="logRR",RD="RD",MD="MD")
  z<-network_arm_data(data,study_id,treatment,measure,mean=mean,sd=sd,n=n,events=event,correction=continuity)
  out<-z$data;names(out)[names(out)=="study_id"]<-"study"
  attr(out,"sampling_covariance")<-z$sampling_covariance
  attr(out,"effect_size_metadata")<-z$metadata
  out
}

nma_split_components <- function(x, sep_components = "+") {
  x <- as.character(x)
  sp <- strsplit(x, sep_components, fixed = TRUE)
  lapply(sp, function(z) {
    z <- trimws(z)
    z[nzchar(z)]
  })
}

nma_component_matrix <- function(treatments, sep_components = "+", inactive = NULL,
                                 C_matrix = NULL) {
  if(!is.null(C_matrix)) {
    C_matrix <- as.matrix(C_matrix)
    storage.mode(C_matrix) <- "double"
    if(is.null(rownames(C_matrix))) {
      stop("C_matrix must have treatment row names.")
    }
    missing_rows <- setdiff(treatments, rownames(C_matrix))
    if(length(missing_rows) > 0L) {
      stop("C_matrix is missing treatment rows: ", paste(missing_rows, collapse = ", "))
    }
    C_matrix <- C_matrix[treatments, , drop = FALSE]
    if(any(!is.finite(C_matrix))) {
      stop("C_matrix must contain only finite numeric values.")
    }
    return(C_matrix)
  }

  comps_by_trt <- nma_split_components(treatments, sep_components = sep_components)
  components <- sort(unique(unlist(comps_by_trt, use.names = FALSE)))
  if(!is.null(inactive)) {
    components <- setdiff(components, inactive)
  }
  C <- matrix(0, nrow = length(treatments), ncol = length(components),
              dimnames = list(treatments, components))
  for(ii in seq_along(treatments)) {
    comps <- comps_by_trt[[ii]]
    comps <- setdiff(comps, inactive)
    C[treatments[ii], intersect(comps, components)] <- 1
  }
  C
}

nma_component_design <- function(C_matrix, reference) {
  ref <- C_matrix[reference, , drop = FALSE]
  sweep(C_matrix, 2L, ref, FUN = "-")
}

nma_fit_component_wls <- function(y, V, X) {
  keep <- is.finite(y) & apply(X, 1L, function(z) all(is.finite(z)))
  y <- y[keep]
  X <- X[keep, , drop = FALSE]
  V <- V[keep, keep, drop = FALSE]
  if(nrow(X) == 0L || ncol(X) == 0L) {
    stop("No identifiable component effects are available.")
  }
  Vinv <- nma_solve_symmetric_matrix(V, tol = 1e+4 * .Machine$double.eps)$cov
  XtVinvX <- crossprod(X, Vinv %*% X)
  XtVinvY <- as.numeric(crossprod(X, Vinv %*% y))
  solver <- nma_solve_symmetric_matrix(XtVinvX, tol = 1e+4 * .Machine$double.eps)
  beta <- as.numeric(solver$solver(XtVinvX, XtVinvY))
  cov_beta <- solver$cov
  fitted <- as.numeric(X %*% beta)
  residual <- y - fitted
  q <- as.numeric(crossprod(residual, Vinv %*% residual))
  df <- max(length(y) - ncol(X), 0L)
  list(
    beta = beta,
    cov_beta = cov_beta,
    fitted = fitted,
    residual = residual,
    Q_additive = q,
    df = df,
    p_value = if(df > 0L) stats::pchisq(q, df = df, lower.tail = FALSE) else NA_real_,
    rank = tryCatch(qr(X)$rank, error = function(e) NA_integer_),
    warning = isTRUE(solver$warning)
  )
}

#' Additive component network meta-analysis
#'
#' @param object A fitted \code{nma_mars} object.
#' @param inactive Optional component with no active effect. Rows containing the
#'   inactive component are retained, but the inactive component column is
#'   removed from the additive model.
#' @param sep_components Separator used to split treatment names into
#'   components. Defaults to \code{"+"}.
#' @param C_matrix Optional treatment-by-component matrix. Row names must match
#'   \code{object$treatments}.
#' @param level Confidence level for component and fitted-combination intervals.
#'
#' @return A \code{cnma_mars} object with component effects, fitted treatment
#'   combinations, the C matrix, and additive model diagnostics.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' cnma_fit <- network_component_meta(nma_fit)
#' cnma_fit$component_effects
#' }
#'
#' @export
network_component_meta <- function(object,
                                   inactive = NULL,
                                   sep_components = "+",
                                   C_matrix = NULL,
                                   level = 0.95) {
  if(!inherits(object, "nma_mars")) {
    stop("object must be a fitted object returned by network_meta().")
  }
  if(!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
     level <= 0 || level >= 1) {
    stop("level must be a numeric value in (0, 1).")
  }
  treatments <- object$treatments
  reference <- object$reference
  C <- nma_component_matrix(
    treatments = treatments,
    sep_components = sep_components,
    inactive = inactive,
    C_matrix = C_matrix
  )
  if(ncol(C) == 0L) {
    stop("No active components were found.")
  }
  D <- nma_component_design(C, reference = reference)
  basic <- setdiff(treatments, reference)
  y <- as.numeric(object$basic_effects[basic])
  V <- object$basic_effects_covariance
  if(is.null(V) || !is.matrix(V) || !all(dim(V) == c(length(basic), length(basic)))) {
    se <- object$league_table_se[reference, basic]
    V <- diag(as.numeric(se)^2, nrow = length(basic))
    dimnames(V) <- list(basic, basic)
  }
  fit <- nma_fit_component_wls(y = y, V = V, X = D[basic, , drop = FALSE])
  names(fit$beta) <- colnames(C)
  dimnames(fit$cov_beta) <- list(colnames(C), colnames(C))

  z <- stats::qnorm((1 + level) / 2)
  component_effects <- data.frame(
    component = colnames(C),
    estimate = fit$beta,
    std_error = sqrt(pmax(diag(fit$cov_beta), 0)),
    stringsAsFactors = FALSE
  )
  component_effects$ci_lower <- component_effects$estimate - z * component_effects$std_error
  component_effects$ci_upper <- component_effects$estimate + z * component_effects$std_error
  component_effects$z_value <- component_effects$estimate / component_effects$std_error
  component_effects$p_value <- 2 * stats::pnorm(abs(component_effects$z_value), lower.tail = FALSE)

  fitted_values <- as.numeric(D %*% fit$beta)
  fitted_cov <- D %*% fit$cov_beta %*% t(D)
  fitted_se <- sqrt(pmax(diag(fitted_cov), 0))
  combinations <- data.frame(
    treatment = treatments,
    estimate = fitted_values,
    std_error = fitted_se,
    ci_lower = fitted_values - z * fitted_se,
    ci_upper = fitted_values + z * fitted_se,
    observed_nma_effect = as.numeric(object$basic_effects[treatments]),
    residual = as.numeric(object$basic_effects[treatments]) - fitted_values,
    stringsAsFactors = FALSE
  )

  out <- list(
    source = object,
    reference = reference,
    inactive = inactive,
    sep_components = sep_components,
    components = colnames(C),
    treatments = treatments,
    C_matrix = C,
    design_matrix = D,
    coefficients = fit$beta,
    varcov_components = fit$cov_beta,
    component_effects = component_effects,
    combinations = combinations,
    fit_stats = data.frame(
      Q_additive = fit$Q_additive,
      df = fit$df,
      p_value = fit$p_value,
      rank = fit$rank,
      singular = fit$warning,
      stringsAsFactors = FALSE
    ),
    level = level,
    call = match.call()
  )
  class(out) <- "cnma_mars"
  out
}

nma_complex_vector <- function(component_object, intervention) {
  if(length(intervention) == 1L && intervention %in% component_object$treatments) {
    return(component_object$C_matrix[intervention, , drop = TRUE])
  }
  comps <- nma_split_components(paste(intervention, collapse = "+"),
                                sep_components = component_object$sep_components)[[1L]]
  comps <- setdiff(comps, component_object$inactive)
  unknown <- setdiff(comps, component_object$components)
  if(length(unknown) > 0L) {
    stop("Unknown component(s): ", paste(unknown, collapse = ", "))
  }
  out <- stats::setNames(rep(0, length(component_object$components)), component_object$components)
  out[intersect(comps, names(out))] <- 1
  out
}

nma_component_combinations <- function(components, size, sep_components = " + ") {
  cmb <- utils::combn(components, size)
  apply(cmb, 2L, paste, collapse = sep_components)
}

#' Estimate arbitrary complex interventions from a component NMA
#'
#' @param object A \code{cnma_mars} object returned by
#'   \code{\link{network_component_meta}}.
#' @param intervention Character vector of complex interventions, or a single
#'   integer giving the size of all component combinations to generate.
#' @param comparator Optional comparator intervention. If \code{NULL}, estimates
#'   are relative to the component model reference.
#' @param level Confidence level.
#' @param backtransf Logical; if \code{TRUE}, exponentiate estimates and
#'   intervals.
#'
#' @return A data frame with estimated effects for arbitrary complex
#'   interventions or intervention comparisons.
#'
#' @examples
#' \donttest{
#' \dontshow{
#' nma_dat <- data.frame(
#'   study = c("S1", "S2", "S3", "S4"),
#'   treatment_1 = c("A", "A", "B", "A"),
#'   treatment_2 = c("B", "C", "C", "B"),
#'   effect = c(0.20, 0.35, 0.10, 0.15),
#'   variance = c(0.04, 0.05, 0.04, 0.06)
#' )
#' nma_fit <- network_meta(
#'   nma_dat,
#'   study_id = "study",
#'   treatment_1 = "treatment_1",
#'   treatment_2 = "treatment_2",
#'   effect = "effect",
#'   variance = "variance",
#'   model_type = "wls"
#' )
#' }
#' cnma_fit <- network_component_meta(nma_fit)
#' network_complex_effect(cnma_fit, intervention = "B", comparator = "A")
#' }
#'
#' @export
network_complex_effect <- function(object,
                                   intervention,
                                   comparator = NULL,
                                   level = object$level,
                                   backtransf = FALSE) {
  if(!inherits(object, "cnma_mars")) {
    stop("object must be returned by network_component_meta().")
  }
  if(missing(intervention)) {
    intervention <- object$treatments
  }
  if(is.numeric(intervention) && length(intervention) == 1L) {
    size <- as.integer(intervention)
    if(!is.finite(size) || size < 1L || size > length(object$components)) {
      stop("numeric intervention must be a valid component-combination size.")
    }
    intervention <- nma_component_combinations(object$components, size = size)
  }
  intervention <- as.character(intervention)
  if(is.null(comparator)) {
    comparator <- object$reference
  }
  comparator <- as.character(comparator)
  if(length(comparator) == 1L) {
    comparator <- rep(comparator, length(intervention))
  }
  if(length(comparator) != length(intervention)) {
    stop("comparator must have length 1 or the same length as intervention.")
  }
  z <- stats::qnorm((1 + level) / 2)
  rows <- lapply(seq_along(intervention), function(ii) {
    v1 <- nma_complex_vector(object, intervention[ii])
    v0 <- nma_complex_vector(object, comparator[ii])
    contrast <- v1 - v0
    est <- as.numeric(sum(contrast * object$coefficients))
    se <- sqrt(pmax(as.numeric(t(contrast) %*% object$varcov_components %*% contrast), 0))
    out <- data.frame(
      intervention = intervention[ii],
      comparator = comparator[ii],
      estimate = est,
      std_error = se,
      ci_lower = est - z * se,
      ci_upper = est + z * se,
      stringsAsFactors = FALSE
    )
    if(isTRUE(backtransf)) {
      out$estimate <- exp(out$estimate)
      out$ci_lower <- exp(out$ci_lower)
      out$ci_upper <- exp(out$ci_upper)
    }
    out
  })
  do.call(rbind, rows)
}


nma_treatment_ranking <- function(treatments, reference, basic_effects, cov_basic = NULL, nsim = 4000L, benefit_direction = c("higher", "lower")) {
  benefit_direction <- match.arg(benefit_direction)
  direction <- if(benefit_direction == "higher") -1 else 1
  n_trt <- length(treatments)
  mu <- rep(NA_real_, n_trt)
  se_trt <- rep(NA_real_, n_trt)
  names(mu) <- treatments
  names(se_trt) <- treatments
  if(!is.null(basic_effects)) {
    mu[names(basic_effects)] <- as.numeric(basic_effects)
  }
  mu[reference] <- 0
  se_trt[reference] <- 0
  basic <- setdiff(treatments, reference)
  if(!is.null(cov_basic) && is.matrix(cov_basic) &&
     all(dim(cov_basic) == c(length(basic), length(basic)))) {
    se_trt[basic] <- sqrt(pmax(diag(cov_basic), 0))
  }

  se_trt[!is.finite(se_trt)] <- NA_real_
  mu[!is.finite(mu)] <- NA_real_

  se_trt <- pmax(se_trt, 0)
  sim_ok <- is.finite(mu) & is.finite(se_trt)
  has_random <- any(sim_ok & names(sim_ok) != reference)
  if(!has_random || nsim <= 0L) {
    rank_prob <- matrix(
      0,
      nrow = n_trt,
      ncol = n_trt,
      dimnames = list(treatments, paste0("rank_", seq_len(n_trt)))
    )
    winner <- which.min(direction*mu)
    rank_prob[winner, "rank_1"] <- 1
    ranking <- data.frame(
      treatment = treatments,
      mean_effect = mu,
      std_error = se_trt,
      mean_rank = as.numeric(rank(direction*mu, na.last = "keep", ties.method = "average")),
      median_rank = as.numeric(rank(direction*mu, na.last = "keep", ties.method = "average")),
      sucra = if(n_trt > 1L) (n_trt - rank(direction*mu, na.last = "keep", ties.method = "average")) / (n_trt - 1L) * 100 else 100,
      sucr_a = if(n_trt > 1L) (n_trt - rank(direction*mu, na.last = "keep", ties.method = "average")) / (n_trt - 1L) * 100 else 100,
      p_best = rank_prob[, "rank_1", drop = TRUE],
      stringsAsFactors = FALSE
    )
    class(ranking) <- c("nma_ranking_table","data.frame")
    rownames(ranking) <- treatments
    return(list(rankings = ranking, rank_probability = rank_prob, benefit_direction = benefit_direction))
  }

  n_draws <- as.integer(nsim)
  if(!is.finite(n_draws) || n_draws < 1L) {
    n_draws <- 4000L
  }
  draws <- matrix(0, nrow = n_draws, ncol = n_trt, dimnames = list(NULL, treatments))
  draws[, reference] <- 0
  if(length(basic) > 0L) {
    if(!is.null(cov_basic) && is.matrix(cov_basic) &&
       all(dim(cov_basic) == c(length(basic), length(basic)))) {
      draws[, basic] <- nma_draw_mvnorm(
        n = n_draws,
        mean = mu[basic],
        sigma = cov_basic
      )
    } else {
      for(tr in basic) {
        draws[, tr] <- if(sim_ok[[tr]]) stats::rnorm(n_draws, mean = mu[[tr]], sd = se_trt[[tr]]) else mu[[tr]]
      }
    }
  }

  ranks <- apply(draws, 1L, function(x) rank(direction*x, ties.method = "average"))
  ranks <- t(ranks)
  colnames(ranks) <- treatments
  mean_rank <- colMeans(ranks, na.rm = TRUE)
  median_rank <- apply(ranks, 2, median, na.rm = TRUE)
  sucra <- colMeans((n_trt - ranks) / (n_trt - 1), na.rm = TRUE) * 100

  rank_prob <- matrix(
    0,
    nrow = n_trt,
    ncol = n_trt,
    dimnames = list(treatments, paste0("rank_", seq_len(n_trt)))
  )
  for(j in seq_len(n_trt)) {
    tab <- table(factor(ranks[, j], levels = seq_len(n_trt)))
    rank_prob[treatments[j], ] <- as.numeric(tab) / n_draws
  }
  p_best <- rank_prob[, "rank_1", drop = TRUE]

  ranking <- data.frame(
    treatment = treatments,
    mean_effect = mu,
    std_error = se_trt,
    mean_rank = mean_rank,
    median_rank = median_rank,
    sucra = sucra,
    sucr_a = sucra,
    p_best = p_best,
    stringsAsFactors = FALSE
  )
  class(ranking) <- c("nma_ranking_table","data.frame")
  rownames(ranking) <- treatments
  ranking <- ranking[order(ranking$mean_rank), , drop = FALSE]
  list(rankings = ranking, rank_probability = rank_prob, benefit_direction = benefit_direction)
}

nma_draw_mvnorm <- function(n, mean, sigma) {
  mean <- as.numeric(mean)
  p <- length(mean)
  if(p == 0L) {
    return(matrix(0, nrow = n, ncol = 0L))
  }
  if(is.null(sigma) || !is.matrix(sigma) || any(dim(sigma) != c(p, p))) {
    sigma <- diag(0, nrow = p)
  }
  ee <- tryCatch(eigen(sigma, symmetric = TRUE), error = function(e) NULL)
  if(is.null(ee)) {
    return(matrix(rep(mean, each = n), nrow = n, byrow = FALSE))
  }
  vals <- pmax(as.numeric(ee$values), 0)
  root <- ee$vectors %*% diag(sqrt(vals), nrow = length(vals))
  z <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  sweep(z %*% t(root), 2, mean, FUN = "+")
}

nma_fit_stats_summary <- function(fit) {
  scalar_chr <- function(x, default = NA_character_) {
    if(is.null(x) || length(x) == 0L) return(default)
    y <- as.character(x)[1L]
    if(length(y) == 0L || is.na(y) || !nzchar(y)) return(default)
    y
  }
  scalar_num <- function(x, default = NA_real_) {
    if(is.null(x) || length(x) == 0L) return(default)
    y <- suppressWarnings(as.numeric(x)[1L])
    if(length(y) == 0L || !is.finite(y)) return(default)
    y
  }
  scalar_int <- function(x, default = NA_integer_) {
    if(is.null(x) || length(x) == 0L) return(default)
    y <- suppressWarnings(as.integer(x)[1L])
    if(length(y) == 0L || is.na(y)) return(default)
    y
  }

  fs <- fit$fit_stats
  if(is.null(fs)) {
    fit_stats <- fit$fit$fit_stats
    if(!is.null(fit_stats) && is.data.frame(fit_stats)) {
      fs <- fit_stats
    }
  }

  if(is.null(fs)) {
    fs <- data.frame(
      logLik = NA_real_,
      Dev = NA_real_,
      AIC = NA_real_,
      BIC = NA_real_,
      AICc = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  if(!is.data.frame(fs)) {
    fs <- as.data.frame(t(unlist(fs)), stringsAsFactors = FALSE)
  }

  q <- fit$QE
  if(is.null(q) && !is.null(fit$fit)) {
    q <- fit$fit$QE
  }
  if(!is.null(q) && is.list(q) && all(c("value", "df", "p") %in% names(q))) {
    q_value <- as.numeric(q$value[1L])
    q_df <- as.integer(q$df[1L])
    q_p <- as.numeric(q$p[1L])
  } else {
    q_value <- NA_real_
    q_df <- NA_integer_
    q_p <- NA_real_
  }

  n_edges <- if(!is.null(fit$comparison_id)) {
    as.integer(length(unique(fit$comparison_id)))
  } else if(!is.null(fit$data) && !is.null(fit$data$comparison_id)) {
    as.integer(length(unique(fit$data$comparison_id)))
  } else if(!is.null(fit$fit) && !is.null(fit$fit$comparison_id)) {
    as.integer(length(unique(fit$fit$comparison_id)))
  } else if(!is.null(fit$fit) && !is.null(fit$fit$data) && !is.null(fit$fit$data$comparison_id)) {
    as.integer(length(unique(fit$fit$data$comparison_id)))
  } else {
    NA_integer_
  }

  data.frame(
    model_type = scalar_chr(fit$model_type),
    heterogeneity = scalar_chr(fit$heterogeneity),
    n_treatments = scalar_int(if(!is.null(fit$treatments)) length(fit$treatments) else ncol(fit$design_matrix) + 1L),
    n_edges = scalar_int(n_edges),
    estimator = scalar_chr(if(!is.null(fit$estimator)) fit$estimator else fit$fit$estimator),
    QE = q_value,
    QE_df = q_df,
    QE_p = q_p,
    logLik = scalar_num(fs$logLik),
    Dev = scalar_num(fs$Dev),
    AIC = scalar_num(fs$AIC),
    BIC = scalar_num(fs$BIC),
    AICc = scalar_num(fs$AICc),
    stringsAsFactors = FALSE
  )
}

compare_nma_models <- function(...) {
  args <- list(...)
  if(length(args) < 2L) {
    stop("compare_nma_models() requires at least two nma_mars objects.")
  }

  rows <- lapply(args, function(obj) {
    if(!inherits(obj, "nma_mars")) {
      stop("All inputs to compare_nma_models() must be nma_mars objects.")
    }
    nma_fit_stats_summary(obj)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- names(args)
  if(any(rownames(out) == "")) {
    rownames(out) <- paste0("model", seq_len(nrow(out)))
  }
  if(any(is.na(out$AIC))) {
    out$AIC_rank <- NA_integer_
  } else {
    out$AIC_rank <- rank(out$AIC, na.last = "keep")
  }
  if(any(is.na(out$BIC))) {
    out$BIC_rank <- NA_integer_
  } else {
    out$BIC_rank <- rank(out$BIC, na.last = "keep")
  }
  if(any(is.na(out$AICc))) {
    out$AICc_rank <- NA_integer_
  } else {
    out$AICc_rank <- rank(out$AICc, na.last = "keep")
  }
  out
}

nma_level_heterogeneity_summary <- function(fit) {
  tau <- nma_tau2_table(fit = fit)
  q_by <- nma_q_by_random_level(fit)

  levels <- if(is.null(fit$random_names) || length(fit$random_names) == 0L) {
    character(0)
  } else {
    as.character(fit$random_names)
  }
  i2 <- fit$I2_within
  i2 <- if(is.null(i2)) rep(NA_real_, length(levels)) else as.numeric(i2)
  if(length(levels) != length(i2)) {
    levels <- paste0("level_", seq_along(i2))
  }
  i2_tbl <- if(length(i2) > 0L) {
    data.frame(level = levels, I2 = i2, stringsAsFactors = FALSE)
  } else {
    data.frame(level = character(0), I2 = numeric(0), stringsAsFactors = FALSE)
  }

  out <- merge(tau, q_by, by.x = "component", by.y = "level", all = TRUE)
  if(nrow(out) == 0L) {
    if(nrow(q_by) > 0L) {
      out <- cbind(component = q_by$level, tau2 = NA_real_, q_by)
      out$component <- as.character(out$component)
    } else if(nrow(i2_tbl) > 0L) {
      out <- cbind(component = i2_tbl$level, tau2 = NA_real_, I2 = i2_tbl$I2)
      out$component <- as.character(out$component)
    } else {
      return(data.frame(component = character(0), tau2 = numeric(0), Q = numeric(0), df = integer(0), p_value = numeric(0), I2 = numeric(0), stringsAsFactors = FALSE))
    }
  }
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  if(!("I2" %in% names(out))) {
    out <- merge(out, i2_tbl, by.x = "component", by.y = "level", all = TRUE)
  }
  out[order(out$component), , drop = FALSE]
}

nma_treatment_order <- function(basic_effects) {
  ord <- sort(basic_effects, decreasing = TRUE)
  data.frame(
    rank = seq_along(ord),
    treatment = names(ord),
    effect_vs_reference = as.numeric(ord),
    stringsAsFactors = FALSE
  )
}

nma_matrix_diag <- function(m, n = NULL) {
  if(is.null(m)) {
    return(numeric(0))
  }

  nr <- suppressWarnings(as.integer(nrow(m)))
  nc <- suppressWarnings(as.integer(ncol(m)))
  if(length(nr) != 1L || length(nc) != 1L || is.na(nr) || is.na(nc)) {
    return(numeric(0))
  }

  p <- if(is.null(n)) min(nr, nc) else min(n, nr, nc)
  if(p <= 0L) {
    return(numeric(0))
  }
  idx <- seq_len(p)
  as.numeric(as.matrix(m)[cbind(idx, idx)])
}

nma_fit_coefficient_summary <- function(fit, robustID = NULL) {
  X <- fit[["design_matrix"]]
  beta <- fit[["beta_r"]]
  if(is.null(beta)) beta <- fit[["beta_fe"]]
  if(is.null(X) || is.null(beta)) {
    return(NULL)
  }

  terms <- colnames(X)
  if(is.null(terms)) {
    terms <- paste0("beta_", seq_along(beta))
  }
  est <- as.numeric(beta)
  k <- min(length(est), length(terms))
  est <- est[seq_len(k)]
  terms <- terms[seq_len(k)]

  se_hessian <- fit[["est_values"]][["hessian_beta"]]
  if(is.null(se_hessian)) {
    se_hessian <- rep(NA_real_, k)
  } else {
    se_hessian <- as.numeric(se_hessian)[seq_len(min(length(se_hessian), k))]
    if(length(se_hessian) < k) {
      se_hessian <- c(se_hessian, rep(NA_real_, k - length(se_hessian)))
    }
  }

  se <- se_hessian
  se_source <- rep("hessian", k)
  df <- rep(Inf, k)
  if(!is.null(robustID) &&
     !is.null(fit[["robust"]]) &&
     !is.null(fit[["robust"]][["vcov"]])) {
    robust_var <- nma_matrix_diag(fit[["robust"]][["vcov"]])
    robust_var <- robust_var[seq_len(min(length(robust_var), k))]
    robust_se <- as.numeric(sqrt(pmax(robust_var, 0)))
    if(length(robust_se) < k) {
      robust_se <- c(robust_se, rep(NA_real_, k - length(robust_se)))
    }
    use_robust <- is.finite(robust_se) & robust_se > 0
    if(any(use_robust)) {
      se[use_robust] <- robust_se[use_robust]
      se_source[use_robust] <- paste0("cluster_robust_", fit[["robust"]][["type"]])
      robust_df <- as.numeric(fit[["robust"]][["df"]])
      robust_df <- robust_df[seq_len(min(length(robust_df), k))]
      df[seq_along(robust_df)] <- robust_df
    }
  } else if(!is.null(robustID)) {
    warning("robustID was supplied, but robust variance is unavailable for this fit; Hessian/alternative SEs are used instead.")
  }

  use_alt <- !is.finite(se) | se <= 0
  if(any(use_alt)) {
    alt_vcov <- tryCatch(covb_mix(X, fit[["weight_matrix"]]), error = function(e) NULL)
    if(!is.null(alt_vcov)) {
      alt_se <- sqrt(pmax(diag(alt_vcov), 0))
      alt_se <- as.numeric(alt_se)[seq_len(min(length(alt_se), k))]
      if(length(alt_se) < k) {
        alt_se <- c(alt_se, rep(NA_real_, k - length(alt_se)))
      }
      idx <- use_alt & is.finite(alt_se) & alt_se > 0
      se[idx] <- alt_se[idx]
      se_source[idx] <- "sandwich"
    }
  }

  z <- est / se
  pval <- ifelse(is.infinite(df),
                 2 * stats::pnorm(abs(z), lower.tail = FALSE),
                 2 * stats::pt(abs(z), df = df, lower.tail = FALSE))
  data.frame(
    term = terms,
    estimate = est,
    std_error = se,
    z_value = z,
    df = df,
    p_value = pval,
    se_source = se_source,
    stringsAsFactors = FALSE
  )
}

nma_heterogeneity_summary <- function(fit) {
  q_total <- fit[["QE"]]
  q_within <- fit[["QE_w"]]
  tau2_tbl <- nma_tau2_table(fit = fit)
  q_by_level <- nma_q_by_random_level(fit)

  list(
    Q_total = if(is.list(q_total)) q_total else NULL,
    Q_within = q_within,
    Q_by_level = q_by_level,
    I2_total = fit[["I2_between"]],
    I2_within = fit[["I2_within"]],
    level_heterogeneity = if(identical(fit[["structure"]], "multilevel")) nma_level_heterogeneity_summary(fit) else NULL,
    tau2 = tau2_tbl
  )
}

nma_q_by_random_level <- function(fit) {
  if(!identical(fit[["structure"]], "multilevel")) {
    return(NULL)
  }

  dat <- fit[["data"]]
  random_names <- fit[["random_names"]]
  residuals <- fit[["residuals"]]
  wmat <- fit[["weight_matrix"]]
  if(is.null(dat) || is.null(random_names) || is.null(residuals) || is.null(wmat)) {
    return(NULL)
  }
  if(length(random_names) == 0) {
    return(NULL)
  }

  w <- tryCatch(diag(as.matrix(wmat)), error = function(e) rep(NA_real_, length(residuals)))
  if(length(w) != length(residuals)) {
    return(NULL)
  }

  rows <- lapply(random_names, function(nm) {
    if(!(nm %in% names(dat))) {
      return(NULL)
    }
    grp <- dat[[nm]]
    split_idx <- split(seq_along(residuals), grp)
    q_sum <- 0
    df_sum <- 0
    n_groups <- 0L

    for(idx in split_idx) {
      wi <- w[idx]
      ri <- residuals[idx]
      keep <- is.finite(wi) & wi > 0 & is.finite(ri)
      wi <- wi[keep]
      ri <- ri[keep]
      if(length(ri) < 2) next
      mu <- sum(wi * ri) / sum(wi)
      q_sum <- q_sum + sum(wi * (ri - mu)^2)
      df_sum <- df_sum + (length(ri) - 1)
      n_groups <- n_groups + 1L
    }

    p_val <- if(df_sum > 0) stats::pchisq(q_sum, df = df_sum, lower.tail = FALSE) else NA_real_
    data.frame(
      level = nm,
      Q = q_sum,
      df = df_sum,
      p_value = p_val,
      n_groups = n_groups,
      stringsAsFactors = FALSE
    )
  })

  rows <- rows[!vapply(rows, is.null, logical(1))]
  if(length(rows) == 0) {
    return(NULL)
  }
  do.call(rbind, rows)
}

nma_tau2_table <- function(fit) {
  tau_mat <- fit[["est_values"]][["Tau"]]
  if(is.null(tau_mat)) {
    return(data.frame(
      component = character(0),
      tau2 = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  tau_diag <- diag(as.matrix(tau_mat))
  tau_diag <- as.numeric(tau_diag)

  if(length(tau_diag) == 0) {
    return(data.frame(
      component = character(0),
      tau2 = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  model_structure <- fit[["structure"]]
  random_names <- fit[["random_names"]]

  if(identical(model_structure, "multilevel")) {
    if(length(random_names) == 0) {
      random_names <- paste0("level_", seq_along(tau_diag))
    }
    if(length(tau_diag) == 1) {
      return(data.frame(
        component = random_names[1],
        tau2 = tau_diag[1],
        stringsAsFactors = FALSE
      ))
    }

    label <- if(length(random_names) == length(tau_diag)) {
      random_names
    } else {
      paste0("level_", seq_along(tau_diag))
    }
    return(data.frame(
      component = label,
      tau2 = tau_diag,
      stringsAsFactors = FALSE
    ))
  }

  if(identical(model_structure, "DIAG2")) {
    return(data.frame(
      component = "common",
      tau2 = tau_diag[1],
      stringsAsFactors = FALSE
    ))
  }

  if(identical(model_structure, "DIAG1")) {
    comp_levels <- levels(factor(fit[["data"]][["comparison_id"]]))
    if(length(comp_levels) != length(tau_diag)) {
      comp_levels <- paste0("component_", seq_along(tau_diag))
    }
    return(data.frame(
      component = comp_levels,
      tau2 = tau_diag,
      stringsAsFactors = FALSE
    ))
  }

  if(length(tau_diag) == 1) {
    return(data.frame(
      component = "common",
      tau2 = tau_diag[1],
      stringsAsFactors = FALSE
    ))
  }

  data.frame(
    component = paste0("component_", seq_along(tau_diag)),
    tau2 = tau_diag,
    stringsAsFactors = FALSE
  )
}

#' @export
summary.nma_mars <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  digits <- nma_validate_digits(digits)
  eff <- object[["effects"]]
  ord <- object[["treatment_order"]]

  structure(
    list(
      display_digits = digits,
      model_type = object[["model_type"]],
      heterogeneity = object[["heterogeneity"]],
      tau_components = object[["tau_components"]],
      nested_levels = object[["nested_levels"]],
      moderators = object[["moderators"]],
      within_varcov_type = object[["within_varcov_type"]],
      within_variance_covariance = object[["within_variance_covariance"]],
      robust_cluster_id = object[["robust_cluster_id"]],
      robust_se = object[["robust_se"]],
      reference = object[["reference"]],
      treatments = object[["treatments"]],
      evidence_summary = object[["evidence_summary"]],
      incoherence_assessment = object[["incoherence_assessment"]],
      contribution_matrix = object[["contribution_matrix"]],
      fit_coefficients = object[["fit_coefficients"]],
      effects = eff,
      treatment_order = ord,
      fit_stats = object[["fit_stats"]],
      ranking = object[["ranking"]],
      node_splitting = object[["node_splitting"]],
      contribution_decomposition = object[["contribution_decomposition"]],
      fixed_effects_diagnostics = object[["fixed_effects_diagnostics"]],
      level_heterogeneity_summary = object[["level_heterogeneity_summary"]],
      heterogeneity_summary = object[["heterogeneity_summary"]],
      indirect_se_note = object[["indirect_se_note"]]
    ),
    class = "summary.nma_mars"
  )
}

#' @export
print.summary.nma_mars <- function(x, ..., digits=if(is.null(x$display_digits)) getOption("digits") else x$display_digits) {
  digits <- nma_validate_digits(digits)
  # Every printed diagnostic table uses the same formatting; input stays numeric.
  print <- function(value, ...) base::print(nma_format_nested(value,digits), ...)

  nma_print_header()
  cat("Network Meta-analysis (MARS)\n")
  cat("Model Type:", x[["model_type"]], "\n")
  cat("Heterogeneity:", x[["heterogeneity"]], "\n")
  if(!is.null(x[["tau_components"]])) {
    cat("Tau components:", x[["tau_components"]], "\n")
  }
  if(!is.null(x[["nested_levels"]]) && length(x[["nested_levels"]]) > 0) {
    cat("Additional nested levels:", paste(x[["nested_levels"]], collapse = ", "), "\n")
  }
  if(!is.null(x[["moderators"]]) && length(x[["moderators"]]) > 0) {
    cat("Moderators:", paste(x[["moderators"]], collapse = ", "), "\n")
  }
  if(!is.null(x[["within_varcov_type"]])) {
    cat("Within-study covariance type:", x[["within_varcov_type"]], "\n")
  }
  if(!is.null(x[["within_variance_covariance"]])) {
    cat("Stored within-study covariance blocks:", length(x[["within_variance_covariance"]]), "\n")
  }
  if(!is.null(x[["robust_cluster_id"]])) {
    cat("Cluster-robust SE by:", x[["robust_cluster_id"]], "\n")
  }
  cat("Reference:", x[["reference"]], "\n")
  cat("Treatments:", paste(x[["treatments"]], collapse = ", "), "\n\n")

  cat("Evidence Summary:\n")
  print(x[["evidence_summary"]])
  cat("\n")

  cat("Incoherence-Factor Assessment:\n")
  if_tbl <- x[["incoherence_assessment"]]
  if(!is.null(if_tbl[["global"]])) {
    cat("Global test:\n")
    print(if_tbl[["global"]], row.names = FALSE)
    cat("\n")
  }
  if(!is.null(if_tbl[["per_comparison"]])) {
    cat("Per-comparison incoherence factors:\n")
    print(if_tbl[["per_comparison"]], row.names = FALSE)
    cat("\n")
  }

  if_mat <- x[["contribution_matrix"]]
  if(!is.null(if_mat)) {
    cat("Contribution Matrix (% information from direct comparisons):\n")
    print(if_mat)
    cat("\n")
  }

  if(!is.null(x[["fit_coefficients"]])) {
    cat("Model Fixed Effects (SE fallback applied when needed):\n")
    print(x[["fit_coefficients"]], row.names = FALSE)
    cat("\n")
  }
  if(!is.null(x[["fit_stats"]])) {
    cat("Fit Statistics:\n")
    print(x[["fit_stats"]], row.names = FALSE)
    cat("\n")
  }

  if(!is.null(x[["node_splitting"]])) {
    cat("Node-Splitting Assessment:\n")
    if(!is.null(x[["node_splitting"]][["global"]])) {
      print(x[["node_splitting"]][["global"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(x[["node_splitting"]][["per_comparison"]])) {
      print(x[["node_splitting"]][["per_comparison"]], row.names = FALSE)
      cat("\n")
    }
  }

  if(!is.null(x[["ranking"]])) {
    cat("Treatment Ranking:\n")
    if(!is.null(x[["ranking"]][["rankings"]])) {
      base::print(x[["ranking"]][["rankings"]], digits=digits, row.names = FALSE)
      cat("\n")
    }
  }

  if(!is.null(x[["contribution_decomposition"]])) {
    cat("Contribution Decomposition (top rows):\n")
    if(!is.null(x[["contribution_decomposition"]][["by_study"]]) &&
       nrow(x[["contribution_decomposition"]][["by_study"]]) > 0L) {
      cds <- x[["contribution_decomposition"]][["by_study"]]
      print(head(cds), row.names = FALSE)
      cat("\n")
    }
    if(!is.null(x[["contribution_decomposition"]][["study_summary"]]) &&
       nrow(x[["contribution_decomposition"]][["study_summary"]]) > 0L) {
      cat("By-comparison study-level summary:\n")
      cds_sum <- x[["contribution_decomposition"]][["study_summary"]]
      print(head(cds_sum), row.names = FALSE)
      cat("\n")
    }
  }

  if(!is.null(x[["fixed_effects_diagnostics"]])) {
    cat("Fixed-Effect Design Diagnostics:\n")
    print(x[["fixed_effects_diagnostics"]], row.names = FALSE)
    cat("\n")
  }

  cat("Treatment Order:\n")
  print(x[["treatment_order"]], row.names = FALSE)

  cat("\nDirect / Indirect / Total Effects:\n")
  print(x[["effects"]], row.names = FALSE)
  cat("\nIndirect SE note:\n")
  cat(x[["indirect_se_note"]], "\n")

  cat("\nHeterogeneity Summary:\n")
  hsum <- x[["heterogeneity_summary"]]
  if(!is.null(hsum)) {
    if(!is.null(hsum[["Q_total"]])) {
      cat("Overall Q:\n")
      print(hsum[["Q_total"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(hsum[["Q_within"]])) {
      cat("Within-level Q:\n")
      print(hsum[["Q_within"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(hsum[["Q_by_level"]])) {
      cat("Q by random effect level:\n")
      print(hsum[["Q_by_level"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(x[["level_heterogeneity_summary"]])) {
      cat("Level-specific I2 / Tau2:\n")
      print(x[["level_heterogeneity_summary"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(hsum[["I2_total"]])) {
      cat("Total I^2:\n")
      print(hsum[["I2_total"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(hsum[["I2_within"]])) {
      cat("Within I^2:\n")
      print(hsum[["I2_within"]], row.names = FALSE)
      cat("\n")
    }
    if(!is.null(hsum[["tau2"]])) {
    cat("Between-study variance (tau^2):\n")
    print(hsum[["tau2"]], row.names = FALSE)
    cat("\n")
    }
  } else {
    cat("No heterogeneity summary available.\n")
  }
  invisible(x)
}
