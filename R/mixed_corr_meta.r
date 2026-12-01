#' Mixed Correlations of Study-Level Effect Sizes and Moderators
#'
#' Compute correlations across rows of effect sizes and moderators, with
#' consistently weighted observed-scale correlations by default. This estimates
#' associations among study-level quantities; it does not pool participant-level
#' correlation matrices reported by multiple studies.
#'
#' @param data A data frame containing the outcome, variance, and moderator columns.
#' @param outcome Name of the effect-size column (for example, \code{"yi"}).
#' @param variance Name of the sampling-variance column used to define
#'   inverse-variance weights (for example, \code{"vi"}).
#' @param moderators Character vector of moderator variable names.
#' @param variable_types Optional named character vector with values in
#'   \code{c("continuous","binary","ordinal")}. When \code{NULL}, types are
#'   inferred from the columns.
#' @param bootstrap Number of bootstrap resamples for estimating the
#'   variance-covariance matrix.
#' @param seed Optional random seed for reproducibility.
#' @param use_fisher_z Logical; if \code{TRUE}, bootstrap covariance is computed
#'   on Fisher-z scale and transformed back to the correlation scale.
#' @param min_non_missing Minimum non-missing pairwise observations required
#'   to compute a correlation.
#'
#' @param correlation_scale `"observed"` computes Pearson correlations on the
#'   supplied values or category scores. `"latent"` uses two-step Gaussian
#'   polyserial/polychoric correlations for categorical variables, including
#'   tetrachoric correlations for binary pairs.
#' @param weighting `"inverse_variance"` applies `1 / variance` to every pair;
#'   `"none"` uses equal weights; `"outcome_only"` weights only pairs involving
#'   the outcome and is a descriptive hybrid whose matrix may be indefinite.
#' @param fallback `"error"` stops when a latent point estimate fails.
#'   `"observed"` explicitly permits a labelled observed-scale fallback.
#' @param cluster_id Optional independent study/cluster column. Bootstrap
#'   sampling retains all rows within each sampled cluster. Without this
#'   argument, rows are assumed independent and are resampled individually.
#' @details
#' Observed binary values are coded 0/1 in sorted level order; the continuous-
#' binary correlation is point-biserial and the binary-binary correlation is phi.
#' Ordinal variables use their ordered factor levels (or sorted supplied scores).
#' Numeric-score correlations depend on that scoring choice. Unordered factors
#' with more than two levels need an explicit scientifically justified type/order.
#'
#' The observed weighted estimator divides the weighted centered cross-product
#' by the product of weighted standard deviations. Pairwise complete rows are
#' used. Common weights give a common target when observations are complete;
#' differing missing-data patterns can still produce an indefinite matrix.
#' `effective_n` is Kish's weight diagnostic, not inferential degrees of freedom.
#'
#' Latent estimators assume underlying Gaussian variables and ordered thresholds.
#' Weighted marginal category proportions determine thresholds. Polyserial
#' fitting uses conditional category probabilities after weighted standardization
#' of the continuous variable. Polychoric/tetrachoric fitting maximizes the
#' weighted contingency-table likelihood using numerical bivariate-normal
#' rectangle probabilities. The correlation search is restricted to (-.995,.995);
#' boundary estimates are failures. Latent values describe underlying continuous
#' variables and are not interchangeable with observed binary/ordinal correlations.
#' Explicit fallback can change the estimand and must be inspected in method labels
#' and bootstrap diagnostics. No optional correlation package is required.
#'
#' Bootstrap draws recompute the selected estimators and weights jointly.
#' Draws with a missing correlation are rejected; requested, accepted and rejected
#' counts and the independent-unit count are retained. The estimated covariance
#' is inspectable in `varcov_matrix`, but the downstream matched covariance is
#' withheld unless at least 50 draws and 80 percent of requested draws succeed.
#' With `use_fisher_z=TRUE`, covariance of transformed draws is back-transformed
#' using a diagonal delta-method Jacobian; FALSE uses empirical raw-r covariance.
#' Stored draws remain on the raw-r scale. A specified seed preserves the caller's
#' RNG state. Large bootstrap counts reduce Monte Carlo error but do not create
#' additional independent studies.
#'
#' `min_eigenvalue` diagnoses matrix validity; no automatic matrix repair occurs.
#' The adapter contains sampling covariance, not a between-study `Tau` estimate.
#' [path_model()] can fit WLS with this matched covariance. Such a model describes
#' associations among the study-level variables, not participant-level causal paths.
#'
#' @returns A list with class \code{"mars_corr"}:
#' \describe{
#'   \item{corr_matrix}{Estimated study-level correlation matrix.}
#'   \item{varcov_matrix}{Bootstrap variance-covariance matrix of pooled correlations
#'     in column-major lower-triangle order.}
#'   \item{method_matrix}{Matrix recording the method used for each pair.}
#'   \item{pair_details}{Data frame with pair, estimate, weighting, and method details.}
#'   \item{mars_object}{A compact object directly consumable by \link{path_model}.}
#' }
#'
#' @examples
#' out <- mixed_corr_meta(
#'   data = teacher_expectancy,
#'   outcome = "yi",
#'   variance = "vi",
#'   moderators = c("year", "weeks"),
#'   bootstrap = 50,
#'   seed = 123
#' )
#'
#' model <- "yi ~ year + weeks"
#' fit <- path_model(out, model = model, adjust_se = TRUE)
#'
#' @export
mixed_corr_meta <- function(data,
                            outcome = "yi",
                            variance = "vi",
                            moderators,
                            variable_types = NULL,
                            bootstrap = 1000,
                            seed = NULL,
                            use_fisher_z = TRUE,
                            min_non_missing = 4,
                            correlation_scale=c("observed","latent"),
                            weighting=c("inverse_variance","none","outcome_only"),
                            fallback=c("error","observed"),cluster_id=NULL) {
  correlation_scale <- match.arg(correlation_scale)
  weighting <- match.arg(weighting)
  fallback <- match.arg(fallback)

  if(!is.data.frame(data)) stop("`data` must be a data.frame.")
  if(missing(moderators) || length(moderators) == 0) {
    stop("Provide at least one moderator in `moderators`.")
  }
  if(!is.numeric(bootstrap) || length(bootstrap) != 1 || !is.finite(bootstrap) || bootstrap < 2 || bootstrap!=as.integer(bootstrap)) {
    stop("`bootstrap` must be an integer >= 2.")
  }
  if(!is.numeric(min_non_missing) || length(min_non_missing)!=1L || !is.finite(min_non_missing) ||
     min_non_missing<4 || min_non_missing!=as.integer(min_non_missing)) stop("min_non_missing must be an integer >= 4.")

  vars <- c(outcome, moderators)
  if(anyDuplicated(vars)) stop("Outcome and moderators must have distinct names.")
  missing_vars <- setdiff(c(vars, variance), names(data))
  if(length(missing_vars) > 0) {
    stop("Missing required columns: ", paste(missing_vars, collapse = ", "))
  }

  if(!is.numeric(data[[variance]]) || any(!is.finite(data[[variance]]) | data[[variance]]<=0))
    stop("Sampling variances must be finite and positive.")
  weights <- 1 / data[[variance]]
  if(!is.null(cluster_id) && (length(cluster_id)!=1L || !cluster_id %in% names(data) ||
      anyNA(data[[cluster_id]]))) stop("cluster_id must name a nonmissing study/cluster column.")

  dat <- data[, vars, drop = FALSE]
  types <- resolve_variable_types(dat, variable_types = variable_types)
  prepared <- lapply(vars, function(v) prepare_variable(dat[[v]], types[[v]]))
  names(prepared) <- vars

  k <- length(vars)
  R <- diag(1, k)
  rownames(R) <- colnames(R) <- vars
  method_matrix <- matrix("diag", nrow = k, ncol = k, dimnames = list(vars, vars))
  weighted_matrix <- matrix(FALSE, nrow = k, ncol = k, dimnames = list(vars, vars))

  pair_grid <- utils::combn(vars, 2)
  pair_details <- vector("list", ncol(pair_grid))
  for(i in seq_len(ncol(pair_grid))) {
    xname <- pair_grid[1, i]
    yname <- pair_grid[2, i]
    x <- prepared[[xname]]
    y <- prepared[[yname]]
    use_w <- weighting=="inverse_variance" || (weighting=="outcome_only" && (identical(xname, outcome) || identical(yname, outcome)))
    w <- if(use_w) weights else NULL

    corr_out <- compute_pair_corr(
      x = x, y = y,
      x_type = types[[xname]],
      y_type = types[[yname]],
      weights = w,
      min_non_missing = min_non_missing,correlation_scale=correlation_scale
    )
    if(grepl("failed",corr_out$method) && fallback=="error") stop("Latent correlation failed for ",xname," / ",yname,"; inspect category support or choose an observed-scale analysis.")
    if(grepl("failed",corr_out$method) && fallback=="observed") {
      corr_out <- compute_pair_corr(x,y,types[[xname]],types[[yname]],w,min_non_missing,"observed")
      corr_out$method <- paste0(corr_out$method,"_fallback")
    }

    R[xname, yname] <- R[yname, xname] <- corr_out$estimate
    method_matrix[xname, yname] <- method_matrix[yname, xname] <- corr_out$method
    weighted_matrix[xname, yname] <- weighted_matrix[yname, xname] <- use_w
    pair_details[[i]] <- data.frame(
      var1 = xname,
      var2 = yname,
      estimate = corr_out$estimate,
      method = corr_out$method,
      weighted = use_w,
      n_used = corr_out$n_used,
      effective_n = if(use_w) {keep <- is.finite(x)&is.finite(y);sum(w[keep])^2/sum(w[keep]^2)} else corr_out$n_used,
      stringsAsFactors = FALSE
    )
  }

  pair_details <- do.call(rbind, pair_details)
  boot <- bootstrap_corr_vcov(
    prepared_data = prepared,
    vars = vars,
    types = types,
    outcome = outcome,
    weights = weights,
    bootstrap = bootstrap,
    seed = seed,
    use_fisher_z = use_fisher_z,
    min_non_missing = min_non_missing,correlation_scale=correlation_scale,
    weighting=weighting,fallback=fallback,clusters=if(is.null(cluster_id)) NULL else data[[cluster_id]]
  )
  V <- boot$V

  beta_vec <- matrix_to_lower_vector(R)
  pair_names <- paste(pair_grid[2, ], pair_grid[1, ], sep = "_")
  names(beta_vec) <- pair_names
  colnames(V) <- rownames(V) <- pair_names
  if(!is.null(boot$reps)) colnames(boot$reps) <- pair_names

  mars_object <- list(
    beta_fe = as.numeric(beta_vec),
    varcov_beta = if(isTRUE(boot$diagnostics$sufficient)) V else NULL,
    est_values = list(Tau = NULL),
    variable_names = pair_names,
    sample_size = nrow(dat),
    bootstrap_corr_draws = boot$reps,bootstrap_diagnostics=boot$diagnostics
  )

  out <- list(
    corr_matrix = R,
    varcov_matrix = V,
    method_matrix = method_matrix,
    weighted_matrix = weighted_matrix,
    variable_types = types,
    pair_details = pair_details,
    mars_object = mars_object,correlation_scale=correlation_scale,weighting=weighting,
    cluster_id=cluster_id,bootstrap_diagnostics=boot$diagnostics,
    specification=list(seed=seed,bootstrap=bootstrap,use_fisher_z=use_fisher_z,fallback=fallback),
    min_eigenvalue=if(all(is.finite(R))) min(eigen(R,symmetric=TRUE,only.values=TRUE)$values) else NA_real_
  )
  class(out) <- "mars_corr"
  out
}

resolve_variable_types <- function(data, variable_types = NULL) {
  vars <- names(data)
  out <- setNames(rep(NA_character_, length(vars)), vars)

  if(!is.null(variable_types)) {
    if(is.null(names(variable_types))) {
      stop("`variable_types` must be a named vector.")
    }
    bad <- setdiff(names(variable_types), vars)
    if(length(bad) > 0) {
      stop("`variable_types` has names not in data: ", paste(bad, collapse = ", "))
    }
    out[names(variable_types)] <- unname(variable_types)
  }

  for(v in vars) {
    if(!is.na(out[[v]])) next
    x <- data[[v]]
    ux <- unique(x[!is.na(x)])

    if(is.ordered(x)) {
      out[[v]] <- "ordinal"
    } else if(length(ux) == 2) {
      out[[v]] <- "binary"
    } else if(is.numeric(x)) {
      out[[v]] <- "continuous"
    } else {
      stop("Unable to infer type for `", v, "`. Supply `variable_types`.")
    }
  }

  ok <- c("continuous", "binary", "ordinal")
  bad_type <- setdiff(unique(out), ok)
  if(length(bad_type) > 0) {
    stop("Unsupported variable type(s): ", paste(bad_type, collapse = ", "))
  }
  out
}

prepare_variable <- function(x, type) {
  if(type == "continuous") return(as.numeric(x))
  if(type == "binary") {
    if(is.factor(x)) x <- as.character(x)
    ux <- sort(unique(x[!is.na(x)]))
    if(length(ux) != 2) stop("Binary variable must have exactly 2 levels.")
    out <- ifelse(is.na(x), NA_real_, ifelse(x == ux[1], 0, 1))
    return(as.numeric(out))
  }
  if(type == "ordinal") {
    if(is.ordered(x)) return(as.integer(x))
    if(is.factor(x)) return(as.integer(factor(as.character(x), levels = levels(x), ordered = TRUE)))
    ux <- sort(unique(x[!is.na(x)]))
    return(as.integer(factor(x, levels = ux, ordered = TRUE)))
  }
  stop("Unknown type in prepare_variable().")
}

compute_pair_corr <- function(x, y, x_type, y_type, weights = NULL, min_non_missing = 4,correlation_scale="observed") {
  keep <- is.finite(x) & is.finite(y)
  if(!is.null(weights)) {
    keep <- keep & is.finite(weights) & weights > 0
  }
  if(sum(keep) < min_non_missing) {
    return(list(estimate = NA_real_, method = "insufficient_data", n_used = sum(keep)))
  }

  xx <- x[keep]
  yy <- y[keep]
  ww <- if(is.null(weights)) NULL else weights[keep]

  method <- choose_corr_method(x_type, y_type, weighted = !is.null(ww),correlation_scale=correlation_scale)
  if(correlation_scale=="latent" && (x_type!="continuous" || y_type!="continuous")) {
    estimate <- tryCatch(weighted_latent_corr(xx,yy,x_type,y_type,ww),error=function(e) NA_real_)
    return(list(estimate=estimate,method=if(is.finite(estimate)) method else paste0(method,"_failed"),n_used=sum(keep)))
  }
  estimate <- if(is.null(ww)) safe_cor(xx,yy) else weighted_pearson(xx,yy,ww)

  if(!is.finite(estimate)) {
    estimate <- NA_real_
  } else {
    estimate <- max(min(estimate, 0.999999), -0.999999)
  }

  list(estimate = estimate, method = method, n_used = sum(keep))
}

choose_corr_method <- function(x_type, y_type, weighted = FALSE,correlation_scale="observed") {
  if(correlation_scale=="latent" && (x_type!="continuous" || y_type!="continuous")) {
    base <- if(x_type=="continuous" || y_type=="continuous") "polyserial" else
      if(x_type=="binary" && y_type=="binary") "tetrachoric" else "polychoric"
    return(paste0(if(weighted) "weighted_" else "",base))
  }
  types <- sort(c(x_type, y_type))
  if(identical(types, c("continuous", "continuous"))) {
    return(if(weighted) "weighted_pearson" else "pearson")
  }
  if(identical(types, c("binary", "continuous"))) {
    return(if(weighted) "weighted_point_biserial" else "point_biserial")
  }
  if(identical(types, c("binary", "binary"))) {
    return(if(weighted) "weighted_phi" else "phi")
  }
  if(identical(types, c("continuous", "ordinal"))) {
    return(if(weighted) "weighted_pearson_scores" else "pearson_scores")
  }
  if(identical(types, c("binary", "ordinal")) || identical(types, c("ordinal", "ordinal"))) {
    return(if(weighted) "weighted_pearson_scores" else "pearson_scores")
  }
  "pearson"
}

weighted_pearson <- function(x, y, w) {
  sw <- sum(w)
  if(!is.finite(sw) || sw <= 0) return(NA_real_)
  mx <- sum(w * x) / sw
  my <- sum(w * y) / sw
  vx <- sum(w * (x - mx)^2) / sw
  vy <- sum(w * (y - my)^2) / sw
  if(vx <= 0 || vy <= 0) return(NA_real_)
  cov_xy <- sum(w * (x - mx) * (y - my)) / sw
  cov_xy / sqrt(vx * vy)
}

safe_cor <- function(x, y, method = "pearson") {
  if(length(unique(x[is.finite(x)])) < 2 || length(unique(y[is.finite(y)])) < 2) {
    return(NA_real_)
  }
  suppressWarnings(stats::cor(x, y, method = method))
}

# Two-step latent Gaussian correlations use weighted marginal thresholds and
# a conditional or bivariate likelihood. Ordinal scores define category order.
weighted_latent_corr <- function(x,y,x_type,y_type,w=NULL) {
  if(is.null(w)) w <- rep(1,length(x))
  w <- w/sum(w)
  if(length(unique(x))<2 || length(unique(y))<2) stop("Insufficient category variation.")
  thresholds <- function(z) {
    levels <- sort(unique(z)); probability <- vapply(levels,function(v) sum(w[z==v]),numeric(1))
    list(index=match(z,levels),cut=c(-Inf,stats::qnorm(head(cumsum(probability),-1)),Inf))
  }
  if(x_type=="continuous" || y_type=="continuous") {
    if(y_type=="continuous") {z<-x;x<-y;y<-z}
    mx <- sum(w*x);sx <- sqrt(sum(w*(x-mx)^2));x <- (x-mx)/sx
    t <- thresholds(y)
    objective <- function(rho) {
      prob <- stats::pnorm((t$cut[t$index+1]-rho*x)/sqrt(1-rho^2))-
        stats::pnorm((t$cut[t$index]-rho*x)/sqrt(1-rho^2))
      -sum(w*log(pmax(prob,1e-15)))
    }
  } else {
    tx <- thresholds(x);ty <- thresholds(y)
    counts <- matrix(0,length(tx$cut)-1,length(ty$cut)-1)
    for(j in seq_along(w)) counts[tx$index[j],ty$index[j]] <- counts[tx$index[j],ty$index[j]]+w[j]
    cells <- which(counts>0,arr.ind=TRUE)
    objective <- function(rho) {
      probs <- vapply(seq_len(nrow(cells)),function(k) {
        i<-cells[k,1];j<-cells[k,2]
        stats::integrate(function(z) stats::dnorm(z)*
          (stats::pnorm((ty$cut[j+1]-rho*z)/sqrt(1-rho^2))-
             stats::pnorm((ty$cut[j]-rho*z)/sqrt(1-rho^2))),
          tx$cut[i],tx$cut[i+1],rel.tol=1e-7)$value
      },numeric(1))
      -sum(counts[cells]*log(pmax(probs,1e-15)))
    }
  }
  fit <- stats::optimize(objective,c(-.995,.995),tol=1e-7)
  if(abs(fit$minimum)>.9949) stop("Latent correlation is at the search boundary.")
  fit$minimum
}

bootstrap_corr_vcov <- function(prepared_data, vars, types, outcome, weights,
                                bootstrap = 1000, seed = NULL,
                                use_fisher_z = TRUE, min_non_missing = 4,
                                correlation_scale="observed",weighting="inverse_variance",
                                fallback="error",clusters=NULL) {
  p <- length(vars)
  pair_grid <- utils::combn(vars, 2)
  k <- ncol(pair_grid)
  n <- length(prepared_data[[vars[1]]])

  if(!is.null(seed)) {
    had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
    on.exit(if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  units <- if(is.null(clusters)) as.list(seq_len(n)) else split(seq_len(n),clusters)
  if(length(units)<2) stop("Bootstrap requires at least two independent units.")
  reps <- matrix(NA_real_, nrow = bootstrap, ncol = k)
  fallback_count <- 0L

  for(b in seq_len(bootstrap)) {
    idx <- unlist(units[sample.int(length(units),length(units),replace=TRUE)],use.names=FALSE)
    wb <- weights[idx]

    rv <- rep(NA_real_, k)
    for(i in seq_len(k)) {
      xname <- pair_grid[1, i]
      yname <- pair_grid[2, i]
      use_w <- weighting=="inverse_variance" || (weighting=="outcome_only" && (identical(xname, outcome) || identical(yname, outcome)))
      corr_out <- compute_pair_corr(
        x = prepared_data[[xname]][idx],
        y = prepared_data[[yname]][idx],
        x_type = types[[xname]],
        y_type = types[[yname]],
        weights = if(use_w) wb else NULL,
        min_non_missing = min_non_missing,correlation_scale=correlation_scale
      )
      if(grepl("failed",corr_out$method) && fallback=="observed") {
        fallback_count <- fallback_count+1L
        corr_out <- compute_pair_corr(prepared_data[[xname]][idx],prepared_data[[yname]][idx],
          types[[xname]],types[[yname]],if(use_w) wb else NULL,min_non_missing,"observed")
      }
      rv[i] <- corr_out$estimate
    }
    reps[b, ] <- rv
  }

  keep <- rowSums(is.finite(reps)) == k
  reps <- reps[keep, , drop = FALSE]
  diagnostics <- list(requested=bootstrap,accepted=nrow(reps),rejected=bootstrap-nrow(reps),
    success_rate=nrow(reps)/bootstrap,independent_units=length(units),
    resampling=if(is.null(clusters)) "rows" else "clusters",fallback_pairs=fallback_count,
    sufficient=nrow(reps)>=50 && nrow(reps)>=.8*bootstrap)
  if(nrow(reps) < 2) {
    out <- matrix(NA_real_,k,k)
    return(list(V = out, reps = reps,diagnostics=diagnostics))
  }

  reps_return <- reps
  if(use_fisher_z) {
    reps_z <- atanh(pmin(pmax(reps, -0.999999), 0.999999))
    Vz <- stats::cov(reps_z, use = "pairwise.complete.obs")

    rbar <- apply(reps_z, 2, mean, na.rm = TRUE)
    d <- 1 - tanh(rbar)^2
    D <- diag(d,nrow=length(d))
    V <- D %*% Vz %*% D
  } else {
    V <- stats::cov(reps, use = "pairwise.complete.obs")
  }

  V <- as.matrix(V)
  V <- (V + t(V)) / 2
  list(V = V, reps = reps_return,diagnostics=diagnostics)
}

#' Convert a Mixed Correlation Object to a mars-Compatible Object
#'
#' @param x An object returned by \code{\link{mixed_corr_meta}}.
#'
#' @returns A list object with the fields required by \code{\link{path_model}}.
#'
#' @examples
#' \donttest{
#' mixed_out <- mixed_corr_meta(
#'   data = teacher_expectancy,
#'   outcome = "yi",
#'   variance = "vi",
#'   moderators = c("year", "weeks", "setting", "tester"),
#'   bootstrap = 20,
#'   seed = 123
#' )
#' mars_like <- corr_to_mars(mixed_out)
#' names(mars_like)
#' }
#'
#' @export
corr_to_mars <- function(x) {
  if(inherits(x, "mars_corr")) return(x$mars_object)
  stop("`x` must inherit from 'mars_corr'.")
}
