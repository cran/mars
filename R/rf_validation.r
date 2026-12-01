#' Grouped Validation for Random Forest Meta-Analysis
#'
#' Refits the complete RF workflow inside folds that hold out whole studies or
#' outermost multilevel groups. Each training fold learns transformations,
#' sampling-covariance pooling, heterogeneity weights and any EM completion.
#'
#' @param object A fitted `mars_rf` object.
#' @param folds Number of folds, at least two and no more than independent groups.
#' @param seed Reproducible fold assignment and refitting seed. RNG state is restored.
#' @param permutation_repeats Number of held-out permutations per moderator;
#'   zero skips importance. Study-invariant predictors are permuted between groups
#'   as whole blocks. Varying predictors require exchangeable groups of equal size;
#'   otherwise their permutation importance is unavailable.
#' @returns A list with row-level held-out predictions, pooled sampling-variance
#'   weighted RMSE and R-squared, outcome-specific metrics, fold diagnostics and
#'   permutation importance. Importance is the increase in weighted squared error
#'   on held-out data, averaged over repetitions and folds using evaluation weights.
#'   Negative values are possible. Results condition on the supplied tuning choices.
#' @details This evaluates population prediction for new groups. Tuning or selecting
#'   moderators with these same folds requires an additional outer validation loop.
#'   Errors in a fold are recorded, not replaced with in-sample predictions; pooled
#'   metrics use successful folds and report coverage. With EM, held-out continuous
#'   predictors are completed using training-fold conditional-normal moments.
#'   Missing categorical prediction moderators are unsupported. Coverage counts
#'   independent groups represented by successful evaluated rows. Errors predict
#'   observed effects rather than latent true effects; studies with greater precision
#'   or more observations can contribute more to pooled scores. Multivariate pooled
#'   R-squared can reflect different outcome means, so inspect by_effect. Permutations
#'   require exchangeable groups and compatible within-group ordering; with EM they
#'   act on completed held-out moderators. At least two held-out groups are required.
#'   Structural effect identity is not included in permutation importance.
#' @examples
#' fit <- mars_rf_univariate(teacher_expectancy, yi ~ year + weeks,
#'   "study", "vi", num_trees = 5, seed = 1)
#' validation <- mars_rf_validate(fit, folds = 3, seed = 2)
#' validation$metrics
#' @export
mars_rf_validate <- function(object, folds = 5L, seed = 1L, permutation_repeats = 0L) {
  if(!inherits(object, "mars_rf") || is.null(object$refit_args)) stop("Supply an RF fit with stored refitting arguments")
  args <- object$refit_args; data <- args$data; id <- args$studyID
  units <- sort(unique(as.character(data[[id]])))
  valid_integer <- function(z, min) is.numeric(z) && length(z) == 1L && is.finite(z) && z >= min && z == floor(z)
  if(anyNA(data[[id]]) || !valid_integer(folds, 2) || folds > length(units)) stop("folds must be between two and the number of independent groups")
  if(!valid_integer(permutation_repeats, 0)) stop("permutation_repeats must be a nonnegative integer")
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if(had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else
    if(exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  assignment <- setNames(sample(rep(seq_len(folds), length.out = length(units))), units)
  results <- diagnostics <- importance <- list()
  moderators <- if(!is.null(args$formula)) all.vars(mars_rf_parse_formula(args$formula)$fixed) else
    all.vars(args$multivariate_covs)
  # Outcomes and identifiers cannot be permuted as candidate moderators.
  forbidden <- unique(c(id, args$variance, args$effectID, args$effectsize_name, args$variable_names,
    if(!is.null(args$formula)) all.vars(args$formula[[2]])))
  moderators <- setdiff(moderators, forbidden)
  for(f in seq_len(folds)) {
    test <- assignment[as.character(data[[id]])] == f
    result <- tryCatch({
      train_args <- args; train_args$data <- data[!test,,drop=FALSE]; train_args$seed <- seed+f
      fit <- do.call(mars_rf, train_args)
      test_args <- args[intersect(names(args), names(formals(mars_rf_prepare_data)))]
      test_args$data <- data[test,,drop=FALSE]
      # Fold completion is learned exclusively from train_args; prepare only targets here.
      if(args$missing == "em") {
        test_args$data <- mars_rf_em_predict(fit$em_spec, test_args$data)
        test_args$missing <- "keep"
      }
      held <- do.call(mars_rf_prepare_data, test_args)
      predicted <- stats::predict(fit, held$model_data, re_form = "population", matrix_action = "none")
      effect <- if(is.null(held$effect_id)) rep("response", length(predicted)) else as.character(held$model_data[[held$effect_id]])
      table <- data.frame(fold = f, group = as.character(held$resample_id), effect = effect,
        actual = held$response, predicted = predicted, weight = held$case_weights)
      # Do not normalize weights separately across folds: recover raw precision.
      table$weight <- 1/mars_rf_variances(held$covariance_info, length(predicted))
      if(permutation_repeats > 0L) for(nm in moderators) {
        increases <- numeric(); note <- ""
        for(repeat_id in seq_len(permutation_repeats)) {
          if(length(unique(held$model_data[[held$study_id]])) < 2L) {
            note <- "At least two held-out groups are required for permutation"; break
          }
          perm <- mars_rf_permute_groups(held$model_data, held$study_id, nm)
          if(is.null(perm)) {note <- "Unequal group sizes for a within-group varying predictor"; break}
          pp <- tryCatch(stats::predict(fit, perm, re_form = "population", matrix_action = "none"),
            error = function(e) e)
          if(inherits(pp, "error")) { note <- conditionMessage(pp); break }
          increases <- c(increases, stats::weighted.mean((held$response-pp)^2-(held$response-predicted)^2, table$weight))
        }
        importance[[length(importance)+1L]] <- data.frame(fold = f, predictor = nm,
          importance = if(length(increases) == permutation_repeats) mean(increases) else NA_real_,
          weight = sum(table$weight), note = note)
      }
      list(table = table, fit = fit)
    }, error = function(e) e)
    if(inherits(result, "error")) {
      diagnostics[[f]] <- data.frame(fold = f, groups = sum(assignment == f), status = "failed", reason = conditionMessage(result))
    } else {
      results[[f]] <- result$table
      diagnostics[[f]] <- data.frame(fold = f, groups = sum(assignment == f), status = "ok", reason = "")
    }
  }
  predictions <- if(length(results)) do.call(rbind, results) else data.frame()
  # Coverage at the independent-group level includes failed or removed groups.
  coverage <- if(nrow(predictions)) length(unique(predictions$group))/length(units) else 0
  metrics <- if(nrow(predictions)) c(rmse = mars_rf_weighted_rmse(predictions$actual, predictions$predicted, predictions$weight),
    r2 = mars_rf_weighted_r2(predictions$actual, predictions$predicted, predictions$weight)) else c(rmse=NA_real_,r2=NA_real_)
  per_effect <- if(nrow(predictions)) mars_rf_metrics_by_effect(predictions$actual, predictions$predicted, predictions$weight, predictions$effect) else data.frame()
  per_fold <- if(length(importance)) do.call(rbind, importance) else data.frame()
  aggregated <- if(nrow(per_fold)) do.call(rbind, lapply(unique(per_fold$predictor), function(nm) {
    z <- per_fold[per_fold$predictor == nm,,drop=FALSE]; ok <- is.finite(z$importance)
    data.frame(predictor = nm, importance = if(any(ok)) stats::weighted.mean(z$importance[ok],z$weight[ok]) else NA_real_,
      evaluated_folds = sum(ok), requested_folds = folds)
  })) else data.frame()
  out <- list(predictions = predictions, metrics = metrics, coverage = coverage, by_effect = per_effect,
    folds = do.call(rbind, diagnostics), assignments = assignment, permutation_importance = aggregated,
    permutation_by_fold = per_fold, seed = seed,
    evaluation = "Population prediction for held-out groups; sampling-variance weighted response-scale errors")
  class(out) <- "mars_rf_validation"
  out
}

mars_rf_permute_groups <- function(data, id, predictor) {
  rows <- split(seq_len(nrow(data)), as.character(data[[id]]))
  invariant <- all(vapply(rows, function(i) length(unique(data[[predictor]][i])) <= 1L, logical(1)))
  permutation <- sample(seq_along(rows))
  if(!invariant && length(unique(lengths(rows))) != 1L) return(NULL)
  out <- data
  for(j in seq_along(rows)) out[[predictor]][rows[[j]]] <- if(invariant)
    data[[predictor]][rows[[permutation[j]]][1]] else data[[predictor]][rows[[permutation[j]]]]
  out
}
