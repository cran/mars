# Shared adapter for diagnostic sampling blocks in observation order.
dta_gaussian_fit <- function(prepared, effect_ids, estimation_method, structure, control) {
  blocks <- prepared$sampling_covariance
  inverse_blocks <- lapply(blocks, function(V) {
    if(rcond(stats::cov2cor(V)) <= 1e-12) return(NULL)
    tryCatch(chol2inv(chol(V)), error = function(e) NULL)
  })
  singular <- vapply(inverse_blocks, is.null, logical(1))
  if(any(singular))
    stop("Sampling covariance must be positive definite. Singular or nearly singular blocks in ",
         paste(names(blocks)[singular], collapse = ", "))

  effects <- prepared$effects
  effects$effect_id <- factor(effects$effect_id, levels = effect_ids)
  fit <- mars(data = effects, studyID = "study_id", effectID = "effect_id",
              sample_size = "total", effectsize_type = "precomputed",
              effectsize_name = "yi", variance = "vi", varcov_type = "multilevel",
              weights = as.matrix(Matrix::bdiag(inverse_blocks)), structure = structure,
              estimation_method = estimation_method, control = control)
  tau <- fit$est_values$Tau
  dimnames(tau) <- list(effect_ids, effect_ids)
  list(fit = fit, tau = tau)
}
