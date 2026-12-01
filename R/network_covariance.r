# Observation identity is independent of comparison/random-effect identity.
nma_observation_ids <- function(data, observation_id = NULL) {
  ids <- if(is.null(observation_id)) as.character(seq_len(nrow(data))) else {
    if(length(observation_id) != 1L || !observation_id %in% names(data))
      stop("observation_id must name a data column.")
    as.character(data[[observation_id]])
  }
  if(anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Observation IDs must be nonmissing, nonempty, and unique.")
  ids
}

nma_validate_covariance <- function(S, ids, repair = c("error", "roundoff"), tolerance = 1e-10) {
  repair <- match.arg(repair)
  S <- as.matrix(S)
  if(!is.numeric(S) || !identical(dim(S), c(length(ids), length(ids))) || any(!is.finite(S)))
    stop("Sampling covariance must be a finite numeric square matrix matching observations.")
  if(is.null(rownames(S)) || is.null(colnames(S)) || anyDuplicated(rownames(S)) ||
     anyDuplicated(colnames(S)) || !setequal(rownames(S), ids) || !setequal(colnames(S), ids))
    stop("Covariance row and column names must match observation IDs exactly.")
  S <- S[ids, ids, drop = FALSE]
  scale <- max(abs(S), .Machine$double.eps)
  if(max(abs(S - t(S))) > tolerance * scale) stop("Sampling covariance is not symmetric.")
  S <- (S + t(S))/2
  if(any(diag(S) <= 0)) stop("Sampling variances must be positive.")
  ee <- eigen(S, symmetric = TRUE)
  adjustment <- 0
  if(min(ee$values) < 0) {
    if(min(ee$values) < -tolerance * scale || repair == "error")
      stop("Sampling covariance is not positive semidefinite; use repair='roundoff' only for numerical roundoff.")
    adjusted <- ee$vectors %*% (pmax(ee$values, 0) * t(ee$vectors))
    adjustment <- max(abs(adjusted - S))
    S <- adjusted
    dimnames(S) <- list(ids, ids)
  }
  attr(S, "adjustment") <- adjustment
  S
}

nma_input_covariance <- function(data, ids, study_id, variance, sampling_covariance = NULL,
                                 repair = "error") {
  studies <- as.character(data[[study_id]])
  if(anyNA(studies) || any(!nzchar(studies))) stop("Study IDs must be nonmissing and nonempty.")
  v <- data[[variance]]
  if(!is.numeric(v) || any(!is.finite(v)) || any(v <= 0)) stop("Variances must be finite and positive.")
  block_adjustment <- 0
  if(is.null(sampling_covariance)) {
    S <- diag(v, nrow = length(v)); dimnames(S) <- list(ids, ids)
  } else if(is.list(sampling_covariance) && !is.data.frame(sampling_covariance)) {
    if(is.null(names(sampling_covariance)) || anyDuplicated(names(sampling_covariance)) ||
       !setequal(names(sampling_covariance), unique(studies)))
      stop("Covariance blocks must be named by study, with exactly one block per study.")
    S <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    for(s in unique(studies)) {
      ii <- which(studies == s)
      block <- nma_validate_covariance(sampling_covariance[[s]], ids[ii], repair)
      block_adjustment <- max(block_adjustment, attr(block,"adjustment"))
      S[ii, ii] <- block
    }
  } else {
    S <- as.matrix(sampling_covariance)
  }
  S <- nma_validate_covariance(S, ids, repair)
  if(any(abs(diag(S) - v) > 1e-7 * pmax(v, .Machine$double.eps)))
    stop("Covariance diagonal disagrees with the variance column.")
  attr(S,"adjustment") <- max(attr(S,"adjustment"),block_adjustment)
  cross_study <- outer(studies, studies, `!=`)
  if(any(abs(S[cross_study]) > 1e-10 * max(diag(S))))
    stop("Cross-study sampling covariance is unsupported; define independent clusters explicitly.")
  S
}

nma_require_estimable <- function(X) {
  if(!ncol(X) || qr(X)$rank < ncol(X))
    stop("Network design is rank deficient: disconnected treatments or nonestimable outcome/time/moderator effects.")
  invisible(TRUE)
}

# Comparison-based likelihood adapter. New one-stage models use explicit Z selection matrices.
mars_sampling_block <- function(S, index) {
  if(isTRUE(attr(S, "observation_local"))) return(S)
  if(is.matrix(S)) S[index,index,drop=FALSE] else S[index]
}
