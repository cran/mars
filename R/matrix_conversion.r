# Convert a square matrix to its lower-triangular elements.
#
# These helpers are intentionally internal. Elements are read in R's
# column-major order, which is the ordering used throughout the package for
# vectors of correlations and covariances.
matrix_to_lower_vector <- function(x, diag = FALSE) {
  if(length(dim(x)) != 2L || nrow(x) != ncol(x)) {
    stop("`x` must be a square matrix-like object.", call. = FALSE)
  }
  if(!is.logical(diag) || length(diag) != 1L || is.na(diag)) {
    stop("`diag` must be TRUE or FALSE.", call. = FALSE)
  }

  as.vector(x[lower.tri(x, diag = diag)])
}

# Convert lower-triangular elements to a symmetric matrix.
#
# When `diag` is FALSE, the inferred matrix diagonal is left as NA. `order`
# optionally describes where each supplied value belongs in the lower-triangle
# vector before the symmetric matrix is assembled.
lower_vector_to_symmetric <- function(x, diag = FALSE, order = NULL) {
  if(!is.logical(diag) || length(diag) != 1L || is.na(diag)) {
    stop("`diag` must be TRUE or FALSE.", call. = FALSE)
  }

  vector_length <- length(x)
  matrix_order <- if(diag) {
    (sqrt(1 + 8 * vector_length) - 1) / 2
  } else {
    (sqrt(1 + 8 * vector_length) + 1) / 2
  }
  matrix_order <- as.integer(round(matrix_order))

  expected_length <- if(diag) {
    matrix_order * (matrix_order + 1) / 2
  } else {
    matrix_order * (matrix_order - 1) / 2
  }
  if(expected_length != vector_length) {
    stop("Length of `x` is incompatible with a symmetric matrix.", call. = FALSE)
  }

  if(!is.null(order)) {
    valid_order <- is.numeric(order) &&
      length(order) == vector_length &&
      !anyNA(order) &&
      all(is.finite(order)) &&
      all(order == as.integer(order)) &&
      identical(sort(as.integer(order)), seq_len(vector_length))
    if(!valid_order) {
      stop("`order` must be a permutation of the positions in `x`.", call. = FALSE)
    }

    reordered <- x
    reordered[order] <- x
    x <- reordered
  }

  out <- matrix(NA, nrow = matrix_order, ncol = matrix_order)
  lower <- lower.tri(out, diag = diag)
  out[lower] <- x

  upper <- upper.tri(out)
  out[upper] <- t(out)[upper]
  out
}
