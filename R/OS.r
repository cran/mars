# Internal helper for the Olkin-Siotani numerator.
OS <- function(data) {
  nvar <- ncol(data)

  pp <- nvar * (nvar - 1) / 2 #number of correlations

  pair_idx <- utils::combn(nvar, 2)
  covmt <- matrix(0, nrow = pp, ncol = pp)

  for (i in seq_len(pp)) {
    s <- pair_idx[1, i]
    t <- pair_idx[2, i]

    for (j in i:pp) {
      u <- pair_idx[1, j]
      v <- pair_idx[2, j]

      x <- 0.5 *
        data[s, t] *
        data[u, v] *
        ((data[s, u])^2 + (data[s, v])^2 + (data[t, u])^2 + (data[t, v])^2) +
        data[s, u] * data[t, v] +
        data[s, v] * data[t, u]

      y <- data[s, t] *
        data[s, u] *
        data[s, v] +
        data[t, s] * data[t, u] * data[t, v] +
        data[u, s] * data[u, t] * data[u, v] +
        data[v, s] * data[v, t] * data[v, u]

      covmt[i, j] <- x - y
      covmt[j, i] <- covmt[i, j]
    }
  }

  covmt
}


#' Olkin & Siotani variance-covariance matrix
#'
#' Computes the Olkin & Siotani (1976) asymptotic variance-covariance matrix
#' for the unique elements of one or more correlation matrices. The resulting
#' matrices can be used as within-study sampling covariance matrices when
#' synthesizing dependent correlations.
#'
#' @param data A list of square, symmetric correlation matrices. Each matrix
#'   should contain the same variables in the same order. Missing correlations
#'   may be coded as `NA`.
#' @param n Numeric vector of study sample sizes, in the same order as `data`.
#' @param type Character string specifying how the Olkin and Siotani numerator
#'   is computed before division by the study-specific sample sizes. See
#'   Details.
#'
#' @details
#' For a correlation matrix with `p` variables, each returned matrix has
#' `p * (p - 1) / 2` rows and columns, corresponding to the vector of unique
#' off-diagonal correlations ordered as the pairs returned by
#' `utils::combn(p, 2)`: `(1, 2)`, `(1, 3)`, ..., `(p - 1, p)`. The function
#' returns one variance-covariance matrix per study.
#'
#' Let `R` be the correlation matrix used for the numerator, and let `r_ab`
#' denote the correlation between variables `a` and `b`. For two correlations
#' indexed by variable pairs `(s, t)` and `(u, v)`, the Olkin-Siotani numerator
#' element is
#'
#' \deqn{
#' A_{st,uv} =
#' \frac{1}{2} r_{st} r_{uv}
#' \left(r_{su}^2 + r_{sv}^2 + r_{tu}^2 + r_{tv}^2\right)
#' + r_{su} r_{tv} + r_{sv} r_{tu}
#' - r_{st} r_{su} r_{sv}
#' - r_{ts} r_{tu} r_{tv}
#' - r_{us} r_{ut} r_{uv}
#' - r_{vs} r_{vt} r_{vu}.
#' }
#'
#' For study `i`, the returned sampling variance-covariance matrix is
#' \eqn{A_i/n_i}, where \eqn{A_i} is either study-specific or computed from a pooled
#' correlation matrix depending on `type`.
#'
#' The `type` argument controls how the correlation matrix used in the
#' Olkin-Siotani numerator is obtained:
#' + `average`: Averages the
#'   correlation matrices element-wise using all available data, computes a single Olkin-Siotani
#'   numerator from that average matrix, and divides copies of that numerator by
#'   each study's sample size.
#' + `weighted`: Forms a sample-size-weighted average correlation matrix. For
#'   each correlation, studies with `NA` do not contribute to the weighted
#'   denominator. A single Olkin-Siotani numerator is computed from the weighted
#'   average matrix and divided by each study's sample size.
#' + `simple`: Computes the Olkin-Siotani numerator separately for each study's
#'   correlation matrix after replacing missing correlations with zero, then
#'   divides each numerator by that study's sample size.
#'
#' The `average` and `weighted` options impose a common correlation structure
#' across studies for the numerator, while `simple` lets the within-study
#' covariance structure vary by study.
#'
#' @references
#' Becker, B. J. (1992). Using results from replicated studies to estimate linear models. Journal of Educational Statistics, 17(4), 341-362.
#'
#' Olkin, I. and Siotani, M. (1976). Asymptotic distribution of functions of a
#' correlation matrix. In S. Ikeda, T. Hayakawa, P. K. Sen, M. Siotani, and
#' Y. Fujikoshi (Eds.), Essays in Probability and Statistics: A Volume in Honor
#' of Professor Junjiro Ogawa (pp. 235-251). Shinko Tsusho.
#'
#' @returns A list of variance-covariance matrices with the same length as
#'   `data`. Each matrix corresponds to one study and is scaled by the
#'   associated value in `n`.
#'
#' @examples
#' R1 <- matrix(c(1, .30, .20,
#'                .30, 1, .40,
#'                .20, .40, 1), 3, 3)
#' R2 <- matrix(c(1, .25, .10,
#'                .25, 1, .35,
#'                .10, .35, 1), 3, 3)
#' olkin_siotani(list(R1, R2), n = c(80, 100), type = "simple")
#'
#' @export
olkin_siotani <- function(data, n, type = c('average', 'weighted', 'simple')) {
  type <- match.arg(type)
  if(!is.list(data) || !length(data) || length(n)!=length(data) ||
     any(!is.finite(n) | n <= 3)) stop("Supply matrices and one finite sample size > 3 per matrix.")
  p <- nrow(data[[1]])
  if(any(vapply(data,function(R) !is.matrix(R) || !is.numeric(R) ||
      !identical(dim(R),c(p,p)) || !isTRUE(all.equal(R,t(R),check.attributes=FALSE)) ||
      any(!is.na(R) & (!is.finite(R) | abs(R)>1)) || any(diag(R)!=1),logical(1))))
    stop("Supply symmetric correlation matrices of equal dimensions with unit diagonals.")
  if (type == 'average') {
    numerator <- average_OS(data)
  } else {
    if (type == 'weighted') {
      numerator <- weighted_OS(data, n)
    } else {
      numerator <- simple_OS(data)
    }
  }

  mapply("/", numerator, n, SIMPLIFY = FALSE)
}

simple_OS <- function(data) {
  data_nomissing <- lapply(data, function(x) replace(x, is.na(x), 0)) # replacing NA by 0

  lapply(data_nomissing, OS)
}


average_OS <- function(data) {
  data_nomissing <- lapply(data, function(x) replace(x, is.na(x), 0)) # replacing NA by 0
  counts <- Reduce('+',lapply(data,function(x) !is.na(x)))
  if(any(counts==0)) stop("Every variable pair needs an observed correlation for pooled covariance construction.")
  data_average <- Reduce('+', data_nomissing) / counts

  num_elements <- diag(data_average) * length(data_nomissing) # number of elements in each mean

  diag(data_average) <- 1

  numerator <- OS(data_average)

  do.call("list", rep(list(numerator), length(data_nomissing)))
}


weighted_OS <- function(data, n) {
  data_nomissing <- lapply(data, function(x) replace(x, is.na(x), 0)) # replacing NA by 0

  data_list <- lapply(data_nomissing, matrix_to_lower_vector) # vectorize
  data_list_n <- mapply("*", data_list, n, SIMPLIFY = FALSE) # multiply by n
  data_sum <- Reduce("+", data_list_n)

  data_withmissing <- lapply(data, matrix_to_lower_vector) # vectorize corr matrix with NA
  missing_loc <- lapply(data_withmissing, is.na) # identify elements with NA
  missing_sampsize <- lapply(seq_along(missing_loc), function(i) {
    ifelse(missing_loc[[i]] == FALSE, n[[i]], NA)
  }) # replace FALSE by sample size

  sample_size <- colSums(do.call(rbind, missing_sampsize), na.rm = TRUE) # sum columns across list
  if(any(sample_size==0)) stop("Every variable pair needs an observed correlation for pooled covariance construction.")

  data_average <- data_sum / sample_size

  data_matrix <- lower_vector_to_symmetric(data_average, diag = FALSE, order = NULL)
  diag(data_matrix) <- 1

  numerator <- OS(data_matrix) # OS for one

  do.call("list", rep(list(numerator), length(data_nomissing)))
}
