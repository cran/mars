#' Math Correlations Data
#'
#' Seven study-level correlation matrices for achievement and mathematics
#' teaching-efficacy variables. The object is stored as a list containing the
#' correlation matrices and their corresponding sample sizes, and is useful for
#' examples involving correlation-matrix synthesis and path modeling.
#'
#' @format A nested list with two elements:
#' \describe{
#'   \item{math_correlations}{A named list of seven 3-by-3 correlation
#'     matrices. Matrix variables are \code{ACH} (achievement),
#'     \code{PTE} (personal teaching efficacy), and \code{GTE} (general
#'     teaching efficacy).}
#'   \item{sample_size}{Numeric vector of study sample sizes aligned with
#'     \code{math_correlations}.}
#' }
#'
#' @source Packaged example data derived from the math-correlation examples in
#' the source repository; see \code{data-raw/math-corr.r}.
#'
#' @examples
#' math_correlations
"math_correlations"
