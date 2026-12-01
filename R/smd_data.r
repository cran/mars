#' Simulated Multivariate Standardized Mean Difference Data
#'
#' Simulated standardized mean difference data with multiple outcomes nested
#' within studies. The data are used in examples for multivariate SMD workflows
#' and methodology-adjusted substantive meta-regression.
#'
#' @format A data frame with 14 rows and 7 columns:
#' \describe{
#'   \item{study}{Study identifier.}
#'   \item{d}{Observed standardized mean difference.}
#'   \item{SE}{Standard error of \code{d}.}
#'   \item{N}{Total study sample size.}
#'   \item{nt}{Treatment-group sample size.}
#'   \item{nc}{Control-group sample size.}
#'   \item{r2do}{Assumed within-study outcome correlation used when building
#'     SMD covariance matrices.}
#' }
#'
#' @source Simulated for package examples; see \code{data-raw/smd-data-sim.r}
#' in the source repository for the data-generation code.
#'
#' @examples
#' smd_data
"smd_data"
