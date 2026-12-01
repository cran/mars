#' BCG Vaccine Trial Data
#'
#' Results from 13 prospective clinical trials comparing tuberculosis rates
#' among participants vaccinated with Bacillus Calmette-Guerin (BCG) and
#' unvaccinated controls. The data are useful for univariate meta-analysis,
#' meta-regression, residual diagnostics, publication-bias examples, and
#' profile-likelihood examples in \pkg{mars}.
#'
#' @format A data frame with 13 rows and 11 columns:
#' \describe{
#'   \item{trial}{Trial identifier.}
#'   \item{author}{Study author label.}
#'   \item{year}{Publication year.}
#'   \item{tpos}{Number of tuberculosis cases in the vaccinated group.}
#'   \item{tneg}{Number without tuberculosis in the vaccinated group.}
#'   \item{cpos}{Number of tuberculosis cases in the control group.}
#'   \item{cneg}{Number without tuberculosis in the control group.}
#'   \item{ablat}{Absolute latitude of the study location, in degrees.}
#'   \item{alloc}{Treatment-allocation method.}
#'   \item{yi}{Log risk-ratio effect-size estimate.}
#'   \item{vi}{Sampling variance of \code{yi}.}
#' }
#'
#' @source van Houwelingen, H. C., Arends, L. R., & Stijnen, T. (2002).
#' Advanced methods in meta-analysis: multivariate approach and
#' meta-regression. \emph{Statistics in Medicine}, 21(4), 589-624.
#' \doi{10.1002/sim.1040}.
#' The data are also distributed with the \pkg{mixmeta} package.
#'
#' @examples
#' bcg
"bcg"
