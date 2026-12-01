#' Modified School Calendar Meta-analysis Data
#'
#' Results from studies of modified school calendars and student achievement.
#' The effect sizes are nested within school districts, making the data useful
#' for multilevel meta-analysis, scale-location models, alternative estimation
#' workflows, and diagnostics examples in \pkg{mars}.
#'
#' @format A data frame with 56 rows and 5 columns:
#' \describe{
#'   \item{district}{School district identifier.}
#'   \item{study}{Study identifier within district.}
#'   \item{effect}{Standardized reading-achievement effect size comparing
#'     year-round and traditional school calendars.}
#'   \item{var}{Within-study sampling variance of \code{effect}.}
#'   \item{year}{Year when the study was performed.}
#' }
#'
#' @source Konstantopoulos, S. (2011). Fixed effects and variance components
#' estimation in three-level meta-analysis. \emph{Research Synthesis Methods},
#' 2(1), 61-76. The data are also distributed with the \pkg{mixmeta} package.
#'
#' @examples
#' school
"school"
