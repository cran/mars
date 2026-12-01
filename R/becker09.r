#' Becker 2009 Correlation Data
#'
#' Study-level correlations among cognitive anxiety, somatic anxiety,
#' self-confidence, and performance. The data include complete and incomplete
#' correlation matrices and are used throughout \pkg{mars} examples for
#' multivariate correlation synthesis, path modeling, latent factor models, and
#' synthesis reports.
#'
#' @format A data frame with 10 rows and 9 columns:
#' \describe{
#'   \item{ID}{Study identifier.}
#'   \item{N}{Study sample size.}
#'   \item{Team}{Moderator indicating individual (\code{I}) or team
#'     (\code{T}) sport context.}
#'   \item{Cognitive_Performance}{Correlation between cognitive anxiety and
#'     performance.}
#'   \item{Somatic_Performance}{Correlation between somatic anxiety and
#'     performance.}
#'   \item{Selfconfidence_Performance}{Correlation between self-confidence and
#'     performance.}
#'   \item{Somatic_Cognitive}{Correlation between somatic anxiety and cognitive
#'     anxiety.}
#'   \item{Selfconfidence_Cognitive}{Correlation between self-confidence and
#'     cognitive anxiety.}
#'   \item{Selfconfidence_Somatic}{Correlation between self-confidence and
#'     somatic anxiety.}
#' }
#'
#' @source Becker correlation-synthesis example data included with the package;
#' see \code{inst/raw_data/Becker09.csv}.
#'
#' @references
#' Becker, B. J. and Aloe, A. M. (2019). Model-Based Meta-Analysis and Related
#' Approaches. In H. Cooper, L. V. Hedges, and J. C. Valentine (Eds.),
#' The Handbook of Research Synthesis and Meta-Analysis (3rd ed., pp. 339-363).
#' Russell Sage Foundation. See this chapter for methodological background.
#'
#' @examples
#' becker09
"becker09"
