#' Teacher Expectancy Data
#'
#' Teacher expectancy intervention study data with observed effect sizes and variances.
#'
#' @format A dataframe with 19 rows and 10 columns:
#' \describe{
#'   \item{study}{Study identifier.}
#'   \item{author}{Study author(s).}
#'   \item{year}{Publication year.}
#'   \item{weeks}{Duration of intervention in weeks.}
#'   \item{setting}{Testing setting (`group` or `indiv`).}
#'   \item{tester}{Tester awareness (`aware` or `blind`).}
#'   \item{n1i}{Treatment group sample size.}
#'   \item{n2i}{Control group sample size.}
#'   \item{yi}{Observed effect size.}
#'   \item{vi}{Sampling variance of effect size.}
#' }
#'
#' @examples
#' teacher_expectancy
"teacher_expectancy"
