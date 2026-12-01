#' Higgins design-by-treatment incoherence tests
#'
#' Intended question: is there disagreement across treatment designs anywhere
#' in the network? Assess whether treatment means can be described by a coherent network after
#' accounting for the specified sampling covariance and treatment heterogeneity.
#' Available for all three joint network interfaces.
#'
#' @param object A fitted joint network model from [network_meta()] or
#'   [network_meta_coherent()]; for `summary()`, a result returned by
#'   `network_design_incoherence()`.
#' @param method `wald` (default) for the Higgins/White design-by-treatment Wald
#'   test with heterogeneity refitted under the alternative by REML; `conditional`
#'   for a Wald test with fitted covariance fixed; or `ML` for a likelihood-ratio
#'   test with both models refitted by ML.
#' @param adjust Multiplicity correction for the local design-deviation tests:
#'   `none`, `holm`, or `bonferroni`. All requested pairs form the family, including
#'   nonestimable hypotheses. The global test is separate and remains unadjusted.
#' @param local_covariance Covariance for local symmetric side-splitting Wald
#'   tests: `gls` (default) conditions on fitted heterogeneity; `observed` uses
#'   the mean-coefficient block of the inverse joint observed information,
#'   including heterogeneity uncertainty, to reproduce Stata's `network sidesplit`
#'   default calculation (White, 2015). `observed` requires `method="wald"`.
#'   It affects local SEs, confidence limits, Wald statistics and p-values;
#'   gamma estimates, heterogeneity fits and the global test are unchanged.
#' @details
#' Printed output states the research question and global null hypothesis that
#' all identifiable design-by-treatment interaction parameters are zero. The local
#' section separately states that each pair's identifiable targeted deviation
#' parameters are zero under the symmetric side-splitting model (White, 2015).
#'
#' The null mean model is \eqn{E(y_i)=X_i d}. The alternative adds columns
#' \eqn{W_i\gamma}; the null hypothesis is that all identifiable added
#' coefficients are zero. Covariance remains sampling covariance plus the selected
#' signed random-treatment covariance. Only columns increasing the mean-design rank
#' are retained. Thus `df` is the number of independently testable added parameters,
#' not the number of graphical triangles.
#'
#' \strong{Global test.} A study design is the set of treatments observed in that
#' study, across its rows. The function interacts design indicators with the basic
#'  treatment-effect design `Z`. Mean strata receive separate interactions when
#' specified. Existing moderator slopes remain in the mean model; this extension
#' does not add design-specific moderator slopes. The joint test assesses
#' between-design disagreement. Within-study multi-arm contrast identities are
#' preserved, so a triangle supplied solely by one common multi-arm design does not
#' create an independent incoherence parameter.
#'
#' \strong{Local tests.} For each unordered treatment pair A/B, eligible designs
#' contain both treatments. Treatment B is perturbed by +1/2 and A by -1/2 in those
#' studies; other treatments are unchanged. The perturbation of a contrast is the
#' second treatment's shift minus the first's. One added column is constructed per
#' mean stratum. These are White's (2015, section 3.6, Table 1) symmetric
#' side-splitting tests, preserving multi-arm identities. They are not independent
#' direct/indirect splits, and a significant
#' result does not uniquely identify a problematic comparison or study.
#' Qin et al. (2024, equation 3) describe the symmetric side-splitting model
#' and its restrictions relative to the full design-by-treatment interaction model.
#'
#' The local mean model is \eqn{E(y)=Xd+w_{AB}\gamma_{AB}}. The sign of gamma
#' follows treatment B minus A, shown in `contrast`. For a single estimable
#' coefficient, `local` reports `gamma`, `se_gamma`, `ci_lower`, and `ci_upper`.
#' The intervals are pointwise 95% normal Wald intervals, regardless of `adjust`
#' or the primary fit's confidence level. With augmented matrix A and fitted total
#' covariance V, GLS coefficient covariance is \eqn{(A^T V^{-1} A)^{-1}}. Its added
#' coefficient block supplies gamma's covariance with `local_covariance="gls"`;
#' heterogeneity estimation uncertainty is then not additionally propagated.
#' For multiple mean strata,
#' `local_coefficients` reports each retained gamma separately while `local`
#' retains the joint test. Scalar gamma fields are missing when more than one
#' coefficient is tested. A likelihood-ratio test still reports Wald coefficient
#' intervals, which need not agree with its p-value.
#'
#' \strong{Refitted Wald calculation.} Fit the augmented design-by-treatment mean
#' model by REML and jointly test its identifiable added coefficients using their
#' model covariance and a chi-squared reference. Heterogeneity is estimated under
#' this alternative, unless fixed through `tau2` or `heterogeneity="none"`.
#' This follows Higgins et al. and White et al. (2012). Failure to identify or
#' estimate the alternative is reported as nonestimable, rather than as agreement.
#'
#' \strong{Observed-information local covariance.} With `method="wald"` and
#' `local_covariance="observed"`, let theta contain the free heterogeneity
#' covariance parameters, V=V(theta), and A the augmented local mean matrix.
#' The joint observed information is the Hessian, with respect to both beta and
#' theta, of
#' \deqn{\tfrac12[\log|V|+(y-A\beta)^T V^{-1}(y-A\beta)+\log|A^T V^{-1}A|].}
#' It is evaluated at the REML heterogeneity estimate and its GLS beta estimate.
#' The beta block of its inverse supplies the local coefficient covariance,
#' retaining the cross-information between mean and heterogeneity parameters.
#' This is not the Hessian of the profiled REML criterion with respect to beta.
#' `gls` instead inverts only the mean-information block. The observed option is
#' model-based and asymptotic, not a small-sample correction or a sandwich variance.
#' Pointwise 95% intervals still use normal quantiles and Holm still adjusts only
#' local p-values. White's Stata `mvmeta` default includes heterogeneity uncertainty;
#' its `nouncertainv` option describes the alternative conditional calculation.
#'
#' The observed calculation supports the fitted linear variance-component kernels
#' and interior unstructured heterogeneity covariance. Fixed `tau2` and
#' `heterogeneity="none"` have no estimated variance parameters, so both covariance
#' options reduce to GLS. An estimated variance on a boundary, singular information,
#' or non-positive-definite joint information makes the local test unavailable:
#' `estimable=FALSE` and `reason` explains why. No automatic GLS fallback or
#' positive-definiteness repair is performed. Use `detailed=TRUE` and
#' `estimable_only=FALSE` to inspect such rows. The default global GLS Wald test
#' is unaffected; conditional and ML tests reject the observed option explicitly.
#'
#' \strong{Conditional calculation.} Refit the augmented mean by generalized least
#' squares using the original fitted total covariance. Compute
#' \eqn{Q=\hat\gamma^T\operatorname{Var}(\hat\gamma)^{-1}\hat\gamma} and use a
#' chi-squared reference distribution with `df` degrees of freedom. This conditions
#' on fitted heterogeneity and does not propagate its estimation uncertainty.
#'
#' \strong{ML calculation.} Refit both null and alternative using ML, even when
#' the primary fit used REML. Calculate \eqn{D=2(\ell_{alternative}-\ell_{null})}
#' and compare with chi-squared(`df`). Heterogeneity is re-estimated unless the
#' original model fixed it through `tau2` or `heterogeneity="none"`. REML likelihoods
#' are not compared across different mean designs. Alternative optimization or
#' identifiability failures are marked in the output.
#'
#' \strong{Interpretation.} A small p-value indicates evidence against the specified
#' coherent mean model, conditional on its covariance and effect-modifier
#' assumptions. It does not measure the size or clinical importance of disagreement.
#' Use [network_nodesplit()] to examine direct-minus-indirect effects and intervals,
#' and [network_influence()] to investigate sensitivity. Large p-values can reflect
#' low power; they do not establish coherence or transitivity. Global and local
#' reference distributions are asymptotic. Local p-values are not multiplicity
#' adjusted unless `adjust` is supplied, and tests use model-based covariance even
#' for a primary CR1 fit. Local tests overlap: their statistics and df cannot be
#' summed to obtain within-design heterogeneity. Use [network_q_decomposition()].
#' @return A list of class `nma_design_incoherence` containing:
#' \describe{
#'   \item{global}{One-row table with `statistic`, `df`, `p_value`, and `estimable`.}
#'   \item{local}{The same fields for each treatment pair, plus `comparison`.
#'     A local row can jointly test several mean-stratum parameters. `p_adjusted`
#'     contains multiplicity-adjusted p-values. For one estimable coefficient,
#'     `gamma`, `se_gamma`, `ci_lower`, and `ci_upper` give the signed departure,
#'     its model-based SE and pointwise 95% interval; `contrast` states direction.}
#'   \item{local_coefficients}{One row per pair and mean stratum, including
#'     `gamma`, `se_gamma`, `ci_lower`, `ci_upper`, and `estimable`.
#'     Unavailable coefficients have missing estimates.}
#'   \item{local_covariance}{Requested local coefficient covariance: `gls` or
#'     `observed`. Fixed heterogeneity makes the two calculations identical.}
#'   \item{adjustment}{Local multiplicity method, family description and size.}
#'   \item{method, assumption}{Descriptions of the calculation and interpretation.}
#' }
#' With `method="wald"` or `method="ML"`, test tables also contain `null_heterogeneity`,
#' `alternative_heterogeneity`, convergence codes (zero indicates convergence), and
#' `reason`. Scalar variance components are labelled; unstructured matrices are
#' flattened in column-major basic-effect coordinate order. These strings are
#' summaries, not confidence intervals. Nonestimable tests have `estimable=FALSE`
#' and missing statistics/p-values; this is different from failing to reject a null.
#' Printing shows the global test and estimable local tests, with shared settings
#' reported once. Constant local df is printed above the results. With no local
#' adjustment, the duplicate adjusted-p column is omitted. Alternative-model
#' heterogeneity, convergence codes and nonestimability reasons remain in the
#' returned tables. Use `print(result, detailed=TRUE, estimable_only=FALSE)` to
#' inspect all diagnostic fields and rows. Display filtering does not change the
#' multiplicity family. `summary(result, digits=3)` remembers display preferences;
#' explicit print arguments override them. No stored values are rounded.
#' @seealso [network_incoherence()], [network_nodesplit()],
#'   [network_transitivity()], [network_incoherence_plot()].
#' @references Higgins, J. P. T., Jackson, D., Barrett, J. K., Lu, G., Ades,
#'   A. E., and White, I. R. (2012). Consistency and inconsistency in network
#'   meta-analysis: concepts and models for multi-arm studies. Research Synthesis
#'   Methods, 3, 98--110. \doi{10.1002/jrsm.1044}.
#'
#'   White, I. R., Barrett, J. K., Jackson, D., and Higgins, J. P. T. (2012).
#'   Consistency and inconsistency in network meta-analysis: model estimation
#'   using multivariate meta-regression. Research Synthesis Methods, 3, 111--125.
#'   \doi{10.1002/jrsm.1045}.
#'
#'   White, I. R. (2015). Network meta-analysis. The Stata Journal, 15(4),
#'   951--985. Section 3.6, Table 1. \doi{10.1177/1536867X1501500403}.
#'
#'   Qin, L., Zhao, S., Guo, W., Tong, T., and Yang, K. (2024). A comparison
#'   of two models for detecting inconsistency in network meta-analysis.
#'   Research Synthesis Methods, 15(6), 851--871. \doi{10.1002/jrsm.1734}.
#' @examples
#'  d <- data.frame(study=1:9, a=rep(c("A","A","B"),3),
#'    b=rep(c("B","C","C"),3), effect=rep(c(.2,.6,.2),3), variance=.04)
#'  fit <- network_meta(d,"study","a","b","effect","variance")
#'  network_design_incoherence(fit)$global
#'  network_design_incoherence(fit,method="ML")$local
#'  network_design_incoherence(fit,local_covariance="observed")$local
#' @export
network_design_incoherence <- function(object, method=c("wald","conditional","ML"),
                               adjust=c("none","holm","bonferroni"),
                               local_covariance=c("gls","observed")) {
  adjust <- match.arg(adjust)
  method<-match.arg(method)
  local_covariance <- match.arg(local_covariance)
  if(local_covariance=="observed" && method!="wald")
    stop("local_covariance='observed' requires method='wald'; conditional tests fix covariance and ML reports likelihood-ratio tests.")
  if(!inherits(object,"nma_coherent")) stop("Requires a one-stage coherent model.")
  if(method=="conditional") return(nma_design_test_result(nma_adjust_diagnostic_tests(nma_coherent_diagnostics(object),adjust)))
  fit<-object$fit; dat<-fit$data; X<-fit$design_matrix
  refit<-function(A) nma_coherent_estimate(dat$effect,A,fit$sampling_covariance,
      fit$blocks,fit$Z,fit$kernels,object$heterogeneity,object$fixed_tau2,if(method=="wald") "REML" else "ML",object$control)
  null<-refit(X)
  covariance_label<-function(f) if(is.null(f$Omega)) paste(names(f$variances),signif(f$variances,5),collapse="; ") else
    paste(signif(as.numeric(f$Omega),5),collapse=", ")
  test<-function(E,edge=NULL) {
    A<-X; retained<-integer()
    for(j in seq_len(ncol(E))) if(qr(cbind(A,E[,j]))$rank>ncol(A)) {
      A<-cbind(A,E[,j]); retained<-c(retained,j)
    }
    df<-ncol(A)-ncol(X)
    row<-data.frame(statistic=NA_real_,df=df,p_value=NA_real_,estimable=FALSE,
      null_heterogeneity=covariance_label(null),alternative_heterogeneity=NA_character_,
      null_convergence=null$convergence,alternative_convergence=NA_integer_,reason="")
    if(df==0) {row$reason<-"No independent incoherence parameters.";return(row)}
    if(ncol(A)>=nrow(A) && !fit$fixed_covariance) {row$reason<-"No residual information for alternative heterogeneity.";return(row)}
    alternative<-tryCatch(refit(A),error=function(e)e)
    if(inherits(alternative,"error")) {row$reason<-conditionMessage(alternative);return(row)}
    row$alternative_heterogeneity<-covariance_label(alternative)
    row$alternative_convergence<-alternative$convergence
    if(null$convergence!=0 || alternative$convergence!=0) {row$reason<-"Optimization did not converge.";return(row)}
    coefficient_covariance <- alternative$vcov
    if(!is.null(edge) && local_covariance=="observed") {
      observed <- tryCatch(nma_observed_coefficient_covariance(alternative,A,dat$effect),
                           error=function(e) e)
      if(inherits(observed,"error")) {row$reason<-conditionMessage(observed);return(row)}
      coefficient_covariance <- observed$vcov
    }
    statistic<-if(method=="wald") {
      added <- seq.int(ncol(X)+1L,ncol(A))
      as.numeric(crossprod(alternative$beta[added],
        solve(coefficient_covariance[added,added,drop=FALSE],alternative$beta[added])))
    } else 2*(alternative$logLik-null$logLik)
    if(statistic < -1e-6) {row$reason<-"Alternative likelihood is below null; inspect optimization.";return(row)}
    row$statistic<-max(0,statistic);row$p_value<-stats::pchisq(row$statistic,df,lower.tail=FALSE)
    row$estimable<-TRUE
    if(!is.null(edge)) {
      added <- seq.int(ncol(X)+1L,ncol(A))
      attr(row,"local_coefficients") <- nma_side_split_coefficients(object,edge,
        alternative$beta[added],coefficient_covariance[added,added,drop=FALSE],retained)
    }
    row
  }
  design<-vapply(split(seq_len(nrow(dat)),dat$study_id),function(ii)
      paste(sort(unique(c(dat$treatment_1[ii],dat$treatment_2[ii]))),collapse=" | "),character(1))[dat$study_id]
  E<-do.call(cbind,lapply(unique(design),function(d) fit$Z*(design==d)))
  edge<-nma_edge_label(object$effects$treatment_1,object$effects$treatment_2)
  local_results<-lapply(unique(edge),function(e) {
    r<-test(nma_local_design_deviation(object,e),edge=e)
    nma_side_split_row(r,object,e)
  })
  local<-do.call(rbind,lapply(local_results,`[[`,"test"))
  coefficients<-do.call(rbind,lapply(local_results,`[[`,"coefficients"))
  nma_design_test_result(nma_adjust_diagnostic_tests(list(global=test(E),local=local,
       local_coefficients=coefficients,local_covariance=local_covariance,
       method=if(method=="wald") "Design-by-treatment Wald tests with heterogeneity refitted by REML" else
         "ML likelihood-ratio tests with heterogeneity refitted",
       assumption="Asymptotic model-based tests; transitivity requires substantive assessment."),adjust))
}

# Coefficients retain their mean-stratum identity even if rank selection drops columns.
nma_side_split_coefficients <- function(object,edge,gamma=numeric(),covariance=NULL,
                                        retained=integer()) {
  pairs <- utils::combn(object$treatments,2)
  j <- match(edge,nma_edge_label(pairs[1,],pairs[2,]))
  keys <- object$spec$keys
  strata <- if(!length(object$spec$stratum_cols)) rep("common",nrow(keys)) else
    apply(keys[,object$spec$stratum_cols,drop=FALSE],1,function(z)
      paste(paste(object$spec$stratum_cols,z,sep="="),collapse="; "))
  out <- data.frame(comparison=edge,contrast=paste(pairs[2,j],"-",pairs[1,j]),
    stratum=strata,gamma=NA_real_,se_gamma=NA_real_,ci_lower=NA_real_,
    ci_upper=NA_real_,estimable=FALSE)
  if(length(retained)) {
    se <- sqrt(diag(covariance))
    out$gamma[retained] <- as.numeric(gamma)
    out$se_gamma[retained] <- se
    out$ci_lower[retained] <- gamma-stats::qnorm(.975)*se
    out$ci_upper[retained] <- gamma+stats::qnorm(.975)*se
    out$estimable[retained] <- TRUE
  }
  out
}

nma_side_split_row <- function(row,object,edge) {
  coefficients <- attr(row,"local_coefficients",exact=TRUE)
  attr(row,"local_coefficients") <- NULL
  if(is.null(coefficients)) coefficients <- nma_side_split_coefficients(object,edge)
  row$comparison <- edge
  row$contrast <- coefficients$contrast[1]
  for(nm in c("gamma","se_gamma","ci_lower","ci_upper"))
    row[[nm]] <- if(sum(coefficients$estimable)==1L)
      coefficients[[nm]][coefficients$estimable] else NA_real_
  list(test=row,coefficients=coefficients)
}

nma_design_test_result <- function(result) {
  if(is.null(result$local_covariance)) result$local_covariance <- "gls"
  result$local_reference <- "White (2015), section 3.6, Table 1; doi:10.1177/1536867X1501500403"
  class(result) <- c("nma_design_incoherence","list")
  result
}

#' @rdname network_design_incoherence
#' @param x A result from `network_design_incoherence()`.
#' @param digits Decimal places to display, an integer from 1 to 22.
#'   Defaults to `getOption("digits")`; stored values retain full precision.
#'   Variance-component labels are preformatted diagnostic strings.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param estimable_only Logical; show only estimable tests (default `TRUE`).
#' @param detailed Logical; show all diagnostic columns (default `FALSE`).
#'   Combine with `estimable_only=FALSE` to inspect unavailable tests and reasons.
#' @param ... Additional print arguments forwarded to [print.data.frame()];
#'   reserved additional arguments for summary.
#' @export
print.nma_design_incoherence <- function(x,...,digits=getOption("digits"),
                                        estimable_only=TRUE,detailed=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits",exact=TRUE)))
    digits <- attr(x,"display_digits",exact=TRUE)
  if(missing(estimable_only) && !is.null(attr(x,"display_estimable_only",exact=TRUE)))
    estimable_only <- attr(x,"display_estimable_only",exact=TRUE)
  if(missing(detailed) && !is.null(attr(x,"display_detailed",exact=TRUE)))
    detailed <- attr(x,"display_detailed",exact=TRUE)
  digits <- nma_validate_digits(digits)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  detailed <- nma_validate_design_detail(detailed)
  cat("Higgins design-by-treatment incoherence\n",
      "=======================================\n",sep="")
  cat("Question: Do treatment effects disagree across designs after accounting for heterogeneity?\n",
      "H0 (global): All identifiable design-by-treatment interaction parameters are zero.\n",sep="")
  cat("Method: ",x$method,"\nAssumption: ",x$assumption,"\n",sep="")
  if("null_heterogeneity" %in% names(x$global))
    cat("Null-model heterogeneity: ",x$global$null_heterogeneity[1],"\n",sep="")
  cat("Local p-value adjustment: ",x$adjustment$method,
      " (family size: ",x$adjustment$size,
      "; includes nonestimable hypotheses)\n",sep="")
  show_test <- function(tab,label,local=FALSE) {
    cat("\n",label,"\n",sep="")
    if(local) cat("Local coefficient covariance: ",if(identical(x$local_covariance,"observed"))
        "observed information (joint mean/heterogeneity); fixed heterogeneity reduces to GLS" else
        "GLS (conditions on fitted heterogeneity)","\n",
      "Question: Is a symmetric departure needed for each treatment pair?\n",
      "H0 (each pair): All identifiable symmetric side-splitting gamma coefficients are zero.\n",
      "Gamma direction: treatment 2 minus treatment 1 (see contrast).\n",
      "Intervals: pointwise 95% normal Wald; p-value adjustment does not adjust intervals.\n",sep="")
    if(estimable_only) tab <- tab[!is.na(tab$estimable) & tab$estimable,,drop=FALSE]
    if(!nrow(tab)) {
      cat(if(local) "No estimable local design-deviation tests are available.\n" else
        "The global design-by-treatment test is not estimable.\n")
      return(invisible(NULL))
    }
    if(!detailed) {
      columns <- c(if(local) c("comparison","contrast","gamma","se_gamma","ci_lower","ci_upper"),
                   "statistic","df","p_value",
                   if(local && x$adjustment$method!="none") "p_adjusted")
      if(local && length(unique(tab$df))==1L && !anyNA(tab$df)) {
        cat("Degrees of freedom for each local test: ",tab$df[1],"\n",sep="")
        columns <- setdiff(columns,"df")
      }
      tab <- tab[,columns,drop=FALSE]
    }
    print(nma_format_output_table(tab,digits),...,row.names=FALSE)
  }
  show_test(x$global,"Global test")
  local_heading <- if(grepl("likelihood-ratio",x$method,fixed=TRUE))
    "Symmetric side-splitting likelihood-ratio tests" else "Symmetric side-splitting Wald tests"
  show_test(x$local,local_heading,local=TRUE)
  if(anyDuplicated(x$local_coefficients$comparison)) {
    cat("\nGamma coefficients by mean stratum (the tests above are joint)\n")
    tab <- x$local_coefficients
    if(estimable_only) tab <- tab[tab$estimable,,drop=FALSE]
    if(!detailed) tab$estimable <- NULL
    print(nma_format_output_table(tab,digits),...,row.names=FALSE)
  }
  if(!detailed)
    cat("\nUse detailed=TRUE for variance-component and convergence details;\n",
        "combine with estimable_only=FALSE to inspect unavailable tests and reasons.\n",sep="")
  invisible(x)
}

#' @rdname network_design_incoherence
#' @export
summary.nma_design_incoherence <- function(object,...,digits=getOption("digits"),
                                          estimable_only=TRUE,detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_estimable_only") <- nma_validate_estimable_only(estimable_only)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

nma_validate_design_detail <- function(value) {
  if(!is.logical(value) || length(value)!=1L || is.na(value))
    stop("detailed must be TRUE or FALSE.")
  value
}

nma_stratum_membership <- function(object) {
  b<-length(object$spec$basic)
  matrix(vapply(seq_len(nrow(object$spec$keys)),function(j)
    as.numeric(rowSums(abs(object$fit$Z[,((j-1)*b+1):(j*b),drop=FALSE]))>0),numeric(nrow(object$fit$Z))),nrow=nrow(object$fit$Z),ncol=nrow(object$spec$keys))
}

#' Summarize effect modifiers across network comparisons
#'
#' Describe numeric and categorical effect modifiers to support substantive
#' assessment of transitivity. This function does not test transitivity.
#' @param data Contrast data containing study IDs, treatment labels and modifiers.
#' @param study_id,treatment_1,treatment_2 Study and treatment column names.
#' @param modifiers Numeric or categorical modifier column names. Encode numeric
#'   category codes as factors if categorical summaries are intended.
#' @details
#' Treatment pairs are labelled without regard to contrast direction. For each
#' modifier separately, identical study/comparison/value combinations are counted
#' once. Different values within the same study and comparison remain distinct.
#' The function summarizes supplied comparison rows; it does not reconstruct
#' unreported or implied multi-arm comparisons.
#'
#' For numeric modifiers, retain finite values and calculate the arithmetic mean,
#' sample SD and range. `observed` counts finite deduplicated values; `studies` counts
#' unique studies in that comparison, including those without a finite modifier.
#' Means/ranges are missing if no finite values remain; SD is missing with fewer
#' than two values. These are observation summaries, not sample-size-weighted means.
#'
#' For nonnumeric modifiers, each observed category has a row. Missing values form
#' an additional category labelled `NA`. `observed` is its count and `proportion`
#' is that count divided by all deduplicated values, including missing values.
#' Categories absent from a comparison are not added as zero-count rows. When a
#' study has different values, proportions need not equal proportions of studies.
#'
#' Compare distributions across treatment comparisons with clinical knowledge of
#' which variables modify relative effects. Differences in age, severity, follow-up,
#' intervention definitions or risk of bias can motivate further investigation or
#' prespecified meta-regression. Similar summaries cannot exclude unmeasured effect
#' modification; differing summaries alone do not demonstrate statistical incoherence.
#' Large amounts of missing modifier information weaken the assessment.
#' @return A data frame containing `comparison`, `modifier`, `type`, `category`,
#'   `studies`, `observed`, `mean`, `sd`, `min`, `max`, and `proportion`.
#'   Numeric rows have missing category/proportion; categorical rows have missing
#'   numeric summary fields. `studies` is repeated across category rows.
#' @seealso [network_incoherence()], [network_nodesplit()].
#' @examples
#'  d <- data.frame(study=1:4,a="A",b=c("B","B","C","C"),
#'    age=c(30,40,50,60),risk=c("low","high","low",NA))
#'  network_transitivity(d,"study","a","b",c("age","risk"))
#' @export
network_transitivity <- function(data,study_id,treatment_1,treatment_2,modifiers) {
  if(!length(modifiers) || any(!c(study_id,treatment_1,treatment_2,modifiers)%in%names(data)))
    stop("Supply existing study, treatment and modifier columns.")
  nma_output_table(do.call(rbind,lapply(modifiers,function(nm) {
    d<-unique(data.frame(study=data[[study_id]],edge=nma_edge_label(data[[treatment_1]],data[[treatment_2]]),v=data[[nm]]))
    do.call(rbind,lapply(split(d,d$edge),function(dd) {
      if(!is.numeric(dd$v)) {
        v <- as.character(dd$v); levels <- sort(unique(v[!is.na(v)]))
        if(anyNA(v)) levels <- c(levels,NA_character_)
        return(do.call(rbind,lapply(levels,function(category) {
          keep <- if(is.na(category)) is.na(v) else !is.na(v) & v==category
          data.frame(comparison=dd$edge[1],modifier=nm,type="categorical",category=category,
            studies=length(unique(dd$study)),observed=sum(keep),mean=NA_real_,sd=NA_real_,
            min=NA_real_,max=NA_real_,proportion=sum(keep)/length(v))
        })))
      }
      v<-dd$v[is.finite(dd$v)]
      data.frame(comparison=dd$edge[1],modifier=nm,type="numeric",category=NA_character_,studies=length(unique(dd$study)),
                 observed=length(v),mean=if(length(v)) mean(v) else NA_real_,
                 sd=stats::sd(v),min=if(length(v)) min(v) else NA_real_,max=if(length(v)) max(v) else NA_real_,proportion=NA_real_)
    }))
  })))
}

#' Sensitivity to specified sampling covariance assumptions
#'
#' Refit a joint network model under analyst-specified within-study sampling
#' covariances while retaining the same effects, mean model and random-effect structure.
#' @param object A fitted joint network model.
#' @param covariance_scenarios Uniquely named list of full sampling covariance
#'   matrices or named study-block lists. Dimensions must be named by observation ID.
#' @details
#' Each scenario replaces sampling covariance `S`, not the heterogeneity covariance.
#' The function performs a complete refit, retaining reference, strata, moderators,
#' random grouping levels, estimation method and inference choice. Heterogeneity is
#' re-estimated unless fixed in the original model.
#'
#' Covariance names are aligned to the fitted observation IDs. Every scenario must
#' retain the original marginal sampling variances, be symmetric and valid under the
#' model's positive-definiteness checks, and have zero cross-study covariance.
#' Each study-block list must contain exactly the fitted studies. Invalid scenarios
#' raise an error; no correlation or participant-overlap information is imputed.
#'
#' Compare treatment estimates, standard errors, intervals, heterogeneity and
#' convergence across plausible scenarios. Stability supports robustness to those
#' specific dependence assumptions, not to all possible assumptions. An independence
#' scenario for shared-arm data is a deliberate sensitivity perturbation, not evidence
#' that those sampling errors are independent. The function does not select a best
#' scenario or perform a statistical test of covariance correctness. Changing the
#' effects, standardizer or marginal variances requires a separately specified analysis.
#' @return A named list of refitted joint network objects, one per scenario. The
#'   model interface and prediction metadata are retained. No automatic difference
#'   difference table or hypothesis test is computed. Treatment p-value adjustment
#'   is retained and recalculated for each refit.
#' @seealso [network_influence()], [network_meta()], [network_smd_data()].
#' @examples
#'  d <- data.frame(id=paste0("i",1:12),study=rep(1:6,each=2),a="A",
#'    b=rep(c("B","C"),6),effect=rep(c(.3,.6),6),variance=.04)
#'  S0 <- diag(d$variance);dimnames(S0)<-list(d$id,d$id)
#'  S1 <- S0
#'  for(ii in split(seq_len(nrow(d)),d$study)) S1[ii,ii]<-matrix(c(.04,.015,.015,.04),2)
#'  fit <- network_meta(d,"study","a","b","effect","variance",
#'    observation_id="id",sampling_covariance=S1)
#'  sensitivity <- network_covariance_sensitivity(fit,list(independent=S0,shared=S1))
#'  vapply(sensitivity,function(x) x$effects$total_se[1],numeric(1))
#' @export
network_covariance_sensitivity <- function(object,covariance_scenarios) {
  if(!inherits(object,"nma_coherent")) stop("Requires a one-stage coherent model.")
  if(!is.list(covariance_scenarios) || !length(covariance_scenarios) ||
     is.null(names(covariance_scenarios)) || anyDuplicated(names(covariance_scenarios)) ||
     any(!nzchar(names(covariance_scenarios)))) stop("Supply uniquely named covariance scenarios.")
  lapply(covariance_scenarios,function(S) {
    args<-object$refit_args;args$sampling_covariance<-S
    nma_copy_interface_metadata(do.call(network_meta_coherent,args),object)
  })
}

#' Independent direct and indirect evidence by node-splitting
#'
#' Estimate a direct-minus-indirect treatment difference using separate study
#' allocation, with explicit handling of multi-arm trials and nonestimable splits.
#' @param object A fitted joint network model.
#' @param method `conditional` holds fitted heterogeneity fixed; `ML` refits
#'   heterogeneity jointly in each split model. Both use normal Wald inference.
#' @param comparisons Optional data frame with `treatment_1` and `treatment_2`
#'   columns selecting unordered pairs. Selection includes all fitted mean strata;
#'   reversing a requested pair does not reverse the returned contrast direction.
#' @param level Coverage of pointwise normal-approximation intervals for direct
#'   effects, indirect effects and their difference.
#' @details
#' For each pair and mean stratum, construct one direct contrast per eligible study
#' from its observed contrast basis using sampling-covariance-aware GLS weights.
#' The target contrast must be estimable within that study/stratum. Thus a three-arm
#' study contributes direct B/C evidence even if its supplied rows are A/B and A/C.
#' Moderators must be constant within each direct study/stratum; reported effects
#' are evaluated at moderator zero, as in the original model.
#'
#' Every study containing both target treatments in the target stratum is excluded
#' from the indirect side, including all its other outcomes or times. Remaining
#' studies must identify an indirect treatment contrast. This is conservative
#' whole-study allocation: it can discard otherwise useful evidence in other strata,
#' but prevents the same multi-arm study from providing both direct and indirect
#' evidence. A network containing only A/B/C trials supplies no independent indirect
#' route for those pairs after allocation.
#'
#' A linear transformation `T` creates the direct study contrasts and retains the
#' indirect observations. Effects, sampling covariance, random-effect design and
#' covariance kernels transform as \eqn{Ty}, \eqn{TST^T}, and their corresponding
#' matrix products. A direct-evidence mean indicator is added to the transformed
#' network model. The `conditional` method uses transformed fitted total covariance;
#' `ML` estimates heterogeneity jointly in that split model unless originally fixed.
#' The latter uses a shared covariance specification, rather than fitting unrelated
#' heterogeneity models separately on the two sides.
#'
#' For a returned pair, all effects are treatment_2 minus treatment_1. Compute
#' \eqn{\Delta=\hat d_{direct}-\hat d_{indirect}} and
#' \eqn{SE(\Delta)^2=SE(\hat d_{direct})^2+SE(\hat d_{indirect})^2-
#' 2\operatorname{Cov}(\hat d_{direct},\hat d_{indirect})}.
#' Direct and indirect intervals are each estimate plus or minus
#' \eqn{z_{(1+level)/2}} times its own SE. Difference intervals are
#' \eqn{\Delta\mathbin{\pm}z_{(1+level)/2}SE(\Delta)}; the two-sided
#' p-value is the standard normal Wald test of \eqn{\Delta=0}. Even with `ML`, this
#' p-value is not a likelihood-ratio test. Covariance estimates are treated as fixed
#' for interval calculation, and primary CR1 inference is not propagated.
#'
#' A positive difference means the direct numerical effect exceeds the indirect
#' one. Whether that favors a treatment depends on outcome and benefit direction.
#' For logarithmic ratios, exponentiating the difference gives the ratio of the
#' direct and indirect ratio estimates, not a pooled treatment effect. Inspect the
#' magnitude and interval on the substantive effect scale, not only the p-value.
#' An interval containing zero does not establish coherence. Pair/stratum tests
#' are not multiplicity adjusted unless `adjust` is supplied.
#' @return One row per selected pair/mean stratum, including:
#' \describe{
#'   \item{network, network_se}{Coherent-model estimate and model-based SE in the
#'     same treatment_2-minus-treatment_1 direction.}
#'   \item{prop}{Direct evidence proportion: coherent-model variance divided by
#'     direct-only variance, both evaluated at the primary fitted covariance.
#'     It describes precision contribution, not the fraction of studies or patients.
#'     It remains on the primary covariance scale even for ML splits. Missing
#'     when direct precision is unavailable or no valid proportion can be formed.}
#'   \item{z}{Signed normal Wald statistic: difference divided by its SE.}
#'   \item{direct, indirect, direct_se, indirect_se}{Split mean effects and
#'     model-based standard errors.}
#'   \item{direct_lower, direct_upper, indirect_lower, indirect_upper}{Pointwise
#'     normal confidence limits at `level` for each evidence estimate. Direct
#'     limits remain available when the indirect route is not estimable.}
#'   \item{direct_indirect_covariance}{Covariance used in the difference variance.}
#'   \item{difference, se, lower, upper, p_value}{Direct-minus-indirect estimate,
#'     its SE, normal interval and two-sided Wald p-value.}
#'   \item{direct_studies}{Number of studies furnishing an estimable direct contrast.}
#'   \item{indirect_studies}{Number of all retained indirect-side studies, including
#'     studies in other strata; not necessarily the number on a particular path.}
#'   \item{estimable, reason, method}{Eligibility/status and calculation. A direct
#'     estimate may be available even when an independent split is not estimable.}
#' }
#' Failure reasons include unavailable independent indirect evidence, aliased mean
#' parameters, nonidentifiable covariance or failed optimization. Missing split
#' results are not nonsignificant results. The returned `allocation` and `inference`
#' attributes describe study allocation and inference assumptions.
#' @references
#' Dias, S., Welton, N. J., Caldwell, D. M., and Ades, A. E. (2010).
#' Checking consistency in mixed treatment comparison meta-analysis.
#' *Statistics in Medicine*, 29(7--8), 932--944. \doi{10.1002/sim.3767}.
#'
#' van Valkenhoef, G., Dias, S., Ades, A. E., and Welton, N. J. (2016).
#' Automated generation of node-splitting models for assessment of
#' inconsistency in network meta-analysis. *Research Synthesis Methods*,
#' 7(1), 80--93. \doi{10.1002/jrsm.1167}.
#' @seealso [network_nodesplit_plot()], [network_incoherence()], [network_incoherence_plot()],
#'   [network_transitivity()], [network_influence()].
#' @examples
#'  d <- data.frame(study=1:9,a=rep(c("A","A","B"),3),
#'    b=rep(c("B","C","C"),3),effect=rep(c(.2,.6,.2),3),variance=.04)
#'  fit <- network_meta(d,"study","a","b","effect","variance")
#'  network_nodesplit(fit,comparisons=data.frame(treatment_1="A",treatment_2="B"))
#'  # A/B: direct .2, indirect .6 - .2 = .4, difference -.2.
#' @param adjust `none`, `holm`, or `bonferroni` for the requested node-split
#'   pair/stratum family, retaining nonestimable hypotheses in its size.
#'   Output adds `p_adjusted` and an `adjustment` attribute. Intervals are pointwise.
#' @export
network_nodesplit <- function(object,method=c("conditional","ML"),comparisons=NULL,level=.95,
                              adjust=c("none","holm","bonferroni")) {
  adjust <- match.arg(adjust)
  method <- match.arg(method)
  if(!inherits(object,"nma_coherent")) stop("Requires a joint network fit.")
  if(length(level)!=1L || !is.finite(level) || level<=0 || level>=1) stop("Invalid level.")
  effects <- object$effects
  if(!is.null(comparisons)) {
    if(!all(c("treatment_1","treatment_2") %in% names(comparisons))) stop("Supply treatment pair columns.")
    wanted <- nma_edge_label(comparisons$treatment_1,comparisons$treatment_2)
    if(any(!wanted %in% nma_edge_label(effects$treatment_1,effects$treatment_2))) stop("Unknown comparison.")
    effects <- effects[nma_edge_label(effects$treatment_1,effects$treatment_2) %in% wanted,,drop=FALSE]
  }
  f <- object$fit; source <- object$refit_args$data
  membership <- nma_stratum_membership(object)
  targets <- nma_coherent_design(effects,"treatment_1","treatment_2",object$spec)$X
  result <- lapply(seq_len(nrow(effects)),function(j) {
    pair <- effects[j,c("treatment_1","treatment_2",object$spec$stratum_cols),drop=FALSE]
    row <- cbind(pair,data.frame(network=NA_real_,network_se=NA_real_,prop=NA_real_,
      direct=NA_real_,direct_se=NA_real_,indirect=NA_real_,indirect_se=NA_real_,
      direct_indirect_covariance=NA_real_,difference=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,
      p_value=NA_real_,z=NA_real_,direct_studies=0L,indirect_studies=0L,estimable=FALSE,reason="",method=method))
    cmean <- as.numeric(targets[j,]); cz <- cmean[seq_len(ncol(f$Z))]
    row$network <- sum(cmean*f$beta)
    network_variance <- max(0,as.numeric(crossprod(cmean,f$vcov%*%cmean)))
    row$network_se <- sqrt(network_variance)
    stratum <- which(vapply(seq_len(ncol(membership)),function(k) {
      b<-length(object$spec$basic);any(cz[((k-1)*b+1):(k*b)]!=0)
    },logical(1)))
    M <- list(); direct_studies <- excluded_studies <- character()
    for(s in names(f$blocks)) {
      ii <- f$blocks[[s]]; ii <- ii[membership[ii,stratum]==1]
      treatments <- unique(c(f$data$treatment_1[ii],f$data$treatment_2[ii]))
      if(!all(c(pair$treatment_1,pair$treatment_2) %in% treatments)) next
      excluded_studies <- c(excluded_studies,s)
      if(any(vapply(object$spec$moderators,function(nm) length(unique(source[[nm]][ii]))>1L,logical(1)))) {
        row$reason <- "Node-splitting requires moderators constant within study and stratum.";return(row)
      }
      w <- nma_estimable_weights(f$Z[ii,,drop=FALSE],f$sampling_covariance[ii,ii,drop=FALSE],cz)
      if(is.null(w)) next
      v <- numeric(nrow(f$data)); v[ii] <- w
      M[[length(M)+1L]] <- v; direct_studies <- c(direct_studies,s)
    }
    row$direct_studies <- length(direct_studies)
    if(length(M)) {
      direct_transform <- do.call(rbind,M)
      direct_V <- direct_transform%*%f$V%*%t(direct_transform)
      w <- nma_estimable_weights(direct_transform%*%f$design_matrix,direct_V,cmean)
      if(!is.null(w)) {
        row$direct <- sum(w*as.numeric(direct_transform%*%f$data$effect))
        row$direct_se <- sqrt(max(0,as.numeric(crossprod(w,direct_V%*%w))))
        if(is.finite(row$direct_se) && row$direct_se>0) {
          proportion <- network_variance/row$direct_se^2
          if(is.finite(proportion) && proportion>=0 && proportion<=1+1e-8)
            row$prop <- min(1,proportion)
        }
      }
    }
    jj <- which(!f$data$study_id %in% excluded_studies)
    row$indirect_studies <- length(unique(f$data$study_id[jj]))
    if(!length(M)) {row$reason<-"No estimable direct contrast.";return(row)}
    if(!length(jj) || is.null(nma_estimable_weights(f$design_matrix[jj,,drop=FALSE],f$V[jj,jj,drop=FALSE],cmean))) {
      row$reason<-"No independent indirect evidence after excluding direct studies.";return(row)
    }
    T <- rbind(do.call(rbind,M),diag(nrow(f$data))[jj,,drop=FALSE])
    studies <- c(direct_studies,f$data$study_id[jj])
    blocks <- split(seq_len(nrow(T)),studies)
    S <- T%*%f$sampling_covariance%*%t(T)
    Z <- T%*%f$Z; X <- T%*%f$design_matrix
    split_column <- c(rep(1,length(M)),rep(0,length(jj)))
    A <- cbind(X,nodesplit=split_column)
    keep <- qr(X)$pivot[seq_len(qr(X)$rank)]
    B <- cbind(X[,keep,drop=FALSE],nodesplit=split_column)
    if(qr(B)$rank<=length(keep)) {row$reason<-"Split difference is not identifiable.";return(row)}
    kernels <- lapply(f$kernels,function(component) {
      H <- matrix(0,nrow(f$data),nrow(f$data))
      for(k in seq_along(f$blocks)) H[f$blocks[[k]],f$blocks[[k]]] <- component[[k]]
      H <- T%*%H%*%t(T)
      lapply(blocks,function(ii) H[ii,ii,drop=FALSE])
    })
    fit <- tryCatch(if(method=="conditional") nma_profile_gls(as.numeric(T%*%f$data$effect),B,T%*%f$V%*%t(T),blocks,"ML") else
      nma_coherent_estimate(as.numeric(T%*%f$data$effect),B,S,blocks,Z,kernels,
        object$heterogeneity,object$fixed_tau2,"ML",object$control),error=function(e)e)
    if(inherits(fit,"error")) {row$reason<-conditionMessage(fit);return(row)}
    if(!is.null(fit$convergence) && fit$convergence!=0) {row$reason<-"Split optimization did not converge.";return(row)}
    # Map estimable contrasts from the full, possibly aliased mean coordinates.
    ee <- eigen(crossprod(A),symmetric=TRUE); active <- ee$values>max(ee$values)*1e-10
    pinv <- ee$vectors[,active,drop=FALSE]%*%(t(ee$vectors[,active,drop=FALSE])/ee$values[active])
    map <- pinv%*%crossprod(A,B)
    indirect <- as.numeric(c(cmean,0)%*%map)
    direct <- as.numeric(c(cmean,1)%*%map)
    contrast <- direct-indirect
    variance <- function(a,b=a) as.numeric(crossprod(a,fit$vcov%*%b))
    row$direct <- sum(direct*fit$beta);row$indirect <- sum(indirect*fit$beta)
    row$direct_se<-sqrt(max(0,variance(direct)));row$indirect_se<-sqrt(max(0,variance(indirect)))
    row$direct_indirect_covariance<-variance(direct,indirect)
    row$difference<-sum(contrast*fit$beta);row$se<-sqrt(max(0,variance(contrast)))
    critical<-stats::qnorm((1+level)/2)
    row$lower<-row$difference-critical*row$se;row$upper<-row$difference+critical*row$se
    row$z <- row$difference/row$se
    row$p_value<-2*stats::pnorm(abs(row$z),lower.tail=FALSE)
    row$estimable<-TRUE;row$reason<-"";row
  })
  out<-do.call(rbind,result);rownames(out)<-NULL
  critical <- stats::qnorm((1+level)/2)
  for(side in c("direct","indirect")) {
    out[[paste0(side,"_lower")]] <- out[[side]]-critical*out[[paste0(side,"_se")]]
    out[[paste0(side,"_upper")]] <- out[[side]]+critical*out[[paste0(side,"_se")]]
  }
  out$p_adjusted <- stats::p.adjust(out$p_value,method=adjust,n=nrow(out))
  attr(out,"adjustment") <- list(method=adjust,size=nrow(out),
    family="Requested node-split pair/stratum hypotheses; nonestimable hypotheses retained")
  attr(out,"allocation")<-"Direct study contrasts; indirect excludes whole direct studies."
  attr(out,"inference")<-"Model-based normal intervals; conditional or jointly refitted ML heterogeneity."
  attr(out,"identifier_cols") <- object$spec$stratum_cols
  nma_output_table(out)
}

nma_estimable_weights <- function(X,V,contrast) {
  if(!nrow(X)) return(NULL)
  W<-chol2inv(chol(V)); info<-crossprod(X,W%*%X)
  ee<-eigen(info,symmetric=TRUE);keep<-ee$values>max(ee$values)*1e-10
  if(!any(keep)) return(NULL)
  inverse<-ee$vectors[,keep,drop=FALSE]%*%(t(ee$vectors[,keep,drop=FALSE])/ee$values[keep])
  if(max(abs(info%*%inverse%*%contrast-contrast))>1e-7) return(NULL)
  as.numeric(contrast%*%inverse%*%crossprod(X,W))
}

#' Profile likelihood interval for common network heterogeneity
#'
#' Quantify uncertainty in one estimated common between-study treatment-contrast
#' variance using a profiled ML likelihood.
#' @param object A joint fit with one estimated common study variance, no
#'   additional random grouping levels, and no fixed `tau2`.
#' @param level Coverage for the approximate profile-likelihood interval.
#' @details
#' For each candidate nonnegative \eqn{\tau^2}, build its total study covariance
#' and maximize the Gaussian ML likelihood over the treatment means by GLS. Find
#' the ML variance estimate and retain values satisfying
#' \eqn{2\{\ell(\hat\tau^2)-\ell(\tau^2)\}\leq\chi^2_{1,level}}.
#' The calculation includes the exact zero boundary. It uses ML even if the fitted
#' object was estimated by REML, so its returned estimate may differ from the
#' original object's REML estimate.
#'
#' `tau2` is variance on the squared effect scale; its square root is the between-
#' study SD. A broad interval indicates weak precision in heterogeneity estimation.
#' A lower bound of zero means the approximate interval includes zero, not that
#' homogeneity has been established. The usual one-degree-of-freedom chi-squared
#' cutoff is approximate and can be inaccurate near a variance boundary or with few
#' studies. Sampling covariance is treated as known. This is not an incoherence
#' or transitivity test, and does not profile an unstructured matrix or several
#' hierarchical variance components. Failure to bracket an upper bound raises an error.
#' @return A one-row data frame with the ML `tau2` estimate, `lower`/`upper` bounds,
#'   requested `level`, and `method`. Bounds refer to variance, not its SD.
#' @seealso [network_incoherence()], [network_prediction_intervals()].
#' @examples
#'  d <- data.frame(study=1:9,a=rep(c("A","A","B"),3),
#'    b=rep(c("B","C","C"),3),effect=c(.1,.5,.2,.4,.8,.1,.2,.4,.4),variance=.04)
#'  fit <- network_meta(d,"study","a","b","effect","variance",heterogeneity="common")
#'  network_heterogeneity_profile(fit)
#' @export
network_heterogeneity_profile <- function(object,level=.95) {
  if(!inherits(object,"nma_coherent") || object$heterogeneity!="common" ||
     length(object$fit$kernels)!=1L || !is.null(object$fixed_tau2))
    stop("Requires one estimated common study heterogeneity variance.")
  if(length(level)!=1L || !is.finite(level) || level<=0 || level>=1) stop("Invalid level.")
  f<-object$fit
  objective<-function(tau) nma_coherent_estimate(f$data$effect,f$design_matrix,f$sampling_covariance,
    f$blocks,f$Z,f$kernels,"common",tau,"ML",object$control)$objective
  upper<-max(stats::var(f$data$effect),mean(diag(f$sampling_covariance)),1e-4)*4
  while(objective(upper)<objective(upper/2) && upper<1e8) upper<-upper*2
  fit<-stats::optimize(objective,c(0,upper),tol=1e-10)
  estimate<-if(objective(0)<=fit$objective) 0 else fit$minimum
  cutoff<-objective(estimate)+stats::qchisq(level,1)
  root<-function(tau) objective(tau)-cutoff
  lower<-if(root(0)<=0) 0 else stats::uniroot(root,c(0,estimate))$root
  upper<-max(upper,estimate*2+1e-4)
  while(root(upper)<0 && upper<1e8) upper<-upper*2
  if(root(upper)<0) stop("Profile upper limit could not be bracketed.")
  nma_output_table(data.frame(tau2=estimate,lower=lower,upper=stats::uniroot(root,c(estimate,upper))$root,
    level=level,method="ML profile likelihood; approximate chi-squared cutoff"))
}

#' Study or design influence on a joint network fit
#'
#' Refit after omitting whole studies or all studies with a common treatment design,
#' and summarize the resulting change in treatment estimates.
#' @param object A fitted joint network model.
#' @param unit `study` omits one independent study at a time; `design` omits all
#'   studies sharing the same observed set of treatments.
#' @details
#' Omissions remove complete study covariance blocks, preserving alignment of the
#' remaining observations, strata and grouping IDs. The same mean/covariance model
#' is refitted. Heterogeneity is re-estimated unless originally fixed. Predictions
#' are evaluated at every original reported treatment-pair/mean-stratum row, with
#' moderators at the original summary values (normally zero).
#'
#' For omission \eqn{g}, report
#' \eqn{\max_j|\hat d_j^{(-g)}-\hat d_j|}, where `j` ranges over the original
#' reported treatment comparisons and strata. This is an unstandardized maximum
#' absolute change on the model's effect scale. It does not summarize changes in
#' SEs, intervals or heterogeneity; inspect the returned fits to examine those.
#' It is not Cook's distance, a p-value, or a threshold for study removal. Maximum
#' changes across differently scaled outcomes need separate interpretation.
#'
#' Large changes can arise from an informative study, sparse connectivity or a
#' scientifically different design, without indicating an error. Evaluate influence
#' with study quality, clinical relevance and uncertainty. Omissions that disconnect
#' a network, remove a required reference/stratum, make covariance unidentified or
#' fail optimization are flagged. Such failures do not establish incoherence.
#' @return A list containing:
#' \describe{
#'   \item{summary}{One row per omission with `omitted`, `unit`, `estimable`,
#'     `reason`, and `max_effect_change`. `estimable` means refitting and comparison
#'     with all original prediction targets succeeded.}
#'   \item{fits}{Named list of successfully fitted omission models. A fit can be
#'     present even if some original prediction targets could not be evaluated.}
#'   \item{unit}{The requested omission unit.}
#' }
#' The summary inherits from `nma_influence_summary` and `data.frame`. Its
#' default printout hides `estimable` while retaining all omission rows and their
#' reasons. The flag remains accessible as `$summary$estimable`;
#' `print(result$summary, detailed=TRUE)` displays it. Printing changes no data.
#' No multiple-testing adjustment or automatic study selection is performed.
#' @seealso [network_nodesplit()], [network_covariance_sensitivity()],
#'   [jackknife_network_meta()].
#' @examples
#'  d <- data.frame(study=1:9,a=rep(c("A","A","B"),3),
#'    b=rep(c("B","C","C"),3),effect=c(.1,.5,.2,.4,.8,.1,.2,.4,.4),variance=.04)
#'  fit <- network_meta(d,"study","a","b","effect","variance")
#'  network_influence(fit)$summary
#'  network_influence(fit,unit="design")$summary
#' @export
network_influence <- function(object,unit=c("study","design")) {
  unit<-match.arg(unit)
  if(!inherits(object,"nma_coherent")) stop("Requires a joint network fit.")
  d<-object$fit$data
  designs<-vapply(object$fit$blocks,function(ii)
    paste(sort(unique(c(d$treatment_1[ii],d$treatment_2[ii]))),collapse=" | "),character(1))
  group<-if(unit=="study") d$study_id else unname(designs[d$study_id])
  fits<-list();tables<-list()
  for(g in unique(group)) {
    keep<-which(group!=g);args<-object$refit_args
    args$data<-args$data[keep,,drop=FALSE]
    ids<-d$.observation_id[keep]
    args$sampling_covariance<-object$fit$sampling_covariance[ids,ids,drop=FALSE]
    if(is.null(args$observation_id)) {
      args$observation_id<-".influence_observation_id";args$data[[args$observation_id]]<-ids
    }
    args$diagnostics<-FALSE
    fit<-tryCatch(do.call(network_meta_coherent,args),error=function(e)e)
    if(inherits(fit,"error") || fit$fit$convergence!=0) {
      tables[[g]]<-data.frame(omitted=g,unit=unit,estimable=FALSE,
        reason=if(inherits(fit,"error")) conditionMessage(fit) else "Optimization did not converge.",
        max_effect_change=NA_real_)
    } else {
      fit<-nma_copy_interface_metadata(fit,object);fits[[g]]<-fit
      target<-object$effects
      pred<-tryCatch(stats::predict(fit,target,se.fit=TRUE),error=function(e)e)
      valid<-!inherits(pred,"error")
      tables[[g]]<-data.frame(omitted=g,unit=unit,estimable=valid,
        reason=if(valid) "" else conditionMessage(pred),
        max_effect_change=if(valid) max(abs(pred$estimate-target$total)) else NA_real_)
    }
  }
  summary <- do.call(rbind,tables)
  class(summary) <- c("nma_influence_summary","data.frame")
  list(summary=summary,fits=fits,unit=unit)
}


#' @rdname network_influence
#' @param x The summary data frame returned by `network_influence()`.
#' @param digits Number of decimal places, from 1 to 22.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param detailed Include the stored `estimable` column; default `FALSE`.
#' @param row.names Display row names; default `FALSE`.
#' @param ... Additional arguments passed to [print.data.frame()].
#' @export
print.nma_influence_summary <- function(x,...,digits=getOption("digits"),
                                        detailed=FALSE,row.names=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  if(missing(detailed) && !is.null(attr(x,"display_detailed"))) detailed <- attr(x,"display_detailed")
  digits <- nma_validate_digits(digits)
  detailed <- nma_validate_design_detail(detailed)
  shown <- x
  class(shown) <- "data.frame"
  if(!detailed) shown$estimable <- NULL
  print(nma_format_output_table(shown,digits),...,row.names=row.names)
  invisible(x)
}

# A symmetric treatment-level perturbation in designs containing the target pair.
# Transforming the supplied contrast basis therefore also transforms these columns.
nma_local_design_deviation <- function(object,edge) {
  d<-object$fit$data
  pairs<-utils::combn(object$treatments,2)
  labels<-nma_edge_label(pairs[1,],pairs[2,])
  j<-match(edge,labels);a<-pairs[1,j];b<-pairs[2,j]
  eligible<-vapply(object$fit$blocks,function(ii)
    all(c(a,b) %in% unique(c(d$treatment_1[ii],d$treatment_2[ii]))),logical(1))
  shift<-.5*((d$treatment_2==b)-(d$treatment_1==b)-(d$treatment_2==a)+(d$treatment_1==a))
  nma_stratum_membership(object)*(shift*eligible[d$study_id])
}

nma_copy_interface_metadata <- function(fit,object) {
  for(nm in c("model_type","nested_levels","moderator_design","moderator_labels","grouping_labels"))
    fit[[nm]]<-object[[nm]]
  fit$covariance_spec$grouping<-unname(fit$grouping_labels)
  fit$heterogeneity_summary$tau2$component<-unname(fit$grouping_labels[names(fit$fit$variances)])
  fit
}

#' Decompose network residual Q into within-design and between-design variation
#'
#' @param object A fitted coherent network model.
#' @details The printed question asks whether residual variation occurs within
#'   designs, between designs, or both. Each row has a distinct null hypothesis:
#'   total: study effects follow the coherent mean model with sampling variation
#'   only; within_designs: study effects follow the design-specific mean model
#'   with sampling variation only; between_designs: design-specific means are
#'   compatible with a coherent network. The printout states these hypotheses
#'   before the corresponding component statistics.
#'
#'   Uses the supplied sampling covariance alone, without adding fitted
#'   heterogeneity. The coherent mean model is nested inside a design-by-treatment
#'   mean model, retaining the original moderator slopes and mean strata. GLS
#'   residual sums of squares give total and within-design Q; their difference is
#'   between-design incoherence Q. Degrees of freedom use the corresponding mean
#'   ranks. For models with shared moderator slopes this is a conditional residual
#'   decomposition, rather than a sum of separately fitted design analyses.
#'   Existing local design-deviation tests are overlapping and are not additive.
#' @return A three-row data frame with `component`, `statistic`, `df`, `p_value`,
#'   and `covariance`, of class `nma_q_decomposition`. Printing omits the repeated
#'   covariance column and states the sampling-only assumption once above the
#'   results; the returned column is retained for programmatic use. Zero residual
#'   df has a missing p-value.
#' @inherit network_design_incoherence references
#' @seealso [network_incoherence()], [network_design_incoherence()]
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#' fit <- network_meta(dat, "study", "a", "b", "yi", "vi")
#' network_q_decomposition(fit)
#' @export
network_q_decomposition <- function(object) {
  if(!inherits(object,"nma_coherent")) stop("Requires a coherent network model.")
  f <- object$fit; d <- f$data; X <- f$design_matrix
  A <- nma_design_mean(object)$matrix
  # Saturated alternatives are valid with known sampling covariance.
  W <- chol2inv(chol(f$sampling_covariance))
  residual_q <- function(B) {
    beta <- solve(crossprod(B,W%*%B),crossprod(B,W%*%d$effect))
    r <- d$effect-as.numeric(B%*%beta)
    as.numeric(crossprod(r,W%*%r))
  }
  total <- residual_q(X); within <- residual_q(A)
  df <- c(nrow(X)-ncol(X),nrow(A)-ncol(A),ncol(A)-ncol(X))
  Q <- c(total,within,max(0,total-within))
  out <- data.frame(component=c("total","within_designs","between_designs"),
    statistic=Q,df=df,p_value=ifelse(df>0,stats::pchisq(Q,df,lower.tail=FALSE),NA_real_),
    covariance="sampling covariance only")
  class(out) <- c("nma_q_decomposition","data.frame")
  out
}

#' Direct versus indirect network incoherence
#'
#' Intended question: do direct and independent indirect estimates disagree for
#' a treatment comparison? This interface uses [network_nodesplit()].
#' @inheritParams network_nodesplit
#' @param object A fitted joint network model. For the summary method, the data
#'   frame returned by `network_incoherence()`.
#' @param method `conditional` (default) holds fitted heterogeneity fixed; `ML`
#'   estimates heterogeneity jointly in each split model. Both use normal Wald
#'   inference for direct-minus-indirect differences. The `wald` value
#'   warns and calls [network_design_incoherence()] for design-level tests.
#' @details
#' Whole studies supplying the target direct contrast are excluded from indirect
#' evidence, including their other multi-arm contrasts. A multi-arm study cannot
#' supply its own independent indirect evidence. The contrast direction is
#' treatment_2 minus treatment_1; `difference` is direct minus indirect.
#' The printout states the intended question: do direct and independent indirect
#' estimates disagree for a treatment contrast? It then states the null hypothesis
#' for each contrast: direct and independent indirect effects are equal
#' (`difference=0`). The z test and p-value test this null, not the network effect
#' or the direct evidence proportion.
#' Printed comparisons use an explicit `contrast` label, for example
#' `Metformin - Acarbose`, matching the direction of direct and indirect effects.
#' Stored `treatment_1` and `treatment_2` columns are unchanged.
#' Nonestimable splits retain a reason and missing difference inference.
#' Printed output shows only estimable comparisons by default. The compact display
#' includes direct-study count (`k`), direct evidence proportion (`prop`), coherent
#' network estimate, direct/indirect estimates, difference, signed `z`, and raw and
#' adjusted p-values. Use `detailed=TRUE` for SEs, intervals and diagnostic fields.
#' `prop` is the ratio of primary model-based network variance to direct-only
#' variance, rather than a study or patient fraction. It does not use the variance
#' from the whole-study-exclusion indirect fit.
#' The returned data frame retains all requested rows, including nonestimable comparisons and
#' their reasons. Use `print(result, estimable_only=FALSE)` to display every row.
#' A shared method is printed once above the results. The `estimable` column is
#' omitted when every displayed row is estimable; empty `reason` columns are
#' omitted. Mixed methods and nonestimability information remain visible.
#' `summary(result, digits=3)` records display precision and returns the complete
#' result; it does not compute column-wise descriptive statistics. Both summary
#' and print accept `estimable_only`, and explicit print arguments override the
#' choices recorded by summary.
#' Display filtering does not recalculate multiplicity-adjusted p-values or
#' change the hypothesis family. If no split is estimable, printing reports that
#' no estimable direct/indirect comparisons are available.

#'
#' This is a pair-specific assessment, not an omnibus test. Split tests overlap;
#' neither their statistics nor their degrees of freedom form an additive
#' heterogeneity decomposition. Use [network_design_incoherence()] for Higgins'
#' design-by-treatment global test and [network_heterogeneity()] for within-design
#' variation. Use [network_q_decomposition()] for total/within/between residual Q.
#'
#' Migration: earlier development versions returned a `global`/`local` design-test
#' list. Move those calls, including `method="conditional"` and `method="ML"`, to
#' [network_design_incoherence()]. Accessing `$global` or `$local` on the new split
#' table raises a migration error rather than silently returning NULL.
#' @return A data frame of class `nma_incoherence`, with the same columns and
#'   attributes as [network_nodesplit()]: direct and indirect estimates, SEs and
#'   intervals; their difference, SE, interval, raw and adjusted p-values; study
#'   counts, estimability, reason and method. There is no global p-value.
#'   Its print method invisibly returns the full input object. A `stratum_cols`
#'   attribute records outcome/time identifiers when present so numeric labels
#'   are preserved during printing.
#'   Explicit `method="wald"` instead returns the design-test list with
#'   a warning; new code should call [network_design_incoherence()] directly.
#' @seealso [network_nodesplit()], [network_design_incoherence()],
#'   [network_heterogeneity()], [network_incoherence_plot()]
#' @examples
#' d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),
#'   b=rep(c("B","C","C"),3),g=rep(c(.2,.6,.2),3),v=.04)
#' f <- network_meta(d,"s","a","b","g","v")
#' network_incoherence(f,adjust="holm")
#' network_design_incoherence(f)$global
#' network_heterogeneity(f)$overall
#' @export
network_incoherence <- function(object, method=c("conditional","ML","wald"),
                               adjust=c("none","holm","bonferroni"),
                               comparisons=NULL, level=.95) {
  method <- match.arg(method)
  adjust <- match.arg(adjust)
  if(method=="wald") {
    if(!is.null(comparisons) || !identical(level,.95))
      stop("comparisons and level apply to direct/indirect splits; use network_design_incoherence() for design tests.")
    warning("method='wald' returns design tests; use network_design_incoherence() for that question. The default network_incoherence() returns direct/indirect splits.",call.=FALSE)
    return(network_design_incoherence(object,method="wald",adjust=adjust))
  }
  out <- network_nodesplit(object,method=method,comparisons=comparisons,
                           level=level,adjust=adjust)
  if(length(object$spec$stratum_cols)) attr(out,"stratum_cols") <- object$spec$stratum_cols
  class(out) <- c("nma_incoherence",class(out))
  out
}


#' @rdname network_incoherence
#' @param x The data frame returned by `network_incoherence()`.
#' @param estimable_only Logical; print only estimable rows (default `TRUE`).
#'   Set to `FALSE` to print all requested rows and nonestimability reasons.
#' @param detailed Logical; show standard errors, intervals and all diagnostic
#'   fields rather than the compact default (`FALSE`).
#' @param row.names Logical; print row names. Defaults to `FALSE`.
#' @param digits Number of decimal places to display, an integer from 1 to
#'   22; defaults to `getOption("digits")`. P-values below 0.0001 print as `<0.0001`; other p-values use at least four decimal places.
#'   Full numerical precision is retained in the result.
#' @param ... Additional print arguments forwarded to [print.data.frame()];
#'   reserved additional arguments for summary.
#' @export
print.nma_incoherence <- function(x,...,estimable_only=TRUE,row.names=FALSE,digits=getOption("digits"),detailed=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits",exact=TRUE)))
    digits <- attr(x,"display_digits",exact=TRUE)
  if(missing(estimable_only) && !is.null(attr(x,"display_estimable_only",exact=TRUE)))
    estimable_only <- attr(x,"display_estimable_only",exact=TRUE)
  if(missing(detailed) && !is.null(attr(x,"display_detailed",exact=TRUE)))
    detailed <- attr(x,"display_detailed",exact=TRUE)
  digits <- nma_validate_digits(digits)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  detailed <- nma_validate_design_detail(detailed)
  displayed <- x
  class(displayed) <- "data.frame"
  if(estimable_only) displayed <- displayed[!is.na(displayed$estimable) & displayed$estimable,,drop=FALSE]
  cat("Direct versus indirect incoherence\n",
      "Question: Do direct and independent indirect estimates disagree for a treatment contrast?\n",
      "H0 (each contrast): Direct and independent indirect effects are equal (difference = 0).\n",
      "Contrast = treatment_2 - treatment_1; difference = direct - indirect.\n\n",sep="")
  if(estimable_only && nrow(displayed)==0L) {
    cat("No estimable direct/indirect comparisons are available.\n")
  } else {
    displayed <- nma_label_display_contrasts(displayed)
    if("method" %in% names(displayed) && nrow(displayed)>0L &&
       !anyNA(displayed$method) && length(unique(displayed$method))==1L) {
      cat("Method: ",as.character(displayed$method[1]),"\n\n",sep="")
      displayed$method <- NULL
    }
    if("estimable" %in% names(displayed) && nrow(displayed)>0L &&
       all(!is.na(displayed$estimable) & displayed$estimable))
      displayed$estimable <- NULL
    if("reason" %in% names(displayed) &&
       all(is.na(displayed$reason) | trimws(displayed$reason)==""))
      displayed$reason <- NULL
    if(!detailed) {
      # Keep identifiers and status when needed, but reserve interval/SE panels
      # for explicit diagnostic inspection.
      label <- names(displayed)[1]
      columns <- c(label,attr(x,"stratum_cols",exact=TRUE),"direct_studies","prop",
                   "network","direct","indirect","difference","z","p_value","p_adjusted",
                   "estimable","reason","method")
      displayed <- displayed[,intersect(columns,names(displayed)),drop=FALSE]
      aliases <- c(direct_studies="k",network="nma",difference="diff",p_value="p",p_adjusted="p_adj")
      names(displayed) <- ifelse(names(displayed) %in% names(aliases),aliases[names(displayed)],names(displayed))
      cat("k = direct studies; prop = network variance / direct-only variance.\n",
          "prop uses primary fitted model-based covariance; z = difference / SE.\n",sep="")
      if(!is.null(attr(x,"adjustment",exact=TRUE))) {
        adjustment <- attr(x,"adjustment",exact=TRUE)
        cat("P-value adjustment: ",adjustment$method,"; family size: ",adjustment$size,".\n",sep="")
      }
      cat("nma = coherent estimate; diff = direct - indirect; p = raw; p_adj = adjusted.\n\n")
    }
    print(nma_format_output_table(displayed,digits,preserve=attr(x,"stratum_cols",exact=TRUE)),...,row.names=row.names)
    if(!detailed) cat("\nUse detailed=TRUE for standard errors, intervals and diagnostic fields.\n")
  }
  invisible(x)
}


#' @rdname network_incoherence
#' @export
summary.nma_incoherence <- function(object,...,digits=getOption("digits"),estimable_only=TRUE,detailed=FALSE) {
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_estimable_only") <- nma_validate_estimable_only(estimable_only)
  object
}

nma_validate_estimable_only <- function(value) {
  if(!is.logical(value) || length(value)!=1L || is.na(value))
    stop("estimable_only must be TRUE or FALSE.")
  value
}

#' @export
`$.nma_incoherence` <- function(x,name) {
  if(name %in% c("global","local"))
    stop("network_incoherence() now returns direct/indirect splits. Use network_design_incoherence() for $global/$local design tests.",call.=FALSE)
  NextMethod("$")
}

#' Within-design network heterogeneity
#'
#' Intended question: how much do study effects vary within the same treatment
#' design, after allowing each design its own treatment means?
#' @param object A fitted coherent network model; for `summary()`, a result from
#'   `network_heterogeneity()`.
#' @details
#' The printout follows its research question with the null hypothesis of no
#' residual within-design heterogeneity beyond sampling variation. The overall Q
#' test applies across designs; each testable design row applies the same null
#' within that design. I-squared is descriptive, with no separate test.
#'
#' A design is the set of treatments observed in a study. Fit the augmented
#' design-by-treatment mean by GLS using sampling covariance alone, preserving
#' shared-arm dependence. The residual Q is within-design heterogeneity; between-
#' design disagreement is excluded from this Q. This is the within-design part
#' of [network_q_decomposition()], not a sum of local incoherence tests.
#'
#' Design-specific contributions use residual quadratic forms in each design.
#' With independent design mean spaces their residual df and chi-squared p-values
#' are reported. If mean parameters, such as moderator slopes, are shared across
#' designs, the Q contributions remain additive but design-specific df and
#' p-values are missing, with a reason. The overall residual test remains valid
#' under its usual Gaussian known-sampling-covariance assumptions.
#'
#' Overall and design-specific `I2_percent` use the Q-based descriptive measure
#' \eqn{100\max(0,1-df/Q)}. For positive independently testable df, Q less than
#' or equal to df (including zero) gives zero. Zero or unavailable df gives
#' `NA`, including design-specific df unavailable because moderator slopes are
#' shared. I-squared describes excess residual variation relative to sampling
#' variation after allowing design-specific means. It is not a fitted variance
#' component, a direct/indirect incoherence measure, or an additive partition:
#' design-specific I-squared values cannot be summed or averaged to obtain the
#' overall within-design I-squared. Small numbers of studies limit its precision.
#'
#' Q uses no fitted random-effect covariance, even for a random-effects input.
#' `fitted_heterogeneity` separately reports the input model's variance summaries;
#' it is not a new estimate under the design-specific mean model. For uncertainty
#' in one common variance use [network_heterogeneity_profile()]. Heterogeneity and
#' incoherence are distinct; small within-design Q p-values do not establish
#' direct/indirect disagreement, and large values do not establish homogeneity.
#' @return A list with `overall` (within-design Q, df, p-value and `I2_percent`),
#'   `by_design` (design, study/contrast counts, Q, residual df, p-value,
#'   `I2_percent` and reason),
#'   `decomposition` (total/within/between Q), `fitted_heterogeneity` (the input
#'   model's heterogeneity summary), `question` and `assumption`, with class
#'   `nma_heterogeneity`. Default printing shows overall Q and only independently
#'   testable designs, under the heading Within-design Q, using design, Q, df,
#'   p-value and I2 (%) columns. Print/summary
#'   accept `digits`, `estimable_only`, and `detailed`; filtering changes only
#'   the display. Shared moderator slopes can preclude independent design tests.
#'   Zero residual df
#'   has a missing p-value. Q contributions are additive; their p-values are not.
#' @references
#' Krahn, U., Binder, H., and König, J. (2013). A graphical tool for
#' locating inconsistency in network meta-analyses. *BMC Medical Research
#' Methodology*, 13, 35. \doi{10.1186/1471-2288-13-35}.
#' @seealso [network_q_decomposition()], [network_heterogeneity_profile()],
#'   [network_incoherence()], [network_design_incoherence()]
#' @examples
#' d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),
#'   b=rep(c("B","C","C"),3),g=rep(c(.2,.6,.2),3),v=.04)
#' f <- network_meta(d,"s","a","b","g","v")
#' network_heterogeneity(f)
#' @export
network_heterogeneity <- function(object) {
  q <- network_q_decomposition(object)
  design <- nma_design_mean(object)
  f <- object$fit; A <- design$matrix
  W <- chol2inv(chol(f$sampling_covariance))
  beta <- solve(crossprod(A,W%*%A),crossprod(A,W%*%f$data$effect))
  residual <- f$data$effect-as.numeric(A%*%beta)
  groups <- split(seq_len(nrow(A)),design$labels)
  ranks <- vapply(groups,function(ii) qr(A[ii,,drop=FALSE])$rank,integer(1))
  independent_means <- sum(ranks)==ncol(A)
  by_design <- do.call(rbind,lapply(names(groups),function(label) {
    ii <- groups[[label]]
    statistic <- as.numeric(crossprod(residual[ii],W[ii,ii,drop=FALSE]%*%residual[ii]))
    df <- if(independent_means) length(ii)-ranks[[label]] else NA_integer_
    data.frame(design=label,studies=length(unique(f$data$study_id[ii])),
      contrasts=length(ii),statistic=statistic,df=df,
      p_value=if(!is.na(df) && df>0) stats::pchisq(statistic,df,lower.tail=FALSE) else NA_real_,
      I2_percent=nma_within_design_i2(statistic,df),
      reason=if(!independent_means) "Mean parameters shared across designs; Q contributions are not independent design tests." else
        if(df==0) "No residual degrees of freedom." else "",row.names=NULL)
  }))
  overall <- q[q$component=="within_designs",,drop=FALSE]
  class(overall) <- "data.frame"
  overall$I2_percent <- nma_within_design_i2(overall$statistic,overall$df)
  structure(list(overall=overall,by_design=by_design,
    decomposition=q,fitted_heterogeneity=object$heterogeneity_summary,
    question="How much do study effects vary within the same treatment design?",
    assumption="Residual Q uses sampling covariance only; fitted variance summaries describe the original model."),
    class=c("nma_heterogeneity","list"))
}

# Shared sampling-Q mean construction keeps global and design contributions aligned.
nma_design_mean <- function(object) {
  f <- object$fit; d <- f$data
  labels <- vapply(f$blocks,function(ii)
    paste(sort(unique(c(d$treatment_1[ii],d$treatment_2[ii]))),collapse=" | "),character(1))[d$study_id]
  E <- do.call(cbind,lapply(unique(labels),function(label) f$Z*(labels==label)))
  A <- f$design_matrix
  for(j in seq_len(ncol(E))) if(qr(cbind(A,E[,j]))$rank>ncol(A)) A <- cbind(A,E[,j])
  list(matrix=A,labels=labels)
}

# A descriptive Q-based percentage; undefined residual df must not imply I2=0.
nma_within_design_i2 <- function(Q,df) {
  out <- rep(NA_real_,length(Q))
  valid <- is.finite(Q) & Q>=0 & !is.na(df) & is.finite(df) & df>0
  out[valid & Q<=df] <- 0
  positive <- valid & Q>df
  out[positive] <- 100*(1-df[positive]/Q[positive])
  out
}

#' @rdname network_influence
#' @param object A fitted joint network model; for the summary method, the
#'   summary data frame returned by `network_influence()`.
#' @export
summary.nma_influence_summary <- function(object,...,digits=getOption("digits"),detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}
