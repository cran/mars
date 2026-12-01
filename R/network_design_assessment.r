#' Between-design disagreement after detaching individual designs
#'
#' Intended question: how much between-design disagreement remains when each
#' treatment design, in turn, is allowed its own treatment effects?
#' @param object A fitted joint coherent network model; for `summary()`, a
#'   result returned by `network_design_detachment()`.
#' @details
#' A design is the set of treatments observed in a study. For each design, add
#' interactions between its indicator and the basic treatment-effect columns,
#' retaining only columns that increase the mean-model rank. Studies and sampling
#' covariance are retained; detachment is not deletion or leave-one-design-out
#' refitting. Existing moderator slopes remain shared and mean strata retain
#' their fitted structure.
#'
#' Let X be the coherent mean matrix, A the full design-by-treatment mean matrix,
#' and B the coherent mean augmented for the selected design. Using sampling
#' covariance S alone, define Q(M) as the GLS residual quadratic form for M.
#' The baseline between-design statistic is Q(X)-Q(A). After detachment it is
#' Q(B)-Q(A), with df equal to rank(A)-rank(B). The reference is chi-squared.
#' No random-effects covariance is used or re-estimated, even for random-effects
#' input. This corresponds to the sampling-only `Q.inc.detach` assessment in
#' `netmeta::decomp.design()` for equivalent inputs and mean models, rather than
#' its random-effects global Higgins test.
#'
#' The printout follows the question with the null hypothesis that no between-
#' design disagreement remains after the selected design is allowed separate
#' effects. The baseline test separately states its null of no between-design
#' disagreement in the original network.
#'
#' Each p-value tests the remaining between-design disagreement, not whether the
#' detached design is individually inconsistent. These overlapping exploratory
#' results are unadjusted. A change in p-value also reflects changing df; it does
#' not establish that a design is erroneous or justify excluding its studies.
#' Designs adding no independent parameters, or whose full design effects cannot
#' be separated from the remaining network, have `detachable=FALSE`. They are
#' retained for inspection but have no detachment p-value.
#' Zero remaining df has no p-value. Default printing shows only detachable designs
#' with a testable remaining statistic, ordered by increasing Q.
#' @return A list of class `nma_design_detachment` with `global` (baseline Q, df,
#'   p-value), `detached` (design, remaining Q, df, p-value, `added_df`, `design_df`, `detachable`,
#'   `estimable`, and `reason`), `question`, and `assumption`. All designs are
#'   retained in the returned data. Print/summary support decimal places,
#'   estimable-only selection and detailed diagnostic fields.
#' @seealso [network_heterogeneity()], [network_q_decomposition()],
#'   [network_design_incoherence()], [network_influence()]
#' @references Krahn, U., Binder, H. and Koenig, J. (2013). A graphical tool for
#'   locating inconsistency in network meta-analyses. BMC Medical Research
#'   Methodology, 13, 35. \doi{10.1186/1471-2288-13-35}.
#' @examples
#' d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
#'   g=rep(c(.2,.6,.2),3),v=.04)
#' fit <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
#' network_design_detachment(fit)
#' @export
network_design_detachment <- function(object) {
  if(!inherits(object,"nma_coherent")) stop("Requires a coherent network model.")
  f <- object$fit
  design <- nma_design_mean(object)
  A <- design$matrix; X <- f$design_matrix
  W <- chol2inv(chol(f$sampling_covariance))
  residual_q <- function(M) {
    beta <- solve(crossprod(M,W%*%M),crossprod(M,W%*%f$data$effect))
    residual <- f$data$effect-as.numeric(M%*%beta)
    as.numeric(crossprod(residual,W%*%residual))
  }
  within <- residual_q(A)
  baseline <- network_q_decomposition(object)
  baseline <- baseline[baseline$component=="between_designs",,drop=FALSE]
  class(baseline) <- "data.frame"
  detached <- do.call(rbind,lapply(sort(unique(design$labels)),function(label) {
    E <- f$Z*(design$labels==label)
    B <- X
    for(j in seq_len(ncol(E)))
      if(qr(cbind(B,E[,j]))$rank>ncol(B)) B <- cbind(B,E[,j])
    added <- ncol(B)-ncol(X)
    design_df <- qr(E)$rank
    detachable <- added>0 && added==design_df
    df <- ncol(A)-ncol(B)
    statistic <- max(0,residual_q(B)-within)
    data.frame(design=label,statistic=statistic,df=df,
      p_value=if(detachable && df>0) stats::pchisq(statistic,df,lower.tail=FALSE) else NA_real_,
      added_df=added,design_df=design_df,detachable=detachable,estimable=detachable && df>0,
      reason=if(added==0) "No independent design-deviation parameters to detach." else
        if(!detachable) "Design effects cannot be separated from the remaining network." else
        if(df==0) "No remaining between-design degrees of freedom." else "")
  }))
  rownames(detached) <- NULL
  structure(list(global=baseline,detached=detached,
    question="How much between-design disagreement remains when each design is allowed its own treatment effects?",
    assumption="Sampling covariance only; studies retained; remaining-disagreement p-values are unadjusted."),
    class=c("nma_design_detachment","list"))
}

#' @rdname network_design_detachment
#' @param x A result from `network_design_detachment()`.
#' @param digits Decimal places, an integer from 1 to 22; defaults to
#'   `getOption("digits")`. Stored precision is unchanged.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param estimable_only Logical; show only detachable designs with positive
#'   remaining df (default `TRUE`). `FALSE` retains all designs in the display.
#' @param detailed Logical; show all diagnostic columns and assumptions
#'   (default `FALSE`). Combine with `estimable_only=FALSE` for every design.
#' @param ... Additional arguments forwarded to [print.data.frame()]; reserved
#'   additional arguments for summary.
#' @export
print.nma_design_detachment <- function(x,...,digits=getOption("digits"),estimable_only=TRUE,detailed=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  if(missing(estimable_only) && !is.null(attr(x,"display_estimable_only"))) estimable_only <- attr(x,"display_estimable_only")
  if(missing(detailed) && !is.null(attr(x,"display_detailed"))) detailed <- attr(x,"display_detailed")
  digits <- nma_validate_digits(digits)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  detailed <- nma_validate_design_detail(detailed)
  cat("Design detachment: remaining between-design Q\nQuestion: ",x$question,
      "\nH0 (each detachment): No between-design disagreement remains after the selected design has separate effects.\n",
      x$assumption,"\n\nBaseline between-design test\n",
      "H0 (baseline): No between-design disagreement in the original network.\n",sep="")
  baseline <- x$global[,c("statistic","df","p_value"),drop=FALSE]
  names(baseline)[1] <- "Q"
  print(nma_format_output_table(baseline,digits),...,row.names=FALSE)
  tab <- x$detached
  if(estimable_only) tab <- tab[tab$detachable & tab$estimable,,drop=FALSE]
  tab <- tab[order(tab$statistic,tab$design),,drop=FALSE]
  cat("\nBetween-design Q after detaching each design\n")
  if(!nrow(tab)) cat("No detachable designs with a testable remaining between-design statistic.\n") else {
    if(!detailed) tab <- tab[,c("design","statistic","df","p_value"),drop=FALSE]
    names(tab)[names(tab)=="statistic"] <- "Q"
    print(nma_format_output_table(tab,digits),...,row.names=FALSE)
  }
  cat("\nEach p-value tests remaining disagreement, not the detached design.\n")
  invisible(x)
}

#' @rdname network_design_detachment
#' @export
summary.nma_design_detachment <- function(object,...,digits=getOption("digits"),estimable_only=TRUE,detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_estimable_only") <- nma_validate_estimable_only(estimable_only)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

#' @rdname network_heterogeneity
#' @param x A result from `network_heterogeneity()`.
#' @param digits Decimal places, an integer from 1 to 22; defaults to
#'   `getOption("digits")`. Stored precision is unchanged.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param estimable_only Logical; show only designs with positive independently
#'   testable residual df (default `TRUE`). `FALSE` displays every design.
#' @param detailed Logical; show all diagnostic columns and additional returned
#'   components (default `FALSE`). Combine with `estimable_only=FALSE` for all rows.
#' @param ... Additional arguments forwarded to [print.data.frame()]; reserved
#'   additional arguments for summary.
#' @export
print.nma_heterogeneity <- function(x,...,digits=getOption("digits"),estimable_only=TRUE,detailed=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  if(missing(estimable_only) && !is.null(attr(x,"display_estimable_only"))) estimable_only <- attr(x,"display_estimable_only")
  if(missing(detailed) && !is.null(attr(x,"display_detailed"))) detailed <- attr(x,"display_detailed")
  digits <- nma_validate_digits(digits)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  detailed <- nma_validate_design_detail(detailed)
  cat("Within-design heterogeneity\nQuestion: ",x$question,
      "\nH0 (overall): No residual within-design heterogeneity beyond sampling variation.\n",
      "Sampling covariance only.\n\nOverall within-design Q\n",sep="")
  overall <- x$overall[,c("statistic","df","p_value","I2_percent"),drop=FALSE]
  names(overall)[1] <- "Q"
  names(overall)[names(overall)=="I2_percent"] <- "I2 (%)"
  print(nma_format_output_table(overall,digits),...,row.names=FALSE)
  tab <- x$by_design
  if(estimable_only) tab <- tab[!is.na(tab$df) & tab$df>0,,drop=FALSE]
  cat("\nWithin-design Q\n",
      "H0 (each design): No residual heterogeneity within the named design beyond sampling variation.\n",sep="")
  if(!nrow(tab)) cat("No independently testable design-specific residual Q statistics.\n") else {
    if(!detailed) tab <- tab[,c("design","statistic","df","p_value","I2_percent"),drop=FALSE]
    names(tab)[names(tab)=="statistic"] <- "Q"
    names(tab)[names(tab)=="I2_percent"] <- "I2 (%)"
    print(nma_format_output_table(tab,digits),...,row.names=FALSE)
  }
  cat("\nI2 (%) is Q-based within-design residual heterogeneity; values are not additive.\n")
  if(detailed) {
    cat("\nSampling-only Q decomposition\n")
    print(nma_format_output_table(x$decomposition,digits),...,row.names=FALSE)
    cat("\nOriginal model's fitted heterogeneity (separate from Q)\n")
    print(nma_format_nested(x$fitted_heterogeneity,digits))
    cat(x$assumption,"\n")
  }
  invisible(x)
}

#' @rdname network_heterogeneity
#' @export
summary.nma_heterogeneity <- function(object,...,digits=getOption("digits"),estimable_only=TRUE,detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_estimable_only") <- nma_validate_estimable_only(estimable_only)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

#' @rdname network_q_decomposition
#' @param x A result from `network_q_decomposition()`.
#' @param digits Decimal places to display, an integer from 1 to 22;
#'   defaults to `getOption("digits")`. Stored values retain full precision.
#'   P-values below 0.0001 print as `<0.0001`; other p-values use at least
#'   four decimal places.
#' @param ... Additional arguments forwarded to [print.data.frame()].
#' @param row.names Logical; print row names (default `FALSE`).
#' @export
print.nma_q_decomposition <- function(x,...,digits=getOption("digits"),row.names=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  digits <- nma_validate_digits(digits)
  displayed <- x
  class(displayed) <- "data.frame"
  displayed$covariance <- NULL
  cat("Network residual Q decomposition\n",
      "Question: Does the network show residual variation within designs, between designs, or both?\n",
      "H0 (total): Study effects follow the coherent mean model, with sampling variation only.\n",
      "H0 (within_designs): Study effects follow the design-specific mean model, with sampling variation only.\n",
      "H0 (between_designs): Design-specific means are compatible with a coherent network.\n",
      "Sampling covariance only.\n\n",sep="")
  print(nma_format_output_table(displayed,digits),...,row.names=row.names)
  invisible(x)
}

#' @rdname network_q_decomposition
#' @param object A fitted coherent network model; for the summary method, a
#'   result from `network_q_decomposition()`.
#' @export
summary.nma_q_decomposition <- function(object,...,digits=getOption("digits")) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  object
}
