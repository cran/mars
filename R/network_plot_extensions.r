#' Recalculate network rankings with an explicit benefit direction
#'
#' Rankings use a multivariate normal approximation to the fitted coefficient
#' distribution. They describe uncertainty in average effects, not new-study
#' outcomes. Rank 1 is best under the specified direction. Interpret rankings
#' alongside effect estimates and intervals, not probability of best alone.
#' @param object A fitted network model; for the ranking-table summary method,
#'   the `rankings` data frame returned by `network_rankings()`.
#' @param benefit_direction Whether `higher` or `lower` effects are preferable.
#' @param strata Named outcome/time selection; exactly one stratum is required.
#' @param nsim Number of draws, at least 100.
#' @param seed Optional local seed; the caller's random-number state is restored.
#' @return Ranking summaries, a rank-probability matrix, and direction metadata.
#' @details
#' \strong{Joint Gaussian draws.} For the selected stratum, form basic effects
#' relative to the reference at moderator zero. If their prediction design is
#' \eqn{X_b}, use \eqn{\hat b=X_b\hat\beta} and the full covariance
#' \eqn{V_b=X_b\operatorname{Var}(\hat\beta)X_b^T}. Draw
#' \eqn{b^{(s)}\sim N(\hat b,V_b)} and set the reference-relative effect to zero.
#' The zero reference is a coordinate choice, not an error-free absolute treatment
#' effect. Draws use an eigen-based covariance square root; negative eigenvalues
#' are truncated to zero. Treatment effects are not sampled independently.
#'
#' \strong{Covariance and conditioning.} Joint fits use `object$fit$vcov`, including
#' CR1 covariance when selected. Rank sampling still uses a multivariate normal
#' approximation for CR1 fits, not a multivariate t distribution. Heterogeneity
#' remains at its fitted value; draws do not re-estimate variance components or
#' propagate their estimation uncertainty. Multiplicity-adjusted treatment
#' p-values do not change this ranking distribution.
#'
#' \strong{Direction and summaries.} Rank 1 is best: sort ascending for `lower`
#' and descending for `higher`, using average ranks for ties. `mean_rank` and
#' `median_rank` summarize draws. `p_best` and the `rank_probability` matrix are
#' on the 0--1 scale. `sucra` (also `sucr_a`) is on the 0--100 percentage scale:
#' \eqn{100\{K-\overline R_i\}/(K-1)}, where \eqn{K} is the treatment count.
#' `sucr_a` is an duplicate output name, hidden by default when printing
#' the ranking table. Use `detailed=TRUE` to display it. Each row
#' of `rank_probability` gives the probabilities of ranks 1 through K for one
#' treatment; its first column equals that treatment's `p_best`. Rows sum to one
#' for continuous draws without ties. These probabilities are comparable in
#' meaning to the probabilities printed by a netmeta rankogram.
#' `sucra` is simulated, not an analytic P-score; repeated seeds/draw counts can
#' assess Monte Carlo stability. `seed` is local and restores the caller's RNG
#' state; `seed=NULL` uses and advances that state.
#'
#' \strong{Why preserve covariance?} Contrast uncertainty is
#' \eqn{\operatorname{Var}(d_i-d_j)=V_{ii}+V_{jj}-2V_{ij}}. Independent treatment
#' draws are equivalent only when they preserve the relevant contrast distribution.
#' For a continuous Gaussian distribution and lower-is-better effects, fractional
#' expected SUCRA is
#' \deqn{\frac{1}{K-1}\sum_{j\ne i}
#' \Phi\!\left(\frac{\hat d_j-\hat d_i}{\sqrt{\operatorname{Var}(d_i-d_j)}}\right).}{
#' sum_{j != i}(Phi((d_hat_j - d_hat_i)/sqrt(Var(d_i - d_j))))/(K-1).}
#' This equals the corresponding Gaussian
#' P-score computed from the same contrast means and SEs; finite simulated SUCRA
#' has Monte Carlo error. Probability of being best and full rank distributions
#' require a compatible joint distribution. Interpret rankings together with
#' effect sizes and intervals; high SUCRA does not demonstrate a clinically
#' important advantage or establish transitivity.
#' @references Rücker, G., and Schwarzer, G. (2015). Ranking treatments in
#'   frequentist network meta-analysis works without resampling methods.
#'   BMC Medical Research Methodology, 15, 58. \doi{10.1186/s12874-015-0060-8}.
#'
#'   Salanti, G., Ades, A. E., and Ioannidis, J. P. A. (2011). Graphical methods
#'   and numerical summaries for presenting results from multiple-treatment
#'   meta-analysis: an overview and tutorial. Journal of Clinical Epidemiology,
#'   64, 163--171. \doi{10.1016/j.jclinepi.2010.03.016}.
#' @seealso [network_rank_plot()], [network_meta()], [confint.nma_coherent()]
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#' fit <- network_meta(dat, "study", "a", "b", "yi", "vi")
#' network_rankings(fit, benefit_direction = "higher", nsim = 500)$rankings
#' @export
network_rankings <- function(object,benefit_direction,strata=NULL,
                             nsim=10000L,seed=1L) {
  benefit_direction<-match.arg(benefit_direction,c("higher","lower"))
  if(length(nsim)!=1 || !is.finite(nsim) || nsim<100 || nsim!=as.integer(nsim)) stop("nsim must be an integer at least 100.")
  object<-nma_plot_select(object,strata)
  if(length(unique(object$effects$.panel))!=1) stop("Select one outcome/time stratum for rankings.")
  reference<-object$reference;basic<-setdiff(object$treatments,reference)
  if(inherits(object,"nma_coherent")) {
    nd<-object$effects[rep(1,length(basic)),,drop=FALSE]
    nd$treatment_1<-reference;nd$treatment_2<-basic
    X<-nma_coherent_design(nd,"treatment_1","treatment_2",object$spec)$X
    mu<-stats::setNames(c(0,as.numeric(X%*%object$fit$beta)),c(reference,basic))
    covariance<-X%*%object$fit$vcov%*%t(X)
  } else {
    mu<-object$basic_effects;covariance<-object$basic_effects_covariance
  }
  if(is.null(mu) || is.null(covariance)) stop("Basic effects and their joint covariance are required.")
  if(!is.null(seed)) {
    had_seed<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had_seed) saved<-get(".Random.seed",envir=.GlobalEnv)
    on.exit(if(had_seed) assign(".Random.seed",saved,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  result<-nma_treatment_ranking(object$treatments,reference,mu,covariance,nsim=nsim,
                                benefit_direction=benefit_direction)
  result$stratum<-unique(object$effects$.panel)
  result$inference<-"Multivariate normal approximation for average treatment effects"
  result
}

#' @rdname network_rankings
#' @param x A ranking table from `network_rankings()`.
#' @param digits Decimal places, from 1 to 22. P-values below 0.0001 print as
#'   `<0.0001`; other p-values use at least four decimal places. Stored values
#'   retain full precision.
#' @param detailed Display the duplicate output name `sucr_a` as well as `sucra`.
#' @param row.names Display row names (default `FALSE`).
#' @param ... Additional arguments passed to [print.data.frame()].
#' @export
print.nma_ranking_table <- function(x,...,digits=getOption("digits"),detailed=FALSE,row.names=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  if(missing(detailed) && !is.null(attr(x,"display_detailed"))) detailed <- attr(x,"display_detailed")
  digits <- nma_validate_digits(digits)
  detailed <- nma_validate_design_detail(detailed)
  shown <- x; class(shown) <- "data.frame"
  if(!detailed) shown$sucr_a <- NULL
  print(nma_format_output_table(shown,digits),...,row.names=row.names)
  invisible(x)
}

#' @rdname network_rankings
#' @export
summary.nma_ranking_table <- function(object,...,digits=getOption("digits"),detailed=FALSE) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  attr(object,"display_detailed") <- nma_validate_design_detail(detailed)
  object
}

#' Plot the full distribution of network treatment ranks
#' @inheritParams network_rankings
#' @inherit network_rankings details references
#' @param main Plot title.
#' @param colors Heatmap palette; the last color is used for bar rankograms.
#' @param type `heatmap` (default) compares all treatments and ranks together;
#'   `bar` draws one rankogram panel per treatment with a common probability axis.
#' @details Both displays use the same joint simulations and return the same
#'   ranking object. The heatmap shows rank 1 on the left, treatments ordered by
#'   mean rank (best average position first), a fixed 0--1 color scale and rounded
#'   percentage labels. Bar panels show rank on the horizontal axis and its
#'   probability on the vertical axis, with treatments in the same mean-rank
#'   order. Each panel sums to one for continuous draws without ties. A sharply
#'   concentrated distribution indicates a more certain rank under this model;
#'   a broad or multi-peaked distribution is hidden by a single SUCRA summary.
#'   These plots concern ranks of average effects, not effect magnitudes,
#'   clinical relevance or new-study predictions. Zero-percent heatmap labels
#'   can represent small nonzero probabilities after rounding.
#' @return Invisibly returns the ranking calculation, including benefit direction.
#' @seealso [network_rankings()] for joint simulation and ranking definitions.
#' @param label_cex Scaling for treatment/axis labels. Font family and style
#'   inherit base graphics settings such as `par(family="sans", font=1)`.
#' @param value_cex Scaling for heatmap probability labels.
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#' fit <- network_meta(dat, "study", "a", "b", "yi", "vi")
#' network_rank_plot(fit, benefit_direction = "higher", nsim = 500)
#' @export
network_rank_plot <- function(object,benefit_direction,strata=NULL,
                              nsim=10000L,seed=1L,main="Treatment rank probabilities",
                              colors=c("#F7FBFF","#0072B2"),type=c("heatmap","bar"),
                              label_cex=.8,value_cex=.8) {
  type <- match.arg(type)
  r<-network_rankings(object,benefit_direction,strata,nsim,seed)
  mat<-r$rank_probability[rownames(r$rankings),,drop=FALSE]
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  if(type=="bar") {
    nc <- min(3L,nrow(mat)); nr <- ceiling(nrow(mat)/nc)
    graphics::par(mfrow=c(nr,nc),mar=c(3.8,4,2.8,1),oma=c(3,0,3,0))
    ymax <- min(1,max(.1,ceiling(10*max(mat))/10))
    for(i in seq_len(nrow(mat))) {
      graphics::barplot(mat[i,],names.arg=seq_len(ncol(mat)),ylim=c(0,ymax),
        col=utils::tail(colors,1),border=NA,xlab="Rank (1 = best)",
        ylab="Probability",main=rownames(mat)[i],cex.names=label_cex*.875,cex.main=label_cex*1.125)
    }
    graphics::mtext(main,side=3,outer=TRUE,line=1,font=2)
    graphics::mtext(paste0(r$benefit_direction," effects are better; ",r$stratum,
      ". Joint normal approximation for average effects."),side=1,outer=TRUE,line=1,cex=.8)
    return(invisible(r))
  }
  rank_labels<-vapply(rownames(mat),function(s) paste(strwrap(s,26),collapse="\n"),character(1))
  graphics::par(mar=c(6.5,12,4,2))
  graphics::image(seq_len(ncol(mat)),seq_len(nrow(mat)),t(mat[nrow(mat):1,,drop=FALSE]),
     zlim=c(0,1),col=grDevices::colorRampPalette(colors)(100),axes=FALSE,xlab="Rank (1 = best)",ylab="",main=main)
  graphics::axis(1,at=seq_len(ncol(mat)));graphics::axis(2,at=seq_len(nrow(mat)),labels=rev(rank_labels),las=1,cex.axis=label_cex)
  for(i in seq_len(nrow(mat))) for(j in seq_len(ncol(mat))) graphics::text(j,nrow(mat)+1-i,
      sprintf("%.0f%%",100*mat[i,j]),col=if(mat[i,j]>.5) "white" else "black",cex=value_cex)
  graphics::mtext(paste0(r$benefit_direction," effects are better; ",r$stratum,
      ". Normal approximation; compare with effect intervals."),side=1,line=4.5,cex=.65)
  invisible(r)
}

#' Plot covariance-aware network incoherence assessments
#'
#' Display descriptive differences, independent node-splitting intervals, or
#' model-based incoherence-test p-values with their calculation labelled.
#' @param object A fitted joint network model.
#' @param estimable_only Logical; for `display="nodesplit"`, omit unavailable
#'   splits from the figure (default `FALSE`). All computed rows and the original
#'   multiplicity family are retained in the invisible return value.
#' @param display `difference` for descriptive conditional differences, `tests`
#'   for global/local tests, or `nodesplit` for independent study-allocation splits.
#' @param method `conditional` or `ML` for tests/node-splitting, or `wald`
#'   for the refitted REML design-by-treatment test display. Test displays default
#'   to `wald`; other displays default to `conditional`. Descriptive
#'   differences require `conditional`.
#' @param strata Named outcome/time values selecting displayed difference or
#'   node-splitting rows. Test displays assess the full model and reject selection.
#' @param ci_level Confidence level for descriptive or node-splitting intervals;
#'   it does not change test p-values.
#' @param main Optional plot title.
#' @param adjust Local test or node-split multiplicity adjustment: `none`, `holm`,
#'   or `bonferroni`. Difference displays require `none`. Intervals stay pointwise.
#' @details
#' \strong{Descriptive differences.} Read direct and indirect GLS summaries from
#' `object$effects`, using the original fitted total covariance. Direct evidence
#' uses supplied rows for the target comparison; indirect evidence removes those
#' rows, not whole studies. Consequently the summaries can share multi-arm study
#' information. The displayed difference is direct minus indirect and its SE retains
#' that cross-covariance. Intervals use the standard normal quantile with
#' heterogeneity held fixed. This is not formal independent node-splitting.
#'
#' \strong{Independent splits.} Call [network_nodesplit()] and display its
#' `difference`, `lower` and `upper`. Whole direct-evidence studies are excluded
#' from the indirect side. Both method choices produce normal Wald intervals;
#' `ML` changes heterogeneity estimation, not the interval into a likelihood-ratio
#' interval. Stratum selection occurs after calculation and does not refit a
#' stratum-specific model.
#'
#' \strong{Test display.} Call [network_design_incoherence()] and plot the global and
#' local p-values. `conditional` uses Wald tests with fitted covariance fixed;
#' `ML` uses refitted-ML likelihood-ratio tests. The dashed .05 line is a visual
#' reference, not an automatic decision rule. Local p-values use the requested
#' adjustment; the global p-value remains unadjusted.
#'
#' For difference displays, zero denotes numerical direct/indirect agreement.
#' Positive differences mean larger direct effects on the treatment_2-minus-
#' treatment_1 scale; benefit direction depends on the outcome. Interpret interval
#' width and substantive effect size. Missing evidence is labelled as unavailable;
#' an interval containing zero or a large p-value does not establish transitivity.
#' Diagnostics remain model-based even for a primary CR1 fit.
#' @return Invisibly returns the displayed data. `difference` returns a table of
#'   differences, limits and SEs; `nodesplit` returns the selected full split table;
#'   `tests` returns global/local test rows with a `comparison` label. No fit is altered.
#' @seealso [network_nodesplit()], [network_design_incoherence()], [network_transitivity()].
#' @examples
#'  d <- data.frame(study=1:9,a=rep(c("A","A","B"),3),
#'    b=rep(c("B","C","C"),3),effect=rep(c(.2,.6,.2),3),variance=.04)
#'  fit <- network_meta(d,"study","a","b","effect","variance")
#'  network_incoherence_plot(fit,display="nodesplit")
#' @param label_cex Scaling for treatment/axis labels. Font family and style
#'   inherit base graphics settings such as `par(family="sans", font=1)`.
#' @param point_cex Scaling for point markers.
#' @export
network_incoherence_plot <- function(object,display=c("difference","tests","nodesplit"),
                                       method=c("conditional","ML","wald"),strata=NULL,
                                       ci_level=.95,main=NULL,adjust=c("none","holm","bonferroni"),
                                       estimable_only=FALSE,point_cex=1,label_cex=.8) {
  display<-match.arg(display)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  if(estimable_only && display!="nodesplit") stop("estimable_only requires display='nodesplit'.")
  if(missing(method)) method <- if(display=="tests") "wald" else "conditional"
  method<-match.arg(method);adjust<-match.arg(adjust)
  if(method=="wald" && display!="tests") stop("wald requires display='tests'.")
  if(display=="difference" && adjust!="none") stop("adjust requires tests or nodesplit display.")
  if(!inherits(object,"nma_coherent")) stop("Requires a one-stage coherent fit.")
  if(display=="nodesplit") {
    tab <- network_nodesplit(object,method,level=ci_level,adjust=adjust)
    if(!is.null(strata)) for(nm in names(strata)) {
      if(!nm %in% object$spec$stratum_cols) stop("Unknown stratum.")
      tab <- tab[as.character(tab[[nm]])==as.character(strata[[nm]]),,drop=FALSE]
    }
    if(!nrow(tab)) stop("No node-splitting rows selected.")
    shown <- if(estimable_only) tab[!is.na(tab$estimable) & tab$estimable,,drop=FALSE] else tab
    if(!nrow(shown)) {
      graphics::plot.new();graphics::title(main=if(is.null(main)) "Independent direct minus indirect effects" else main)
      graphics::text(.5,.5,"No estimable direct/indirect comparisons are available.")
      return(invisible(tab))
    }
    labels <- paste(shown$treatment_2,"-",shown$treatment_1)
    if(length(object$spec$stratum_cols)) labels <- paste(labels,
      apply(shown[,object$spec$stratum_cols,drop=FALSE],1,paste,collapse=" / "),sep=" | ")
    dat <- data.frame(comparison=labels,
      difference=shown$difference,difference_lower=shown$lower,difference_upper=shown$upper,se=shown$se)
    nma_draw_network_forest(dat,"difference",ci_level,
      if(is.null(main)) "Independent direct minus indirect effects" else main,"Difference in effect estimates",
      list(difference="#0072B2"),list(difference=19),list(difference=1),
      point_cex=point_cex,label_cex=label_cex,
      note=paste("Whole-study evidence allocation;",method,"model-based inference; intervals unadjusted"))
    return(invisible(tab))
  }
  if(display=="difference") {
    if(method!="conditional") stop("ML provides a test, not a conditional difference CI; use display='tests'.")
    selected<-nma_plot_select(object,strata);e<-selected$effects
    nma_plot_level(ci_level)
    z<-stats::qnorm((1+ci_level)/2)
    dat<-data.frame(comparison=paste(e$.comparison,e$.panel,sep=" | "),
      difference=e$incoherence_factor,difference_lower=e$incoherence_factor-z*e$if_se,
      difference_upper=e$incoherence_factor+z*e$if_se,se=e$if_se)
    nma_draw_network_forest(dat,"difference",ci_level,
       if(is.null(main)) "Direct minus indirect effects" else main,"Difference in effect estimates",
       list(difference="#0072B2"),list(difference=19),list(difference=1),
       point_cex=point_cex,label_cex=label_cex,
       note="Conditional GLS; direct-indirect covariance retained; heterogeneity held fixed")
    return(invisible(dat))
  }
  if(!is.null(strata)) stop("Test plots assess the full fitted model; strata selection is not supported.")
  tests<-network_design_incoherence(object,method,adjust=adjust)
  tab<-rbind(data.frame(comparison="Global",tests$global),tests$local[,c("comparison",names(tests$global))])
  tab$p_adjusted <- c(tab$p_value[1],tests$local$p_adjusted)
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  graphics::par(mar=c(6.5,10,4,2))
  y<-rev(seq_len(nrow(tab)))
  graphics::plot(c(0,1),range(c(0,y+1)),type="n",yaxt="n",xlab=paste0("P-value (local adjustment: ",adjust,"; global unadjusted)"),ylab="",
      main=if(is.null(main)) paste(method,"incoherence tests") else main)
  graphics::axis(2,at=y,labels=vapply(tab$comparison,function(s) paste(strwrap(s,26),collapse="\n"),character(1)),las=1,cex.axis=label_cex)
  good<-tab$estimable & is.finite(tab$p_adjusted)
  graphics::points(tab$p_adjusted[good],y[good],pch=19,col="#0072B2",cex=point_cex)
  graphics::text(.5,y[!good],"Not estimable",col="gray40")
  graphics::abline(v=.05,lty=2,col="gray60")
  graphics::mtext(tests$method,side=1,line=4.5,cex=.65)
  invisible(tab)
}

#' Plot direct and indirect node-split effects side by side
#'
#' Display independently allocated direct and indirect evidence estimates with
#' separate pointwise confidence intervals and numerical columns.
#' @inheritParams network_nodesplit
#' @param strata Named list selecting fitted outcome/time strata for display.
#'   Adjustment uses all requested comparisons before this display selection.
#' @param main Plot title.
#' @param estimable_only Logical; omit unavailable splits from the figure
#'   (default `FALSE`). Returned rows and the adjustment family are unchanged.
#' @details
#' Calls [network_nodesplit()] and plots treatment_2 minus treatment_1 for each
#' pair/stratum. The direct and indirect series use separate symbols and vertical
#' offsets on a shared effect axis. Unavailable evidence is labelled not estimable;
#' an available direct estimate is still shown when an indirect route is absent.
#' Intervals are model-based normal intervals, conditional on the fitted covariance
#' or the jointly refitted ML covariance. `adjust` changes the difference-test
#' p-values in the returned table, not these pointwise intervals. Interval overlap
#' is not the direct-minus-indirect Wald test: use the returned difference interval
#' and p-value, which retain direct-indirect covariance.
#'
#' These whole-study node splits differ from the descriptive conditional GLS
#' summaries displayed by [network_forest_overlay_plot()]. For a plot of the
#' direct-minus-indirect difference, use [network_incoherence_plot()] with
#' `display="nodesplit"`.
#' @return Invisibly returns the selected node-split table, including confidence
#'   limits, adjusted p-values, estimability and failure reasons.
#' @seealso [network_nodesplit()], [network_incoherence_plot()]
#' @examples
#' d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),
#'   b=rep(c("B","C","C"),3),g=rep(c(.2,.6,.2),3),v=.04)
#' fit <- network_meta(d,"s","a","b","g","v")
#' network_nodesplit_plot(fit,adjust="holm")
#' @param label_cex Scaling for treatment/axis labels. Font family and style
#'   inherit base graphics settings such as `par(family="sans", font=1)`.
#' @param point_cex Scaling for point markers.
#' @export
network_nodesplit_plot <- function(object,method=c("conditional","ML"),
                                  comparisons=NULL,level=.95,
                                  adjust=c("none","holm","bonferroni"),
                                  strata=NULL,main="Direct and indirect node-split effects",estimable_only=FALSE,
                                  point_cex=1,label_cex=.8) {
  method <- match.arg(method);adjust <- match.arg(adjust)
  estimable_only <- nma_validate_estimable_only(estimable_only)
  # Validate display selection without changing the inferential family.
  nma_plot_select(object,strata)
  tab <- network_nodesplit(object,method,comparisons,level,adjust)
  if(!is.null(strata)) for(nm in names(strata))
    tab <- tab[as.character(tab[[nm]]) %in% as.character(strata[[nm]]),,drop=FALSE]
  if(!nrow(tab)) stop("No node-splitting rows selected.")
  dat <- if(estimable_only) tab[!is.na(tab$estimable) & tab$estimable,,drop=FALSE] else tab
  if(!nrow(dat)) {
    graphics::plot.new();graphics::title(main=main)
    graphics::text(.5,.5,"No estimable direct/indirect comparisons are available.")
    return(invisible(tab))
  }
  dat$comparison <- paste(dat$treatment_2,"-",dat$treatment_1)
  if(length(object$spec$stratum_cols)) dat$comparison <- paste(dat$comparison,
    apply(dat[,object$spec$stratum_cols,drop=FALSE],1,paste,collapse=" / "),sep=" | ")
  nma_draw_network_forest(dat,c("direct","indirect"),level,main,
    "Effect (treatment_2 - treatment_1)",
    list(direct="#0072B2",indirect="#D55E00"),list(direct=19,indirect=17),
    list(direct=1,indirect=1),offsets=list(direct=.18,indirect=-.18),
    point_cex=point_cex,label_cex=label_cex,
    legend=TRUE,legend_position="top",
    note=paste("Whole-study evidence allocation;",method,
      "model-based normal intervals; pointwise confidence intervals"))
  invisible(tab)
}

#' Plot network treatment effects over numeric follow-up times
#' @param object A one-stage coherent fit with time-specific means or a numeric
#'   time moderator.
#' @param time Name of the numeric time column.
#' @param comparator Treatment used as comparator.
#' @param treatments Treatments to display; defaults to all other treatments.
#' @param newdata Optional prediction rows containing time and all other strata
#'   and moderators. Required for fixed time trends and multiple outcomes.
#' @param ci_level Confidence level.
#' @param prediction Include dashed new-study prediction bounds.
#' @param benefit_direction Optional `higher` or `lower` interpretation.
#' @param main Plot title.
#' @return Invisibly returns prediction rows, including interval bounds.
#' @param label_cex Scaling for treatment/axis labels. Font family and style
#'   inherit base graphics settings such as `par(family="sans", font=1)`.
#' @param point_cex Scaling for point markers.
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#'
#' repeated <- rbind(transform(dat, time = 0),
#'                   transform(dat, study = study + 6, time = 6, yi = yi + .1))
#' fit <- network_meta(repeated, "study", "a", "b", "yi", "vi",
#'                     time = "time", treatment_effects = "by_time")
#' network_trajectory_plot(fit, time = "time")
#' @export
network_trajectory_plot <- function(object,time,comparator=object$reference,
                                    treatments=setdiff(object$treatments,comparator),newdata=NULL,
                                    ci_level=.95,prediction=FALSE,benefit_direction=NULL,
                                    main="Treatment effects over time",point_cex=1,label_cex=1) {
  if(!inherits(object,"nma_coherent")) stop("Requires a one-stage coherent fit.")
  if(is.null(newdata)) {
    if(!identical(object$spec$stratum_cols,time) || length(object$spec$moderators))
      stop("Supply newdata with time, other strata and moderators.")
    newdata<-object$spec$keys
  }
  if(!time%in%names(newdata) || !is.numeric(newdata[[time]]) || any(!is.finite(newdata[[time]])))
    stop("Trajectory times must be finite numeric values.")
  other<-setdiff(object$spec$stratum_cols,time)
  if(any(vapply(newdata[,other,drop=FALSE],function(v) length(unique(v))>1,logical(1))))
    stop("Select one outcome/other stratum per trajectory plot.")
  if(!length(treatments) || any(!c(comparator,treatments)%in%object$treatments) || any(treatments==comparator))
    stop("Specify distinct known treatments and comparator.")
  rows<-do.call(rbind,lapply(treatments,function(tr) {
    d<-newdata;d$treatment_1<-comparator;d$treatment_2<-tr
    d<-d[order(d[[time]]),,drop=FALSE]
    if(anyDuplicated(d[[time]])) stop("Provide exactly one prediction row per time.")
    stats::predict(object,d,se.fit=TRUE,interval=if(prediction) "prediction" else "confidence",level=ci_level)
  }))
  # Confidence bounds remain available even when prediction intervals are requested.
  confidence<-stats::predict(object,rows,se.fit=TRUE,interval="confidence",level=ci_level)
  rows$ci_lower<-confidence$lower;rows$ci_upper<-confidence$upper
  palette<-rep(c("#0072B2","#D55E00","#009E73","#CC79A7","#E69F00","#56B4E9"),length.out=length(treatments))
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  graphics::par(mar=c(6.5,5,4,2))
  graphics::plot(range(rows[[time]]),range(c(rows$lower,rows$upper)),type="n",xlab=time,
       ylab=nma_plot_axis_label(object,NULL,benefit_direction),main=main,cex.lab=label_cex,cex.axis=label_cex)
  graphics::abline(h=0,lty=2,col="gray70")
  for(j in seq_along(treatments)) {
    r<-rows[rows$treatment_2==treatments[j],,drop=FALSE];x<-r[[time]]
    graphics::polygon(c(x,rev(x)),c(r$ci_lower,rev(r$ci_upper)),col=grDevices::adjustcolor(palette[j],alpha.f=.15),border=NA)
    graphics::lines(x,r$estimate,col=palette[j],lwd=2);graphics::points(x,r$estimate,col=palette[j],pch=15+j,cex=point_cex)
    if(prediction) { graphics::lines(x,r$lower,col=palette[j],lty=2);graphics::lines(x,r$upper,col=palette[j],lty=2) }
  }
  graphics::legend("topright",legend=paste(treatments,"-",comparator),col=palette,lwd=2,pch=15+seq_along(treatments),bty="n",cex=label_cex,pt.cex=point_cex)
  graphics::mtext(if(prediction) "Shading: confidence intervals; dashed lines: prediction intervals" else "Shading: confidence intervals",side=1,line=4.5,cex=.65)
  invisible(rows)
}

#' Export a network plot at explicit publication dimensions
#' @param plot A zero-argument function that draws the plot.
#' @param file Output filename ending in pdf, png, or svg.
#' @param width,height Device dimensions in inches.
#' @param dpi PNG resolution.
#' @param family Font family, default `sans`, applied consistently across devices.
#' @return Invisibly returns the output filename. The device is closed on errors.
#' @examples
#' dat <- data.frame(study = 1:6, a = rep(c("A", "A", "B"), 2),
#'                   b = rep(c("B", "C", "C"), 2),
#'                   yi = c(.2, .5, .3, .3, .6, .4), vi = .04)
#' fit <- network_meta(dat, "study", "a", "b", "yi", "vi")
#'
#' path <- tempfile(fileext = ".pdf")
#' network_plot_export(function() network_rank_plot(fit, "higher", nsim = 500), path)
#' file.exists(path)
#' unlink(path)
#' @export
network_plot_export <- function(plot,file,width=10,height=7,dpi=300,family="sans") {
  if(!is.function(plot)) stop("plot must be a zero-argument drawing function.")
  if(any(!is.finite(c(width,height,dpi))) || any(c(width,height,dpi)<=0)) stop("Dimensions and dpi must be positive.")
  type<-tolower(tools::file_ext(file))
  switch(type,pdf=grDevices::pdf(file,width=width,height=height,useDingbats=FALSE,family=family),
         png=grDevices::png(file,width=width,height=height,units="in",res=dpi),
         svg=grDevices::svg(file,width=width,height=height),stop("Use a pdf, png, or svg filename."))
  device<-grDevices::dev.cur();on.exit(grDevices::dev.off(device),add=TRUE)
  graphics::par(family=family)
  plot()
  invisible(file)
}
