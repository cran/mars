#' MARS: Meta Analysis and Research Synthesis
#'
#' MARS fits meta-analytic models for independent and dependent effect sizes.
#' It covers the analysis from effect-size construction and covariance
#' specification through estimation, inference, diagnostics, and reporting.
#' It also provides specialized models for treatment networks, repeated effects,
#' diagnostic accuracy, and correlation synthesis.
#'
#' @section Effect sizes and dependence:
#' Start with [compute_es()] to calculate effect sizes and sampling variances
#' from study summaries. Use [es_methods()] to see the supported measures and
#' [transform_es()] to change effect scales where a conversion is available.
#'
#' Distinguish sampling covariance from heterogeneity. Sampling covariance
#' describes how estimation errors are related, for instance when two effects
#' share a control group. Heterogeneity describes how the underlying true
#' effects vary. Use [compute_es_covariance()] to construct sampling covariance
#' blocks for supported designs. In [mars()], `varcov_type` selects the
#' sampling covariance construction and `structure` specifies the
#' heterogeneity model. The model uses both to weight the evidence.
#'
#' @section Core meta-analytic models:
#' \describe{
#'   \item{Univariate synthesis and meta-regression}{Use [mars()] with a
#'     formula for a pooled mean or to relate effects to moderators. Ordinary
#'     fits default to restricted maximum likelihood (REML). Maximum likelihood
#'     is available. In a univariate model, `tau2 = 0` fits a common-effect
#'     model, and other fixed values support sensitivity analysis.}
#'   \item{Multivariate synthesis}{Jointly pool several outcomes or the entries
#'     of study correlation matrices. Choose an unstructured between-study
#'     covariance, outcome-specific variances with zero covariance, or one
#'     common diagonal variance. A diagonal heterogeneity model can still
#'     account for correlated sampling errors within a study.}
#'   \item{Multilevel synthesis}{Use random-effect terms in `formula` to
#'     model variation at different levels, such as effects within studies
#'     and studies within districts.}
#'   \item{Location-scale meta-regression}{Use `scale_formula` to model how
#'     log heterogeneity varies with moderators in supported univariate and
#'     multilevel fits. The mean formula specifies how the expected effect
#'     changes. The scale formula specifies how much true effects vary.}
#' }
#'
#' @section Specialized models:
#' \describe{
#'   \item{Repeated effects}{Use [mars_repeated()] for effects measured
#'     across outcomes, groups, or follow-up times. It constructs study blocks
#'     from explicit working assumptions, such as AR(1) dependence over time
#'     or a correlation for effects sharing a control. The mean can vary by
#'     outcome, group, time, or supported combinations.}
#'   \item{Treatment networks}{Use [network_meta()] to estimate relative
#'     treatment effects jointly from direct and indirect evidence under
#'     coherence. Choose common-effect weighted least squares or a joint model
#'     with a heterogeneity structure suited to the design.
#'     Use [repeated network models][network_meta_repeated] when comparisons
#'     span outcomes or times. Use [node splitting][network_nodesplit] and
#'     [design incoherence tests][network_design_incoherence] to investigate
#'     disagreement across sources of evidence.}
#'   \item{Diagnostic accuracy}{Use [mars_dta()] to pool sensitivity and
#'     specificity jointly. It supports Gaussian models of study logits and
#'     a binomial model for the original counts. Use [mars_dta_paired()] for
#'     two tests applied to the same participants, or [mars_dta_thresholds()]
#'     for one test evaluated at multiple cutoffs. Both support Gaussian and
#'     multinomial models. The threshold multinomial model gives monotone
#'     predictions across cutoffs.}
#'   \item{Correlation, path, and factor models}{After pooling correlations
#'     with [mars()], use [path_model()], [efa_from_synthesis()], or
#'     [cfa_from_synthesis()] for a downstream analysis. These workflows can
#'     propagate uncertainty from the pooled correlations where supported.
#'     Use [mixed correlation analysis][mixed_corr_meta] to estimate
#'     associations among effect sizes and moderators across studies.}
#'   \item{Moderator and bias analyses}{Use [masmr()] to compare methodology-only
#'     and joint meta-regressions, [mars_lasso()] for penalized moderator
#'     selection, or [mars_rf()] to explore nonlinear prediction and variable
#'     importance. LASSO and forests provide their own summaries.
#'     Ordinary coefficient tests do not account for moderator selection.
#'     Use [publication_bias()] to assess sensitivity to a specified
#'     publication-selection model.}
#' }
#'
#' @section Choosing coefficient inference:
#' For supported fits, choose inference in `summary()` after estimation.
#' This changes uncertainty estimates, tests, or intervals for the mean
#' coefficients while leaving the fitted coefficients and heterogeneity
#' estimates in place. Use matching options in `confint()` for ordinary
#' MARS and coherent network fits.
#'
#' \describe{
#'   \item{Model-based Wald tests}{Normal tests use the model covariance and a
#'     standard normal reference distribution. For eligible independent
#'     univariate fits, `test = "t"` uses residual degrees of freedom with the
#'     same covariance.}
#'   \item{Hartung-Knapp-Sidik-Jonkman (HKSJ)}{For independent univariate
#'     models with constant heterogeneity estimated by ML or REML and
#'     inverse-variance GLS weights, HKSJ rescales the coefficient covariance
#'     by residual dispersion and uses residual degrees of freedom. The
#'     modified version floors the covariance multiplier at one.}
#'   \item{Model-based Satterthwaite}{Uses the expected information for the
#'     covariance parameters to approximate how uncertainty in estimated
#'     heterogeneity affects the degrees of freedom of each coefficient or
#'     contrast. It requires an identifiable, interior heterogeneity fit.
#'     Fixed or boundary estimates do not qualify.}
#'   \item{Cluster-robust inference}{Uses a sandwich covariance constructed
#'     from independent clusters. Keep all dependent rows in the same cluster.
#'     Adjustments include CR2 and CR3. Robust Satterthwaite derives degrees of
#'     freedom from cluster contributions, a separate calculation from the
#'     model-based method. Use [robust_wald()] for joint coefficient hypotheses
#'     when the fitted model contains robust inference information.}
#' }
#'
#' See [mars_inference_options] for the model compatibility table, argument
#' combinations, and estimability requirements. Network and repeated-effects
#' models support model normal, model Satterthwaite, and robust inference
#' where eligible. HKSJ and residual-df model t apply to independent
#' univariate fits. In network models, overrides cover basic coefficients and
#' total treatment contrasts. Direct and indirect tests, incoherence diagnostics,
#' rankings, and predictions use their fitted calculations.
#'
#' @section Profiling, resampling, and interpretation:
#' \describe{
#'   \item{Profile likelihood}{Use [profile_likelihood()] or
#'     [profile_random_effects()] to see how the likelihood changes while a
#'     parameter is held fixed and other parameters are reoptimized.
#'     Profiles can reveal asymmetry, weak identification, or a variance
#'     boundary that a Wald interval may obscure.}
#'   \item{Bootstrap and jackknife}{Bootstrap refits quantify sampling
#'     variability under the chosen resampling design. Jackknife refits show
#'     how estimates change when independent units are omitted. The range of
#'     omitted-fit estimates is a sensitivity summary. Use
#'     [mars_alt_estimation()] or [network_alt_estimation()] to run supported refits.}
#'   \item{Permutation tests}{Use [replicate_permutation()] for supported
#'     independent univariate null tests. The intercept-only test uses sign
#'     changes. Moderator permutation tests a global null and requires
#'     exchangeability. Network permutation tests are unsupported.}
#'   \item{Confidence, prediction, and multiplicity}{A confidence interval
#'     for a mean effect quantifies uncertainty in that mean. A prediction
#'     interval addresses an effect in a new study and accounts for
#'     heterogeneity. See [network_prediction_intervals()] for network contrasts.
#'     Holm or Bonferroni adjustment of network contrast p-values leaves
#'     their confidence intervals pointwise.}
#' }
#'
#' Check [residual patterns][residual_diagnostics] and
#' [influential studies][influence_diagnostics]. For dependent effects,
#' consider how results change under plausible sampling covariance assumptions.
#' If you use `missing = "em"` to complete continuous moderators, standard
#' errors condition on that completion and exclude imputation uncertainty.
#'
#' @examples
#' fit <- mars(school, formula = effect ~ 1, studyID = "study",
#'             variance = "var", varcov_type = "univariate",
#'             structure = "univariate")
#' summary(fit, inference = "model", test = "z")
#' summary(fit, inference = "model", test = "hksj",
#'         hksj_adjust = "modified")
#' summary(fit, inference = "robust", cluster = "district",
#'         robust_type = "CR2", test = "Satterthwaite")
#'
#' @seealso Run \code{vignette(package = "mars")} to list installed vignettes.
#' See the [package website](https://mars.brandonlebeau.org/) for worked examples.
"_PACKAGE"
