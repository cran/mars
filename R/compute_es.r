#' Available effect-size computation routes
#'
#' Lists supported measure/design/input combinations for [compute_es()], with
#' formulas, required inputs, defaults, assumptions and source references.
#' @return A data frame with one row per supported route. Columns are:
#' \describe{
#'   \item{route_id, method_version}{Route identifier and computation-specification
#'     version. These identify the calculation, not the installed package version.}
#'   \item{measure, design, input, status}{Target measure, eligible design, selected
#'     input route, and implementation status.}
#'   \item{required, optional}{Inputs the user must supply, and optional route
#'     controls with their defaults. Study/effect IDs are optional for all routes.}
#'   \item{estimate_formula, variance_formula}{Point-estimate and sampling-variance
#'     formulas. Variance formulas are labelled by method; reconstructed SDs and
#'     any explicitly applied pseudo-counts are used where appropriate.}
#'   \item{variance_methods, default_variance_method, default_correction}{Accepted
#'     variance methods and defaults when the corresponding arguments are omitted.
#'     SMD/GLASS default to exact Hedges correction; other measures use none.}
#'   \item{analysis_scale, effect_direction}{Scale of yi/vi and contrast direction.}
#'   \item{assumptions}{Design and distribution requirements; these are declarations
#'     to verify in the source study, not assumptions tested by this function.}
#'   \item{reference, source_url, source_locator}{References and source locations.
#'     A missing URL means the route preserves a study's reported estimate/SE.}
#' }
#' @details
#' This function returns a registry; it does not calculate or synthesize effects.
#' Filter its rows to find the measure, design and input you intend to use, then
#' supply that combination explicitly to compute_es. Matching numerical degrees
#' of freedom alone does not establish design eligibility.
#'
#' In formulas, n1/n2 are arm sizes, d is uncorrected standardization, yi is the
#' analysis-scale estimate, J is the selected bias-correction factor, and R2 is
#' full-model unadjusted R-squared. For binary comparisons a/b are group 1
#' events/non-events and c/d are group 2 events/non-events. Symbols named d thus
#' have a different meaning in binary and standardized-mean formulas. See
#' compute_es for complete definitions, boundary policies and reconstruction rules.
#'
#' Normal Wald intervals and most sampling variances are approximations. Exact
#' Hedges correction does not make the variance or confidence interval exact.
#' Log and Fisher-z measures have analysis-scale variances; back-transformed
#' display estimates must not be paired with those variances. Dependence between
#' effect rows is unspecified until explicitly constructed with
#' [compute_es_covariance()]. [transform_es()] propagates uncertainty through an
#' explicit transformation. The registry covers the supported routes and does
#' not claim complete coverage of Lipsey and Wilson (2001), Appendix B.
#' @seealso [compute_es()], [aggregate_es_subgroups()], [compute_es_covariance()],
#'   [transform_es()]
#' @examples
#' methods <- es_methods()
#' methods[methods$measure == "SMD",
#'   c("input", "required", "default_correction", "default_variance_method")]
#' methods[methods$design == "ordinary_regression",
#'   c("measure", "input", "analysis_scale")]
#' methods[methods$input == "means_ci", c("measure", "required", "optional")]
#' @export
es_methods <- function() {
  base <- data.frame(
    route_id = c("smd.means_sd.v1", "smd.student_t.v1", "smd.anova_f.v1", "smd.p_value.v1"),
    input = c("means_sd", "student_t", "anova_f", "p_value"),
    measure = "SMD", design = "independent_groups", status = "implemented",
    required = c("m1, sd1, n1, m2, sd2, n2", "t, df, n1, n2",
                 "f, df1, df, effect_sign, n1, n2", "p, df, effect_sign, n1, n2"),
    estimate_formula = c("d=(m1-m2)/sqrt(((n1-1)*sd1^2+(n2-1)*sd2^2)/(n1+n2-2))",
      "d=t*sqrt(1/n1+1/n2)", "d=effect_sign*sqrt(f)*sqrt(1/n1+1/n2); df1=1",
      "d=effect_sign*qt(p/2,df,lower.tail=FALSE)*sqrt(1/n1+1/n2)"),
    variance_methods = "LS; J2_LS",
    assumptions = c("Independent groups; common population variance; normally distributed outcomes for correction/variance theory",
      "Unadjusted equal-variance Student t test; df=n1+n2-2; group1 minus group2",
      "Unadjusted two-group one-way ANOVA; numerator df=1; residual df=n1+n2-2; direction supplied",
      "Exact two-sided p from the unadjusted pooled Student t test; df=n1+n2-2; direction supplied"),
    reference = "Hedges (1981); metafor escalc SMD documentation; Lipsey and Wilson (2001), Appendix B (route family)",
    source_url = "https://wviechtb.github.io/metafor/reference/escalc.html",
    source_locator = "Measures for Two-Group Comparisons / SMD",
    method_version = "1.0.0", stringsAsFactors = FALSE
  )
  extra <- base[rep(1,3), , drop=FALSE]
  extra$input <- c("means_se", "means_ci", "means_total_sd")
  extra$route_id <- paste0("smd.",extra$input,".v1")
  extra$required <- c("m1, se1, n1, m2, se2, n2, se_type",
    "m1, lower1, upper1, n1, m2, lower2, upper2, n2, ci_level1, ci_level2, ci_method, ci_tolerance",
    "m1, m2, n1, n2, sd_total, total_sd_scope")
  extra$estimate_formula <- c("sd_i=se_i*sqrt(n_i); then means_sd",
    "se_i=(upper_i-lower_i)/(2*qt((1+level_i)/2,n_i-1)); then means_se",
    "sp^2=((N-1)*sd_total^2-n1*n2/N*(m1-m2)^2)/(N-2); d=(m1-m2)/sp")
  extra$assumptions <- c("SEs of unadjusted arithmetic arm means; independent observations; common population variance",
    "Two-sided Student-t CIs for unadjusted arm means; df_i=n_i-1; reported means agree with CI midpoints; common population variance",
    "Sample SD of exactly the two combined independent groups; common population variance; positive recovered within-group SS")
  extra$source_url <- c("https://www.campbellcollaboration.org/calculator/d-means-ses",
    "https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-06",
    "https://www.campbellcollaboration.org/calculator/d-means-full-sample-sd")
  extra$reference <- c("Wilson (2023), companion calculator", "Cochrane Handbook chapter 6; inversion of declared Student-t mean interval", "Wilson (2023); within/between sums-of-squares identity")
  extra$source_locator <- c("Mean SE reconstruction", "Section 6.5.2.2", "Combined-sample SD reconstruction")
  smd <- rbind(base, extra)
  summaries <- smd[smd$input %in% c("means_sd","means_se","means_ci"),,drop=FALSE]
  md <- glass <- summaries
  md$measure <- "MD"; md$route_id <- paste0("md.",md$input,".v1")
  md$estimate_formula <- "Reconstruct arm SDs if needed; yi=m1-m2; vi=sd1^2/n1+sd2^2/n2"
  md$variance_methods <- "LS"
  md$assumptions <- "Independent unadjusted arm means; unequal population variances allowed; eligible SE/Student-t CI reconstruction when selected"
  glass$measure <- "GLASS"; glass$route_id <- paste0("glass.",glass$input,".v1")
  glass$required <- paste0(glass$required,", reference_group")
  glass$estimate_formula <- "Reconstruct arm SDs if needed; d=(m1-m2)/sd_reference; yi=J(n_reference-1)*d"
  glass$variance_methods <- "HET; LS; J2_LS; JOINT_DELTA"
  smd$variance_methods[smd$input %in% c("means_sd","means_se","means_ci")] <- "LS; J2_LS; JOINT_DELTA"
  glass$assumptions <- "Independent normal outcomes; explicitly selected reference arm; HET allows unequal variances; LS/J2_LS assume equal population variances"
  for(nm in c("md","glass")) {
    obj <- get(nm)
    obj$reference <- "Hedges (1981); metafor escalc MD, SMD1 and SMD1H definitions"
    obj$source_url <- "https://wviechtb.github.io/metafor/reference/escalc.html"
    obj$source_locator <- "MD (LS), SMD1 (LS/LS2), SMD1H"
    obj$method_version <- "1.2.0"
    assign(nm,obj)
  }
  smd$method_version[smd$input %in% c("means_sd","means_se","means_ci")] <- "1.5.0"
  glass$method_version <- "1.5.0"
  es_registry_details(rbind(smd,md,glass,es_family_registry(smd)))
}

#' Compute effect sizes from reported study statistics
#'
#' Computes continuous, correlation, binary, proportion and ratio effect sizes
#' from explicitly selected reported statistics. This release supports only the routes listed
#' by [es_methods()]. No automatic selection among competing statistics occurs.
#'
#' @param data A data frame. Its row order is preserved; the original data are
#'   retained separately in `original_data` without overwriting any columns.
#' @param measure Target measure: `"SMD"` (pooled-SD d/g), `"MD"` (raw mean
#'   difference), or `"GLASS"` (reference-arm SD standardization). May identify
#'   a column for row-specific measures. MD/GLASS support means_sd, means_se
#'   and means_ci; test-statistic and combined-SD routes remain SMD-only.
#'   Other measures: COR/ZCOR (Pearson r/Fisher z), PCOR/ZPCOR (partial),
#'   SPCOR/ZSPCOR (semipartial), OR/RR (log odds/risk ratios), RD (risk
#'   difference), PR/PLO/PLN (raw/logit/log proportion), IRR (log incidence
#'   rate ratio), ROM (log response ratio), HR (reported log hazard ratio).
#' @param design Required design: independent_groups for group contrasts,
#'   independent_observations for COR/ZCOR, ordinary_regression for partial/
#'   semipartial correlations, single_group for proportions, survival for HR.
#'   May identify a data column; unsupported designs receive diagnostics.
#' @param input Required route: `"means_sd"`, `"student_t"`, `"anova_f"`, or
#'   `"p_value"`, `"means_se"`, `"means_ci"`, or `"means_total_sd"`. May identify
#'   a column containing row-specific route names. Other families use correlation,
#'   regression_t, binary_counts, proportion_counts, incidence_counts, or
#'   reported_log_se. ROM supports means_sd/means_se/means_ci. See es_methods().
#' @param m1,sd1,n1,m2,sd2,n2 Group means, SDs and sample sizes, with group 1 minus
#'   group 2 defining the effect direction. Supply unquoted/quoted column names,
#'   numeric vectors of length `nrow(data)`, or scalar constants. Only the selected
#'   route's statistics are used for each row. Sample sizes must be integers > 1;
#'   SDs nonnegative; SMD requires positive pooled SD and GLASS positive reference SD.
#' @param se1,se2 SEs of individual arm means for `means_se`.
#' @param se_type Required for `means_se`: `"unadjusted_mean"`. Contrast SEs,
#'   adjusted means, and cluster-based SEs are not eligible.
#' @param lower1,upper1,lower2,upper2 Confidence limits for the individual arm means.
#' @param ci_level1,ci_level2 Reported arm-mean confidence levels, each strictly
#'   between zero and one. These are distinct from the output `conf_level`.
#' @param ci_method Required for `means_ci`: `"student_t"`, meaning unadjusted,
#'   two-sided arm-mean intervals using \eqn{\mathrm{df}_i=n_i-1}{df_i = n_i - 1}. Other constructions are rejected.
#' @param ci_tolerance Allowed midpoint error as a fraction of the interval's
#'   half-width (default 1e-8), plus machine-roundoff allowance. Set explicitly
#'   for rounded reports; must be in [0,1). The reported mean is never replaced.
#' @param sd_total Sample SD across both groups combined, including between-group
#'   variation. This is not the within-group pooled SD.
#' @param total_sd_scope Required for `means_total_sd`: `"two_groups"`, declaring
#'   that sd_total covers exactly the two groups at the same outcome/time.
#' @param t Signed pooled Student t for input=student_t, or ordinary OLS focal
#'   coefficient t for input=regression_t. Welch, paired, robust and clustered
#'   tests are ineligible; only regression_t allows covariate adjustment.
#' @param f Nonnegative F statistic from a two-group unadjusted one-way ANOVA.
#' @param df Residual degrees of freedom for test-statistic routes. Must equal
#'   \eqn{n_1+n_2-2} for pooled tests or \eqn{n_{\mathrm{total}}-k-1}{n_total - k - 1}
#'   for `regression_t`, where `predictors` gives the number of slopes \eqn{k}.
#'   For continuous summary-statistic routes, df is inferred from sample sizes.
#' @param df1 Numerator degrees of freedom for F, which must equal 1.
#' @param p Exact two-sided p-value from the eligible Student t test, in `(0,1]`.
#'   Rounded zero, inequalities such as `"<.05"`, and one-sided p-values must not
#'   be entered as exact two-sided probabilities.
#' @param effect_sign Direction (`-1` or `1`) required for unsigned F and p routes.
#' @param r Reported Pearson, partial or semipartial correlation, according to
#'   measure. Fisher transformation is selected through the Z-prefixed measure.
#' @param n_total Total observation count for correlations or single proportions.
#' @param predictors Total regression slopes, including the focal predictor and
#'   controls, excluding the intercept. Must be an integer >= 1. Residual df is
#'   \eqn{n_{\mathrm{total}}-k-1}{n_total - k - 1} for \eqn{k} slopes. The
#'   `regression_t` route requires this df explicitly.
#' @param r_digits,r_squared_digits Optional decimal reporting precision (integer
#'   0 through 15) for directly reported semipartial r and R-squared. Nearest-
#'   rounding intervals distinguish contradictory inputs from rounding ambiguity.
#'   Compatible but inconsistent reported points receive rounding_ambiguous:
#'   the point is retained but variance is withheld; no value is clipped or replaced.
#' @param r_squared Full-model, unadjusted R-squared in [0,1), required for
#'   semipartial correlations and their variances. It must be at least \eqn{r^2}.
#' @param events1,non_events1,events2,non_events2 Nonnegative integer binomial
#'   cells. Each arm must have a positive total. Ratios contrast group 1 with
#'   group 2. events1/events2 also supply incidence counts for IRR.
#' @param events Nonnegative integer events for a single proportion.
#' @param person_time1,person_time2 Positive exposures in comparable units for
#'   independent Poisson incidence counts; required for IRR.
#' @param zero_cell Required for count routes: none or add_half. add_half adds
#'   0.5 to all four binomial cells if any is zero, both proportion cells at a
#'   boundary, or both incidence counts if one is zero (exposure unchanged).
#'   RD and PR require none. Both-zero event comparisons remain unavailable for
#'   ratios; OR also excludes both-all-event comparisons. No rows are dropped.
#' @param estimate,estimate_se Reported log hazard ratio and its positive SE on
#'   the log scale. A raw HR must first be logged; its raw-scale SE is ineligible.
#' @param adjustment Required for HR: adjusted or unadjusted. The original data
#'   should retain the adjustment variables and model details for comparability.
#' @param reference_group Required for GLASS: numeric 1 or 2, identifying the arm
#'   whose SD defines the standardizer. May be a column or row-specific vector.
#'   This choice does not change the group1-minus-group2 numerator.
#' @param correction `"hedges_exact"`, `"hedges_approx"`, or `"none"`.
#'   When omitted, SMD/GLASS use hedges_exact and all other measures use none. Explicit Hedges
#'   correction for MD is rejected. GLASS uses reference-arm \eqn{\mathrm{df}=n_r-1}{df = n_r - 1}, where
#'   \eqn{n_r} is the reference-arm sample size.
#' @param variance_method `"JOINT_DELTA"` is available for SMD/GLASS from
#'   separate arm SDs, SEs or CIs. It uses joint normal-summary delta variances
#'   compatible with [compute_es_covariance()]. Existing defaults are unchanged.
#'   For SMD, `"LS"` (default) uses \eqn{1/n_1+1/n_2+y_i^2/[2(n_1+n_2)]}.
#'   `"J2_LS"` uses \eqn{J^2[1/n_1+1/n_2+d^2/[2(n_1+n_2)]]}. Both are approximations;
#'   their names and the correction are retained in the result.
#'   MD uses LS: \eqn{s_1^2/n_1+s_2^2/n_2}, allowing unequal population variances.
#'   GLASS defaults to HET (metafor SMD1H convention); explicit LS/J2_LS assume
#'   equal population variances. All other families currently use LS only.
#'   See Details and the installed family specification for formulas.
#' @param conf_level Confidence level for normal-approximation Wald intervals.
#' @param study_id Optional study identifiers. These do not assert independence
#'   between multiple effects sharing a study.
#' @param effect_id Optional unique, nonmissing effect identifiers. Defaults to
#'   sequential row identifiers.
#' @param errors `"collect"` preserves invalid rows with missing estimates and
#'   explicit status/messages; `"stop"` fails if any row lacks a complete result.
#'   With residual df <= 2, the point estimate is retained but variance and
#'   intervals are unavailable: the normal-theory SMD has no finite variance.
#' @return A `mars_es` list with `data` (one result row per input row),
#'   `original_data`, normalized `inputs`, `provenance`, `assumptions`,
#'   `reconstruction` (recovered SEs/SDs and numerical notes), `diagnostics`, the formula
#'   `display` (back-transformed estimates/limits, scale labels and separate
#'   display diagnostics; no transformed variances), `inference_notes` (cautions
#'   that do not exclude rows or change their analysis status),
#'   `registry`, `settings`, and `sampling_covariance = NULL`. NULL means that
#'   cross-effect covariance was not computed, not that it is zero.
#' @details
#' Provenance includes variance_formula and variance_basis. Small effective
#'   samples (<30) and sparse cells (<5) generate inference notes as screening
#'   heuristics, not validated pass/fail cutoffs. Semipartial results always note
#'   their distinct random-X sampling assumptions. These notes do not improve
#'   interval coverage or justify filtering studies with unavailable variances.
#'
#' [transform_es()] provides explicit first-order delta propagation, including
#' full supplied covariance matrices. The original results are preserved.
#' The exact Hedges correction is
#' \eqn{J=\Gamma(\nu/2)/(\sqrt{\nu/2}\Gamma((\nu-1)/2))},
#' with \eqn{\nu=n_1+n_2-2}. Its approximation is \eqn{1-3/(4\nu-1)}.
#' \eqn{y_i=Jd}, with \eqn{J=1} for Cohen's \eqn{d}. Normality and common population variance
#' underlie this correction's usual unbiasedness interpretation. An exact bias
#' correction does not make the variance or confidence interval exact.
#'
#' For GLASS let \eqn{r} denote the reference arm and \eqn{o} the other arm.
#' Here \eqn{\nu=n_r-1} and \eqn{d=(m_1-m_2)/s_r}. HET uses
#' \eqn{v=(s_o/s_r)^2/(n_o-1)+1/(n_r-1)+y_i^2/[2(n_r-1)]}.
#' LS uses \eqn{1/n_1+1/n_2+y_i^2/(2n_r)}; J2_LS uses
#' \eqn{J^2[1/n_1+1/n_2+d^2/(2n_r)]}. These are named approximations, matching
#' metafor SMD1H and SMD1 LS/LS2 respectively; HET permits unequal variances.
#' At reference df <= 1 corrected GLASS is unavailable (raw d retained);
#' at reference df <= 2 no GLASS variance or interval is returned.
#' All output intervals use normal Wald quantiles, including MD; they are not
#' Welch-t or exact intervals. Zero estimated MD variance is diagnosed rather
#' than supplied as a usable inverse-variance weight. MD's d and df are NA.
#' For JOINT_DELTA, let \eqn{q=\sum_i w_i s_i^2}{q = sum_i(w_i s_i^2)}. SMD uses
#' \eqn{w_i=(n_i-1)/(n_1+n_2-2)}; GLASS puts weight 1 on the reference arm.
#' With \eqn{y_i=J(m_1-m_2)/\sqrt{q}}{y_i = J(m_1 - m_2)/sqrt(q)}, the implemented variance is
#' \deqn{v=J^2(s_1^2/n_1+s_2^2/n_2)/q
#' +y_i^2\sum_h w_h^2 s_h^4/(n_h-1)/(2q^2).}
#' This plug-in first-order approximation treats the sample sizes and correction
#' J as fixed and accounts for uncertainty in the standardizer. It assumes
#' independent normal arms and does not require equal observed SDs. It differs
#' from LS, J2_LS and HET and is never selected automatically. Full formulas
#' are installed in compute-es/COVARIANCE.md.
#' Per-row correction and variance choices are recorded in data and provenance;
#' settings records the call-level choices and whether defaults were used.
#'
#' COR uses \eqn{v=(1-r^2)^2/(n-1)}, and ZCOR uses \eqn{1/(n-3)}.
#' With \eqn{k} total slopes, PCOR uses \eqn{(1-r^2)^2/(n-k)} and ZPCOR uses
#' \eqn{1/(n-k-2)}. SPCOR uses the variance
#' \deqn{v=[(1-R^2)^2+(R^2-r^2)(1-R^2+r^2)]/n.}
#' ZSPCOR divides this variance by \eqn{(1-r^2)^2}.
#' Fisher z is not variance stabilizing for semipartial correlations. Regression
#' t reconstruction requires ordinary OLS with an intercept, not robust,
#' clustered, weighted or generalized-model t statistics.
#'
#' OR, RR, IRR, ROM and HR return log-scale yi/vi. PR, PLO and PLN use raw,
#' logit and log probability scales respectively. See display for transformed
#' interpretation; analyze data$yi with data$vi, never pair display estimates
#' with analysis-scale variances. Wald limits on bounded raw scales are not
#' clipped and can exceed the parameter bounds. Sparse-data approximations can
#' be poor; zero estimated variance is diagnosed, not used as infinite precision.
#' The full formulas, assumptions and boundary policies are installed in
#' compute-es/FAMILIES.md. These routes do not establish complete Appendix B
#' coverage, and do not estimate cross-effect sampling covariance.
#'
#' This interface does not pool estimates or convert paired/adjusted effects to
#' unadjusted SMDs. Inspect diagnostics before selecting rows for analysis. Other
#' supplied statistics are preserved but do not override the explicitly chosen
#' route. No dependency on metafor is required for computation.
#' @references
#' Hedges, L. V. (1981). Distribution theory for Glass's estimator of effect size
#' and related estimators. Journal of Educational Statistics, 6, 107-128.
#' \doi{10.3102/10769986006002107}.
#'
#' Lipsey, M. W. and Wilson, D. B. (2001). Practical Meta-Analysis. Sage.
#' Appendix B. This release implements selected route families, not the complete
#' appendix.
#'
#' Aloe, A. M., and Becker, B. J. (2012). An Effect Size for Regression Predictors in
#' Meta-Analysis. Journal of Educational and Behavioral Statistics, 37(2), 278–297.
#' \doi{10.3102/1076998610396901}.
#'
#' Aloe, A. M., and Thompson, C. G. (2013). The Synthesis of Partial Effect Sizes.
#' Journal of the Society for Social Work and Research, 4(4), 390–405.
#' \doi{10.5243/jsswr.2013.24}.
#'
#' Aloe, A. M. (2014). An Empirical Investigation of Partial Effect Sizes in
#' Meta-Analysis of Correlational Data. The Journal of General Psychology, 141(1),
#' 47–64. \doi{10.1080/00221309.2013.853021}.
#'
#' Hedges, L. V., Gurevitch, J., and Curtis, P. S. (1999). The Meta-Analysis of
#' Response Ratios in Experimental Ecology. Ecology, 80(4), 1150–1156.
#' \doi{10.1890/0012-9658(1999)080[1150:TMAORR]2.0.CO;2}.
#'
#' Lajeunesse, M. J. (2011). On the Meta-Analysis of Response Ratios for Studies with
#' Correlated and Multi-Group Designs. Ecology, 92(11), 2049–2055.
#' \doi{10.1890/11-0423.1}.
#' @examples
#' dat <- data.frame(mt=12, st=3, nt=30, mc=10, sc=3, nc=30)
#' es <- compute_es(dat, design="independent_groups", input="means_sd",
#'                  m1=mt, sd1=st, n1=nt, m2=mc, sd2=sc, n2=nc)
#' es$data
#' es_methods()
#' @export
compute_es <- function(data, measure = "SMD", design, input,
                       m1 = NULL, sd1 = NULL, n1 = NULL, m2 = NULL, sd2 = NULL, n2 = NULL,
                       t = NULL, f = NULL, df = NULL, df1 = NULL, p = NULL, effect_sign = NULL,
                       correction = c("hedges_exact", "hedges_approx", "none"),
                       variance_method = c("LS", "J2_LS"), conf_level = .95,
                       study_id = NULL, effect_id = NULL, errors = c("collect", "stop"),
                       se1 = NULL, se2 = NULL, se_type = NULL,
                       lower1 = NULL, upper1 = NULL, lower2 = NULL, upper2 = NULL,
                       ci_level1 = NULL, ci_level2 = NULL, ci_method = NULL, ci_tolerance = 1e-8,
                       sd_total = NULL, total_sd_scope = NULL, reference_group = NULL,
                       r = NULL, n_total = NULL, predictors = NULL, r_squared = NULL, events1 = NULL, non_events1 = NULL, events2 = NULL, non_events2 = NULL, events = NULL, person_time1 = NULL, person_time2 = NULL, zero_cell = NULL, estimate = NULL, estimate_se = NULL, adjustment = NULL,
                       r_digits = NULL, r_squared_digits = NULL) {
  if(!is.data.frame(data) || anyDuplicated(names(data))) stop("data must be a data frame with unique column names.")
  if(missing(design) || missing(input)) stop("Specify design and input explicitly; see es_methods().")
  correction_default <- missing(correction); variance_default <- missing(variance_method)
  correction <- match.arg(correction); variance_method <- if(variance_default) "LS" else match.arg(variance_method, c("LS","J2_LS","HET","JOINT_DELTA"))
  errors <- match.arg(errors)
  if(!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("conf_level must be strictly between 0 and 1.")
  n <- nrow(data); caller <- parent.frame(); call_env <- environment()
  expressions <- as.list(substitute(list(measure, design, input, m1, sd1, n1, m2, sd2, n2,
                                        t, f, df, df1, p, effect_sign, study_id, effect_id,
                                        se1,se2,se_type,lower1,upper1,lower2,upper2,ci_level1,ci_level2,ci_method,ci_tolerance,sd_total,total_sd_scope,reference_group,r,n_total,predictors,r_squared,events1,non_events1,events2,non_events2,events,person_time1,person_time2,zero_cell,estimate,estimate_se,adjustment,r_digits,r_squared_digits)))[-1]
  names(expressions) <- c("measure", "design", "input", "m1", "sd1", "n1", "m2", "sd2", "n2",
                          "t", "f", "df", "df1", "p", "effect_sign", "study_id", "effect_id",
                          "se1","se2","se_type","lower1","upper1","lower2","upper2","ci_level1","ci_level2","ci_method","ci_tolerance","sd_total","total_sd_scope","reference_group","r","n_total","predictors","r_squared","events1","non_events1","events2","non_events2","events","person_time1","person_time2","zero_cell","estimate","estimate_se","adjustment","r_digits","r_squared_digits")
  # Resolve promises in this call for defaults, and in the caller/data for supplied expressions.
  supplied <- names(match.call(expand.dots = FALSE))[-1]
  default_values <- list(measure="SMD",ci_tolerance=1e-8)
  mapped <- lapply(names(expressions), function(nm) {
    if(!nm %in% supplied) return(rep(if(nm %in% names(default_values)) default_values[[nm]] else NA, n))
    expr <- expressions[[nm]]
    value <- tryCatch(eval(expr, data, caller), error=function(e) {
      # Forwarded ... promises retain their original evaluation environment.
      tryCatch(eval(as.name(nm),call_env), error=function(e2)
        stop("Cannot resolve ", nm, ": ", conditionMessage(e2)))
    })
    if(is.character(value) && length(value) == 1L && value %in% names(data)) value <- data[[value]]
    if(is.null(value)) value <- NA
    if(!is.atomic(value) || is.matrix(value) || (length(value) == 0L && n > 0L) || !length(value) %in% c(1L,n))
      stop(nm, " must be a scalar or an atomic vector of length nrow(data).")
    if(length(value) == 1L) rep(value,n) else value
  })
  names(mapped) <- names(expressions)
  ids <- if("effect_id" %in% supplied && !identical(expressions$effect_id, quote(NULL))) mapped$effect_id else as.character(seq_len(n))
  if(anyNA(ids) || anyDuplicated(ids) || any(!nzchar(as.character(ids)))) stop("effect_id must be unique and nonmissing.")
  registry <- es_methods()
  corrections <- if(correction_default) ifelse(mapped$measure %in% c("SMD","GLASS"), correction, "none") else rep(correction,n)
  variances <- if(variance_default) ifelse(mapped$measure == "GLASS", "HET", variance_method) else rep(variance_method,n)
  corrections[is.na(corrections)] <- correction
  variances[is.na(variances)] <- variance_method
  results <- lapply(seq_len(n), function(i) {
    row <- lapply(mapped, `[`, i)
    es_compute_row(row, corrections[i], variances[i], conf_level, registry)
  })
  empty <- es_empty_row()
  values <- if(n) do.call(rbind, lapply(results, as.data.frame, stringsAsFactors=FALSE)) else as.data.frame(empty, stringsAsFactors=FALSE)[FALSE,]
  rownames(values) <- NULL
  audit_columns <- c("se1_used","se2_used","sd1_used","sd2_used","sd_pooled","ci_error1","ci_error2","note")
  reconstruction <- data.frame(effect_id=as.character(ids),values[,audit_columns,drop=FALSE],row.names=NULL)
  values <- values[,setdiff(names(values),audit_columns),drop=FALSE]
  out <- data.frame(effect_id=as.character(ids), study_id=as.character(mapped$study_id), values,
                    stringsAsFactors=FALSE, row.names=NULL)
  out$measure <- as.character(mapped$measure); out$design <- as.character(mapped$design)
  out$input <- as.character(mapped$input)
  out$correction <- corrections; out$variance_method <- variances
  out$metric <- ifelse(out$measure == "MD", "mean_difference",
    ifelse(out$measure == "GLASS", ifelse(corrections == "none","glass_delta","glass_delta_corrected"),
      ifelse(corrections == "none","cohen_d","hedges_g")))
  out$scale <- ifelse(out$measure == "MD","raw_mean_difference","standardized_mean_difference")
  family <- !is.na(es_family_scale(out$measure))
  out$scale[family] <- es_family_scale(out$measure[family])
  out$metric[family] <- out$scale[family]
  diagnostics <- out[out$status != "ok",c("effect_id","status","message"),drop=FALSE]
  if(errors == "stop" && nrow(diagnostics)) stop(paste(paste0(diagnostics$effect_id, ": ", diagnostics$message), collapse="; "))
  idx <- match(paste(out$measure,out$input), paste(registry$measure,registry$input))
  provenance <- data.frame(effect_id=out$effect_id, route_id=registry$route_id[idx],
    applied=is.finite(out$yi), status=out$status,
    source_url=registry$source_url[idx], reference=registry$reference[idx],
    source_locator=registry$source_locator[idx],
    method_version=registry$method_version[idx], correction=out$correction,
    variance_method=out$variance_method, stringsAsFactors=FALSE)
  provenance <- cbind(provenance,es_variance_provenance(out))
  assumptions <- data.frame(effect_id=out$effect_id, route_assumptions=registry$assumptions[idx],
    cross_effect_dependence=rep("unspecified; sampling covariance not computed",n),
    inference=rep("Approximate sampling variance and normal Wald interval",n),stringsAsFactors=FALSE)
  structure(list(data=out, original_data=data, inputs=as.data.frame(mapped, stringsAsFactors=FALSE),
    provenance=provenance, assumptions=assumptions, inference_notes=es_inference_notes(out,mapped),
    display=es_display(out), reconstruction=reconstruction, diagnostics=diagnostics, registry=registry, sampling_covariance=NULL,
    settings=list(correction=correction, variance_method=variance_method, conf_level=conf_level,
                  method_version="1.6.0", defaults=list(correction=correction_default, variance_method=variance_default))), class="mars_es")
}

es_empty_row <- function() list(yi=NA_real_, vi=NA_real_, sei=NA_real_, ci_lb=NA_real_, ci_ub=NA_real_,
  d=NA_real_, J=NA_real_, df=NA_real_, status="ok", message="",
  se1_used=NA_real_,se2_used=NA_real_,sd1_used=NA_real_,sd2_used=NA_real_,sd_pooled=NA_real_,
  ci_error1=NA_real_,ci_error2=NA_real_,note="")

es_compute_row <- function(row, correction, variance_method, conf_level, registry) {
  out <- es_empty_row()
  fail <- function(status, message) { out$status <- status; out$message <- message; out }
  if(!is.na(row$measure) && !row$measure %in% c("SMD","MD","GLASS"))
    return(es_compute_family(row,correction,variance_method,conf_level,registry))
  if(is.na(row$measure)) return(fail("unsupported","Specify a supported measure; see es_methods()."))
  if(is.na(row$design) || row$design != "independent_groups") return(fail("unsupported", "Only independent_groups is implemented; paired, Welch, clustered and adjusted tests are not eligible."))
  if(is.na(row$input) || !row$input %in% registry$input) return(fail("unsupported", "Unknown input route; see es_methods()."))
  route <- match(paste(row$measure,row$input),paste(registry$measure,registry$input))
  if(is.na(route)) return(fail("unsupported", "This input route is unavailable for the selected measure."))
  if(row$measure == "MD" && (correction != "none" || variance_method != "LS"))
    return(fail("incompatible_design", "MD requires correction='none' and variance_method='LS'."))
  if(row$measure == "SMD" && variance_method == "HET")
    return(fail("incompatible_design", "HET is available only for GLASS."))
  if(variance_method == "JOINT_DELTA" && !row$input %in% c("means_sd","means_se","means_ci"))
    return(fail("incompatible_design", "JOINT_DELTA requires separate arm SDs (means_sd, means_se or means_ci)."))
  required <- strsplit(registry$required[route], ", ", fixed=TRUE)[[1]]
  if(row$input == "means_ci") required <- c(required,"ci_tolerance")
  absent <- required[vapply(row[required], function(x) is.na(x), logical(1))]
  if(length(absent)) return(fail("missing_input", paste("Required:",paste(absent,collapse=", "))))
  numeric_required <- setdiff(required,c("se_type","ci_method","total_sd_scope"))
  invalid <- numeric_required[!vapply(row[numeric_required], function(x) is.numeric(x) && !is.factor(x) && is.finite(x), logical(1))]
  if(length(invalid)) return(fail("invalid_input", paste("Finite numeric values required:",paste(invalid,collapse=", "))))
  n1 <- row$n1; n2 <- row$n2
  if(n1 <= 1 || n2 <= 1 || n1 != floor(n1) || n2 != floor(n2)) return(fail("invalid_input", "Sample sizes must be integers greater than 1."))
  nu <- n1+n2-2
  if(!is.finite(nu)) return(fail("invalid_input", "Sample-size sum overflowed."))
  if(row$input %in% c("student_t","anova_f","p_value") && row$df != nu)
    return(fail("incompatible_design", "Residual df must equal n1+n2-2 for the pooled unadjusted test."))
  if(row$input %in% c("anova_f","p_value") && !row$effect_sign %in% c(-1,1))
    return(fail("invalid_input", "effect_sign must be -1 or 1 for unsigned statistics."))
  summary_routes <- c("means_sd","means_se","means_ci","means_total_sd")
  if(row$input %in% summary_routes) {
    rec <- es_reconstruct_summary(row)
    if(rec$status != "ok") return(fail(rec$status,rec$message))
    for(nm in intersect(names(out),names(rec))) out[[nm]] <- rec[[nm]]
    if(row$measure != "SMD") return(es_compute_continuous(row,out,correction,variance_method,conf_level))
    if(row$input == "means_total_sd") {
      d <- rec$d
    } else {
      scale <- max(rec$sd1_used,rec$sd2_used)
      if(!is.finite(scale) || scale == 0) return(fail("invalid_input", "Pooled SD must be finite and strictly positive."))
      sp <- sqrt((n1-1)/nu*(rec$sd1_used/scale)^2+(n2-1)/nu*(rec$sd2_used/scale)^2)
      out$sd_pooled <- scale*sp
      d <- ((row$m1-row$m2)/scale)/sp
    }
  } else if(row$input == "student_t") {
    d <- row$t*sqrt(1/n1+1/n2)
  } else if(row$input == "anova_f") {
    if(row$df1 != 1 || row$f < 0) return(fail("incompatible_design", "F requires numerator df=1 and a nonnegative statistic."))
    d <- row$effect_sign*sqrt(row$f)*sqrt(1/n1+1/n2)
  } else {
    if(row$p <= 0 || row$p > 1) return(fail("invalid_input", "p must be an exact two-sided probability in (0,1], not rounded zero or a threshold."))
    # Log probabilities avoid underflow when dividing a very small p by two.
    t_abs <- stats::qt(log(row$p)-log(2),df=nu,lower.tail=FALSE,log.p=TRUE)
    d <- row$effect_sign*t_abs*sqrt(1/n1+1/n2)
  }
  J <- switch(correction, none=1, hedges_approx=1-3/(4*nu-1),
    hedges_exact=es_hedges_J(nu))
  yi <- J*d
  if(nu <= 2 && all(is.finite(c(d,J,yi)))) {
    out$yi <- yi; out$d <- d; out$J <- J; out$df <- nu
    return(fail("variance_unavailable", "Residual df <= 2: normal-theory SMD variance is not finite; point estimate only."))
  }
  vi <- if(variance_method == "LS") 1/n1+1/n2+yi^2/(2*(n1+n2)) else
    J^2*(1/n1+1/n2+d^2/(2*(n1+n2)))
  if(variance_method == "JOINT_DELTA") {
    w <- c(n1-1,n2-1)/nu
    # Standardized variances are invariant to a common change of units.
    s2 <- (c(out$sd1_used,out$sd2_used)/max(out$sd1_used,out$sd2_used))^2
    q <- sum(w*s2)
    vi <- J^2*sum(s2/c(n1,n2))/q + yi^2*sum(w^2*s2^2/c(n1-1,n2-1))/(2*q^2)
  }
  if(any(!is.finite(c(d,J,yi,vi))) || vi <= 0 || J <= 0) return(fail("numerical_failure", "Calculation did not produce a finite effect and positive variance."))
  se <- sqrt(vi); z <- stats::qnorm((1+conf_level)/2)
  ci <- yi+c(-1,1)*z*se
  if(any(!is.finite(ci))) return(fail("numerical_failure", "Confidence interval overflowed."))
  out[c("yi","vi","sei","ci_lb","ci_ub","d","J","df")] <- list(yi,vi,se,ci[1],ci[2],d,J,nu)
  out
}

es_hedges_J <- function(df) {
  # The equivalent beta identity avoids subtracting two large log-gamma values.
  exp(.5*log(2/df) + lgamma(.5) - lbeta((df-1)/2,.5))
}

#' @rdname compute_es
#' @param x A `mars_es` result.
#' @param ... Additional arguments passed to the data-frame print method.
#' @export
print.mars_es <- function(x, ...) {
  cat("Effect-size calculations:", sum(x$data$status == "ok"), "of", nrow(x$data), "rows available\n")
  print(x$data[,c("effect_id","yi","vi","input","status","message"),drop=FALSE],row.names=FALSE,...)
  invisible(x)
}

#' @rdname compute_es
#' @param row.names,optional Passed to the data-frame conversion method.
#' @export
as.data.frame.mars_es <- function(x, row.names=NULL, optional=FALSE, ...) {
  as.data.frame(x$data, row.names=row.names, optional=optional, ...)
}
