#' Publication-Bias Selection Models and Small-Study Diagnostics
#'
#' Fits a normal selection likelihood to an ordinary fitted [mars()] model.
#' Estimates describe sensitivity to a specified selection mechanism. A changed
#' estimate or significant asymmetry test does not establish publication bias.
#'
#' @param mars_object Ordinary fitted mars object. Penalized fits are unsupported.
#' @param method beta_selection, beta_binomial or logistic_selection; see Details
#'   for their exact weight functions. The names do not imply equivalence to
#'   similarly named models in other software.
#' @param p_value_tail With \eqn{z=y/\mathrm{SE}}{z = y/SE} and standard normal
#'   CDF \eqn{\Phi}{Phi}, `two.sided` uses \eqn{2\Phi(-|z|)}{2*pnorm(-abs(z))}.
#'   When weights decrease with \eqn{p}, `right` favors significant positive
#'   effects using \eqn{1-\Phi(z)}{pnorm(z, lower.tail = FALSE)}, and `left`
#'   favors negative effects using \eqn{\Phi(z)}{pnorm(z)}. Prespecify direction.
#' @param n_bins Integer at least three. Beta-binomial bins are \eqn{[j/m,(j+1)/m)},
#'   where \eqn{j=0,\ldots,m-1}{j = 0, ..., m-1} and \eqn{m} is `n_bins`.
#'   The last bin includes \eqn{p=1}. This controls
#'   selection-shape discretization, not the number of free bin parameters.
#'   Ignored by the continuous weight functions.
#' @param p_value_min P-value censoring threshold: \eqn{p} is replaced by
#'   \eqn{\min(\max(p,p_{\min}),1-p_{\min})}{min(max(p, p_value_min), 1 - p_value_min)} in both observed weights and normalizers.
#'   NULL uses 1e-5 for beta_selection and 1e-12 otherwise. Beta selection requires
#'   a positive value with numerically distinct bounds; other models permit zero.
#'   Treat censoring as a sensitivity assumption, not only a numerical setting.
#' @param maxit Positive integer iteration limit for each optimization start.
#'   control$maxit overrides this value.
#' @param integration_control Named list: rel_tol (default 1e-10) and subdivisions
#'   (1000) control scalar adaptive integration; bivariate_rel_tol (1e-9) and
#'   bivariate_subdivisions (500) control outer conditional-normal integration.
#'   Inner integrals use scalar settings. Tolerances are in (0,1); subdivision
#'   limits are positive integers. Beta-binomial scalar integrals use exact normal
#'   interval probabilities and do not depend on quadrature controls. Full infinite
#'   normal tails are retained. These settings are saved and reused by profiling.
#' @param starts Integer from one to three. The default tries three deterministic
#'   initial selection shapes and heterogeneity values. One uses the parent means,
#'   parent positive tau2 (or 0.01 when zero), and shapes (1,1) for beta methods or
#'   (0,1) for logistic. Additional beta shapes are (0.5,2) and (2,0.5); logistic
#'   starts are (-2,0.5) and (2,2). Estimated initial tau2 is multiplied by 0.5 and
#'   2 in those starts. Valid converged candidates take precedence; the smallest
#'   negative log likelihood among them is selected. If none converges, the best
#'   finite candidate is returned with unavailable Wald inference.
#' @param gradient_tol Positive stationarity threshold, default 1e-4. The diagnostic
#'   is max(abs(gradient))/(1+abs(negative_log_likelihood)), where numerical study
#'   scores give the gradient on the optimizer scale. Failing it suppresses Wald
#'   inference even when optim reports convergence. It is sensitive to units and
#'   parameterization and does not prove a global optimum.
#' @param level Confidence level in (0,1), default 0.95, for adjusted and unadjusted
#'   coefficient intervals in the comparison. Robust unadjusted intervals retain
#'   the parent's normal/t reference and coefficient-specific degrees of freedom.
#' @param funnel_plot Logical; draw a funnel plot after fitting.
#' @param funnel_args Uniquely named list of arguments passed to [funnel_plot()].
#' @param control Uniquely named BFGS controls: trace, REPORT, fnscale, parscale,
#'   ndeps, maxit, abstol and reltol. Positive fnscale retains minimization;
#'   parscale and ndeps must be positive vectors matching optimizer parameters.
#'   These control optimization, not quadrature.
#' @param comparison_vcov model uses the parent model covariance and normal
#'   intervals; robust uses its stored cluster-robust covariance and reference
#'   distribution, requiring a parent fit with robustID. This does not change
#'   the selection-model fit or its inference setting.
#' @param inference model uses the inverse observed Hessian; sandwich uses
#'   independent study score contributions. Nonconvergence, failed stationarity
#'   or invalid curvature produces unavailable SEs and Wald tests.
#' @param egger_robust_args Named robust covariance controls for the separate
#'   Egger-type test. Defaults to CR1S with a G-1 t reference. Other controls follow
#'   [mars()] robust_args. This does not choose selection-model inference.
#' @param ... Unsupported arguments are rejected.
#'
#' @returns A pub_bias object. coefficients contains adjusted estimates, SEs,
#'   normal-reference z tests and p-values; adjusted_vs_unadjusted contains
#'   intervals, signed differences, percent change relative to abs(unadjusted),
#'   direction changes and interval overlap. Overlap is descriptive, not a test
#'   of the difference. selection contains shape parameters and estimated tau2
#'   only when re-estimated. covariance_mode records covariance treatment;
#'   integration_control records quadrature settings. optimization_diagnostics
#'   stores each start's objective, convergence and selection, numerical gradient,
#'   stationarity, extreme nuisance parameters and near-zero estimated tau2.
#'   model_data stores aligned effects, sampling SEs, censored p-values, relative
#'   observed weights and mean predictions. egger_test is a separate diagnostic.
#'   summary() reports estimates, comparison, optimization and inference status.
#'
#' @details For study g, the selected density is
#'   \deqn{f_{sel}(y_g)=\phi(y_g;X_g\beta,V_g)
#'       \prod_j w(p_{gj}) / E_{\phi}\{\prod_j w(p_{gj})\}.}
#'   Studies are independent. Within a study the product of outcome-specific
#'   weights defines the joint selection mechanism, while V_g retains dependence.
#'   This is not a general model of publication based on any one significant
#'   outcome, selective outcome omission or an unknown decision rule. Missing
#'   outcomes handled by the parent are not modeled as selective missingness.
#'   P-values test a zero effect using sampling SEs, without subtracting the fitted
#'   mean or including heterogeneity in the SE. Every reported and fitted p-value
#'   uses the same positive sampling variance, without a variance floor.
#'
#'   beta_selection uses \eqn{w(p)=p^{\alpha-1}(1-p)^{\beta-1}}{w(p) = p^(alpha-1) * (1-p)^(beta-1)},
#'   with \eqn{\alpha,\beta>0}{alpha, beta > 0}.
#'   Setting \eqn{\alpha=\beta=1}{alpha = beta = 1} gives constant selection. The shape may be nonmonotone.
#'   beta_binomial uses the bin weights
#'   \deqn{w_j=\binom{m}{j}\frac{B(j+\alpha,m-j+\beta)}{B(\alpha,\beta)},}{
#'   w_j = choose(m,j) * B(j+alpha,m-j+beta)/B(alpha,beta),}
#'   where \eqn{m=n_{\mathrm{bins}}-1}{m = n_bins - 1}.
#'   Setting \eqn{\alpha=\beta=1}{alpha = beta = 1} yields constant bin weights. These are relative
#'   weights with a beta-binomial shape; their sum-one normalization does not make
#'   them publication probabilities or observed p-value-bin probabilities.
#'   logistic_selection uses \eqn{w(p)=\operatorname{plogis}(a-b\log p)}{w(p) = plogis(a - b*log(p))},
#'   with \eqn{b>0}. It is decreasing
#'   in p; b approaching zero gives constant weights and can weaken identification
#'   of a. This two-parameter function differs from metafor's model named logistic.
#'   The beta kernel agrees with the Citkowicz--Vevea formulation when censoring,
#'   tails, data and covariance assumptions match. Beta-binomial and logistic
#'   functions here are specified sensitivity models, not interchangeable defaults.
#'
#'   Absolute weight scale cancels from the density. Relative displayed weights
#'   cannot identify the fraction of unpublished studies. Fitting uses log weights
#'   and normalizers. Independent covariance components factor exactly. Connected
#'   components of size two use deterministic conditional-normal integration;
#'   larger components are unsupported. Do not discard correlations to bypass
#'   this limit. Bivariate fitting can be expensive, particularly with three starts.
#'
#'   Univariate constant heterogeneity is re-estimated jointly by ML unless the
#'   parent fixed tau2. Fixed tau2, including zero, is preserved. Multivariate,
#'   multilevel and scale-location models condition on fitted parent covariance;
#'   scale coefficients and covariance parameters are not re-estimated. Their
#'   estimation uncertainty is omitted. Observation-local sampling matrices retain
#'   observation order; outcome-category indices select heterogeneity separately.
#'   Inconsistent covariance metadata are rejected. Inputs and numerical predictors
#'   should be expressed on a well-conditioned scale.
#'
#'   Means are unrestricted. Positive nuisance parameters are optimized on log
#'   scales. Estimated tau2 approaches zero but is not represented as an exact
#'   zero boundary. Multiple starts and a zero optim code do not guarantee a global
#'   maximum. Absolute log nuisance values exceeding 20 and estimated tau2 below
#'   1e-8 are descriptive flags, not formal identifiability tests. Inspect curvature,
#'   start agreement, gradient, profiles and changes under tighter quadrature and
#'   alternative censoring thresholds; changed censoring fits are distinct models.
#'
#'   Model covariance is \eqn{H^{-1}} for the negative log likelihood. Sandwich covariance
#'   is \eqn{H^{-1}(\sum_g s_g s_g')H^{-1}}{H^(-1) (sum_g(s_g s_g')) H^(-1)}, with no small-sample correction and more studies
#'   than parameters required. Both require identifiable positive curvature and
#'   use asymptotic normal Wald inference. Failure is reported as unavailable
#'   inference, not a zero SE. No general finite-sample coverage is guaranteed.
#'
#'   Egger fits y/SE on an asymmetry intercept and the parent mean design divided
#'   by SE, without extra inverse-variance weighting. With a mean intercept only,
#'   this equals raw-effect regression on sampling SE with inverse-variance weights.
#'   Moderators are retained and inference uses the parent's stored robustID
#'   cluster when available, otherwise studyID.
#'   A rank-deficient design or invalid inference makes the check unavailable.
#'   Diagnostics flag fewer than ten studies and little SE variation. Ten studies
#'   is a rule of thumb, not a guarantee. Effect-SE coupling can create artefactual
#'   asymmetry, particularly for SMDs and odds ratios; assess suitability rather
#'   than automatically treating Egger as a bias test. Nonsignificance does not
#'   exclude missing evidence. See the Cochrane Handbook, Chapter 13.
#'
#' @references
#' Citkowicz, M., & Vevea, J. L. (2017). A parsimonious weight function for
#' modeling publication bias. \emph{Psychological Methods}, 22(1), 28-41.
#' \doi{10.1037/met0000119}.
#'
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' bias_fit <- publication_bias(fit, method = "beta_selection")
#' summary(bias_fit)
#' }
#'
#' @export
publication_bias <- function(mars_object,
                             method = c("beta_selection", "beta_binomial", "logistic_selection"),
                             p_value_tail = c("two.sided", "right", "left"),
                             n_bins = 10,
                             p_value_min = NULL,
                             maxit = 2000,
                             integration_control = list(),
                             starts = 3L,
                             gradient_tol = 1e-4,
                             level = 0.95,
                             funnel_plot = FALSE,
                             funnel_args = list(),
                             control = list(),
                             comparison_vcov = c("model", "robust"),
                             inference = c("model", "sandwich"),
                             egger_robust_args = list(type = "CR1S", inference = "naive-t"),
                             ...) {
  method <- match.arg(method)
  p_value_tail <- match.arg(p_value_tail)
  comparison_vcov <- match.arg(comparison_vcov)
  inference <- match.arg(inference)
  dots <- list(...)

  if(!inherits(mars_object, "mars")) {
    stop("mars_object must inherit from class 'mars'")
  }
  pb_scalar(n_bins,"n_bins",lower=3,integer=TRUE)
  pb_scalar(maxit,"maxit",lower=1,integer=TRUE)
  pb_scalar(starts,"starts",lower=1,upper=3,integer=TRUE)
  pb_scalar(gradient_tol,"gradient_tol",lower=0,strict=TRUE)
  pb_scalar(level,"level",lower=0,upper=1,strict=TRUE)
  pb_flag(funnel_plot,"funnel_plot")
  pb_named_list(funnel_args,"funnel_args")
  pb_named_list(control,"control")
  allowed_control <- c("trace","REPORT","fnscale","parscale","ndeps","maxit","abstol","reltol")
  if(length(setdiff(names(control),allowed_control))) stop("Unsupported optim control: ",paste(setdiff(names(control),allowed_control),collapse=", "))
  for(nm in names(control)) {
    value <- control[[nm]]
    if(!is.numeric(value) || !length(value) || any(!is.finite(value))) stop("control$",nm," must be finite numeric")
    if(nm %in% c("parscale","ndeps")) {
      if(any(value<=0)) stop("control$",nm," must be positive")
    } else {
      if(length(value)!=1L) stop("control$",nm," must be scalar")
      if(nm %in% c("fnscale","reltol","REPORT") && value<=0) stop("control$",nm," must be positive")
      if(nm=="maxit" && value<1) stop("control$maxit must be positive")
      if(nm %in% c("maxit","trace","REPORT") && (value<0 || value!=floor(value))) stop("control$",nm," must be a nonnegative integer")
    }
  }
  integration_control <- pb_integration_control(integration_control)
  pb_named_list(egger_robust_args,"egger_robust_args")
  resolve_robust_args(egger_robust_args)
  integration_points <- 121; integration_limit <- 8
  if(is.null(p_value_min)) {
    p_value_min <- if(method == "beta_selection") 1e-5 else 1e-12
  }
  if(!is.numeric(p_value_min) || length(p_value_min) != 1L ||
     !is.finite(p_value_min) || p_value_min < 0 || p_value_min >= 0.5) {
    stop("p_value_min must be a single numeric value in [0, 0.5).")
  }
  if(method == "beta_selection" && (p_value_min == 0 || 1 - p_value_min == 1)) {
    stop("beta_selection requires p_value_min > 0 with numerically distinct censoring bounds.")
  }
  if(length(dots) > 0L) {
    stop("Additional ... arguments are not supported; use control for optim controls.")
  }
  extracted <- pb_extract_model_inputs(mars_object)
  yi <- extracted$yi
  vi <- extracted$vi
  X <- extracted$X
  if(qr(X)$rank<ncol(X)) stop("Mean design must have full column rank for selection fitting")
  cluster <- extracted$cluster
  blocks <- extracted$blocks
  estimate_tau <- isTRUE(extracted$estimate_tau)

  # Reject unsupported integration before optim can mistake a penalty or a
  # constant-weight starting value for a valid fitted selection likelihood.
  for(block in blocks) {
    pb_assert_independent_covariance(pb_block_covariance(block, tau = 0,
                                                         estimate_tau = estimate_tau))
  }

  n <- length(yi)
  p <- ncol(X)

  beta_start <- pb_initial_beta(mars_object, X, yi, vi)
  alpha_start <- if(method == "logistic_selection") 0 else 1
  beta_shape_start <- 1

  par_start <- pb_pack_parameters(
    beta = beta_start,
    tau = if(estimate_tau) pb_initial_tau(mars_object) else NULL,
    alpha = alpha_start,
    beta_shape = beta_shape_start,
    method = method,
    estimate_tau = estimate_tau
  )

  opt_control <- utils::modifyList(list(maxit = maxit), control)

  objective <- function(par) {
    ll_i <- pb_loglik_components(
      par = par,
      blocks = blocks,
      p = p,
      p_value_tail = p_value_tail,
      p_value_min = p_value_min,
      method = method,
      n_bins = n_bins,
      integration_points = integration_points,
      integration_limit = integration_limit,
      estimate_tau = estimate_tau, integration_control = integration_control
    )
    if(any(!is.finite(ll_i))) {
      return(1e14)
    }
    nll <- -sum(ll_i)
    if(!is.finite(nll)) {
      return(1e14)
    }
    nll
  }

  if(any(c("parscale","ndeps") %in% names(control))) {
    for(nm in intersect(c("parscale","ndeps"),names(control)))
      if(length(control[[nm]])!=length(par_start)) stop("control$",nm," must match the number of optimizer parameters")
  }
  shape_starts <- if(method=="logistic_selection") list(c(0,1),c(-2,.5),c(2,2)) else
    list(c(1,1),c(.5,2),c(2,.5))
  attempts <- lapply(seq_len(starts),function(i) {
    shape <- shape_starts[[i]]
    initial <- pb_pack_parameters(beta_start,if(estimate_tau) pb_initial_tau(mars_object)*c(1,.5,2)[i] else NULL,
                                  shape[1],shape[2],method,estimate_tau)
    tryCatch(stats::optim(initial,objective,method="BFGS",control=opt_control),error=function(e)
      list(par=initial,value=Inf,convergence=99L,message=conditionMessage(e)))
  })
  valid <- vapply(attempts,function(z)is.finite(z$value) && z$value<1e14 && all(is.finite(z$par)),logical(1))
  if(!any(valid)) stop("Publication-bias likelihood normalization failed for every start.")
  converged <- valid & vapply(attempts,function(z)z$convergence==0L,logical(1))
  eligible <- which(if(any(converged)) converged else valid)
  chosen <- eligible[which.min(vapply(attempts[eligible],function(z)z$value,numeric(1)))]
  opt <- attempts[[chosen]]
  opt$hessian <- tryCatch(stats::optimHess(opt$par,objective,control=opt_control),
    error=function(e)matrix(NA_real_,length(opt$par),length(opt$par)))
  start_diagnostics <- data.frame(start=seq_len(starts),
    objective=vapply(attempts,function(z)z$value,numeric(1)),
    convergence=vapply(attempts,function(z)as.integer(z$convergence),integer(1)),
    valid=valid,selected=seq_len(starts)==chosen,
    message=vapply(attempts,function(z)if(is.null(z$message)) "" else z$message,character(1)))
  par_hat <- opt$par
  unpacked <- pb_unpack_parameters(par_hat, p = p, method = method, estimate_tau = estimate_tau)
  beta_hat <- unpacked$beta
  tau2_hat <- unpacked$tau
  alpha_hat <- unpacked$alpha
  beta_shape_hat <- unpacked$beta_shape

  vcov_info <- invert_hessian_robust(opt$hessian)
  opg_info <- pb_opg_se(
    par_hat = par_hat,
    blocks = blocks,
    p = p,
    p_value_tail = p_value_tail,
    p_value_min = p_value_min,
    method = method,
    n_bins = n_bins,
    integration_points = integration_points,
    integration_limit = integration_limit,
    estimate_tau = estimate_tau, integration_control = integration_control
  )
  gradient <- if(is.null(opg_info$scores)) rep(NA_real_,length(par_hat)) else -colSums(opg_info$scores)
  scaled_gradient <- max(abs(gradient))/(1+abs(opt$value))
  stationary <- is.finite(scaled_gradient) && scaled_gradient<=gradient_tol
  inference_info <- pb_inference_covariance(opt$hessian, opg_info$scores,
                                             inference, opt$convergence)
  if(!stationary) inference_info <- list(ok=FALSE,vcov=NULL,se=rep(NA_real_,length(par_hat)),
    message="Wald inference unavailable: numerical stationarity check failed.")
  se_all <- inference_info$se
  beta_se <- se_all[seq_len(p)]
  beta_z <- beta_hat / beta_se
  beta_p <- 2 * stats::pnorm(abs(beta_z), lower.tail = FALSE)
  se_note <- c(inference_info$message,
    "Wald inference uses an asymptotic normal reference; finite-sample coverage is not guaranteed.")
  if(!estimate_tau) {
    se_note <- c(
      se_note,
      "Covariance structure: used the fitted MARS within/between-study covariance blocks directly for the publication-bias likelihood."
    )
  }
  if(!is.null(mars_object[["scale_formula"]])) {
    se_note <- c(se_note,
      "Scale-location covariance is held fixed at the parent fit; scale coefficients are not re-estimated and their uncertainty is not propagated.")
  }
  if(method == "beta_binomial") {
    se_note <- c(
      se_note,
      "beta_binomial uses discretized p-value bins; coefficient magnitudes can differ materially from beta_selection."
    )
  }

  coef_table <- data.frame(
    term = colnames(X),
    estimate = beta_hat,
    std_error = beta_se,
    z_value = beta_z,
    p_value = beta_p,
    stringsAsFactors = FALSE
  )

  rownames(coef_table) <- NULL
  unadjusted_table <- pb_unadjusted_coefficients(
    mars_object, terms = coef_table$term, vcov_source = comparison_vcov, level = level
  )
  adjusted_vs_unadjusted <- pb_adjusted_comparison(
    adjusted = coef_table,
    unadjusted = unadjusted_table, level = level
  )

  if(method == "logistic_selection") {
    selection <- c(logit_intercept = alpha_hat, logit_slope = beta_shape_hat)
  } else {
    selection <- c(alpha = alpha_hat, beta = beta_shape_hat)
  }
  if(estimate_tau) {
    selection <- c(selection, tau2 = tau2_hat)
  }
  if(method == "beta_binomial") {
    selection <- c(selection, n_bins = n_bins)
  }

  se_obs_hat <- sqrt(vi)
  p_obs_hat <- pb_pvalue_from_effect(yi, se_obs_hat, tail = p_value_tail, p_value_min = p_value_min)
  w_obs_hat <- pb_relative_selection_weight(
    p = p_obs_hat,
    method = method,
    alpha = alpha_hat,
    beta_shape = beta_shape_hat,
    n_bins = n_bins,
    p_value_min = p_value_min
  )

  model_data <- data.frame(
    effect = yi,
    se = se_obs_hat,
    p_value = p_obs_hat,
    selection_weight = w_obs_hat,
    fitted = as.numeric(X %*% beta_hat),
    stringsAsFactors = FALSE
  )

  egger_test <- pb_egger_test(
    yi = yi, vi = vi, cluster = pb_egger_clusters(mars_object,extracted),
    robust_args = egger_robust_args, mean_design = X
  )
  final_vcov <- inference_info$vcov
  adjusted_center <- pb_reference_prediction(beta_hat = beta_hat, term_names = colnames(X))

  out <- list(
    method = method,
    structure = mars_object[["structure"]],
    mars_object = mars_object,
    n_effects = n,
    n_studies = extracted$n_studies,
    p_value_tail = p_value_tail,
    p_value_min = p_value_min,
    coefficients = coef_table,
    selection = selection,
    inference = inference,
    inference_info = inference_info,
    covariance_mode = if(estimate_tau) "publication_bias_tau2" else "fixed_mars_structure",
    covariance_structure = list(
      structure = extracted$structure,
      Tau = extracted$tau_fixed,
      scale_formula = mars_object[["scale_formula"]]
    ),
    integration_control = integration_control,
    level = level,
    optimization_diagnostics = list(starts=start_diagnostics,selected_start=chosen,
      gradient=gradient,scaled_gradient=scaled_gradient,gradient_tol=gradient_tol,stationary=stationary,
      extreme_parameters=abs(par_hat[-seq_len(p)])>20,parameter_scale="mean coefficients and log-positive nuisance parameters",
      near_zero_tau=estimate_tau && unpacked$tau<1e-8),
    objective = opt$value,
    convergence = opt$convergence,
    convergence_message = pb_optim_message(opt$convergence),
    selection_weights = pb_selection_weight_table(
      method = method,
      alpha = alpha_hat,
      beta_shape = beta_shape_hat,
      n_bins = n_bins,
      p_value_min = p_value_min
    ),
    adjusted_vs_unadjusted = adjusted_vs_unadjusted,
    comparison_vcov = comparison_vcov,
    egger_test = egger_test,
    model_data = model_data,
    adjusted_center = adjusted_center,
    vcov = final_vcov,
    hessian_info = vcov_info,
    opg_info = opg_info,
    standard_error_note = if(length(se_note) > 0) paste(unique(se_note), collapse = " ") else NULL,
    call = match.call()
  )

  class(out) <- "pub_bias"
  if(isTRUE(funnel_plot)) {
    do.call("funnel_plot", c(list(out), funnel_args))
  }
  out
}

pb_pack_parameters <- function(beta, tau, alpha, beta_shape, method, estimate_tau) {
  out <- as.numeric(beta)
  if(isTRUE(estimate_tau)) {
    out <- c(out, log(pmax(as.numeric(tau), 1e-8)))
  }
  if(method == "logistic_selection") {
    c(out, alpha, log(beta_shape))
  } else {
    c(out, log(alpha), log(beta_shape))
  }
}

pb_unpack_parameters <- function(par, p, method, estimate_tau) {
  beta <- par[seq_len(p)]
  next_idx <- p + 1L
  tau <- NULL
  if(isTRUE(estimate_tau)) {
    tau <- exp(par[next_idx])
    next_idx <- next_idx + 1L
  }
  if(method == "logistic_selection") {
    alpha <- par[next_idx]
    beta_shape <- exp(par[next_idx + 1L])
  } else {
    alpha <- exp(par[next_idx])
    beta_shape <- exp(par[next_idx + 1L])
  }
  list(beta = beta, tau = tau, alpha = alpha, beta_shape = beta_shape)
}

pb_loglik_components <- function(par, blocks, p, p_value_tail, p_value_min, method, n_bins,
                                 integration_points, integration_limit,
                                 estimate_tau, integration_control = list()) {
  unpacked <- pb_unpack_parameters(par, p = p, method = method, estimate_tau = estimate_tau)

  vapply(blocks, function(block) {
    mu <- as.numeric(block$X %*% unpacked$beta)
    cov <- pb_block_covariance(block = block, tau = unpacked$tau, estimate_tau = estimate_tau)
    if(any(!is.finite(cov))) {
      return(NA_real_)
    }

    if(length(block$y)==1L) {
      if(cov[1,1]<=0) return(NA_real_)
      log_pdf<-stats::dnorm(block$y,mu,sqrt(cov[1,1]),log=TRUE)
    } else {
    chol_info <- safe_chol_factor(cov)
    if(!isTRUE(chol_info$ok)) {
      return(NA_real_)
    }

    resid <- as.matrix(block$y - mu)
    logdet <- 2 * sum(log(diag(chol_info$R)))
    z <- forwardsolve(t(chol_info$R), resid)
    log_pdf <- -0.5 * (length(block$y) * log(2 * pi) + logdet + sum(z * z))

    }

    p_obs <- pb_pvalue_from_effect(block$y, block$se_sampling, tail = p_value_tail, p_value_min = p_value_min)
    log_w_obs <- pb_log_selection_weight(
      p = p_obs,
      method = method,
      alpha = unpacked$alpha,
      beta_shape = unpacked$beta_shape,
      n_bins = n_bins,
      p_value_min = p_value_min
    )

    log_A <- pb_selection_normalizer_block(
      mu = mu,
      cov = cov,
      se_sampling = block$se_sampling,
      alpha = unpacked$alpha,
      beta_shape = unpacked$beta_shape,
      tail = p_value_tail,
      p_value_min = p_value_min,
      method = method,
      n_bins = n_bins,
      integration_points = integration_points,
      integration_limit = integration_limit, log_scale = TRUE, integration_control = integration_control
    )
    if(!is.finite(log_A)) {
      return(NA_real_)
    }

    log_pdf + sum(log_w_obs) - log_A
  }, numeric(1))
}

pb_opg_se <- function(par_hat, blocks, p, p_value_tail, p_value_min, method, n_bins,
                      integration_points, integration_limit, estimate_tau,
                      eps = 1e-5, integration_control = list()) {
  k <- length(par_hat)
  n <- length(blocks)
  scores <- matrix(NA_real_, nrow = n, ncol = k)
  for(jj in seq_len(k)) {
    h <- eps * pmax(abs(par_hat[jj]), 1)
    p_plus <- par_hat
    p_minus <- par_hat
    p_plus[jj] <- p_plus[jj] + h
    p_minus[jj] <- p_minus[jj] - h

    ll_plus <- pb_loglik_components(
      par = p_plus, blocks = blocks, p = p,
      p_value_tail = p_value_tail, p_value_min = p_value_min, method = method, n_bins = n_bins,
      integration_points = integration_points, integration_limit = integration_limit,
      estimate_tau = estimate_tau, integration_control = integration_control
    )
    ll_minus <- pb_loglik_components(
      par = p_minus, blocks = blocks, p = p,
      p_value_tail = p_value_tail, p_value_min = p_value_min, method = method, n_bins = n_bins,
      integration_points = integration_points, integration_limit = integration_limit,
      estimate_tau = estimate_tau, integration_control = integration_control
    )
    scores[, jj] <- (ll_plus - ll_minus) / (2 * h)
  }
  if(any(!is.finite(scores))) {
    return(list(ok = FALSE, se = rep(NA_real_, k), vcov = NULL, message = "non-finite OPG scores"))
  }
  info <- crossprod(scores)
  inv <- invert_hessian_robust(info)
  list(ok = isTRUE(inv$ok), se = inv$se, vcov = inv$vcov, message = inv$message, scores = scores)
}

pb_block_covariance <- function(block, tau, estimate_tau) {
  if(isTRUE(estimate_tau)) {
    return(as.matrix(block$sampling_cov + diag(as.numeric(tau), nrow = length(block$y))))
  }
  as.matrix(block$full_cov)
}

pb_covariance_components <- function(cov) {
  remaining <- seq_len(nrow(cov)); groups <- list()
  while(length(remaining)) {
    component <- remaining[1L]
    repeat {
      expanded <- sort(unique(c(component, which(colSums(cov[component,,drop=FALSE] != 0) > 0))))
      if(identical(expanded, component)) break
      component <- expanded
    }
    groups[[length(groups)+1L]] <- component
    remaining <- setdiff(remaining, component)
  }
  groups
}

pb_assert_independent_covariance <- function(cov) {
  if(!is.matrix(cov) || nrow(cov) != ncol(cov) || any(!is.finite(cov)) ||
     any(diag(cov) <= 0) || !isSymmetric(cov, tol=1e-12))
    stop("Publication-bias covariance blocks must be finite, symmetric, with positive variances.")
  if(is.null(tryCatch(chol(cov), error=function(e) NULL)))
    stop("Publication-bias covariance must be positive definite.")
  if(any(lengths(pb_covariance_components(cov)) > 2L))
    stop("Correlated outcome blocks with connected components larger than two are not supported; do not remove correlations to bypass this limit.")
  invisible(NULL)
}

# Deterministic conditional-normal integration. Partition the outer outcome at
# every censoring/bin boundary; the inner scalar integral is controlled/exact.
pb_bivariate_log_normalizer <- function(mu, cov, se, alpha, beta_shape, tail,
                                        eps, method, n_bins, rel.tol=1e-9, integration_control = list()) {
  settings <- pb_integration_control(integration_control)
  if(missing(rel.tol)) rel.tol <- settings$bivariate_rel_tol
  ord <- order(se, diag(cov), mu)
  mu<-mu[ord];cov<-cov[ord,ord];se<-se[ord]
  p_mode <- if(method=="beta_selection" && alpha>1 && beta_shape>1)
    (alpha-1)/(alpha+beta_shape-2) else if(method=="logistic_selection")
      exp(min(alpha/beta_shape,0)) else .5
  pp<-sort(unique(c(eps,1-eps,pmin(pmax(p_mode,eps),1-eps),
                    if(method=="beta_binomial") (0:n_bins)/n_bins)))
  yy<-switch(tail,left=qnorm(pp)*se[1],right=-qnorm(pp)*se[1],
             two.sided=c(0,qnorm(pp/2)*se[1],-qnorm(pp/2)*se[1]))
  cuts<-sort(unique(c(-Inf,(yy-mu[1])/sqrt(cov[1,1]),-4,-1,0,1,4,Inf)))
  wmax<-if(method=="beta_binomial")
    max(pb_log_selection_weight(((0:(n_bins-1))+.5)/n_bins,method,alpha,beta_shape,n_bins,eps)) else
    max(pb_log_selection_weight(pmin(pmax(pp,eps),1-eps),method,alpha,beta_shape,n_bins,eps))
  shift<-2*wmax
  conditional_v<-cov[2,2]-cov[1,2]^2/cov[1,1]
  if(method=="beta_binomial") {
    pc<-sort(unique(c((0:n_bins)/n_bins,eps,1-eps)))
    yc<-switch(tail,left=qnorm(pc)*se[2],right=-qnorm(pc)*se[2],
               two.sided=c(qnorm(pc/2)*se[2],-qnorm(pc/2)*se[2]))
    yc<-sort(unique(yc));lo<-utils::head(yc,-1);hi<-utils::tail(yc,-1)
    mid<-ifelse(!is.finite(lo),hi-1,ifelse(!is.finite(hi),lo+1,lo/2+hi/2))
    inner_lw<-pb_log_selection_weight(pb_pvalue_from_effect(mid,se[2],tail,eps),
                                     method,alpha,beta_shape,n_bins,eps)
    integrand<-function(z) {
      y<-mu[1]+sqrt(cov[1,1])*z
      cm<-mu[2]+cov[2,1]/cov[1,1]*(y-mu[1])
      terms<-vapply(seq_along(lo),function(i) {
        zl<-(lo[i]-cm)/sqrt(conditional_v);zu<-(hi[i]-cm)/sqrt(conditional_v)
        mass<-ifelse(zl>=0,pnorm(zl,lower.tail=FALSE)-pnorm(zu,lower.tail=FALSE),
                     pnorm(zu)-pnorm(zl))
        inner_lw[i]+log(pmax(mass,0))
      },numeric(length(z)))
      terms<-matrix(terms,nrow=length(z))
      m<-apply(terms,1,max)
      inner<-m+log(rowSums(exp(terms-m)))
      p<-pb_pvalue_from_effect(y,se[1],tail,eps)
      exp(stats::dnorm(z,log=TRUE)+pb_log_selection_weight(p,method,alpha,beta_shape,n_bins,eps)+inner-shift)
    }
  } else   integrand<-function(z) vapply(z,function(zz) {
    y<-mu[1]+sqrt(cov[1,1])*zz
    cm<-mu[2]+cov[2,1]/cov[1,1]*(y-mu[1])
    inner<-pb_selection_normalizer(cm,conditional_v,se[2]^2,alpha,beta_shape,tail,
                                   eps,method,n_bins,121,8,log_scale=TRUE,integration_control=settings)
    p<-pb_pvalue_from_effect(y,se[1],tail,eps)
    exp(stats::dnorm(zz,log=TRUE)+pb_log_selection_weight(p,method,alpha,beta_shape,n_bins,eps)+inner-shift)
  },numeric(1))
  values<-vapply(seq_len(length(cuts)-1L),function(i) {
    ans<-tryCatch(stats::integrate(integrand,cuts[i],cuts[i+1],rel.tol=rel.tol,
                            abs.tol=0,subdivisions=settings$bivariate_subdivisions),error=function(e) NULL)
    if(is.null(ans) || ans$message!="OK") return(NA_real_)
    ans$value
  },numeric(1))
  if(any(!is.finite(values))) return(NA_real_)
  shift+log(sum(values))
}

pb_selection_normalizer_block <- function(mu, cov, se_sampling, alpha, beta_shape, tail,
                                          p_value_min, method, n_bins, integration_points,
                                          integration_limit, log_scale = FALSE, integration_control = list()) {
  if(length(mu)==1L && identical(dim(cov),c(1L,1L))) {
    if(!is.finite(cov[1,1]) || cov[1,1]<=0)
      stop("Publication-bias covariance blocks must have finite positive variances.")
    return(pb_selection_normalizer(mu,cov[1,1],se_sampling^2,alpha,beta_shape,
      tail,p_value_min,method,n_bins,integration_points,integration_limit,
      log_scale=log_scale, integration_control=integration_control))
  }
  pb_assert_independent_covariance(cov)
  ans<-sum(vapply(pb_covariance_components(cov),function(ix) {
    if(length(ix)==1L) return(pb_selection_normalizer(mu[ix],cov[ix,ix],se_sampling[ix]^2,
      alpha,beta_shape,tail,p_value_min,method,n_bins,integration_points,integration_limit,log_scale=TRUE,integration_control=integration_control))
    pb_bivariate_log_normalizer(mu[ix],cov[ix,ix],se_sampling[ix],alpha,beta_shape,
                               tail,p_value_min,method,n_bins,integration_control=integration_control)
  },numeric(1)))
  if(log_scale) ans else exp(ans)
}

pb_inference_covariance <- function(hessian, scores, inference="model", convergence=0) {
  H <- invert_hessian_robust(hessian)
  k <- nrow(hessian)
  fail <- function(message) list(ok=FALSE,vcov=NULL,se=rep(NA_real_,k),message=message)
  if(convergence != 0) return(fail("Wald inference unavailable: optimization did not converge."))
  if(!H$ok) return(fail(paste("Wald inference unavailable:",H$message)))
  V<-H$vcov
  message<-"Model-based covariance is the inverse observed Hessian of the negative log likelihood."
  if(inference=="sandwich") {
    if(is.null(scores) || any(!is.finite(scores)) || nrow(scores)<=k)
      return(fail("Sandwich inference requires finite study scores and more studies than parameters."))
    V<-V %*% crossprod(scores) %*% V
    V<-(V+t(V))/2
    message<-"Study-cluster sandwich covariance H^-1 (sum of study score outer products) H^-1; no small-sample correction."
  }
  if(any(!is.finite(V)) || any(diag(V)<0)) return(fail("Non-finite or invalid covariance."))
  list(ok=TRUE,vcov=V,se=sqrt(diag(V)),message=message)
}

pb_unadjusted_coefficients <- function(mars_object, terms,
                                       vcov_source = c("model", "robust"), level = 0.95) {
  vcov_source <- match.arg(vcov_source)
  est_raw <- mars_object[["beta_r"]]
  if(is.null(est_raw)) {
    est_raw <- mars_object[["beta_fe"]]
  }
  if(is.null(est_raw)) {
    est_raw <- mars_object[["est_values"]][["mu"]]
  }

  est_vec <- as.numeric(est_raw)
  est_names <- names(est_raw)
  if(is.matrix(est_raw) || is.data.frame(est_raw)) {
    est_vec <- as.numeric(est_raw[, 1, drop = TRUE])
    est_names <- rownames(est_raw)
  }
  if(length(est_names) != length(est_vec)) {
    est_names <- NULL
  }

  out_est <- rep(NA_real_, length(terms))
  if(length(est_vec) == length(terms)) {
    if(!is.null(est_names) && all(terms %in% est_names)) {
      out_est <- est_vec[match(terms, est_names)]
    } else {
      out_est <- est_vec
    }
  } else if(!is.null(est_names) && any(terms %in% est_names)) {
    idx <- match(terms, est_names)
    keep <- is.finite(idx)
    out_est[keep] <- est_vec[idx[keep]]
  }

  if(vcov_source=="robust") {
    tab <- mars_robust_coefficient_table(mars_object,level=level)
    ix <- match(terms,tab$attribute)
    return(data.frame(term=terms,unadjusted_estimate=tab$estimate[ix],unadjusted_se=tab$SE[ix],
      unadjusted_ci_lower=tab$lower[ix],unadjusted_ci_upper=tab$upper[ix],
      unadjusted_df=tab$df[ix],unadjusted_reference=tab$inference[ix]))
  }
  se_vec <- rep(NA_real_, length(terms))
  vc <- if(vcov_source == "robust") {
    if(is.null(mars_object[["robust"]][["vcov"]])) {
      stop("comparison_vcov = 'robust' requires a MARS fit created with robustID.")
    }
    mars_object[["robust"]][["vcov"]]
  } else {
    mars_object[["varcov_beta"]]
  }
  if(is.matrix(vc) && nrow(vc) > 0) {
    d <- sqrt(pmax(diag(vc), 0))
    vc_names <- colnames(vc)
    if(length(d) == length(terms)) {
      if(!is.null(vc_names) && all(terms %in% vc_names)) {
        se_vec <- d[match(terms, vc_names)]
      } else {
        se_vec <- d
      }
    } else if(!is.null(vc_names) && any(terms %in% vc_names)) {
      idx <- match(terms, vc_names)
      keep <- is.finite(idx)
      se_vec[keep] <- d[idx[keep]]
    }
  }

  data.frame(
    term = terms,
    unadjusted_estimate = out_est,
    unadjusted_se = se_vec,
    unadjusted_ci_lower = out_est - qnorm((1+level)/2) * se_vec,
    unadjusted_ci_upper = out_est + qnorm((1+level)/2) * se_vec,
    stringsAsFactors = FALSE
  )
}

pb_adjusted_comparison <- function(adjusted, unadjusted, level = 0.95) {
  out <- merge(adjusted, unadjusted, by = "term", all.x = TRUE, sort = FALSE)
  out <- out[match(adjusted$term, out$term), , drop = FALSE]
  rownames(out) <- NULL

  out$adjusted_ci_lower <- out$estimate - qnorm((1+level)/2) * out$std_error
  out$adjusted_ci_upper <- out$estimate + qnorm((1+level)/2) * out$std_error
  out$estimate_diff <- out$estimate - out$unadjusted_estimate
  out$percent_change <- ifelse(
    is.finite(out$unadjusted_estimate) & abs(out$unadjusted_estimate) > 1e-12,
    100 * out$estimate_diff / abs(out$unadjusted_estimate),
    NA_real_
  )
  out$direction_changed <- ifelse(
    is.finite(out$estimate) & is.finite(out$unadjusted_estimate),
    sign(out$estimate) != sign(out$unadjusted_estimate),
    NA
  )

  both_ci <- is.finite(out$adjusted_ci_lower) & is.finite(out$adjusted_ci_upper) &
    is.finite(out$unadjusted_ci_lower) & is.finite(out$unadjusted_ci_upper)
  ci_overlap <- rep(NA, nrow(out))
  ci_overlap[both_ci] <- (pmax(out$adjusted_ci_lower[both_ci], out$unadjusted_ci_lower[both_ci]) <=
    pmin(out$adjusted_ci_upper[both_ci], out$unadjusted_ci_upper[both_ci]))
  out$ci_overlap <- ci_overlap

  out[, c(
    "term",
    "unadjusted_estimate", "unadjusted_se", "unadjusted_ci_lower", "unadjusted_ci_upper",
    "estimate", "std_error", "adjusted_ci_lower", "adjusted_ci_upper",
    "estimate_diff", "percent_change", "direction_changed", "ci_overlap",
    intersect(c("unadjusted_df","unadjusted_reference"),names(out))
  )]
}

pb_extract_model_inputs <- function(mars_object) {
  data <- mars_object[["data"]]
  if(!is.data.frame(data)) {
    stop("mars_object does not contain a valid data component")
  }

  effect_name <- mars_object[["effect_size_name"]]
  if(is.null(effect_name) || !nzchar(effect_name) || !effect_name %in% names(data)) {
    effect_name <- mars_object[["outcome_name"]]
  }
  if(is.null(effect_name) || !effect_name %in% names(data)) {
    stop("Unable to identify the effect-size column in mars_object")
  }

  yi <- as.numeric(data[[effect_name]])
  if(any(!is.finite(yi))) {
    stop("Effect sizes contain missing/non-finite values")
  }

  study_col <- mars_object[["study_id"]]
  if(is.null(study_col) || !study_col %in% names(data)) study_col <- NULL

  vi <- pb_extract_sampling_variance(mars_object, data = data, study_col = study_col, n = length(yi))
  if(any(!is.finite(vi)) || any(vi <= 0)) {
    stop("Unable to extract positive, finite sampling variances from mars_object")
  }

  X <- as.matrix(mars_object[["design_matrix"]])
  if(is.null(dim(X))) {
    X <- matrix(X, ncol = 1)
  }
  if(nrow(X) != length(yi)) {
    stop("design_matrix row count does not match the number of effect sizes")
  }
  if(!ncol(X) || any(!is.finite(X))) stop("Mean design must be finite")
  if(is.null(colnames(X))) {
    colnames(X) <- paste0("beta_", seq_len(ncol(X)))
  }

  blocks <- pb_extract_blocks(
    mars_object = mars_object,
    data = data,
    yi = yi,
    X = X,
    study_col = study_col
  )

  n_studies <- if(!is.null(study_col)) {
    length(unique(data[[study_col]]))
  } else {
    length(yi)
  }

  cluster <- if(!is.null(study_col) && study_col %in% names(data)) {
    as.character(data[[study_col]])
  } else {
    as.character(seq_len(length(yi)))
  }

  list(
    yi = yi,
    vi = vi,
    X = X,
    n_studies = n_studies,
    cluster = cluster,
    blocks = blocks$blocks,
    structure = mars_object[["structure"]],
    tau_fixed = blocks$tau_fixed,
    estimate_tau = isTRUE(mars_object[["structure"]] == "univariate") &&
      is.null(mars_object[["scale_formula"]]) && !isTRUE(mars_object[["fixed_tau2"]])
  )
}

pb_extract_blocks <- function(mars_object, data, yi, X, study_col) {
  structure <- mars_object[["structure"]]
  split_index <- if(!is.null(study_col) && study_col %in% names(data)) {
    split(seq_len(nrow(data)), data[[study_col]])
  } else {
    split(seq_len(nrow(data)), as.character(seq_len(nrow(data))))
  }

  sampling_blocks <- pb_extract_sampling_blocks(mars_object, data = data, study_col = study_col)
  split_index <- pb_align_block_indices(split_index = split_index, sampling_blocks = sampling_blocks, n = nrow(data))
  if(length(sampling_blocks) != length(split_index)) {
    stop("Unable to align within-study covariance blocks with model data.")
  }
  X_blocks <- lapply(split_index, function(idx) X[idx, , drop = FALSE])
  y_blocks <- lapply(split_index, function(idx) yi[idx])
  tau_fixed <- mars_object[["est_values"]][["Tau"]]
  if(is.null(tau_fixed)) {
    n_tau <- max(c(vapply(sampling_blocks, nrow, integer(1)),
                   unlist(lapply(sampling_blocks, attr, "tau_index"))))
    tau_fixed <- diag(0, nrow = n_tau)
  } else {
    tau_fixed <- as.matrix(tau_fixed)
  }

  full_blocks <- if(!is.null(mars_object[["scale_formula"]])) {
    pb_scale_covariance_blocks(mars_object, split_index, nrow(data))
  } else if(identical(structure, "multilevel")) {
    pb_multilevel_full_covariance_blocks(mars_object = mars_object, sampling_blocks = sampling_blocks)
  } else if(identical(structure, "univariate")) {
    lapply(sampling_blocks, function(S) as.matrix(S + diag(as.numeric(tau_fixed),nrow(S))))
  } else {
    lapply(sampling_blocks, function(S) {
      idx <- attr(S, "tau_index")
      if(is.null(idx)) {
        idx <- seq_len(nrow(as.matrix(S)))
      }
      if(any(idx > nrow(tau_fixed)) || nrow(tau_fixed) != ncol(tau_fixed)) {
        stop("Outcome category indices exceed the fitted heterogeneity covariance.")
      }
      as.matrix(S) + tau_fixed[idx, idx, drop = FALSE]
    })
  }

  blocks <- lapply(seq_along(split_index), function(ii) {
    S_i <- as.matrix(sampling_blocks[[ii]])
    list(
      y = as.numeric(y_blocks[[ii]]),
      X = as.matrix(X_blocks[[ii]]),
      sampling_cov = S_i,
      full_cov = as.matrix(full_blocks[[ii]]),
      se_sampling = sqrt(diag(S_i))
    )
  })

  list(blocks = blocks, tau_fixed = tau_fixed)
}

# Scale-location fits supply their already fitted covariance in data-row order.
# Reusing it avoids replacing observation/study-specific scales with a median
# variance component or a newly estimated common tau2.
pb_scale_covariance_blocks <- function(mars_object, split_index, n) {
  if(is.null(mars_object[["invPsi"]])) {
    stop("Scale-location publication bias requires a fitted precision matrix.")
  }
  precision <- as.matrix(mars_object[["invPsi"]])
  if(!identical(dim(precision), c(n, n)) || any(!is.finite(precision)) ||
     !isSymmetric(precision, tol = 1e-10)) {
    stop("Scale-location publication bias requires a finite symmetric fitted precision matrix matching the data.")
  }
  R <- tryCatch(chol(precision), error = function(e) NULL)
  if(is.null(R)) {
    stop("Scale-location fitted precision must be positive definite.")
  }
  covariance <- chol2inv(R)
  if(identical(mars_object[["structure"]], "univariate")) {
    tau <- as.numeric(mars_object[["est_values"]][["Tau"]])
    sampling <- pb_extract_sampling_blocks(mars_object, mars_object[["data"]],
                                           mars_object[["study_id"]])
    if(length(tau) != n || any(!is.finite(tau)) || any(tau < 0)) {
      stop("Univariate scale-location fits require one fitted scale variance per observation.")
    }
    for(i in seq_along(split_index)) {
      idx <- split_index[[i]]
      expected <- sampling[[i]] + diag(tau[idx], nrow = length(idx))
      actual <- covariance[idx, idx, drop = FALSE]
      if(max(abs(actual - expected)) > 1e-8 * max(abs(expected), .Machine$double.eps)) {
        stop(paste0("Univariate scale-location fitted precision disagrees with fitted scale variances; ",
                    "publication_bias cannot use this inconsistent parent fit. ",
                    "The parent covariance calculation must be repaired before refitting."))
      }
    }
  }
  membership <- integer(n)
  for(i in seq_along(split_index)) membership[split_index[[i]]] <- i
  if(any(membership == 0L) ||
     any(covariance[outer(membership, membership, "!=")] != 0)) {
    stop("Scale-location covariance must contain independent study blocks.")
  }
  lapply(split_index, function(idx) covariance[idx, idx, drop = FALSE])
}

pb_align_block_indices <- function(split_index, sampling_blocks, n) {
  split_sizes <- vapply(split_index, length, integer(1))
  block_sizes <- vapply(sampling_blocks, nrow, integer(1))

  if(length(split_sizes) == length(block_sizes) &&
     identical(unname(as.integer(split_sizes)), unname(as.integer(block_sizes)))) {
    return(split_index)
  }

  stop("Within-study covariance block sizes do not match the study rows; cannot infer observation alignment.")
}

pb_extract_sampling_blocks <- function(mars_object, data, study_col) {
  Ss <- mars_object[["Ss"]]
  if(!is.list(Ss) || length(Ss) == 0L) {
    stop("mars_object does not contain within-study covariance blocks.")
  }

  if(is.null(study_col) || !study_col %in% names(data)) {
    return(lapply(Ss, as.matrix))
  }

  split_index <- split(seq_len(nrow(data)), data[[study_col]])
  ss_names <- names(Ss)
  if(!is.null(ss_names) &&
     (anyNA(ss_names) || anyDuplicated(ss_names) ||
      !setequal(ss_names, names(split_index)))) {
    stop("Named sampling covariance blocks must match study IDs exactly.")
  }
  effect_id <- mars_object[["effect_id"]]

  lapply(seq_along(split_index), function(ii) {
    study_id <- names(split_index)[ii]
    S_i <- if(!is.null(ss_names) && study_id %in% ss_names) {
      Ss[[study_id]]
    } else if(ii <= length(Ss)) {
      Ss[[ii]]
    } else {
      NULL
    }
    if(is.null(S_i)) {
      stop("Missing within-study covariance block for study: ", study_id)
    }
    S_i <- as.matrix(S_i)

    rows <- split_index[[ii]]
    idx <- if(!is.null(effect_id) && effect_id %in% names(data)) {
      as.numeric(data[rows, effect_id, drop = TRUE])
    } else seq_along(rows)
    if(any(!is.finite(idx)) || any(idx < 1) || any(idx != as.integer(idx))) {
      stop("Outcome category indices must be positive integers.")
    }
    # A local sampling matrix already indexes observations. Outcome indices
    # are used independently to select heterogeneity, even for sparse studies.
    if(!isTRUE(attr(S_i, "observation_local")) &&
       !is.null(effect_id) && effect_id %in% names(data)) {
      if(any(idx > nrow(S_i)) || nrow(S_i) != ncol(S_i)) {
        stop("Outcome category indices exceed the sampling covariance.")
      }
      S_i <- S_i[idx, idx, drop = FALSE]
    }
    if(!identical(dim(S_i), c(length(rows), length(rows)))) {
      stop("Sampling covariance dimensions do not match observations in study: ", study_id)
    }
    attr(S_i, "tau_index") <- idx

    S_i
  })
}

pb_multilevel_full_covariance_blocks <- function(mars_object, sampling_blocks) {
  formula <- mars_object[["formula"]]
  data <- mars_object[["data"]]
  if(is.null(formula) || !is.data.frame(data)) {
    stop("Unable to reconstruct fitted multilevel covariance")
  }

  random_components <- parse_randomeffect(parse_formula(formula)[["randomeffect"]])
  Z_list <- Z_matrix_structured_general(random_components, data = data)
  D_blocks <- precompute_D_blocks(Z_list)
  tau_diag <- diag(as.matrix(mars_object[["est_values"]][["Tau"]]))
  if(length(D_blocks) != length(sampling_blocks) || length(tau_diag) == 0L) {
    stop("Unable to reconstruct fitted multilevel covariance")
  }

  lapply(seq_along(sampling_blocks), function(ii) {
    cov_i <- as.matrix(sampling_blocks[[ii]])
    for(jj in seq_along(tau_diag)) {
      cov_i <- cov_i + tau_diag[jj] * as.matrix(D_blocks[[ii]][[jj]])
    }
    cov_i
  })
}

pb_extract_sampling_variance <- function(mars_object, data, study_col, n) {
  Ss <- mars_object[["Ss"]]
  if(is.list(Ss) && !is.null(study_col) && study_col %in% names(data)) {
    study_values <- data[[study_col]]
    split_index <- split(seq_len(n), study_values)
    vi <- rep(NA_real_, n)
    sampling_blocks <- pb_extract_sampling_blocks(mars_object, data, study_col)
    for(ii in seq_along(split_index)) {
      vi[split_index[[ii]]] <- diag(sampling_blocks[[ii]])
    }

    if(all(is.finite(vi)) && all(vi > 0)) {
      return(vi)
    }
  }

  rep(NA_real_, n)
}

pb_initial_beta <- function(mars_object, X, yi, vi) {
  beta_start <- mars_object[["beta_r"]]
  if(is.null(beta_start)) {
    beta_start <- mars_object[["beta_fe"]]
  }
  beta_start <- as.numeric(beta_start)

  if(length(beta_start) == ncol(X) && all(is.finite(beta_start))) {
    return(beta_start)
  }

  w <- 1 / vi
  XtWX <- crossprod(X, X * w)
  XtWy <- crossprod(X, yi * w)
  solved <- tryCatch(
    as.numeric(solve(XtWX, XtWy)),
    error = function(e) rep(0, ncol(X))
  )

  if(length(solved) != ncol(X) || any(!is.finite(solved))) {
    solved <- rep(0, ncol(X))
  }
  solved
}

pb_initial_tau <- function(mars_object) {
  Tau <- mars_object[["est_values"]][["Tau"]]
  if(is.null(Tau)) {
    return(0.01)
  }

  if(length(Tau) == 1) {
    tau_val <- as.numeric(Tau)
  } else {
    tau_val <- mean(diag(as.matrix(Tau)), na.rm = TRUE)
  }

  if(!is.finite(tau_val) || tau_val <= 0) {
    tau_val <- 0.01
  }
  tau_val
}

pb_pvalue_from_effect <- function(y, se, tail = "two.sided", p_value_min = 1e-12) {
  z <- y / se
  p <- switch(
    tail,
    two.sided = 2 * stats::pnorm(abs(z), lower.tail = FALSE),
    right = stats::pnorm(z, lower.tail = FALSE),
    left = stats::pnorm(z, lower.tail = TRUE)
  )
  pmin(pmax(p, p_value_min), 1 - p_value_min)
}

pb_log_selection_weight <- function(p, method, alpha, beta_shape, n_bins = 10,
                                     p_value_min = 1e-12) {
  p <- pmin(pmax(p, p_value_min), 1 - p_value_min)
  if(method == "beta_selection")
    return((alpha - 1) * log(p) + (beta_shape - 1) * log1p(-p))
  if(method == "logistic_selection")
    return(stats::plogis(alpha - beta_shape * log(p), log.p = TRUE))
  j <- pmin(floor(p * n_bins), n_bins - 1)
  lchoose(n_bins - 1, j) + lbeta(j + alpha, n_bins - 1 - j + beta_shape) -
    lbeta(alpha, beta_shape)
}

pb_selection_weight <- function(p, method, alpha, beta_shape, n_bins = 10, p_value_min = 1e-12) {
  exp(pb_log_selection_weight(p, method, alpha, beta_shape, n_bins, p_value_min))
}

pb_relative_selection_weight <- function(p, method, alpha, beta_shape,
                                          n_bins=10, p_value_min=1e-12) {
  lw<-pb_log_selection_weight(p,method,alpha,beta_shape,n_bins,p_value_min)
  exp(lw-max(lw))
}

pb_logsumexp <- function(x) {
  m <- max(x)
  if(!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

pb_selection_weight_table <- function(method, alpha, beta_shape, n_bins = 10, p_value_min = 1e-12) {
  if(method == "beta_selection") {
    p_grid <- seq(0.01, 0.99, length.out = 10)
    return(data.frame(
      model = "beta_selection",
      p_value = p_grid,
      weight = pb_relative_selection_weight(
        p = p_grid,
        method = method,
        alpha = alpha,
        beta_shape = beta_shape,
        n_bins = n_bins,
        p_value_min = p_value_min
      ),
      stringsAsFactors = FALSE
    ))
  }
  if(method == "logistic_selection") {
    p_grid <- seq(0.01, 0.99, length.out = 10)
    return(data.frame(
      model = "logistic_selection",
      p_value = p_grid,
      weight = pb_relative_selection_weight(
        p = p_grid,
        method = method,
        alpha = alpha,
        beta_shape = beta_shape,
        n_bins = n_bins,
        p_value_min = p_value_min
      ),
      stringsAsFactors = FALSE
    ))
  }

  m <- n_bins - 1
  j <- 0:(n_bins - 1)
  weight <- exp(lchoose(m, j) + lbeta(j + alpha, m - j + beta_shape) - lbeta(alpha, beta_shape))
  weight <- weight / sum(weight)

  data.frame(
    bin = seq_len(n_bins),
    p_lower = j / n_bins,
    p_upper = (j + 1) / n_bins,
    weight = weight,
    stringsAsFactors = FALSE
  )
}

pb_reference_prediction <- function(beta_hat, term_names) {
  if(length(beta_hat) == 0L) {
    return(NA_real_)
  }
  if(length(term_names) != length(beta_hat)) {
    return(NA_real_)
  }

  ref_row <- rep(0, length(beta_hat))
  int_idx <- which(term_names %in% c("(Intercept)", "Intercept"))
  if(length(int_idx) > 0L) {
    ref_row[int_idx[1L]] <- 1
  }
  sum(ref_row * beta_hat)
}

# Integrate a censored scalar beta kernel over the entire normal distribution.
# Split at every censoring boundary: a narrow high-weight plateau must not be
# represented by one point of a grid that moves with the fitted mean.
pb_beta_normalizer_scalar <- function(mu, s2, vi, alpha, beta_shape, tail,
                                      p_value_min, rel.tol = 1e-10, log_scale = FALSE, subdivisions = 1000L) {
  if(any(!is.finite(c(mu, s2, vi, alpha, beta_shape, p_value_min))) ||
     s2 <= 0 || vi <= 0 || alpha <= 0 || beta_shape <= 0 ||
     p_value_min <= 0 || p_value_min >= .5 || 1 - p_value_min == 1) return(NA_real_)

  if(alpha == 1 && beta_shape == 1) return(if(log_scale) 0 else 1)
  eps <- p_value_min
  sd_total <- sqrt(s2)
  sd_sampling <- sqrt(vi)
  log_weight <- function(p) {
    p <- pmin(pmax(p, eps), 1 - eps)
    (alpha - 1) * log(p) + (beta_shape - 1) * log1p(-p)
  }
  p_mode <- if(alpha > 1 && beta_shape > 1) {
    (alpha - 1) / (alpha + beta_shape - 2)
  } else .5
  p_cuts <- sort(unique(c(eps, 1 - eps, pmin(pmax(p_mode, eps), 1 - eps))))
  y_cuts <- switch(tail,
    two.sided = c(0, qnorm(p_cuts / 2) * sd_sampling,
                      -qnorm(p_cuts / 2) * sd_sampling),
    right = -qnorm(p_cuts) * sd_sampling,
    left = qnorm(p_cuts) * sd_sampling
  )
  # Normal-scale anchors also expose the bulk of the density when mu is far
  # from the p-value boundaries. Infinite tails are retained, not truncated.
  cuts <- sort(unique(c(-Inf, (y_cuts - mu) / sd_total, -4, -1, 0, 1, 4, Inf)))
  shift <- max(log_weight(p_cuts))
  integrand <- function(z) {
    pp <- pb_pvalue_from_effect(mu + sd_total * z, sd_sampling,
                               tail = tail, p_value_min = eps)
    exp(log_weight(pp) - shift + stats::dnorm(z, log = TRUE))
  }
  pieces <- vapply(seq_len(length(cuts) - 1L), function(i) {
    lo <- cuts[i]; hi <- cuts[i + 1L]
    # Use a stable tail probability for intervals on the positive normal tail.
    mass <- if(lo >= 0) pnorm(lo, lower.tail = FALSE) - pnorm(hi, lower.tail = FALSE) else
      pnorm(hi) - pnorm(lo)
    if(mass == 0) return(0)
    mid <- if(!is.finite(lo)) hi - 1 else if(!is.finite(hi)) lo + 1 else lo / 2 + hi / 2
    raw_p <- pb_pvalue_from_effect(mu + sd_total * mid, sd_sampling,
                                  tail = tail, p_value_min = 0)
    # Each censored region has exactly constant weight, including the tiny
    # interval around y=0 for two-sided p-values near one.
    if(raw_p <= eps || raw_p >= 1 - eps) {
      return(mass * exp(log_weight(raw_p) - shift))
    }
    ans <- tryCatch(stats::integrate(integrand, lo, hi, rel.tol = rel.tol,
                                    abs.tol = 0, subdivisions = subdivisions),
                    error = function(e) NULL)
    if(is.null(ans) || !identical(ans$message, "OK")) return(NA_real_)
    ans$value
  }, numeric(1))
  if(any(!is.finite(pieces))) return(NA_real_)
  ans <- shift + log(sum(pieces))
  if(log_scale) ans else exp(ans)
}

# Exact scalar expectation of the piecewise-constant beta-binomial weights.
# Partition raw p-values, then evaluate the weight AFTER censoring. This also
# assigns censored tail mass correctly when a censoring bound is a bin edge.
pb_binomial_normalizer_scalar <- function(mu, s2, vi, alpha, beta_shape, tail,
                                          p_value_min, n_bins, log_scale = FALSE) {
  if(any(!is.finite(c(mu, s2, vi, alpha, beta_shape, p_value_min, n_bins))) ||
     s2 <= 0 || vi <= 0 || alpha <= 0 || beta_shape <= 0 ||
     p_value_min < 0 || p_value_min >= .5 || n_bins < 3 ||
     n_bins != as.integer(n_bins)) return(NA_real_)
  cuts <- sort(unique(c(seq(0, 1, length.out = n_bins + 1L),
                        p_value_min, 1 - p_value_min)))
  lo <- utils::head(cuts, -1L); hi <- utils::tail(cuts, -1L)
  weights <- pb_log_selection_weight(lo / 2 + hi / 2, method = "beta_binomial",
                                 alpha = alpha, beta_shape = beta_shape,
                                 n_bins = n_bins, p_value_min = p_value_min)
  # Avoid subtracting two CDF values close to one in the right normal tail.
  normal_mass <- function(lower, upper) {
    zl <- (lower - mu) / sqrt(s2)
    zu <- (upper - mu) / sqrt(s2)
    ans <- numeric(length(zl))
    right <- zl >= 0
    ans[right] <- pnorm(zl[right], lower.tail = FALSE) -
      pnorm(zu[right], lower.tail = FALSE)
    ans[!right] <- pnorm(zu[!right]) - pnorm(zl[!right])
    ans
  }
  sd_sampling <- sqrt(vi)
  mass <- switch(tail,
    left = normal_mass(qnorm(lo) * sd_sampling, qnorm(hi) * sd_sampling),
    right = normal_mass(-qnorm(hi) * sd_sampling, -qnorm(lo) * sd_sampling),
    two.sided = {
      inner <- -qnorm(hi / 2) * sd_sampling
      outer <- -qnorm(lo / 2) * sd_sampling
      normal_mass(inner, outer) + normal_mass(-outer, -inner)
    }
  )
  ans <- pb_logsumexp(weights + log(mass))
  if(log_scale) ans else exp(ans)
}

# Controlled logistic integration is also needed for independent block factors.
pb_logistic_normalizer_scalar <- function(mu, s2, vi, alpha, beta_shape, tail,
                                          p_value_min, rel.tol = 1e-10, log_scale = FALSE, subdivisions = 1000L) {
  if(any(!is.finite(c(mu, s2, vi, alpha, beta_shape, p_value_min))) ||
     s2 <= 0 || vi <= 0 || beta_shape <= 0 ||
     p_value_min < 0 || p_value_min >= .5) return(NA_real_)
  # Split at censoring boundaries and at the logistic transition (weight 1/2).
  pp <- sort(unique(c(p_value_min, 1 - p_value_min,
                       pmin(pmax(exp(min(alpha / beta_shape, 0)), p_value_min),
                            1 - p_value_min))))
  yy <- switch(tail,
    left = qnorm(pp) * sqrt(vi), right = -qnorm(pp) * sqrt(vi),
    two.sided = c(0, qnorm(pp / 2) * sqrt(vi), -qnorm(pp / 2) * sqrt(vi)))
  cuts <- sort(unique(c(-Inf, (yy - mu) / sqrt(s2), -4, -1, 0, 1, 4, Inf)))
  shift <- pb_log_selection_weight(p_value_min, "logistic_selection", alpha, beta_shape, p_value_min = p_value_min)
  integrand <- function(z) {
    p <- pb_pvalue_from_effect(mu + sqrt(s2) * z, sqrt(vi), tail, p_value_min)
    exp(stats::dnorm(z, log = TRUE) + pb_log_selection_weight(p, "logistic_selection", alpha, beta_shape,
                                  p_value_min = p_value_min) - shift)
  }
  pieces <- vapply(seq_len(length(cuts) - 1L), function(i) {
    ans <- tryCatch(stats::integrate(integrand, cuts[i], cuts[i + 1L],
                                    rel.tol = rel.tol, abs.tol = 0,
                                    subdivisions = subdivisions), error = function(e) NULL)
    if(is.null(ans) || !identical(ans$message, "OK")) return(NA_real_)
    ans$value
  }, numeric(1))
  if(any(!is.finite(pieces))) return(NA_real_)
  ans <- shift + log(sum(pieces))
  if(log_scale) ans else exp(ans)
}

pb_selection_normalizer <- function(mu, s2, vi, alpha, beta_shape, tail,
                                    p_value_min,
                                    method, n_bins,
                                    integration_points, integration_limit, log_scale = FALSE, integration_control = list()) {
  settings <- pb_integration_control(integration_control)
  if(method == "beta_selection") {
    return(vapply(seq_along(mu), function(i) pb_beta_normalizer_scalar(
      mu[i], s2[i], vi[i], alpha, beta_shape, tail, p_value_min, log_scale = log_scale,
      rel.tol = settings$rel_tol, subdivisions = settings$subdivisions
    ), numeric(1)))
  }
  if(method == "beta_binomial") {
    return(vapply(seq_along(mu), function(i) pb_binomial_normalizer_scalar(
      mu[i], s2[i], vi[i], alpha, beta_shape, tail, p_value_min, n_bins, log_scale = log_scale
    ), numeric(1)))
  }
  vapply(seq_along(mu), function(i) pb_logistic_normalizer_scalar(
    mu[i], s2[i], vi[i], alpha, beta_shape, tail, p_value_min, log_scale = log_scale,
      rel.tol = settings$rel_tol, subdivisions = settings$subdivisions
  ), numeric(1))
}

pb_optim_message <- function(code) {
  switch(
    as.character(code),
    "0" = "Converged",
    "1" = "Iteration limit reached",
    "10" = "Degenerate Nelder-Mead simplex",
    "51" = "L-BFGS-B warning",
    "52" = "L-BFGS-B error",
    "Optimization exited with a non-zero code"
  )
}

pb_egger_test <- function(yi, vi, cluster,
                          robust_args = list(type = "CR1S", inference = "naive-t"),
                          mean_design = NULL) {
  n <- length(yi)
  if(length(vi) != n || length(cluster) != n) {
    return(list(
      ok = FALSE,
      message = "Egger test input lengths are inconsistent."
    ))
  }

  if(n<3L || !is.numeric(yi) || !is.numeric(vi) || any(!is.finite(yi)) ||
     any(!is.finite(vi) | vi<=0)) return(list(ok=FALSE,message="Egger requires finite effects, positive variances and at least three observations"))
  if(anyNA(cluster)) return(list(ok=FALSE,message="Egger clusters must be nonmissing"))
  se <- sqrt(vi)
  snd <- yi / se

  if(is.null(mean_design)) mean_design <- matrix(1,n,1,dimnames=list(NULL,"precision"))
  mean_design <- as.matrix(mean_design)
  if(nrow(mean_design)!=n || any(!is.finite(mean_design)) ||
     any(!is.finite(yi)) || any(!is.finite(vi)) || any(vi<=0))
    return(list(ok=FALSE,message="Egger input data and mean design must be finite and aligned."))
  X <- cbind(asymmetry = 1, mean_design / se)
  if(is.null(colnames(mean_design))) colnames(X)[-1]<-paste0("mean_",seq_len(ncol(mean_design)),"/SE") else
    colnames(X)[-1]<-paste0(colnames(mean_design),"/SE")
  column_scale<-apply(abs(X),2,max)
  if(any(!is.finite(column_scale)) || any(column_scale==0))
    return(list(ok=FALSE,message="Egger mean design and sampling SE are rank deficient."))
  normalized<-sweep(X,2,column_scale,"/")
  QR<-qr(normalized)
  if(QR$rank<ncol(X) || n<=ncol(X))
    return(list(ok=FALSE,message="Egger mean design and sampling SE are rank deficient or lack residual degrees of freedom."))
  beta<-unname(as.numeric(qr.coef(QR,snd))/column_scale)
  bread_scaled<-matrix(0,ncol(X),ncol(X))
  bread_scaled[QR$pivot,QR$pivot]<-chol2inv(qr.R(QR))
  bread<-bread_scaled/outer(column_scale,column_scale)
  dimnames(bread)<-list(colnames(X),colnames(X))
  if(any(!is.finite(beta)) || any(!is.finite(bread)))
    return(list(ok=FALSE,message="Egger QR calculation was numerically unidentified."))
  w<-rep(1,n)
  fitted <- as.numeric(X %*% beta)
  resid <- snd - fitted

  cluster <- as.character(cluster)
  ug <- unique(cluster)
  G <- length(ug)
  k <- ncol(X)
  if(G < 2L) {
    return(list(
      ok = FALSE,
      message = "Egger test needs at least two clusters for robust inference."
    ))
  }

  robust <- tryCatch(
    robust_se(
      data = data.frame(.cluster = cluster),
      clusterID = ".cluster",
      Psi = diag(1 / w, nrow = n),
      X = X,
      cov_b = bread,
      residuals = resid,
      robust_args = robust_args
    ),
    error = function(e) e
  )
  if(inherits(robust, "error")) {
    return(list(ok = FALSE, message = paste("Egger robust inference failed:", conditionMessage(robust))))
  }
  se_cr <- sqrt(pmax(diag(as.matrix(robust$vcov)), 0))

  stat <- beta[1L] / se_cr[1L]
  df <- robust$df[1L]
  p_value <- if(is.infinite(df)) {
    2 * stats::pnorm(abs(stat), lower.tail = FALSE)
  } else {
    2 * stats::pt(abs(stat), df = df, lower.tail = FALSE)
  }

  if(!is.finite(se_cr[1]) || se_cr[1]<=0 || is.na(df) || df<=0 || !is.finite(p_value))
    return(list(ok=FALSE,message="Egger inference requires a positive finite SE and valid reference degrees of freedom"))
  list(
    ok = TRUE,
    diagnostics = list(few_studies=G<10L,limited_se_variation=stats::sd(se)/mean(se)<1e-3,
      interpretation="Asymmetry can reflect heterogeneity or effect-SE coupling; assess effect-measure suitability."),
    model = "SND ~ 1 + mean_design / SE",
    coefficients = beta,
    design = X, vcov = as.matrix(robust$vcov),
    method = paste0("Egger-type small-study-effects regression with study-cluster robust SE (",
                    robust$type, ", ", robust$inference, ")"),
    intercept = beta[1L],
    intercept_se = se_cr[1L],
    slope = beta[2L],
    slope_se = se_cr[2L],
    statistic = stat,
    df = df,
    p_value = p_value,
    n_effects = n,
    n_clusters = G,
    robust = robust
  )
}

#' @export
summary.pub_bias <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  if(any(names(list(...)) %in% c("inference","test","robust_type","cluster","hksj_adjust")))
    stop("Coefficient inference overrides are not supported for this model family.")
  coef_tbl <- object[["coefficients"]]
  if(!is.null(coef_tbl)) {
    coef_tbl$estimate <- round(coef_tbl$estimate, digits)
    coef_tbl$std_error <- round(coef_tbl$std_error, digits)
    coef_tbl$z_value <- round(coef_tbl$z_value, digits)
    coef_tbl$p_value <- round(coef_tbl$p_value, digits)
  }

  selection_tbl <- data.frame(
    parameter = names(object[["selection"]]),
    estimate = round(as.numeric(object[["selection"]]), digits),
    stringsAsFactors = FALSE
  )

  weight_tbl <- object[["selection_weights"]]
  if(!is.null(weight_tbl)) {
    numeric_cols <- vapply(weight_tbl, is.numeric, logical(1L))
    weight_tbl[numeric_cols] <- lapply(weight_tbl[numeric_cols], round, digits = digits)
  }
  compare_tbl <- object[["adjusted_vs_unadjusted"]]
  if(!is.null(compare_tbl)) {
    numeric_cols <- vapply(compare_tbl, is.numeric, logical(1L))
    compare_tbl[numeric_cols] <- lapply(compare_tbl[numeric_cols], round, digits = digits)
  }

  structure(
    list(
      method = object[["method"]],
      structure = object[["structure"]],
      n_effects = object[["n_effects"]],
      n_studies = object[["n_studies"]],
      p_value_tail = object[["p_value_tail"]],
      convergence = object[["convergence"]],
      convergence_message = object[["convergence_message"]],
      objective = round(object[["objective"]], digits),
      optimization_diagnostics = object[["optimization_diagnostics"]],
      level = object[["level"]], covariance_mode = object[["covariance_mode"]],
      coefficients = coef_tbl,
      selection = selection_tbl,
      selection_weights = weight_tbl,
      adjusted_vs_unadjusted = compare_tbl,
      egger_test = object[["egger_test"]],
      adjusted_center = round(object[["adjusted_center"]], digits),
      standard_error_note = object[["standard_error_note"]]
    ),
    class = "summary.pub_bias"
  )
}

#' @export
print.summary.pub_bias <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("Publication Bias Model (MARS)\n")
  cat("Method:", x[["method"]], "\n")
  cat("Structure:", x[["structure"]], "\n")
  cat("Effects:", x[["n_effects"]], " | Studies:", x[["n_studies"]], "\n")
  cat("P-value tail:", x[["p_value_tail"]], "\n")
  cat("Convergence:", x[["convergence"]], "-", x[["convergence_message"]], "\n")
  cat("Objective:", format(x[["objective"]], digits = digits), "\n\n")

  diag <- x[["optimization_diagnostics"]]
  if(!is.null(diag)) {
    cat("Optimization starts:\n");print(diag$starts,row.names=FALSE)
    cat("Scaled gradient:",format(diag$scaled_gradient,digits=digits),"| Stationary:",diag$stationary,"\n")
    if(any(diag$extreme_parameters)) cat("Extreme optimizer parameters: inspect selection shape and identifiability.\n")
    if(isTRUE(diag$near_zero_tau)) cat("Estimated tau2 is near zero.\n")
  }
  cat("Covariance mode:",x[["covariance_mode"]],"\n")
  cat("Comparison interval level:",x[["level"]],"\n\n")
  cat("Selection Parameters:\n")
  print(x[["selection"]], row.names = FALSE)
  if(!is.null(x[["selection_weights"]]) && nrow(x[["selection_weights"]]) > 0) {
    weight_label <- switch(
      x[["method"]],
      beta_binomial = "Selection Weight Profile (relative bin weights):",
      "Selection Weight Profile (p-value grid):"
    )
    cat("\n", weight_label, "\n", sep = "")
    print(x[["selection_weights"]], row.names = FALSE)
  }

  cat("\nBias-Adjusted Coefficients:\n")
  print(x[["coefficients"]], row.names = FALSE)
  if(!is.null(x[["adjusted_vs_unadjusted"]]) && nrow(x[["adjusted_vs_unadjusted"]]) > 0) {
    cat("\nAdjusted vs Unadjusted Summary:\n")
    print(x[["adjusted_vs_unadjusted"]], row.names = FALSE)
  }
  egger <- x[["egger_test"]]
  if(is.list(egger) && isTRUE(egger$ok)) {
    cat("\nSmall-Study Effects Check (Egger-type):\n")
    if(isTRUE(egger$diagnostics$few_studies)) cat("Interpretation note: fewer than ten independent study clusters; asymmetry inference is fragile.\n")
    if(isTRUE(egger$diagnostics$limited_se_variation)) cat("Interpretation note: sampling SEs have little variation.\n")
    cat("Model:", egger$model, "\n")
    cat("Method:", egger$method, "\n")
    cat("Intercept:", round(egger$intercept, digits),
        "SE:", round(egger$intercept_se, digits),
        "t:", round(egger$statistic, digits),
        "df:", egger$df,
        "p:", round(egger$p_value, digits), "\n")
  } else if(is.list(egger) && !is.null(egger$message)) {
    cat("\nSmall-Study Effects Check (Egger-type):\n")
    cat("Unavailable -", egger$message, "\n")
  }
  if(!is.null(x[["standard_error_note"]])) {
    cat("\nSE note:\n")
    cat(x[["standard_error_note"]], "\n")
  }

  invisible(x)
}

#' Funnel Plot for Publication-Bias Models
#'
#' Draws a funnel directly from an ordinary mars fit, a pub_bias fit, or a
#' precomputed [trim_fill()] result. Selection fitting is not required.
#'
#' @param object Ordinary mars fit, pub_bias fit or mars_trimfill result. Network
#'   fits use [network_funnel_plot()].
#' @param y_axis One of \code{"se"} (standard error, default) or
#'   \code{"precision"}.
#' @param center adjusted uses the ordinary fitted intercept/reference prediction
#'   for mars, the selection-adjusted reference for pub_bias, or the augmented
#'   estimate when trim_fill=TRUE. References use predictor zero, and an intercept-
#'   free model gives zero. observed uses only observed studies' marginal inverse-
#'   sampling-variance mean; none omits the line. These are not row-specific
#'   moderator predictions or dependence-adjusted pooled means.
#' @param show_contours Logical; if \code{TRUE}, adds pseudo confidence contours.
#' @param contour_levels Numeric vector of contour levels (e.g., \code{c(0.90, 0.95)}).
#' @param point_cex Point size scaling.
#' @param point_col Point color.
#' @param xlab Label for x-axis.
#' @param ylab Optional y-axis label. If \code{NULL}, chosen from \code{y_axis}.
#' @param main Plot title.
#' @param center_line_col Center-line color.
#' @param contour_col Contour-line color.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#' @param trim_fill Logical; TRUE computes [trim_fill()] on the ordinary parent
#'   and plots observed plus hypothetical studies. It does not combine trim-and-fill
#'   with selection-adjusted effects. A precomputed mars_trimfill result always
#'   plots its augmented data; use its parent to omit or change the adjustment.
#' @param trim_fill_args Named controls passed to [trim_fill()], excluding object.
#'   Requires trim_fill=TRUE and cannot modify a precomputed result.
#' @param filled_pch,filled_col Symbol and border color for hypothetical studies;
#'   observed studies use solid circles in point_col. Default filled points are open.
#' @param show_legend Logical; add observed/imputed symbol labels with trim-and-fill.
#' @param ... Named graphics arguments passed to [graphics::plot()], overriding
#'   plotting defaults where supplied; axes limits can include imputed points.
#'
#' @details Pseudo contours are center plus/minus qnorm((1+level)/2)*sampling SE.
#'   They are descriptive sampling guides, omit heterogeneity and uncertainty in
#'   the center, and are not simultaneous intervals or null-significance contours.
#'   Raw effects with moderators or multiple outcomes can have different expected
#'   means; interpret their combined funnel cautiously or plot suitable strata.
#'   SE axes decrease upwards; precision axes increase upwards. Trim-and-fill is
#'   restricted to independent, intercept-only univariate models and preserves the
#'   parent's ML/REML or fixed heterogeneity convention. Filled effects reflect
#'   selected observed effects around a trimmed symmetry center and retain their
#'   variances. Filling is a sensitivity analysis, not recovery of missing studies.
#'   Without trimming, ordinary multilevel/multivariate raw funnels remain descriptive
#'   and do not display study-cluster-adjusted sampling uncertainty. See [trim_fill()]
#'   and [egger_test()] for assumptions, limitations and the independent test.
#' @return Invisibly returns plotted effect, se, fitted and imputed columns, plus
#'   source-row/study metadata with trim-and-fill. The trim_fill attribute stores
#'   its full sensitivity result (NULL for ordinary plots); center stores the
#'   actual guide center, including NA when omitted.
#'
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' funnel_plot(fit)
#' egger_test(fit)
#' funnel_plot(fit,trim_fill=TRUE,trim_fill_args=list(side="left"))
#' bias_fit <- publication_bias(fit)
#' funnel_plot(bias_fit)
#' }
#'
#' @export
funnel_plot <- function(object, ...) {
  UseMethod("funnel_plot")
}

#' @rdname funnel_plot
#' @export
funnel_plot.pub_bias <- function(object,
                                 y_axis = c("se", "precision"),
                                 center = c("adjusted", "observed", "none"),
                                 show_contours = TRUE,
                                 contour_levels = c(0.90, 0.95),
                                 point_cex = 0.9,
                                 point_col = "#1F4E79",
                                 xlab = "Effect size",
                                 ylab = NULL,
                                 main = "Funnel Plot",
                                 center_line_col = "gray40",
                                 contour_col = "gray65",
                                 main_adj = 0.5,
                                 main_line = NULL,
                                 trim_fill = FALSE, trim_fill_args = list(),
                                 filled_pch = 21, filled_col = "#C0392B",
                                 show_legend = TRUE,
                                 ...) {
  y_axis <- match.arg(y_axis)
  center <- match.arg(center)
  pb_flag(show_contours,"show_contours")
  pb_flag(trim_fill,"trim_fill");pb_flag(show_legend,"show_legend")
  pb_named_list(trim_fill_args,"trim_fill_args")
  trim_function<-get("trim_fill",mode="function")
  if(length(setdiff(names(trim_fill_args),setdiff(names(formals(trim_function)),"object")))) stop("Unsupported trim_fill_args")
  if(!is.numeric(contour_levels) || any(!is.finite(contour_levels) | contour_levels<=0 | contour_levels>=1)) stop("contour_levels must be finite values in (0,1)")

  dat <- object[["model_data"]]
  if(!is.data.frame(dat) || !all(c("effect", "se", "fitted") %in% names(dat))) {
    stop("pub_bias object does not contain the required model_data for funnel plotting.")
  }

  if(any(!is.finite(dat$effect)) || any(!is.finite(dat$se) | dat$se<=0)) stop("Funnel data require finite effects and positive SEs")
  sensitivity<-NULL
  if(trim_fill) {
    sensitivity<-if(!is.null(object$trim_fill_result)) object$trim_fill_result else
      do.call(trim_function,c(list(object=object$mars_object),trim_fill_args))
    dat<-sensitivity$data
    dat$fitted<-sensitivity$adjusted$estimate
  } else if(length(trim_fill_args)) stop("trim_fill_args requires trim_fill=TRUE")
  if(!"imputed"%in%names(dat)) dat$imputed<-FALSE
  x <- dat$effect
  se <- dat$se
  y <- if(y_axis == "se") se else 1 / se

  ylab_text <- if(!is.null(ylab)) {
    ylab
  } else if(y_axis == "se") {
    "Standard Error"
  } else {
    "Precision (1/SE)"
  }

  ylim <- if(y_axis == "se") rev(range(y, finite = TRUE)) else range(y, finite = TRUE)

  plot_args<-list(x=x,y=y,pch=ifelse(dat$imputed,filled_pch,19),cex=point_cex,
    col=ifelse(dat$imputed,filled_col,point_col),xlab=xlab,ylab=ylab_text,main="",ylim=ylim)
  dots<-list(...);pb_named_list(dots,"plot arguments")
  do.call(graphics::plot,utils::modifyList(plot_args,dots))
  title_args <- list(main = main, adj = main_adj)
  if(!is.null(main_line)) title_args$line <- main_line
  do.call(graphics::title, title_args)

  center_val <- switch(
    center,
    adjusted = if(trim_fill) sensitivity$adjusted$estimate else as.numeric(object[["adjusted_center"]]),
    observed = stats::weighted.mean(dat$effect[!dat$imputed], w = 1 / dat$se[!dat$imputed]^2, na.rm = TRUE),
    none = NA_real_
  )

  if(is.finite(center_val)) {
    graphics::abline(v = center_val, lty = 2, col = center_line_col)
  }

  if(show_contours && is.finite(center_val) && length(contour_levels) > 0) {
    lev <- contour_levels[is.finite(contour_levels) & contour_levels > 0 & contour_levels < 1]
    if(length(lev) > 0) {
      zvals <- stats::qnorm((1 + lev) / 2)
      y_seq <- seq(min(se, na.rm = TRUE), max(se, na.rm = TRUE), length.out = 80)
      for(zz in zvals) {
        x_left <- center_val - zz * y_seq
        x_right <- center_val + zz * y_seq
        if(y_axis == "se") {
          yy <- y_seq
        } else {
          yy <- 1 / y_seq
        }
        graphics::lines(x_left, yy, lty = 3, col = contour_col)
        graphics::lines(x_right, yy, lty = 3, col = contour_col)
      }
    }
  }

  if(trim_fill && show_legend) graphics::legend("topright",legend=c("Observed","Trim-and-fill imputed"),
    pch=c(19,filled_pch),col=c(point_col,filled_col),bty="n")
  attr(dat,"trim_fill")<-sensitivity
  attr(dat,"center")<-center_val
  invisible(dat)
}

#' @rdname funnel_plot
#' @export
funnel_plot.mars <- function(object,...) {
  parent<-pb_ordinary_parent(object);ex<-pb_extract_model_inputs(parent)
  proxy<-list(model_data=data.frame(effect=ex$yi,se=sqrt(ex$vi),fitted=drop(ex$X%*%as.numeric(parent$beta_r))),
    adjusted_center=pb_reference_prediction(as.numeric(parent$beta_r),colnames(ex$X)),mars_object=parent)
  funnel_plot.pub_bias(proxy,...)
}

#' @rdname funnel_plot
#' @export
funnel_plot.mars_trimfill <- function(object,trim_fill=TRUE,trim_fill_args=list(),...) {
  pb_flag(trim_fill,"trim_fill");pb_named_list(trim_fill_args,"trim_fill_args")
  if(!trim_fill || length(trim_fill_args)) stop("Use the parent fit to change or omit a precomputed trim-and-fill analysis")
  proxy<-list(model_data=transform(object$data,fitted=object$adjusted$estimate),
    adjusted_center=object$adjusted$estimate,mars_object=object$parent,trim_fill_result=object)
  funnel_plot.pub_bias(proxy,trim_fill=TRUE,...)
}

#' Selection-Function Plot for Publication-Bias Models
#'
#' Draws the estimated selection function (selection weight versus p-value)
#' from a fitted \code{pub_bias} object.
#'
#' @param object A fitted object returned by \code{\link{publication_bias}}.
#' @param normalize Logical; TRUE divides weights by the largest weight on the
#'   plotted grid or among bins. FALSE returns the beta kernel, logistic weight
#'   or beta-binomial shape weight directly. Scaling does not identify absolute
#'   publication probabilities. Normalized values can depend on the plotted grid.
#' @param p_grid Numeric vector of p-values where the selection function is
#'   evaluated for continuous methods.
#' @param line_col Line color used for continuous selection models.
#' @param line_lwd Line width used for continuous selection models.
#' @param bar_col Fill color used for bin bars when
#'   \code{method = "beta_binomial"}.
#' @param border_col Border color for bin bars.
#' @param xlab X-axis label.
#' @param ylab Optional y-axis label.
#' @param main Plot title.
#' @param main_adj Horizontal title alignment in \code{[0, 1]}.
#' @param main_line Optional title line. If \code{NULL}, default is used.
#' @param ... Additional arguments passed to \code{\link[graphics]{plot}}.
#'
#' @details The plot describes the assumed fitted selection shape. Neither a
#'   nonconstant curve nor an adjusted effect establishes publication bias. For
#'   nonconverged or unidentified fits, curves are candidate sensitivity shapes.
#'   Extreme unnormalized kernels can overflow; use normalize=TRUE to display
#'   their relative shape stably. Beta-binomial bars span the equal-width p bins.
#' @return Invisibly returns evaluated p/bin coordinates and weight_plot.
#'
#' @examples
#' \donttest{
#' fit <- mars(
#'   data = teacher_expectancy,
#'   studyID = "study",
#'   effectID = NULL,
#'   sample_size = NULL,
#'   formula = yi ~ 1,
#'   variance = "vi",
#'   varcov_type = "univariate",
#'   structure = "univariate"
#' )
#' bias_fit <- publication_bias(fit)
#' selection_plot(bias_fit)
#' }
#'
#' @export
selection_plot <- function(object, ...) {
  UseMethod("selection_plot")
}

#' @rdname selection_plot
#' @export
selection_plot.pub_bias <- function(object,
                                    normalize = TRUE,
                                    p_grid = seq(0.001, 0.999, length.out = 200),
                                    line_col = "#C0392B",
                                    line_lwd = 2,
                                    bar_col = "#F3A683",
                                    border_col = "#B23A2B",
                                    xlab = "P-value",
                                    ylab = NULL,
                                    main = "Estimated Selection Function",
                                    main_adj = 0.5,
                                    main_line = NULL,
                                    ...) {
  pb_flag(normalize,"normalize")
  method <- object[["method"]]
  selection <- object[["selection"]]

  if(!is.character(method) || length(method) != 1L || !is.list(object)) {
    stop("object must be a valid pub_bias fit.")
  }
  if(!is.numeric(p_grid) || length(p_grid) < 5L) {
    stop("p_grid must be a numeric vector with at least 5 points.")
  }
  p_grid <- p_grid[is.finite(p_grid)]
  p_grid <- p_grid[p_grid > 0 & p_grid < 1]
  p_grid <- sort(unique(p_grid))
  if(length(p_grid) < 5L) {
    stop("p_grid must contain at least 5 finite values strictly between 0 and 1.")
  }

  ylab_text <- if(!is.null(ylab)) ylab else {
    if(isTRUE(normalize)) "Relative selection weight" else "Selection weight"
  }

  if(method == "beta_binomial") {
    w_tbl <- object[["selection_weights"]]
    if(!is.data.frame(w_tbl) || !all(c("p_lower", "p_upper", "weight") %in% names(w_tbl))) {
      stop("pub_bias object does not contain the required beta-binomial selection_weights.")
    }
    dat <- w_tbl[, c("p_lower", "p_upper", "weight"), drop = FALSE]
    dat$weight_plot <- dat$weight
    if(isTRUE(normalize)) {
      dat$weight_plot <- dat$weight_plot / max(dat$weight_plot, na.rm = TRUE)
    }

    ylim <- c(0, max(dat$weight_plot, na.rm = TRUE) * 1.05)
    graphics::plot(
      NA_real_, NA_real_,
      xlim = c(0, 1),
      ylim = ylim,
      xlab = xlab,
      ylab = ylab_text,
      main = "",
      ...
    )
    title_args <- list(main = main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    graphics::rect(
      xleft = dat$p_lower,
      ybottom = 0,
      xright = dat$p_upper,
      ytop = dat$weight_plot,
      col = bar_col,
      border = border_col
    )
    invisible(dat)
  } else {
    if(method == "logistic_selection") {
      alpha <- as.numeric(selection[["logit_intercept"]])
      beta_shape <- as.numeric(selection[["logit_slope"]])
    } else {
      alpha <- as.numeric(selection[["alpha"]])
      beta_shape <- as.numeric(selection[["beta"]])
    }
    if(!is.finite(alpha) || !is.finite(beta_shape)) {
      stop("pub_bias object does not contain valid selection parameters for plotting.")
    }

    p_value_min <- object[["p_value_min"]]
    if(is.null(p_value_min)) {
      p_value_min <- if(method == "beta_selection") 1e-5 else 1e-12
    }

    w <- if(normalize) pb_relative_selection_weight(
      p = p_grid,
      method = method,
      alpha = alpha,
      beta_shape = beta_shape,
      n_bins = as.integer(selection[["n_bins"]]),
      p_value_min = p_value_min
    )
    else pb_selection_weight(p_grid,method,alpha,beta_shape,p_value_min=p_value_min)
    dat <- data.frame(p_value = p_grid, weight = w, stringsAsFactors = FALSE)
    dat$weight_plot <- dat$weight
    if(isTRUE(normalize)) {
      dat$weight_plot <- dat$weight_plot / max(dat$weight_plot, na.rm = TRUE)
    }

    graphics::plot(
      dat$p_value, dat$weight_plot,
      type = "l",
      lwd = line_lwd,
      col = line_col,
      xlab = xlab,
      ylab = ylab_text,
      main = "",
      ...
    )
    title_args <- list(main = main, adj = main_adj)
    if(!is.null(main_line)) title_args$line <- main_line
    do.call(graphics::title, title_args)
    invisible(dat)
  }
}

#' @rdname selection_plot
#' @param x A fitted object returned by `publication_bias()`.
#' @param type Plot type: `"funnel"` or `"selection"`.
#' @param ... Additional arguments passed to `funnel_plot()` or `selection_plot()`.
#' @export
plot.pub_bias <- function(x, type = c("funnel", "selection"), ...) {
  type <- match.arg(type)
  if(type == "funnel") {
    return(funnel_plot(x, ...))
  }
  selection_plot(x, ...)
}


pb_scalar <- function(value,name,lower=-Inf,upper=Inf,strict=FALSE,integer=FALSE) {
  if(!is.numeric(value) || length(value)!=1L || !is.finite(value) ||
     (if(strict) value<=lower || value>=upper else value<lower || value>upper) ||
     (integer && value!=floor(value))) stop(name," must be a finite scalar within its allowed range",if(integer) " and an integer" else "")
  invisible(value)
}
pb_flag <- function(value,name) {
  if(!is.logical(value) || length(value)!=1L || is.na(value)) stop(name," must be TRUE or FALSE")
}
pb_named_list <- function(value,name) {
  if(!is.list(value) || (length(value) && (is.null(names(value)) || anyNA(names(value)) ||
      any(!nzchar(names(value))) || anyDuplicated(names(value))))) stop(name," must be a uniquely named list")
}
pb_integration_control <- function(control=list()) {
  pb_named_list(control,"integration_control")
  defaults <- list(rel_tol=1e-10,bivariate_rel_tol=1e-9,subdivisions=1000L,bivariate_subdivisions=500L)
  if(length(setdiff(names(control),names(defaults)))) stop("Unknown integration_control: ",paste(setdiff(names(control),names(defaults)),collapse=", "))
  out <- utils::modifyList(defaults,control,keep.null=TRUE)
  for(nm in c("rel_tol","bivariate_rel_tol")) pb_scalar(out[[nm]],paste0("integration_control$",nm),0,1,strict=TRUE)
  for(nm in c("subdivisions","bivariate_subdivisions")) pb_scalar(out[[nm]],paste0("integration_control$",nm),1,integer=TRUE)
  out
}
