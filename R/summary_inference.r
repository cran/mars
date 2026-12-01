# Inference on a copy of a fit. No refitting or resampling is performed here.
mars_validate_inference_level <- function(level) {
  if(!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between zero and one.")
}

mars_inference_test <- function(test) {
  if(is.null(test)) return(NULL)
  if(!is.character(test) || length(test) != 1L || is.na(test)) stop("test must name one inference method.")
  key <- tolower(test)
  choices <- c(z="z", t="t", satterthwaite="Satterthwaite", hksj="hksj",
               knha="hksj", `naive-t`="naive-t", `naive-tp`="naive-tp")
  if(!key %in% names(choices)) stop("test must be z, t, Satterthwaite, hksj, naive-t, or naive-tp.")
  unname(choices[key])
}

# Delta-method Satterthwaite approximation using expected ML/REML information.
# D contains derivatives of the TOTAL observation covariance with respect to
# free covariance coordinates. C is conditional GLS coefficient covariance.
mars_model_satterthwaite <- function(X, W, derivatives, estimator, contrasts = diag(ncol(X))) {
  C <- chol2inv(chol(crossprod(X, W %*% X)))
  P <- if(estimator == "REML") W - W %*% X %*% C %*% t(X) %*% W else W
  PD <- lapply(derivatives, function(D) P %*% D)
  info <- outer(seq_along(PD), seq_along(PD), Vectorize(function(i,j) .5 * sum(PD[[i]] * t(PD[[j]]))))
  if(!length(info) || any(!is.finite(info)) || any(diag(info) <= 0))
    stop("Model-based Satterthwaite requires identifiable covariance parameters.")
  scale <- sqrt(diag(info))
  R <- tryCatch(chol(info / outer(scale,scale)), error=function(e) NULL)
  if(is.null(R) || rcond(info / outer(scale,scale)) < 1e-10)
    stop("Model-based Satterthwaite covariance information is singular or ill-conditioned.")
  Vtheta <- chol2inv(R) / outer(scale,scale)
  B <- W %*% X %*% C %*% t(contrasts)
  gradients <- vapply(derivatives, function(D) colSums(B * (D %*% B)), numeric(nrow(contrasts)))
  gradients <- matrix(gradients, nrow=nrow(contrasts))
  variance <- diag(contrasts %*% C %*% t(contrasts))
  variance_of_variance <- rowSums((gradients %*% Vtheta) * gradients)
  df <- 2 * variance^2 / variance_of_variance
  if(any(!is.finite(df) | df <= 0)) stop("Model-based Satterthwaite degrees of freedom are unavailable.")
  list(df=df, information=info, covariance_parameters=Vtheta,
       gradients=gradients, approximation="Expected-information delta-method Satterthwaite")
}

mars_covariance_derivatives <- function(object) {
  if(!is.null(object$scale_formula)) stop("Model-based Satterthwaite is not supported for location-scale models.")
  if(isTRUE(object$fixed_tau2) || !object$estimator %in% c("MLE","REML"))
    stop("Model-based Satterthwaite requires estimated heterogeneity in an ML or REML fit.")
  mars_check_convergence(object, "stop")
  qf <- object$q_f; qr <- object$q_r
  par <- object$optim_values$par
  if(is.null(qf) || is.null(qr) || is.null(par) || length(par) <= qf || is.null(object$Ss) || is.null(object$yID))
    stop("The fit does not retain the covariance information needed for model-based Satterthwaite.")
  bounds <- params_helper(qf, qr, structure=object$structure)
  idx <- seq.int(qf+1L,length(par))
  if(any(par[idx]-bounds$lower[idx] <= 1e-7*pmax(1,abs(par[idx]))) ||
     any(bounds$upper[idx]-par[idx] <= 1e-7*pmax(1,abs(par[idx]))))
    stop("Model-based Satterthwaite requires an interior heterogeneity estimate; a parameter is on a boundary.")
  Tau <- object$est_values$Tau
  if(any(!is.finite(Tau)) || min(eigen(as.matrix(Tau),symmetric=TRUE,only.values=TRUE)$values) <= 1e-8)
    stop("Model-based Satterthwaite requires an interior positive-definite heterogeneity covariance.")
  Z <- if(object$structure == "multilevel") {
    chunks <- parse_formula(object$formula)
    Z_matrix_structured_general(parse_randomeffect(chunks$randomeffect), data=object$data)
  } else NULL
  covariance <- function(parameters) inverse_psi(object$Ss,
    correlation_export(parameters,q_f=qf,q_r=qr,structure=object$structure),
    num_studies=length(object$Ss),yID=object$yID,Z_list=Z,
    structure=object$structure,inverse=FALSE)
  V <- as.matrix(covariance(par))
  W <- as.matrix(object$weight_matrix)
  if(!isTRUE(all.equal(V %*% W,diag(nrow(W)),tolerance=1e-6,check.attributes=FALSE)))
    stop("Reconstructed covariance does not match the fit; this model is unsupported for model-based Satterthwaite.")
  lapply(idx,function(j) {
    h <- .Machine$double.eps^(1/3)*max(1,abs(par[j]))
    h <- min(h,(par[j]-bounds$lower[j])/4,(bounds$upper[j]-par[j])/4)
    hi <- lo <- par; hi[j] <- hi[j]+h; lo[j] <- lo[j]-h
    (as.matrix(covariance(hi))-as.matrix(covariance(lo)))/(2*h)
  })
}

mars_summary_robust <- function(object, robust_type=NULL, cluster=NULL, test=NULL, level=.95) {
  old <- object$robust
  if(is.null(cluster)) cluster <- old$cluster
  if(is.null(cluster)) stop("Robust inference requires stored clustering information or an explicit cluster column name.")
  if(!is.null(object$scale_formula)) stop("Summary robust overrides are not supported for location-scale models.")
  args <- list(type=if(is.null(robust_type)) if(is.null(old)) "CR2" else old$type else robust_type,
               inference=if(is.null(test)) if(is.null(old)) "Satterthwaite" else old$inference else if(test=="t") "naive-t" else test,
               level=level, fallback="error")
  W <- as.matrix(object$weight_matrix)
  X <- as.matrix(object$design_matrix)
  if(is.null(object$residuals) || !identical(dim(W),rep(nrow(X),2L)))
    stop("Fit does not retain aligned residuals and covariance for robust inference.")
  # Clusters must contain, rather than split, dependent observation blocks.
  if(!is.character(cluster) || length(cluster)!=1L || !cluster %in% names(object$data))
    stop("cluster must name one column in the fitted analysis data.")
  ids <- as.character(object$data[[cluster]])
  if(anyNA(ids)) stop("cluster contains missing values.")
  between <- outer(ids,ids,`!=`)
  if(any(abs(W[between]) > 1e-8*max(abs(W))))
    stop("The requested clusters split dependent observations; choose independent clusters.")
  C <- chol2inv(chol(crossprod(X,W %*% X)))
  robust_se(object$data,cluster,Psi=solve(W),X=X,cov_b=C,
            residuals=object$residuals,robust_args=args)
}

mars_inference_table <- function(beta, V, df, level) {
  if(length(df)!=length(beta) || anyNA(df) || any(df<=0))
    stop("Selected inference has unavailable or non-positive degrees of freedom.")
  se <- sqrt(pmax(0,diag(V)))
  statistic <- as.numeric(beta)/se
  critical <- stats::qt((1+level)/2,df)
  data.frame(attribute=names(beta), estimate=as.numeric(beta), SE=se,
    statistic=statistic,df=df,p_value=2*stats::pt(abs(statistic),df,lower.tail=FALSE),
    lower=as.numeric(beta)-critical*se,upper=as.numeric(beta)+critical*se,row.names=NULL)
}

mars_coefficient_inference <- function(object, inference=NULL, test=NULL, robust_type=NULL,
                                      hksj_adjust=NULL, cluster=NULL, level=.95,
                                      vcov_method=NULL, contrasts=NULL) {
  mars_validate_inference_level(level)
  if(identical(object$estimator,"LASSO")) stop("Coefficient inference overrides are unsupported for penalized fits.")
  test <- mars_inference_test(test)
  if(is.null(inference)) inference <- if(!is.null(robust_type) || !is.null(cluster)) "robust" else "model"
  inference <- match.arg(inference,c("model","robust"))
  beta <- mars_fixed_coefficients(object)
  X <- as.matrix(object$design_matrix); p <- ncol(X); n <- nrow(X)
  if(is.null(contrasts)) contrasts <- diag(p)
  if(!is.matrix(contrasts) || !is.numeric(contrasts) || ncol(contrasts)!=p || any(!is.finite(contrasts)))
    stop("contrasts must be a finite numeric matrix with one column per coefficient.")
  if(is.null(rownames(contrasts))) rownames(contrasts) <- if(identical(contrasts,diag(p))) names(beta) else paste0("contrast",seq_len(nrow(contrasts)))
  approximation <- NULL; adjustment <- 1
  if(inference=="robust") {
    if(!is.null(vcov_method) || !is.null(hksj_adjust)) stop("Robust inference cannot be combined with vcov_method or hksj_adjust.")
    if(identical(test,"hksj")) stop("Hartung-Knapp cannot be combined with robust inference.")
    robust <- mars_summary_robust(object,robust_type,cluster,test,level)
    V <- as.matrix(robust$vcov); test <- robust$inference
    df <- robust_df_for_contrasts(robust$internals,contrasts,test,robust$n_clusters,p)
    covariance <- robust$type
  } else {
    if(!is.null(robust_type) || !is.null(cluster)) stop("robust_type and cluster require inference='robust'.")
    if(is.null(test)) test <- "z"
    selected <- mars_select_vcov(object,vcov_method)
    V <- as.matrix(selected$varcov_beta); covariance <- selected$vcov_method
    if(test %in% c("naive-t","naive-tp")) stop("naive-t and naive-tp are robust tests; use test='t' for eligible univariate model inference.")
    if(!is.null(hksj_adjust) && test!="hksj") stop("hksj_adjust requires test='hksj'.")
    if(test %in% c("t","hksj")) {
      if(!identical(object$structure,"univariate") || !is.null(object$scale_formula) ||
         anyDuplicated(object$data[[object$study_id]]))
        stop("Model t and Hartung-Knapp inference require an independent univariate model without a scale formula.")
      if(qr(X)$rank!=p || n<=p) stop("Positive residual degrees of freedom and a full-rank design are required.")
    }
    df <- rep(Inf,nrow(contrasts))
    if(test=="t") df[] <- n-p
    if(test=="hksj") {
      if(!object$estimator %in% c("MLE","REML") || isTRUE(object$fixed_tau2))
        stop("Hartung-Knapp requires an ML or REML fit with estimated heterogeneity.")
      if(covariance!="gls") stop("Hartung-Knapp requires GLS model covariance, not observed information.")
      mars_check_convergence(object,"stop")
      W <- as.matrix(object$weight_matrix)
      if(any(abs(W[row(W)!=col(W)]) > 1e-10*max(abs(W)))) stop("Hartung-Knapp requires independent sampling errors.")
      C <- chol2inv(chol(crossprod(X,W %*% X)))
      if(!isTRUE(all.equal(V,C,check.attributes=FALSE,tolerance=1e-6))) stop("Hartung-Knapp requires matched inverse-variance GLS weights.")
      residual <- as.numeric(object$residuals)
      adjustment <- as.numeric(crossprod(residual,W %*% residual))/(n-p)
      if(!is.finite(adjustment) || adjustment<0) stop("Hartung-Knapp residual scale is unavailable.")
      hksj_adjust <- if(is.null(hksj_adjust)) "standard" else match.arg(hksj_adjust,c("standard","modified"))
      if(hksj_adjust=="modified") adjustment <- max(1,adjustment)
      V <- V*adjustment; df[] <- n-p
    }
    if(test=="Satterthwaite") {
      if(covariance!="gls") stop("Model-based Satterthwaite requires GLS covariance, not observed information.")
      approx <- mars_model_satterthwaite(X,as.matrix(object$weight_matrix),
        mars_covariance_derivatives(object),object$estimator,contrasts)
      df <- approx$df; approximation <- approx$approximation
    }
  }
  estimates <- as.numeric(contrasts %*% beta); names(estimates) <- rownames(contrasts)
  outV <- contrasts %*% V %*% t(contrasts)
  tab <- mars_inference_table(estimates,outV,df,level)
  list(table=tab,vcov=outV,inference=inference,test=test,covariance=covariance,
       level=level,adjustment=adjustment,hksj_adjust=hksj_adjust,approximation=approximation,
       scope="Coefficient/contrast inference only; heterogeneity, scale, prediction and model-fit tests are unchanged.")
}

# Network kernels are already derivatives in linear variance coordinates.
nma_satterthwaite_derivatives <- function(object) {
  f <- object$fit
  if(isTRUE(f$fixed_covariance) || object$heterogeneity=="none")
    stop("Model-based Satterthwaite requires estimated network heterogeneity.")
  if(f$convergence!=0 || any(f$boundary))
    stop("Model-based Satterthwaite requires a converged interior network fit.")
  n <- nrow(f$design_matrix)
  if(is.null(f$Omega)) return(lapply(f$kernels,function(blocks) {
    D <- matrix(0,n,n)
    for(j in seq_along(f$blocks)) D[f$blocks[[j]],f$blocks[[j]]] <- blocks[[j]]
    D
  }))
  ij <- which(lower.tri(f$Omega,diag=TRUE),arr.ind=TRUE)
  lapply(seq_len(nrow(ij)),function(j) {
    E <- matrix(0,nrow(f$Omega),ncol(f$Omega)); E[ij[j,1],ij[j,2]] <- E[ij[j,2],ij[j,1]] <- 1
    D <- matrix(0,n,n)
    for(ii in f$blocks) D[ii,ii] <- f$Z[ii,,drop=FALSE] %*% E %*% t(f$Z[ii,,drop=FALSE])
    D
  })
}

nma_summary_inference <- function(object,inference=NULL,test=NULL,robust_type=NULL,
                                  hksj_adjust=NULL,cluster=NULL,level=NULL) {
  if(is.null(level)) level <- object$ci_level
  mars_validate_inference_level(level)
  if(!is.null(hksj_adjust)) stop("Hartung-Knapp is not supported for network models.")
  test <- mars_inference_test(test)
  if(is.null(inference)) inference <- if(!is.null(robust_type) || !is.null(cluster)) "robust" else
    if(object$inference=="model") "model" else "robust"
  inference <- match.arg(inference,c("model","robust"))
  if(identical(test,"t") && inference=="robust") test <- "naive-t"
  if(!is.null(test) && test %in% c("t","hksj")) stop("Network inference supports z or Satterthwaite, and robust naive-t/naive-tp; HKSJ and model t are unsupported.")
  f <- object$fit; X <- f$design_matrix; W <- f$W
  C <- f$model_vcov
  approximation <- NULL
  if(inference=="model") {
    if(!is.null(robust_type) || !is.null(cluster)) stop("robust_type and cluster require inference='robust'.")
    if(is.null(test)) test <- "z"
    if(!test %in% c("z","Satterthwaite")) stop("Unsupported model-based network test.")
    V <- C; covariance <- "gls"
    D <- if(test=="Satterthwaite") nma_satterthwaite_derivatives(object) else NULL
    dfs <- function(L) if(test=="z") rep(Inf,nrow(L)) else
      mars_model_satterthwaite(X,W,D,f$estimator,L)$df
    if(test=="Satterthwaite") approximation <- "Expected-information delta-method Satterthwaite"
  } else {
    if(is.null(test)) test <- if(object$inference=="model") "Satterthwaite" else "naive-t"
    if(is.null(robust_type)) robust_type <- if(object$inference=="model") "CR2" else "CR1"
    data <- f$data
    # The fitted contrast data always store study_id in analysis order.
    if(is.null(cluster)) cluster <- "study_id"
    adapter <- list(data=data,weight_matrix=W,design_matrix=X,residuals=f$residuals)
    robust <- mars_summary_robust(adapter,robust_type,cluster,test,level)
    V <- robust$vcov; covariance <- robust$type; test <- robust$inference
    dfs <- function(L) robust_df_for_contrasts(robust$internals,L,test,robust$n_clusters,ncol(X))
  }
  beta <- stats::setNames(as.numeric(f$beta),colnames(X))
  coefficient_table <- mars_inference_table(beta,V,dfs(diag(ncol(X))),level)
  nd <- object$effects[,c("treatment_1","treatment_2",object$spec$stratum_cols),drop=FALSE]
  for(nm in object$spec$moderators) nd[[nm]] <- 0
  L <- nma_coherent_design(nd,"treatment_1","treatment_2",object$spec)$X
  effects <- mars_inference_table(stats::setNames(as.numeric(L %*% beta),seq_len(nrow(L))),
    L %*% V %*% t(L),dfs(L),level)
  object$fit_coefficients$std_error <- coefficient_table$SE
  object$fit_coefficients$df <- coefficient_table$df
  object$fit_coefficients$z_value <- coefficient_table$statistic
  object$fit_coefficients$p_value <- coefficient_table$p_value
  object$fit_coefficients$se_source <- paste(inference,covariance,test,sep="_")
  for(pair in list(c("total_se","SE"),c("total_df","df"),c("total_ci_lower","lower"),
                   c("total_ci_upper","upper"),c("total_p_value","p_value")))
    object$effects[[pair[1]]] <- effects[[pair[2]]]
  object$effects$total_p_adjusted <- stats::p.adjust(effects$p_value,method=object$adjustment$method,n=nrow(effects))
  object$summary_inference <- list(inference=inference,test=test,covariance=covariance,level=level,
    approximation=approximation,coefficients=coefficient_table,contrasts=effects,vcov=V,
    scope="Summary overrides affect basic coefficients and total treatment contrasts only; direct/indirect, heterogeneity, diagnostic, prediction and ranking results retain the fitted settings.")
  object
}

#' Coefficient inference options in mars
#'
#' @description
#' Summary-time choices select inference for mean coefficients without changing
#' estimates, variance components or the original fit. Use matching options in
#' `confint()` to obtain the same ordinary or network coefficient intervals.
#'
#' @section Model compatibility:
#' The table concerns explicit summary-time overrides, not every inference
#' method available when fitting a model. Yes means supported subject to the
#' requirements below; it does not guarantee estimability for every dataset.
#'
#' \tabular{llllll}{
#' Model/workflow \tab Model z \tab Model t \tab HKSJ \tab Model Satterthwaite \tab Robust tests \cr
#' Independent univariate \tab Yes \tab Yes \tab Yes \tab Yes \tab Yes \cr
#' Dependent univariate \tab Yes \tab No \tab No \tab If covariance is reconstructible \tab Yes \cr
#' Multivariate/correlation synthesis \tab Yes \tab No \tab No \tab Yes \tab Yes \cr
#' Multilevel \tab Yes \tab No \tab No \tab Yes \tab Yes \cr
#' Location-scale \tab Yes \tab No \tab No \tab No \tab No summary override \cr
#' Coherent network, including repeated networks \tab Yes \tab No \tab No \tab Yes \tab Yes \cr
#' Repeated-effects (mars_repeated) \tab Yes \tab No \tab No \tab Common heterogeneity only \tab Yes \cr
#' MASMR / HSMD \tab Inherit \tab Inherit \tab Inherit \tab Inherit \tab Inherit \cr
#' Selection, LASSO, forest, downstream path/factor \tab No override \tab No \tab No \tab No \tab No override \cr
#' }
#'
#' Model t requires one observation per study, a full-rank mean design and
#' positive n-p residual df. HKSJ additionally requires ML/REML-estimated
#' constant heterogeneity and matched inverse-variance GLS covariance; it
#' excludes common-effect and user-fixed tau2 fits. A zero estimated variance
#' does not itself exclude HKSJ.
#'
#' Model-based Satterthwaite requires estimated, interior, identifiable
#' heterogeneity and conditional GLS covariance. Common-effect/none and
#' user-fixed heterogeneity, active variance boundaries, nonconvergence and
#' singular covariance information are excluded. Ordinary fits must retain
#' their sampling covariance, outcome indices, design and covariance parameters.
#' Correlation synthesis means inference on fitted pooled coefficients, not
#' automatic Satterthwaite tests for a subsequent path or factor model.
#'
#' Robust overrides require retained aligned design, residuals and covariance,
#' independent clusters, an estimable sandwich adjustment and positive df.
#' These conditions also apply to common-effect or user-fixed-heterogeneity
#' fits: retaining a model class alone is not enough. An explicit cluster
#' cannot split observations that are dependent in the working covariance.
#' Location-scale fits retain their usual summaries, including stored robust
#' results where available; selecting a new robust summary override is unsupported.
#' MASMR and HSMD check each underlying fitted model separately.
#'
#' @section Argument combinations:
#' \describe{
#'   \item{inference}{Use model for model covariance or robust for sandwich
#'     inference. Ordinary summary defaults retain the existing tables;
#'     explicit selections return one selected coefficient table.}
#'   \item{test}{Model z is normal Wald inference. Model t is restricted to
#'     eligible independent univariate fits. Model Satterthwaite uses expected
#'     covariance-parameter information; robust Satterthwaite uses cluster
#'     influences. Robust z, naive-t (clusters minus one df) and naive-tp
#'     (clusters minus coefficients df) are available; robust t aliases naive-t.
#'     HKSJ/knha is model-only and follows the compatibility table.}
#'   \item{vcov_method}{Ordinary summary/confint model-covariance selection:
#'     gls or observed. Observed requires a valid interior ML fit. HKSJ and
#'     model Satterthwaite require gls. Do not combine vcov_method with robust
#'     inference. Network and repeated-effects summaries do not accept it.}
#'   \item{robust_type and cluster}{For robust inference only. Covariance
#'     types are CR0, CR1, CR1p, CR1S, CR2 and CR3. An ordinary fit uses its
#'     stored robust type/cluster when available; otherwise supply cluster,
#'     and the covariance defaults to CR2. Networks and repeated-effects
#'     models default to study clustering. A network fit already using CR1
#'     retains CR1 and naive-t unless explicitly overridden.}
#'   \item{hksj_adjust}{Only with model HKSJ for eligible independent
#'     univariate fits: standard or modified. Unsupported on network and
#'     repeated-effects models; it is not a robust covariance adjustment.}
#'   \item{level}{Pointwise coefficient confidence level. Network summaries
#'     also update total treatment-contrast confidence intervals. This does
#'     not set prediction coverage, simultaneous coverage or resampling coverage.}
#' }
#'
#' @details
#' Ordinary [mars()] fits support normal model inference and cluster-robust
#' inference with explicit covariance and df choices. Standard and modified HKSJ
#' are restricted to independent univariate ML/REML fits with estimated constant
#' heterogeneity and inverse-variance GLS weights. Model `test='t'` uses n-p df
#' without rescaling covariance. HKSJ rescales covariance by \eqn{Q_{\mathrm{res}}/(n-p)}{Q_residual/(n-p)}.
#' `hksj_adjust='modified'` uses \eqn{\max(1,Q_{\mathrm{res}}/(n-p))}{max(1, Q_residual/(n-p))}.
#'
#' Model-based `test='Satterthwaite'` uses expected covariance-parameter
#' information, not the inverse joint observed Hessian. For ML this information
#' is \eqn{I_{ab}=\mathrm{tr}(WD_a WD_b)/2}{I_ab = tr(W D_a W D_b)/2}. For REML, replace \eqn{W} by
#' \eqn{P=W-WX(X'WX)^{-1}X'W}. Here \eqn{D_a} denotes a derivative of the total
#' observation covariance. For contrast variance v and its covariance-parameter
#' gradient \eqn{g}, \eqn{\mathrm{df}=2v^2/(g'I^{-1}g)}{df = 2v^2/(g' I^(-1) g)}. Covariance derivatives for ordinary
#' fits are evaluated numerically in the fitted covariance coordinates;
#' network and repeated-effects models use their analytic variance kernels.
#' Singular information and variance boundaries produce errors, not repaired
#' or substituted approximations. Scale models are excluded from these overrides.
#'
#' Cluster-robust Satterthwaite is a different calculation using cluster
#' influence contributions and the selected sandwich adjustment. `CR2` and
#' `CR3` must be estimable; summary overrides do not silently fall back.
#' Use `cluster` only for independent units that contain all dependent rows.
#' A stored robust fit supplies its existing cluster and covariance type.
#'
#' [network_meta_coherent()] and [mars_repeated()] summaries support model
#' normal/Satterthwaite and robust inference, but not HKSJ or residual-df model t.
#' Network overrides update only basic coefficients and total treatment
#' contrasts (including the fitted p-value adjustment). Direct/indirect tests,
#' diagnostic tests, rankings and predictions retain their fitted calculations.
#' [masmr()] stage summaries and [hsmd()] underlying models inherit ordinary
#' options; stored MASMR substantive joint tests and benchmark uncertainty
#' are not recalculated. Selection models, penalized models, forests and
#' downstream path/factor models do not support these coefficient overrides.
#'
#' Summary options do not launch bootstrap, jackknife or permutation fitting.
#' Use [mars_alt_estimation()] or explicit replicate functions and summarize
#' their returned results. Jackknife omission ranges remain sensitivity
#' descriptions rather than sampling confidence intervals.
#'
#' @examples
#' fit <- mars(school, formula=effect~1, studyID="study", variance="var",
#'             varcov_type="univariate", structure="univariate")
#' summary(fit, inference="model", test="hksj", hksj_adjust="modified")
#' summary(fit, inference="model", test="Satterthwaite")
#' summary(fit, inference="robust", cluster="district", robust_type="CR2",
#'         test="Satterthwaite")
#' confint(fit, inference="model", test="hksj", hksj_adjust="modified")
#' @references
#' Hedges, L. V., Tipton, E., and Johnson, M. C. (2010). Robust variance
#' estimation in meta-regression with dependent effect size estimates.
#' *Research Synthesis Methods*, 1(1), 39--65. \doi{10.1002/jrsm.5}.
#'
#' Tipton, E. (2015). Small sample adjustments for robust variance estimation
#' with meta-regression. *Psychological Methods*, 20(3), 375--393.
#' \doi{10.1037/met0000011}.
#'
#' Pustejovsky, J. E., and Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed
#' effects models. *Journal of Business & Economic Statistics*, 36(4),
#' 672--683. \doi{10.1080/07350015.2016.1247004}.
#'
#' Sidik, K., and Jonkman, J. N. (2002). A simple confidence interval for
#' meta-analysis. *Statistics in Medicine*, 21(21), 3153--3159.
#' \doi{10.1002/sim.1262}.
#'
#' Knapp, G., and Hartung, J. (2003). Improved tests for a random effects
#' meta-regression with a single covariate. *Statistics in Medicine*, 22(17),
#' 2693--2710. \doi{10.1002/sim.1482}.
#'
#' Röver, C., Knapp, G., and Friede, T. (2015). Hartung-Knapp-Sidik-Jonkman
#' approach and its modification for random-effects meta-analysis with few
#' studies. *BMC Medical Research Methodology*, 15, 99.
#' \doi{10.1186/s12874-015-0091-1}.
#' @seealso [summary.mars()], [summary.mars_repeated()], [network_model_summary]
#' @name mars_inference_options
NULL
