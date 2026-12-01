#' Penalized Meta-Regression with Study-Grouped Cross-Validation
#'
#' Fits univariate, nested multilevel or multivariate meta-regression with an
#' L1 penalty on moderator coefficients and unpenalized mean baselines.
#'
#' @param data Data frame of effect estimates, sampling inputs and moderators.
#' @param studyID Column naming independent studies or the outermost multilevel group.
#' @param formula Two-sided univariate/multilevel formula. One additive nested
#'   random-intercept term is supported for multilevel fits; random slopes and
#'   crossed terms are unsupported. Parenthesized predictors and response expressions
#'   are preserved. Specify predictors explicitly rather than using a dot formula.
#' @param variance Sampling variance column for formula inputs.
#' @param structure univariate or multilevel for formula inputs; multivariate is
#'   inferred for effect-size inputs.
#' @param effectID Effect ID column for long-form SMD inputs. Correlation inputs
#'   generate canonical pair IDs and do not require this argument.
#' @param sample_size Sample-size column for multivariate inputs.
#' @param effectsize_type cor or smd for multivariate inputs.
#' @param variable_names Complete pair-named correlation columns for wide input.
#' @param effectsize_name Effect estimate column for long-form SMD input.
#' @param varcov_type Sampling-covariance type. Defaults to univariate/multilevel
#'   for formula inputs and weighted for correlations. Specify a valid SMD type
#'   explicitly. Sampling covariance must be positive definite.
#' @param multivariate_covs Explicit one-sided moderator formula for multivariate input.
#' @param outcome_specific FALSE fits common moderator slopes across outcomes;
#'   TRUE fits separate penalized slopes by outcome, retaining unpenalized baselines.
#' @param lambda_grid Distinct finite nonnegative penalties. The default grid is
#'   fixed in advance, not computed from held-out outcomes. Fits run in descending
#'   order with warm starts. Expand the grid if selection reaches an endpoint.
#' @param folds Number of study/group cross-validation folds, at least three and
#'   no greater than independent groups. Each training fold refits all preprocessing
#'   and variance components. Use NULL with selection='fixed' to skip tuning.
#' @param selection min minimizes mean held-out Gaussian negative log likelihood;
#'   1se chooses the largest penalty within one fold-score standard error of the
#'   minimum. Exact min-score ties prefer the largest lambda. fixed uses lambda
#'   directly and skips cross-validation.
#' @param lambda Explicit penalty with selection='fixed'.
#' @param penalty_factor Optional nonnegative weights for fixed design columns,
#'   preferably named. Unspecified moderator weights are one; baseline weights
#'   are always zero. No rescaling of penalty factors is performed.
#' @param standardize TRUE centers and scales nonbaseline design columns using
#'   training-fold sample standard deviations. Encoded categorical contrasts and
#'   interaction columns are scaled individually. Baselines remain unscaled;
#'   no centering occurs in an explicitly intercept-free formula.
#' @param heterogeneity estimate fits nonnegative ML variance components; none
#'   fixes all components at zero, yielding penalized sampling-covariance GLS.
#' @param prediction_scale Correlation fits use fisher_z by default, with \eqn{\operatorname{atanh}(r)}{atanh(r)}
#'   and delta covariance \eqn{JSJ^T}. Predictions return \eqn{\tanh(\hat z)}{tanh(fitted working location)}.
#'   raw fits r directly and can extrapolate beyond correlation bounds.
#' @param missing remove drops incomplete required records (whole matrices for
#'   wide correlation input); em supports training-fold continuous-moderator
#'   completion. Entirely missing or categorical incomplete EM moderators are
#'   unsupported. Imputation uncertainty is not propagated.
#' @param seed Fold assignment seed; the caller's RNG state is restored.
#' @param maxit Maximum alternating mean/covariance iterations per start.
#' @param tol Positive numerical convergence tolerance.
#' @param ... Unsupported arguments are rejected.
#' @returns A mars_lasso object containing selected point estimates, lambda,
#'   coefficient and variance-component paths, convergence diagnostics, training
#'   preprocessing, fold assignments, group-level validation scores and CV summary.
#'   Ordinary Wald standard errors, p-values and confidence intervals are not
#'   returned for selected coefficients. These require selection-aware inference.
#' @details For G independent groups, the optimized criterion is
#'   \deqn{[\sum_g \{\log|V_g|+(y_g-X_g\beta)^T V_g^{-1}(y_g-X_g\beta)\}]/(2G)
#'     + \lambda \sum_j a_j |\beta_j|.}
#'   Penalties apply on the standardized design scale; reported coefficients are
#'   restored to the supplied design units. Transformed predictors retain their
#'   transformation units. Intercepts and multivariate outcome baselines have
#'   \eqn{a_j=0}. Categorical contrasts are penalized individually, not as a group, so
#'   selection can depend on contrast coding. A zero coefficient is a numerical
#'   LASSO selection result, not evidence of a zero causal or population effect.
#'
#'   Sampling covariance is represented in every block. Univariate heterogeneity
#'   adds an independent effect-level variance; nested multilevel models add
#'   random-intercept covariance; multivariate models use diagonal between-study
#'   heterogeneity by outcome. They do not estimate an unstructured between-outcome
#'   heterogeneity matrix. REML, scale formulas, random slopes and post-selection
#'   robust/Wald inference are outside this interface.
#'
#'   Coordinate descent solves the mean LASSO problem conditional on covariance;
#'   bounded ML optimization updates variance components. Stationarity diagnostics
#'   and multiple deterministic starts are used because joint variance estimation
#'   is nonconvex. Final KKT residuals must not exceed \eqn{\max(10^{-5},\sqrt{\mathrm{tol}})}{max(1e-5, sqrt(tol))};
#'   coordinate updates use tol directly. Convergence does not prove a global
#'   optimum. Failed paths or
#'   folds are diagnosed, not assigned fabricated scores; a lambda is eligible for
#'   selection only when every fold succeeds and its full-data fit converges.
#'
#'   Validation predicts population means for new groups and uses training
#'   covariance estimates plus held-out sampling covariance. Correlation pooled
#'   covariance is learned from training matrices and transferred to held-out
#'   sample sizes. Each group contributes its whole multivariate log-density score;
#'   larger blocks can contribute more. The 1se rule uses the standard deviation
#'   of fold mean scores divided by \eqn{\sqrt{K}}{sqrt(K)}, an approximate tuning rule rather
#'   than a confidence interval. Tuning-fold results are not an independent final
#'   performance evaluation; use an outer grouped validation loop for that purpose.
#'
#'   Unknown categorical levels/outcomes fail prediction and are reported in CV
#'   diagnostics. Coefficients are mean-model coefficients, not BLUPs.
#'   With pooled correlation covariance, held-out Fisher-z derivatives use training
#'   pooled correlations; simple sampling covariance uses supplied held-out study
#'   sampling inputs. Correlation prediction supports explicit complete-matrix
#'   checks and repair; bounded pairs
#'   alone do not guarantee a positive-semidefinite matrix.
#'   The main [mars()] interface with lasso=TRUE delegates to this same engine
#'   and returns this same class. Place tuning controls in its lasso_args list;
#'   folds can also be named K. Both routes share defaults and produce identical
#'   estimates, paths, CV scores and predictions for matched inputs. Call records
#'   may differ. Explicit estimation_method in mars() must be MLE, and an explicit
#'   multivariate structure must be multivariate or DIAG1. See [mars()] for
#'   unsupported ordinary-fitting arguments and argument mapping.
#' @references
#' Tibshirani, R. (1996). Regression shrinkage and selection via the lasso.
#' *Journal of the Royal Statistical Society: Series B (Methodological)*,
#' 58(1), 267--288. \doi{10.1111/j.2517-6161.1996.tb02080.x}.
#'
#' Friedman, J. H., Hastie, T., and Tibshirani, R. (2010). Regularization
#' paths for generalized linear models via coordinate descent.
#' *Journal of Statistical Software*, 33(1), 1--22. \doi{10.18637/jss.v033.i01}.
#' @examples
#' fit <- mars_lasso_univariate(teacher_expectancy, yi ~ year + weeks,
#'   "study", "vi", lambda_grid=c(10,1,.1), folds=3, seed=1)
#' coef(fit)
#'
#' # The general interface also accepts a fixed penalty.
#' general <- mars_lasso(teacher_expectancy, "study", yi ~ year + weeks, "vi",
#'                       selection = "fixed", lambda = .1)
#' coef(general)
#'
#' x <- seq(-2, 2, length.out = 24)
#' nested <- data.frame(district = rep(1:8, each = 3), study = 1:24,
#'                      x = x, y = 2 + .6 * x + .05 * sin(1:24), vi = .05)
#' multilevel <- mars_lasso_multilevel(nested, y ~ x + (1 | district/study),
#'                                     "district", "vi",
#'                                     lambda_grid = c(1, .1), folds = 3)
#' coef(multilevel)
#'
#' i <- 1:12
#' correlations <- data.frame(study = i, n = seq(60, 170, 10), z = i,
#'                            b_a = .1 + .01 * i, c_a = .2 + .01 * i,
#'                            c_b = .3 + .01 * i)
#' multivariate <- mars_lasso_multivariate(
#'   correlations, "study", "cor", sample_size = "n",
#'   variable_names = c("b_a", "c_a", "c_b"), multivariate_covs = ~ z,
#'   lambda_grid = c(1, .1), folds = 3
#' )
#' coef(multivariate)
#' @export
mars_lasso <- function(data,studyID,formula=NULL,variance=NULL,structure="univariate",
                       effectID=NULL,sample_size=NULL,effectsize_type=NULL,variable_names=NULL,
                       effectsize_name=NULL,varcov_type=NULL,multivariate_covs=NULL,
                       outcome_specific=FALSE,lambda_grid=10^seq(2,-3,length.out=20),folds=5L,
                       selection=c("1se","min","fixed"),lambda=NULL,penalty_factor=NULL,
                       standardize=TRUE,heterogeneity=c("estimate","none"),
                       prediction_scale=c("fisher_z","raw"),missing=c("remove","em"),
                       seed=1L,maxit=200L,tol=1e-7,...) {
  call<-match.call()
  if(length(list(...))) stop("Unsupported arguments: ",paste(names(list(...)),collapse=", "))
  selection<-match.arg(selection);heterogeneity<-match.arg(heterogeneity)
  prediction_scale<-match.arg(prediction_scale);missing<-match.arg(missing)
  if(!is.null(effectsize_type)) {
    if(!is.character(effectsize_type)||length(effectsize_type)!=1L||is.na(effectsize_type)) stop("effectsize_type must be cor or smd")
    effectsize_type<-match.arg(tolower(effectsize_type),c("cor","smd"))
  }
  structure<-match.arg(structure,c("univariate","multilevel","multivariate"))
  if(!is.null(formula) && (!is.null(effectsize_type) || !is.null(multivariate_covs) || !is.null(variable_names))) stop("Choose formula or multivariate effect-size inputs")
  if(is.null(formula)) {
    if(structure=="multilevel") stop("Multilevel fits require a formula")
    structure<-"multivariate"
  } else if(structure=="multivariate") stop("Use effect-size inputs for multivariate fits")
  if(!is.null(formula) && isTRUE(outcome_specific)) stop("outcome_specific requires multivariate inputs")
  for(flag in list(standardize,outcome_specific)) if(!is.logical(flag)||length(flag)!=1L||is.na(flag)) stop("standardize and outcome_specific must be TRUE or FALSE")
  if(!is.numeric(tol)||length(tol)!=1L||!is.finite(tol)||tol<=0) stop("tol must be positive and finite")
  if(!is.numeric(maxit)||length(maxit)!=1L||!is.finite(maxit)||maxit<1||maxit!=floor(maxit)) stop("maxit must be a positive integer")
  if(is.null(varcov_type)) varcov_type<-if(!is.null(formula)) structure else if(identical(effectsize_type,"cor")) "weighted" else stop("Specify varcov_type for SMD inputs")
  if(selection=="fixed") {
    if(!is.numeric(lambda)||length(lambda)!=1L||!is.finite(lambda)||lambda<0) stop("fixed selection requires one nonnegative lambda")
    lambda_grid<-lambda
  } else {
    if(!is.null(lambda)) stop("Use selection='fixed' for an explicit lambda")
    if(!is.numeric(lambda_grid)||!length(lambda_grid)||any(!is.finite(lambda_grid)|lambda_grid<0)||anyDuplicated(lambda_grid)) stop("lambda_grid must contain distinct finite nonnegative values")
  }
  lambda_grid<-sort(lambda_grid,decreasing=TRUE)
  args<-mget(setdiff(names(formals(mars_lasso)),"..."),envir=environment())
  args$intercept<-FALSE
  had_seed<-exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed<-get(".Random.seed",.GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed",old_seed,.GlobalEnv) else
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv))
  set.seed(seed)
  context<-mars_lasso_prepare(args)
  n_groups<-context$groups
  if(heterogeneity=="estimate" && n_groups<2L) stop("Variance estimation requires at least two independent groups")
  path<-mars_lasso_path_fit(context,lambda_grid,heterogeneity=="estimate",maxit,tol)
  assignments<-NULL;fold_scores<-fold_diagnostics<-data.frame()
  cv<-data.frame(lambda=lambda_grid,mean_nll=NA_real_,se_nll=NA_real_,successful_folds=0L,
    full_converged=vapply(path,function(f)isTRUE(f$converged),logical(1)),eligible=FALSE)
  if(selection!="fixed") {
    units<-sort(unique(as.character(data[[studyID]])));units<-units[!is.na(units)]
    if(!is.numeric(folds)||length(folds)!=1L||!is.finite(folds)||folds<3||folds!=floor(folds)||folds>length(units)) stop("folds must be at least three and no more than independent groups")
    assignments<-setNames(sample(rep(seq_len(folds),length.out=length(units))),units)
    for(k in seq_len(folds)) {
      held<-as.character(data[[studyID]])%in%names(assignments)[assignments==k]
      fold<-tryCatch(mars_lasso_fold(args,data[!held,,drop=FALSE],data[held,,drop=FALSE],lambda_grid,k),error=function(e)e)
      if(inherits(fold,"error")) {
        fold_diagnostics<-rbind(fold_diagnostics,data.frame(fold=k,lambda=lambda_grid,status="failed",reason=conditionMessage(fold)))
      } else {
        fold_scores<-rbind(fold_scores,fold$scores);fold_diagnostics<-rbind(fold_diagnostics,fold$diagnostics)
      }
    }
    for(j in seq_along(lambda_grid)) {
      z<-fold_scores[fold_scores$lambda==lambda_grid[j],,drop=FALSE]
      if(nrow(z)) {
        means<-vapply(split(z$nll,z$fold),mean,numeric(1))
        cv$successful_folds[j]<-length(means)
        if(length(means)==folds) {
          cv$mean_nll[j]<-mean(means);cv$se_nll[j]<-stats::sd(means)/sqrt(folds)
          cv$eligible[j]<-cv$full_converged[j]
        }
      }
    }
    eligible<-which(cv$eligible & is.finite(cv$mean_nll))
    if(!length(eligible)) stop("No lambda succeeded in every fold and the full-data fit. ",
      if(nrow(fold_diagnostics)) paste(unique(fold_diagnostics$reason[nzchar(fold_diagnostics$reason)]),collapse="; ") else "Inspect convergence or expand maxit.")
    best<-eligible[which.min(cv$mean_nll[eligible])]
    chosen<-best
    if(selection=="1se") {
      candidates<-eligible[cv$mean_nll[eligible]<=cv$mean_nll[best]+cv$se_nll[best]]
      chosen<-candidates[which.max(cv$lambda[candidates])]
    }
  } else {
    chosen<-1L
    if(!isTRUE(path[[1]]$converged)) stop("Selected lambda failed convergence: ",path[[1]]$diagnostic)
  }
  selected<-path[[chosen]]
  beta<-mars_lasso_original_beta(context,selected$beta)
  fitted_working<-drop(context$X%*%selected$beta)
  fitted<-if(identical(effectsize_type,"cor")&&prediction_scale=="fisher_z") tanh(fitted_working) else fitted_working
  coefficients<-do.call(cbind,lapply(path,function(f) if(!isTRUE(f$converged)) rep(NA_real_,ncol(context$X)) else mars_lasso_original_beta(context,f$beta)))
  rownames(coefficients)<-colnames(context$X);colnames(coefficients)<-as.character(lambda_grid)
  diagnostics<-do.call(rbind,lapply(path,function(f) data.frame(lambda=f$lambda,converged=isTRUE(f$converged),
    iterations=if(is.null(f$iterations)) NA_integer_ else f$iterations,
    mean_kkt=if(is.null(f$mean_kkt)) NA_real_ else f$mean_kkt,
    variance_kkt=if(is.null(f$variance_kkt)) NA_real_ else f$variance_kkt,
    attempted_starts=if(is.null(f$attempted_starts)) 0L else f$attempted_starts,
    successful_starts=if(is.null(f$successful_starts)) 0L else f$successful_starts,reason=f$diagnostic)))
  notes<-character()
  if(selection!="fixed" && length(lambda_grid)>1L && selected$lambda%in%range(lambda_grid)) notes<-c(notes,"Selected lambda is a grid endpoint; consider expanding the penalty range.")
  if(qr(context$X)$rank<ncol(context$X)) notes<-c(notes,"The mean design is rank deficient; individual penalized coefficients may not be uniquely identified.")
  out<-list(call=call,structure=structure,estimator="LASSO",estimation_method="ML",coefficients=beta,
    standardized_coefficients=selected$beta,penalty_factor=context$penalty,lambda=selected$lambda,
    selection=selection,heterogeneity=heterogeneity,standardize=standardize,cv=cv,fold_scores=fold_scores,fold_diagnostics=fold_diagnostics,fold_assignments=assignments,
    coefficient_path=coefficients,variance_path=lapply(path,function(f) if(isTRUE(f$converged)) f$tau else
      setNames(rep(NA_real_,length(context$info$bases[[1]])),names(context$info$bases[[1]]))),path_diagnostics=diagnostics,
    tau=selected$tau,objective=selected$objective,fitted_values=fitted,residuals=context$prep$response-fitted,
    response=context$prep$response,data=context$prep$model_data,study_id=context$prep$study_id,
    effect_id=context$prep$effect_id,effectsize_type=effectsize_type,
    prediction_scale=if(identical(effectsize_type,"cor")) prediction_scale else "response",
    context=context,notes=notes,refit_args=args,seed=seed,
    inference="Penalized point estimates; ordinary Wald inference is unavailable after selection")
  class(out)<-"mars_lasso"
  out
}

#' @rdname mars_lasso
#' @export
mars_lasso_univariate <- function(data,formula,studyID,variance,...) {
  mars_lasso(data,studyID,formula=formula,variance=variance,structure="univariate",...)
}
#' @rdname mars_lasso
#' @export
mars_lasso_multilevel <- function(data,formula,studyID,variance,...) {
  mars_lasso(data,studyID,formula=formula,variance=variance,structure="multilevel",...)
}
#' @rdname mars_lasso
#' @export
mars_lasso_multivariate <- function(data,studyID,effectsize_type,effectID=NULL,...){
  mars_lasso(data,studyID,effectsize_type=effectsize_type,effectID=effectID,structure="multivariate",...)
}

# Normalize only interface aliases; all numerical fitting stays in mars_lasso().
mars_lasso_controls <- function(controls) {
  if(!is.list(controls) || (length(controls) &&
     (is.null(names(controls)) || anyNA(names(controls)) || any(!nzchar(names(controls))) || anyDuplicated(names(controls)))))
    stop("lasso_args must be a uniquely named list")
  if("K" %in% names(controls)) {
    if("folds" %in% names(controls)) stop("Supply only one of K and folds")
    controls["folds"] <- controls["K"]; controls$K <- NULL
  }
  if("all_lasso_metrics" %in% names(controls)) {
    if(!identical(controls$all_lasso_metrics,FALSE))
      stop("All fold diagnostics are always retained; omit all_lasso_metrics")
    controls$all_lasso_metrics <- NULL
  }
  if("lambda_tolerance" %in% names(controls)) {
    value <- controls$lambda_tolerance
    if(!is.numeric(value) || length(value)!=1L || !is.finite(value) || value!=0)
      stop("lambda_tolerance is unsupported; use selection='min' or '1se'")
    controls$lambda_tolerance <- NULL
  }
  allowed <- c("lambda_grid","folds","selection","lambda","penalty_factor",
    "standardize","heterogeneity","prediction_scale","outcome_specific","seed","maxit","tol")
  bad <- setdiff(names(controls),allowed)
  if(length(bad)) stop("Unsupported lasso_args: ",paste(bad,collapse=", "))
  controls
}
