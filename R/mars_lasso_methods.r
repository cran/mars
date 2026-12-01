mars_lasso_fold <- function(args,train,test,lambdas,fold_id) {
  train_args<-args;train_args$data<-train
  # Fold preprocessing is learned from its training observations alone.
  if(!is.null(train_args$formula)) attr(train_args$formula,"mars_resample_design") <- NULL
  if(!is.null(train_args$multivariate_covs)) attr(train_args$multivariate_covs,"mars_resample_design") <- NULL
  train_context<-mars_lasso_prepare(train_args)
  if(args$heterogeneity=="estimate" && train_context$groups<2L) stop("Training-fold variance estimation requires at least two groups")
  fits<-mars_lasso_path_fit(train_context,lambdas,args$heterogeneity=="estimate",args$maxit,args$tol)
  test_args<-args
  if(args$missing=="em") test<-mars_rf_em_predict(train_context$em_spec,test)
  test_args$data<-test;test_args$missing<-"remove"
  held<-mars_lasso_prepare(test_args,training=train_context)
  held$X<-mars_lasso_predict_design(train_context,held$prep$model_data)
  # Variance component names and outcome identity follow the training schema.
  if(train_context$prep$meta$structure=="multivariate") {
    held$info$bases<-lapply(held$info$block_rows,function(i) {
      out<-lapply(train_context$design$spec$effect_levels,function(e)
        diag(as.numeric(as.character(held$prep$model_data[[held$prep$effect_id]][i])==e),length(i)))
      names(out)<-names(train_context$info$bases[[1]]);out
    })
  }
  # Pooled correlation covariance uses a training numerator, not test outcomes.
  if(identical(args$effectsize_type,"cor") && metric_normalize_varcov_type(args$varcov_type)%in%c("weighted","average")) {
    raw_info<-train_context$prep$covariance_info
    j<-1L;train_rows<-raw_info$block_rows[[j]]
    numerator<-raw_info$Ss[[j]]*unique(train_context$prep$model_data$N[train_rows])
    template<-train_context$prep$model_data[train_rows,,drop=FALSE]
    if(args$prediction_scale=="fisher_z") {
      # Derivatives use the training pooled correlation, not held-out r.
      raw_data<-train_context$prep$model_data
      pooled<-vapply(template$numID,function(e) {
        i<-raw_data$numID==e
        if(metric_normalize_varcov_type(args$varcov_type)=="weighted") {
          w<-raw_data$N[i]
          stats::weighted.mean(raw_data$ri[i],w)
        } else mean(raw_data$ri[i])
      },numeric(1))
      J<-diag(1/(1-pooled^2),length(pooled));numerator<-J%*%numerator%*%J
    }
    held$info$Ss<-lapply(held$info$block_rows,function(i) {
      pos<-match(held$prep$model_data$numID[i],template$numID)
      S<-numerator[pos,pos,drop=FALSE]/unique(held$prep$model_data$N[i])
      mars_rf_validate_covariance(S);S
    })
  }
  scores<-diagnostics<-list()
  for(j in seq_along(fits)) {
    fit<-fits[[j]]
    if(!isTRUE(fit$converged)) {
      diagnostics[[j]]<-data.frame(fold=fold_id,lambda=lambdas[j],status="failed",reason=fit$diagnostic)
      next
    }
    values<-tryCatch(vapply(seq_along(held$info$block_rows),function(g) {
      i<-held$info$block_rows[[g]];V<-held$info$Ss[[g]]
      for(k in seq_along(fit$tau)) V<-V+fit$tau[k]*held$info$bases[[g]][[k]]
      R<-chol(V);r<-held$y[i]-drop(held$X[i,,drop=FALSE]%*%fit$beta)
      sum(log(diag(R)))+.5*sum(forwardsolve(t(R),r)^2)+length(i)*log(2*pi)/2
    },numeric(1)),error=function(e)e)
    if(inherits(values,"error")) {
      diagnostics[[j]]<-data.frame(fold=fold_id,lambda=lambdas[j],status="failed",reason=conditionMessage(values))
    } else {
      scores[[j]]<-data.frame(fold=fold_id,lambda=lambdas[j],group=names(held$info$block_rows),nll=values)
      diagnostics[[j]]<-data.frame(fold=fold_id,lambda=lambdas[j],status="ok",reason="")
    }
  }
  list(scores=if(length(scores)) do.call(rbind,scores) else data.frame(),diagnostics=do.call(rbind,diagnostics))
}

#' Coefficients and Prediction for Penalized MARS Models
#'
#' @param object Fitted mars_lasso object.
#' @param s NULL for the selected penalty, or an exact fitted lambda value.
#'   No interpolation or refitting is performed.
#' @param standardized Return coefficients on the optimization scale instead of
#'   the original supplied design scale.
#' @param newdata Raw predictor records. NULL uses the training data. Correlation
#'   matrix prediction needs the internal study and effect columns stored on object.
#' @param type response returns effect-scale population predictions; working returns
#'   the fitting scale; matrix returns complete named predicted correlation matrices.
#' @param matrix_action warn, error, repair or none, as in predict.mars_rf().
#'   Explicit repair records matrix changes; bounded pairs do not ensure joint validity.
#' @param ... Unsupported arguments are rejected.
#' @returns Coefficients as a named numeric vector, or predictions as a vector/list
#'   of matrices. Predictions omit BLUPs and do not provide post-selection intervals.
#'   A zero coefficient is not a hypothesis-test result. Frozen training transforms
#'   and conditional EM moments are used for new records.
#' @export
coef.mars_lasso <- function(object,s=NULL,standardized=FALSE,...) {
  if(length(list(...))) stop("Unsupported coefficient arguments")
  if(!is.logical(standardized)||length(standardized)!=1L||is.na(standardized)) stop("standardized must be TRUE or FALSE")
  if(is.null(s)) return(if(standardized) object$standardized_coefficients else object$coefficients)
  j<-match(s,object$cv$lambda)
  if(length(j)!=1L||is.na(j)||!object$path_diagnostics$converged[j]) stop("s must match one converged fitted lambda")
  b<-object$coefficient_path[,j]
  if(standardized) {
    # Original-scale baseline offsets are reversed using the same saved centers.
    offset<-sum(object$context$center*b)
    base<-object$context$design$baseline
    b[base]<-b[base]+offset;b<-b*object$context$scale
  }
  b
}

#' @rdname coef.mars_lasso
#' @export
predict.mars_lasso <- function(object,newdata=NULL,s=NULL,type=c("response","working","matrix"),
                               matrix_action=c("warn","error","repair","none"),...) {
  if(length(list(...))) stop("Unsupported prediction arguments")
  type<-match.arg(type);matrix_action<-match.arg(matrix_action)
  if(is.null(newdata)) newdata<-object$data
  X<-mars_lasso_predict_design(object$context,newdata)
  values<-drop(X%*%stats::coef(object,s=s,standardized=TRUE))
  if(type=="working") return(values)
  if(object$prediction_scale=="fisher_z") values<-tanh(values)
  if(identical(object$effectsize_type,"cor")) return(mars_rf_correlation_predictions(object,newdata,values,type,matrix_action))
  if(type=="matrix") stop("Matrix prediction requires a correlation model")
  values
}

#' Summarize and Plot a Penalized MARS Model
#'
#' @param object,x Fitted mars_lasso object or its summary, as appropriate.
#' @param digits Significant digits to print.
#' @param type cv plots validation scores and approximate fold standard errors;
#'   coefficients plots the supplied-unit coefficient path. Zero lambdas use a
#'   linear horizontal axis; positive-only paths use a logarithmic axis.
#' @param ... Additional graphical parameters for plot; unsupported summary and
#'   print arguments are rejected.
#' @returns Summary returns point estimates, variance components, tuning scores
#'   and diagnostics. Print and plot return their input invisibly.
#' @details Selected-model coefficients have no ordinary Wald tests or intervals.
#'   The approximate 1se tuning threshold is not a confidence interval. Variance
#'   components are conditional ML point estimates under the penalized mean model.
#' @export
summary.mars_lasso <- function(object,...) {
  if(length(list(...))) stop("Unsupported summary arguments")
  out<-list(call=object$call,structure=object$structure,lambda=object$lambda,selection=object$selection,heterogeneity=object$heterogeneity,prediction_scale=object$prediction_scale,
    coefficients=data.frame(term=names(object$coefficients),estimate=unname(object$coefficients),
      penalized=object$penalty_factor>0,selected=ifelse(object$penalty_factor==0,TRUE,object$standardized_coefficients!=0)),
    tau=data.frame(component=names(object$tau),variance=unname(object$tau)),cv=object$cv,
    path_diagnostics=object$path_diagnostics,fold_diagnostics=object$fold_diagnostics,
    notes=object$notes,inference=object$inference)
  class(out)<-"summary.mars_lasso";out
}
#' @rdname summary.mars_lasso
#' @export
print.summary.mars_lasso <- function(x,digits=4L,...) {
  if(length(list(...))) stop("Unsupported print arguments")
  cat("MARS LASSO meta-regression\nStructure:",x$structure,"\nSelected lambda:",format(x$lambda,digits=digits),
    "\nSelection:",x$selection,"\nFitting scale:",x$prediction_scale,"\n\nPenalized mean-model point estimates:\n")
  print(x$coefficients,row.names=FALSE,digits=digits)
  cat(if(x$heterogeneity=="none") "\nVariance components (fixed at zero):\n" else
    "\nVariance components (conditional ML point estimates):\n")
  print(x$tau,row.names=FALSE,digits=digits)
  if(any(is.finite(x$cv$mean_nll))) {cat("\nGrouped cross-validation:\n");print(x$cv,row.names=FALSE,digits=digits)}
  cat("\nConverged full-data path fits:",sum(x$path_diagnostics$converged),"/",nrow(x$path_diagnostics),"\n")
  if(nrow(x$fold_diagnostics)) cat("Successful fold/penalty fits:",sum(x$fold_diagnostics$status=="ok"),"/",nrow(x$fold_diagnostics),"\n")
  if(length(x$notes)) cat("\n",paste(x$notes,collapse="\n"),"\n",sep="")
  cat("\n",x$inference,"\n",sep="");invisible(x)
}
#' @rdname summary.mars_lasso
#' @export
print.mars_lasso <- function(x,digits=4L,...) {
  print(summary(x),digits=digits,...);invisible(x)
}
#' @rdname summary.mars_lasso
#' @export
plot.mars_lasso <- function(x,type=c("cv","coefficients"),...) {
  type<-match.arg(type);lambda<-x$cv$lambda;log<-if(all(lambda>0)) "x" else ""
  if(type=="cv") {
    if(!any(is.finite(x$cv$mean_nll))) stop("CV plot requires a tuned model")
    graphics::plot(lambda,x$cv$mean_nll,type="b",log=log,xlab="Lambda",ylab="Held-out NLL per group",...)
    graphics::arrows(lambda,x$cv$mean_nll-x$cv$se_nll,lambda,x$cv$mean_nll+x$cv$se_nll,angle=90,code=3,length=.04)
  } else {
    graphics::matplot(lambda,t(x$coefficient_path),type="l",lty=1,log=log,xlab="Lambda",ylab="Coefficient",...)
    if(nrow(x$coefficient_path)<=10) graphics::legend("topright",legend=rownames(x$coefficient_path),
      col=seq_len(nrow(x$coefficient_path)),lty=1,cex=.75,bty="n")
  }
  graphics::abline(v=x$lambda,lty=2);invisible(x)
}
