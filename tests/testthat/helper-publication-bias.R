bcg_publication_bias_parent <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      fit <<- mars(bcg, formula = yi ~ 1, studyID = "trial", variance = "vi",
                   varcov_type = "univariate", structure = "univariate",
                   estimation_method = "MLE")
    }
    fit
  }
})

bcg_publication_bias_fit <- local({
  fits <- list()
  function(method = "beta_selection") {
    if (is.null(fits[[method]])) {
      fits[[method]] <<- publication_bias(
        bcg_publication_bias_parent(), method = method, n_bins = 8,
        maxit = 400, integration_control = list(rel_tol = 1e-10)
      )
    }
    fits[[method]]
  }
})
