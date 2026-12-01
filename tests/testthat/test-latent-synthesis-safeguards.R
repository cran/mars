latent_audit_object <- function() {
  structure(list(beta_r = c(.56, .72, .63), varcov_beta = diag(3)*1e-6,
    est_values = list(Tau = diag(3)), sample_size = 500,
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    data = data.frame(numID = rep(1:3, 2),
                      ri = c(.5, .7, .6, .6, .74, .66), N = rep(c(100, 200), each = 3)),
    effect_size_name = "ri", effect_id = "numID", sample_size_name = "N"), class = "mars")
}

test_that("inadmissible and unidentified latent models are rejected", {
  expect_false(sem_valid_covariance(matrix(c(1, 1.5, 1.5, 1), 2)*1e-12))
  expect_false(sem_valid_covariance(matrix(c(0, .1, .1, 1), 2)))
  Q <- matrix(.3, 6, 6)
  Q[1:3,1:3] <- Q[4:6,4:6] <- .2
  diag(Q) <- 1
  dimnames(Q) <- list(paste0("x",1:6), paste0("x",1:6))
  expect_error(model_fit("F1 =~ x1+x2+x3\nF2 =~ x4+x5+x6", Q, N=500), "Inadmissible")
  R <- extract_model(latent_audit_object(), latent_audit_object()$variable_names)$beta_matrix
  expect_error(model_fit("F =~ y1+y2+y3\nF ~~ -1*F", R, N=500), "Fixed variances")
  expect_error(model_fit("F =~ y1+y2+y3\ny1 ~~ y2", R, N=500), "unidentified")
  sp <- build_sem_spec("F =~ 0*y1+y2+y3", R)
  expect_equal(sp$directed_table$value[1:2], c(0,1))
  expect_false(sp$directed_table$free[2])
  sp <- build_sem_spec("F =~ y1+y2+y3\nF ~~ 1*F", R)
  expect_true(all(sp$directed_table$free))
  expect_error(model_fit("F =~ y1+y2+y3", R, N=1), "greater than one")
})

test_that("standalone covariance fit and Hessian scaling agree with single-sample theory", {
  o <- latent_audit_object()
  R <- extract_model(o, o$variable_names)$beta_matrix
  f100 <- model_fit("F =~ y1+y2+y3", R, N=100)
  f1000 <- model_fit("F =~ y1+y2+y3", R, N=1000)
  expect_equal(f100$C_mat, R, tolerance=1e-5)
  expect_equal(f100$directed_vcov[2,2]/f1000$directed_vcov[2,2], 999/99)
})

test_that("pooled factor fits never claim single-sample fit inference", {
  o <- latent_audit_object()
  f <- cfa_from_synthesis(o, "F =~ y1+y2+y3", num_obs=10000, fit_method="descriptive")
  expect_true(is.na(f$fit_measures$Model[['Chi2']]))
  expect_true(all(is.na(c(f$fit_measures$CFI, f$fit_measures$RMSEA))))
  expect_true(is.finite(f$fit_measures$SRMR))
  expect_match(f$fit_note, "not a stage-two")
  e <- efa_from_synthesis(o, num_obs=10000)
  expect_null(e$fit$STATISTIC)
  expect_null(e$fit$PVAL)
  expect_error(efa_from_synthesis(o, n_factors=1.5), "integer")
})

test_that("Fisher fallback remains on r scale and alternative uncertainty is withheld", {
  o <- latent_audit_object()
  o$data <- o$data[o$data$numID != 3, ]
  o$beta_r[3] <- .8
  a <- extract_model(o, o$variable_names, synthesis_method="weighted", synthesis_transform="fisher_z")
  expect_equal(a$beta_matrix[3,2], .8)
  expect_null(a$var_matrix)
  expect_false(a$synthesis$uncertainty_available)
  a <- extract_model(o, o$variable_names)
  expect_equal(a$var_matrix, o$varcov_beta)
  o$beta_r <- c(.9,.9,-.9)
  a <- extract_model(o, o$variable_names, pd_adjust="eigen_clip")
  expect_true(a$synthesis$pd_adjusted)
  expect_null(a$var_matrix)
  o <- latent_audit_object()
  f <- cfa_from_synthesis(o, "F =~ y1+y2+y3", synthesis_method="average", se_method="simulation")
  expect_null(f$computed_var)
  expect_match(f$se_note, "cannot be reused")
})

test_that("oblique reports reproduce the unrotated common covariance", {
  # Emulate the older factanal guard that rejects function-valued rotations.
  factanal <- stats::factanal
  local_mocked_bindings(factanal = function(..., rotation) {
    if(rotation != "none") stop("rotation must be applied after extraction")
    factanal(..., rotation = rotation)
  }, .package = "stats")
  L <- matrix(c(.8,.7,.6,0,0,0,0,0,0,.8,.7,.6),6,2)
  R <- tcrossprod(L); diag(R) <- 1
  pairs <- combn(paste0("x",1:6),2)
  o <- structure(list(beta_r=matrix_to_lower_vector(R), varcov_beta=diag(15)*1e-6,
                      variable_names=paste(pairs[2,],pairs[1,],sep="_"),
                      sample_size=500, est_values=list(Tau=diag(15))), class="mars")
  oblique <- function(x) {
    # Force a factor permutation and sign change as well as oblique rotation.
    T <- matrix(c(0,-1,1,.4),2)
    list(loadings=x%*%T, rotmat=T)
  }
  e <- efa_from_synthesis(o, n_factors=2, rotation=oblique)
  expect_equal(unname(e$implied_matrix), R, tolerance=1e-4)
  expect_equal(unname(e$communalities), 1-e$fit$uniquenesses, tolerance=1e-4, ignore_attr=TRUE)
  expect_gt(max(abs(e$implied_matrix - (tcrossprod(e$fit$loadings)+diag(e$fit$uniquenesses)))), .05)
  rpt <- synthesis_factor_report(o, factor_method="efa", n_factors=2, rotation=oblique)
  expect_equal(unname(rpt$plots$implied_R), R, tolerance=1e-4)
  expect_equal(rpt$factor_correlations, rpt$factor_fit$factor_correlations)
  resampled <- efa_from_synthesis(o, n_factors=2, rotation=oblique,
                                 se_method="simulation", se_draws=50, se_seed=1)
  expect_equal(resampled$se_diagnostics$accepted, 50)
  expect_true(resampled$se_diagnostics$sufficient)
  expect_true(all(is.finite(resampled$loading_se)))
})

test_that("EFA rotation names, functions and rotation arguments agree", {
  L <- matrix(c(.8,.7,.6,0,0,0,0,0,0,.8,.7,.6),6,2)
  R <- tcrossprod(L); diag(R) <- 1
  unrotated <- synthesis_factanal(R, 2, rotation="none")
  expect_equal(unrotated$loadings, stats::factanal(covmat=R, factors=2,
                                                rotation="none")$loadings)
  named <- synthesis_factanal(R, 2, rotation="promax", control=list(rotate=list(m=3)))
  functional <- synthesis_factanal(R, 2, rotation=stats::promax, rotate=list(m=3))
  expect_equal(named$loadings, functional$loadings)
  expect_equal(named$rotmat, functional$rotmat)
  matrix_only <- synthesis_factanal(R, 2, rotation=function(x) unclass(x))
  expect_equal(matrix_only$loadings, unrotated$loadings)
  expect_null(matrix_only$rotmat)
})

test_that("resampling validates covariance, bootstrap ordering, failures and RNG", {
  o <- latent_audit_object()
  expect_error(draw_corr_vectors(c(0,0), matrix(c(1,2,2,1),2), 10), "positive semidefinite")
  expect_equal(draw_corr_vectors(c(.1,.2), matrix(0,2,2), 2), matrix(c(.1,.1,.2,.2),2))
  expect_error(cfa_from_synthesis(o, "F =~ y1+y2+y3", se_method="bootstrap"), "Bootstrap requires")
  set.seed(123); old_seed <- .Random.seed
  f <- cfa_from_synthesis(o, "F =~ y1+y2+y3", se_method="simulation", se_draws=50, se_seed=10)
  expect_identical(.Random.seed, old_seed)
  expect_equal(f$se_diagnostics$accepted, 50)
  expect_true(f$se_diagnostics$sufficient)
  expect_true(is.na(summary(f)$fixed_coef$p_value[1]))
  draws <- matrix(rep(o$beta_r, each=50),50)
  colnames(draws) <- o$variable_names
  o$bootstrap_corr_draws <- draws[,3:1]
  b <- cfa_from_synthesis(o, "F =~ y1+y2+y3", se_method="bootstrap", se_draws=50)
  expect_equal(b$se_diagnostics$accepted, 50)
  o$bootstrap_corr_draws[1:20,] <- 2
  b <- cfa_from_synthesis(o, "F =~ y1+y2+y3", se_method="bootstrap", se_draws=50)
  expect_null(b$computed_var)
  expect_equal(b$se_diagnostics$accepted, 30)
  expect_equal(unname(b$se_diagnostics$failure_counts['invalid_correlation']),20)
  expect_match(b$se_note, "withheld")
})

test_that("unit-variance factor draws align equivalent signs", {
  o <- latent_audit_object()
  R <- extract_model(o, o$variable_names)$beta_matrix
  ref <- model_fit("F =~ y1+y2+y3\nF ~~ 1*F", R, N=500)
  reflected <- ref
  reflected$directed_table$estimate <- -ref$directed_table$estimate
  labels <- paste(ref$directed_table$from, ref$directed_table$to, sep="->")
  expect_equal(align_sem_draw_signs(reflected$directed_table$estimate, labels, reflected, ref),
               ref$directed_table$estimate)
})

test_that("downstream bootstrap uncertainty retains upstream failure thresholds", {
  o <- latent_audit_object()
  o$bootstrap_corr_draws <- matrix(rep(o$beta_r, each=50),50,
                                   dimnames=list(NULL,o$variable_names))
  o$bootstrap_diagnostics <- list(requested=100,accepted=50,sufficient=FALSE)
  cfa <- cfa_from_synthesis(o,"F =~ y1+y2+y3",se_method="bootstrap",se_draws=50)
  expect_false(cfa$se_diagnostics$sufficient)
  expect_null(cfa$computed_var)
  expect_match(cfa$se_note,"upstream")
  efa <- efa_from_synthesis(o,n_factors=1,se_method="bootstrap",se_draws=50)
  expect_false(efa$se_diagnostics$sufficient)
  expect_null(efa$loading_se)
  expect_match(efa$se_note,"upstream")
})

test_that("matrix completion changes only missing lower-triangle pairs", {
  r <- rep(.3, 6); r[4] <- NA_real_
  fallback <- rep(.3, 6); fallback[4] <- -.99
  completed <- em_complete_corr_vector(r, fallback)
  expect_equal(completed[-4], r[-4])
  expect_gt(completed[4], fallback[4])
})
