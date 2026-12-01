test_that("masmr works with formula workflow (univariate)", {
  out <- masmr(
    data = teacher_expectancy,
    methodology_mods = c("factor(tester)"),
    substantive_mods = c("year", "weeks", "factor(setting)"),
    formula = yi ~ 1 + year + weeks + factor(setting) + factor(tester),
    studyID = "study",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    estimation_method = "REML"
  )

  expect_s3_class(out, "masmr")
  expect_s3_class(out$stage1, "mars")
  expect_s3_class(out$stage2, "mars")
  expect_identical(out$joint, out$stage2)
  expect_identical(out$baseline, out$stage1)
  expect_equal(out$stage2$effect_size, out$stage1$effect_size)
})

test_that("masmr preserves intercept-free formulas in formula workflow", {
  out <- masmr(
    data = teacher_expectancy,
    methodology_mods = c("factor(tester)"),
    substantive_mods = c("year"),
    formula = yi ~ 0 + year + factor(tester),
    studyID = "study",
    variance = "vi",
    varcov_type = "univariate",
    structure = "univariate",
    intercept = FALSE,
    estimation_method = "MLE"
  )

  stage1_txt <- paste(deparse(out$stage1$formula), collapse = " ")
  stage2_txt <- paste(deparse(out$stage2$formula), collapse = " ")
  expect_match(stage1_txt, "~ 0 \\+ factor\\(tester\\)")
  expect_match(stage2_txt, "~ 0 \\+ factor\\(tester\\) \\+ year")
})

test_that("masmr preserves multiple random terms in formula workflow", {
  dat <- teacher_expectancy
  # Identical grouping terms deliberately exercise singular random effects.
  dat$district <- dat$study

  f1 <- build_masmr_formula(
    "yi",
    mods = c("year"),
    random_terms = c("(1 | study)", "(1 | district)"),
    include_intercept = TRUE
  )
  expect_match(
    paste(deparse(f1), collapse = " "),
    "yi ~ 1 \\+ year \\+ \\(1 \\| study\\) \\+ \\(1 \\| district\\)"
  )

  expect_warning(expect_warning(out <- masmr(
    data = dat,
    methodology_mods = c("factor(tester)"),
    substantive_mods = c("year"),
    formula = yi ~ 1 + year + factor(tester) + (1 | study) + (1 | district),
    studyID = "study",
    variance = "vi",
    varcov_type = "univariate",
    structure = "multilevel",
    estimation_method = "MLE"
  ), "Hessian inversion failed"), "Hessian inversion failed")

  expect_s3_class(out, "masmr")
  expect_s3_class(out$stage1, "mars")
  expect_s3_class(out$stage2, "mars")
})

test_that("masmr supports smd-style workflow", {
  dat <- smd_data
  dat$effect <- ave(dat$study, dat$study, FUN = seq_along)
  dat$substantive <- seq_len(nrow(dat))^2

  out <- masmr(
    data = dat,
    methodology_mods = c("N"),
    substantive_mods = c("substantive"),
    studyID = "study",
    effectID = "effect",
    sample_size = "N",
    effectsize_type = "smd",
    effectsize_name = "d",
    varcov_type = "outcome",
    structure = "UN",
    estimation_method = "FE"
  )

  expect_s3_class(out, "masmr")
  expect_equal(out$workflow, "smd")
  expect_equal(out$baseline$Ss, out$joint$Ss)
  expect_equal(out$joint$effect_size, out$joint$data$d)
  expect_true("substantive" %in% colnames(out$joint$design_matrix))
  expect_s3_class(summary(out), "summary.masmr")
})

test_that("joint MASMR agrees with independent GLS for correlated moderators", {
  set.seed(432)
  n <- 40; m <- as.numeric(scale(rnorm(n)))
  z <- as.numeric(scale(resid(lm(rnorm(n) ~ m))))
  x <- .8*m + .6*z
  d <- data.frame(study=1:n, yi=1+2*x+3*m, vi=seq(.05,.2,length.out=n), m=m, x=x)
  for(intercept in c(TRUE,FALSE)) {
    f <- if(intercept) yi~m+x else yi~0+m+x
    out <- masmr(d,"m","x",formula=f,studyID="study",variance="vi",
                 varcov_type="univariate",structure="univariate",estimation_method="MLE",tau2=0)
    X <- model.matrix(f,d); V <- solve(crossprod(X,X/d$vi))
    b <- V%*%crossprod(X,d$yi/d$vi)
    expect_equal(as.numeric(out$joint$beta_r),as.numeric(b),tolerance=1e-8)
    expect_equal(unname(out$joint$varcov_beta),unname(V),tolerance=1e-8)
    k <- which(colnames(X)=="x")
    expect_equal(out$substantive_coefficients$estimate,as.numeric(b[k]),tolerance=1e-8)
    expect_equal(out$substantive_test$statistic,as.numeric(b[k]^2/V[k,k]),tolerance=1e-8)
    expect_equal(out$joint$effect_size,d$yi)
  }
})

test_that("MASMR preserves sampling covariance and shares missing-data rows", {
  d <- teacher_expectancy
  d$year[1] <- NA
  out <- masmr(d,"factor(tester)","year",formula=yi~1,studyID="study",
               variance="vi",varcov_type="univariate",structure="univariate",estimation_method="FE")
  expect_identical(out$baseline$data,out$joint$data)
  expect_equal(out$baseline$Ss,out$joint$Ss)
  expect_true(all(is.finite(out$substantive_coefficients$std_error)))
})

test_that("MASMR parses random terms structurally and rejects unsupported modes", {
  expect_equal(extract_random_terms("(1 | study) + x"),"(1 | study)")
  expect_equal(extract_random_terms("x + (1 + log(time) | study)"),"(1 + log(time) | study)")
  expect_length(extract_random_terms("x + (m + z)"),0)
  parts <- masmr_formula_parts(quote(x + (1 | study) - 1))
  expect_equal(parts$random,"(1 | study)")
  expect_equal(attr(terms(as.formula(call("~", parts$fixed))),"intercept"),0L)
  args <- list(data=teacher_expectancy,methodology_mods="factor(tester)",
       substantive_mods="year",formula=yi~1,studyID="study",variance="vi",
       varcov_type="univariate",structure="univariate")
  expect_error(do.call(masmr,c(args,list(lasso=TRUE))),"lasso")
  expect_s3_class(do.call(masmr,c(args,list(missing="em"))), "masmr")
  args$substantive_mods <- "factor(tester)"
  expect_error(do.call(masmr,args),"overlap")
})

test_that("MASMR joint fit matches direct REML and groups factor contrasts", {
  d <- teacher_expectancy
  args <- list(data=d,studyID="study",variance="vi",varcov_type="univariate",
               structure="univariate",estimation_method="REML")
  out <- do.call(masmr,c(args,list(methodology_mods="year",
                         substantive_mods=c("weeks","factor(tester)"),formula=yi~1)))
  direct <- do.call(mars,c(args,list(formula=yi~year+weeks+factor(tester))))
  expect_equal(out$joint$beta_r,direct$beta_r)
  expect_equal(out$joint$varcov_beta,direct$varcov_beta)
  expect_equal(out$substantive_test$df,ncol(direct$design_matrix)-2L)
  expect_false("year" %in% out$substantive_coefficients$term)
  bad <- out$joint; bad$optim_values$convergence <- 1
  expect_true(is.na(masmr_substantive_inference(bad,3L)$test$p_value))
})
