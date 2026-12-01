test_that("CFA path annotations use fitted covariance parameters on their raw scale", {
  nodes <- c("y1","y2","F1","F2")
  S <- diag(c(.4,.7,2,3)); dimnames(S) <- list(nodes,nodes)
  S[3,4] <- S[4,3] <- .6
  fit <- structure(list(fit_measures=list(S_mat=S,
    wls_spec=list(free_params=data.frame(matrix="S",row=4L,col=4L)))),class="cfa_mars")
  out <- sr_path_covariance_data(fit,c("F1","F2"),c("y1","y2"))
  expect_equal(out$edges$value,.6)
  expect_equal(out$residuals$value,c(.4,.7))
  expect_equal(out$variances$value,c(2,3))
  expect_identical(out$variances$fixed,c(TRUE,FALSE))
  fit$fit_measures$S_mat[3,4] <- fit$fit_measures$S_mat[4,3] <- 0
  expect_equal(nrow(sr_path_covariance_data(fit,c("F1","F2"),c("y1","y2"))$edges),0)
})

test_that("synthesis_factor_report returns standardized report sections", {
  dat <- data.frame(
    study = rep(c("s1", "s2", "s3"), each = 3),
    numID = rep(1:3, times = 3),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45,
           0.35, 0.50, 0.40),
    N = c(40, 40, 40,
          200, 200, 200,
          60, 60, 60)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 300,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rpt <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "efa",
    n_factors = 1,
    synthesis_method = "weighted",
    synthesis_transform = "fisher_z",
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(rpt, "synthesis_report")
  expect_true(is.matrix(rpt$pooled_R))
  expect_true(is.matrix(rpt$se_matrix))
  expect_true(is.matrix(rpt$ci_lower_matrix))
  expect_true(is.matrix(rpt$heterogeneity_matrix))
  expect_true(is.list(rpt$model_decisions))
  expect_true(is.data.frame(rpt$publication_tables$pooled_correlation))
  expect_true(is.data.frame(rpt$publication_tables$heterogeneity))
  expect_true(is.data.frame(rpt$publication_tables$factor_loadings))
  expect_true(is.list(rpt$reproducibility))
  expect_true(is.list(rpt$limitations))
  expect_true(is.data.frame(rpt$plots$influence))
  expect_gt(nrow(rpt$plots$influence), 0)
  expect_no_error(capture.output(print(rpt)))
  expect_s3_class(summary(rpt), "synthesis_report")
})

test_that("synthesis_report plotting methods run for heatmaps, loadings, and influence", {
  dat <- data.frame(
    study = rep(c("s1", "s2"), each = 3),
    numID = rep(1:3, times = 2),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45),
    N = c(40, 40, 40,
          200, 200, 200)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 240,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rpt <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "cfa",
    cfa_model = "F =~ y1 + y2 + y3",
    synthesis_method = "average",
    pd_adjust = "eigen_clip"
  )

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(plot(rpt, type = "pooled_r"))
  expect_no_error(plot(rpt, type = "heterogeneity"))
  expect_no_error(plot(rpt, type = "residuals"))
  expect_no_error(plot(rpt, type = "calibration"))
  expect_no_error(plot(rpt, type = "loadings"))
  expect_no_error(plot(rpt, type = "path"))
  expect_no_error(plot(rpt, type = "path", path_covariances = FALSE,
                       path_residuals = FALSE, path_factor_variances = FALSE, path_digits = 2))
  expect_error(plot(rpt, type = "path", path_digits = -1), "path_digits")
  expect_no_error(plot(rpt, type = "influence"))
  expect_no_error(plot(rpt, type = "influence_heatmap"))
})

test_that("synthesis_report heatmaps handle long labels and legends", {
  rpt <- structure(list(
    plots = list(
      pooled_R = matrix(
        c(1, 0.42, -0.18, 0.07,
          0.42, 1, 0.31, -0.56,
          -0.18, 0.31, 1, -0.49,
          0.07, -0.56, -0.49, 1),
        nrow = 4,
        byrow = TRUE,
        dimnames = list(
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence"),
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence")
        )
      ),
      heterogeneity = matrix(
        c(0.00, 0.03, 0.08, 0.02,
          0.03, 0.00, 0.05, 0.11,
          0.08, 0.05, 0.00, 0.09,
          0.02, 0.11, 0.09, 0.00),
        nrow = 4,
        byrow = TRUE,
        dimnames = list(
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence"),
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence")
        )
      ),
      residuals = matrix(
        c(0.00, 0.04, -0.06, 0.02,
          0.04, 0.00, 0.03, -0.05,
          -0.06, 0.03, 0.00, -0.01,
          0.02, -0.05, -0.01, 0.00),
        nrow = 4,
        byrow = TRUE,
        dimnames = list(
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence"),
          c("Academic Performance", "Cognitive Flexibility", "Somatic Symptoms", "Self-Confidence")
        )
      ),
      influence = data.frame(study = c("s1", "s2"), frobenius_change = c(0.1, 0.2)),
      influence_detail = data.frame(
        study = c("Study with a long label 1", "Study with a long label 2"),
        pair = c("Academic Performance vs Cognitive Flexibility", "Somatic Symptoms vs Self-Confidence"),
        abs_delta = c(0.03, 0.08),
        stringsAsFactors = FALSE
      )
    ),
    factor_fit = structure(list(), class = "cfa_mars"),
    multi_group = NULL
  ), class = "synthesis_report")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 1200, height = 900)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)

  expect_no_error(plot(rpt, type = "pooled_r"))
  expect_no_error(plot(rpt, type = "heterogeneity"))
  expect_no_error(plot(rpt, type = "residuals"))
  expect_no_error(plot(rpt, type = "influence_heatmap"))
})

test_that("synthesis_report export helpers return markdown/html and docx guard works", {
  dat <- data.frame(
    study = rep(c("s1", "s2"), each = 3),
    numID = rep(1:3, times = 2),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45),
    N = c(40, 40, 40,
          200, 200, 200)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 240,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rpt <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "cfa",
    cfa_model = "F =~ y1 + y2 + y3",
    synthesis_method = "average",
    pd_adjust = "eigen_clip"
  )

  md <- as_markdown(rpt)
  html <- as_html(rpt)
  expect_true(is.character(md) && length(md) == 1)
  expect_true(grepl("# Synthesis Factor Report", md, fixed = TRUE))
  expect_true(is.character(html) && length(html) == 1)
  expect_true(grepl("<html>", html, fixed = TRUE))

  expect_error(as_docx(rpt, file = ""), "output file path")
  if(!(requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available())) {
    expect_error(
      as_docx(rpt, file = tempfile(fileext = ".docx")),
      "requires the rmarkdown package and pandoc"
    )
  }
})

test_that("synthesis_factor_report retires invalid multi-group checks", {
  dat <- data.frame(
    study = rep(c("s1", "s2", "s3", "s4"), each = 3),
    numID = rep(1:3, times = 4),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45,
           0.35, 0.50, 0.40,
           0.45, 0.60, 0.55),
    N = c(40, 40, 40,
          200, 200, 200,
          60, 60, 60,
          90, 90, 90),
    grp = rep(c("A", "A", "B", "B"), each = 3)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 390,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rpt <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "cfa",
    cfa_model = "F =~ y1 + y2 + y3",
    group_var = "grp",
    synthesis_method = "average",
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(rpt, "synthesis_report")
  expect_true(is.list(rpt$multi_group))
  expect_false(rpt$multi_group$ok)
  expect_true(is.data.frame(rpt$multi_group$fit_by_group))
  expect_true(is.data.frame(rpt$multi_group$delta))
  expect_equal(nrow(rpt$multi_group$delta), 0L)
  expect_match(rpt$multi_group$message, "joint estimation")

  img <- tempfile(fileext = ".png")
  grDevices::png(filename = img, width = 900, height = 700)
  on.exit({
    if(grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(img)
  }, add = TRUE)
  expect_error(plot(rpt, type = "invariance"), "unavailable")
})

test_that("missing correlation handling and sensitivity comparison are reported", {
  dat <- data.frame(
    study = rep(c("s1", "s2", "s3"), each = 2),
    numID = rep(c(1, 2), times = 3), # pair 3 absent for all studies
    ri = c(0.40, 0.55,
           0.50, 0.65,
           0.35, 0.50),
    N = c(40, 40,
          200, 200,
          60, 60)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 300,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rpt <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "none",
    synthesis_method = "average",
    synthesis_transform = "none",
    missing_corr = "em",
    missing_sensitivity = TRUE,
    pd_adjust = "eigen_clip"
  )

  expect_s3_class(rpt, "synthesis_report")
  expect_true(rpt$model_decisions$missing_corr == "em")
  expect_true(is.list(rpt$missing_sensitivity))
  expect_true(is.data.frame(rpt$missing_sensitivity$comparison))
  expect_true(all(c("method", "frobenius_change", "max_abs_change") %in%
                  names(rpt$missing_sensitivity$comparison)))
  expect_true(all(c("available", "pairwise", "em") %in%
                  rpt$missing_sensitivity$comparison$method))
  expect_true("missing_data_sensitivity" %in% names(rpt$limitations))
  expect_no_error(as_markdown(rpt))
})

test_that("attenuation correction with reliability input changes pooled correlations", {
  dat <- data.frame(
    study = rep(c("s1", "s2", "s3"), each = 3),
    numID = rep(1:3, times = 3),
    ri = c(0.40, 0.55, 0.50,
           0.50, 0.65, 0.45,
           0.35, 0.50, 0.40),
    N = c(40, 40, 40,
          200, 200, 200,
          60, 60, 60),
    Variable1 = rep(c("y2", "y3", "y3"), times = 3),
    Variable2 = rep(c("y1", "y1", "y2"), times = 3)
  )

  mars_object <- structure(list(
    beta_r = c(0.45, 0.60, 0.475),
    varcov_beta = diag(3) * 1e-4,
    est_values = list(Tau = diag(3) * 0.02),
    variable_names = c("y2_y1", "y3_y1", "y3_y2"),
    sample_size = 300,
    data = dat,
    effect_size_name = "ri",
    effect_id = "numID",
    sample_size_name = "N",
    missing = "remove"
  ), class = "mars")

  rel <- c(y1 = 0.90, y2 = 0.80, y3 = 0.85)

  rpt_none <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "none",
    synthesis_method = "average",
    attenuation = "none"
  )
  rpt_attn <- synthesis_factor_report(
    mars_object = mars_object,
    factor_method = "none",
    synthesis_method = "average",
    attenuation = "correct",
    reliability = rel,
    reliability_missing = "error",
    attenuation_sensitivity = TRUE,
    reliability_scenarios = list(
      low = c(y1 = 0.80, y2 = 0.75, y3 = 0.78),
      high = c(y1 = 0.95, y2 = 0.92, y3 = 0.93)
    )
  )

  expect_true(rpt_attn$model_decisions$attenuation == "correct")
  expect_true(is.list(rpt_attn$model_decisions))
  expect_true(any(abs(rpt_none$pooled_R - rpt_attn$pooled_R) > 1e-6))
  expect_true(is.list(rpt_attn$attenuation_sensitivity))
  expect_true(is.data.frame(rpt_attn$attenuation_sensitivity$comparison))
  expect_true(all(c("scenario", "attenuation", "frobenius_change", "max_abs_change") %in%
                  names(rpt_attn$attenuation_sensitivity$comparison)))
  expect_true(any(grepl("^correct_", rpt_attn$attenuation_sensitivity$comparison$scenario)))
  expect_no_error(as_markdown(rpt_attn))
})
