test_that("replicate_jackknife leaves out one row per replication for single-level data", {
  local_mocked_bindings(
    mars = function(data, ...) list(data = data),
    .package = "mars"
  )

  dat <- data.frame(
    row_id = 1:5,
    study = 1:5,
    yi = seq(0.1, 0.5, by = 0.1),
    stringsAsFactors = FALSE
  )

  out <- replicate_jackknife(
    data = dat,
    structure = "univariate",
    studyID = "study",
    effectID = NULL,
    sample_size = "study",
    effectsize_type = "smd",
    effectsize_name = "yi",
    varcov_type = "univariate"
  )
  expect_length(out, nrow(dat))
  expect_false("parallel" %in% names(formals(replicate_jackknife)))

  for (i in seq_len(nrow(dat))) {
    expect_equal(nrow(out[[i]]$data), nrow(dat) - 1)
    expect_false(dat$row_id[i] %in% out[[i]]$data$row_id)
  }
})


test_that("replicate_jackknife leaves out one highest-level cluster for multilevel data", {
  local_mocked_bindings(
    mars = function(data, ...) list(data = data),
    .package = "mars"
  )

  dat <- data.frame(
    row_id = 1:6,
    district = c("d1", "d1", "d2", "d2", "d3", "d3"),
    study = c("s1", "s2", "s3", "s4", "s5", "s6"),
    yi = rnorm(6),
    stringsAsFactors = FALSE
  )

  out <- replicate_jackknife(
    data = dat,
    structure = "multilevel",
    formula = yi ~ 1 + (1 | district/study),
    studyID = "district",
    effectID = NULL,
    sample_size = "row_id",
    effectsize_type = "smd",
    effectsize_name = "yi",
    variance = "row_id",
    varcov_type = "multilevel"
  )
  kept_cluster_names <- names(out)
  expect_setequal(kept_cluster_names, unique(dat$district))

  for (cluster in kept_cluster_names) {
    expect_false(cluster %in% out[[cluster]]$data$district)
    expect_equal(
      nrow(out[[cluster]]$data),
      nrow(dat) - sum(dat$district == cluster)
    )
  }
})

test_that("replicate_jackknife can target publication-bias models", {
  local_mocked_bindings(
    mars = function(data, ...) {
      list(
        data = data,
        structure = "univariate",
        design_matrix = matrix(1, nrow = nrow(data), ncol = 1, dimnames = list(NULL, "(Intercept)"))
      )
    },
    publication_bias = function(mars_object, method, ...) {
      list(
        method = method,
        data = mars_object$data
      )
    },
    .package = "mars"
  )

  dat <- data.frame(
    row_id = 1:4,
    study = 1:4,
    yi = seq(0.1, 0.4, by = 0.1),
    vi = seq(0.01, 0.04, by = 0.01),
    stringsAsFactors = FALSE
  )

  out <- replicate_jackknife(
    data = dat,
    structure = "univariate",
    studyID = "study",
    effectID = NULL,
    sample_size = "study",
    effectsize_type = "smd",
    effectsize_name = "yi",
    varcov_type = "univariate",
    jackknife_target = "beta_selection",
    publication_bias_args = list(p_value_tail = "two.sided")
  )

  expect_length(out, nrow(dat))
  expect_true(all(vapply(out, function(x) identical(x$method, "beta_selection"), logical(1))))
  expect_true(all(vapply(out, function(x) nrow(x$data) == nrow(dat) - 1L, logical(1))))
})

test_that("mars_alt_estimation forwards jackknife publication-bias targets", {
  local_mocked_bindings(
    mars = function(data, ...) {
      list(
        data = data,
        structure = "univariate",
        design_matrix = matrix(1, nrow = nrow(data), ncol = 1, dimnames = list(NULL, "(Intercept)"))
      )
    },
    publication_bias = function(mars_object, method, ...) {
      structure(list(method = method, data = mars_object$data), class = "pub_bias")
    },
    .package = "mars"
  )

  dat <- data.frame(
    row_id = 1:3,
    study = 1:3,
    yi = c(0.1, 0.2, 0.3),
    vi = c(0.01, 0.02, 0.03),
    stringsAsFactors = FALSE
  )

  out <- mars_alt_estimation(
    type = "jackknife",
    data = dat,
    structure = "univariate",
    studyID = "study",
    effectID = NULL,
    sample_size = "study",
    effectsize_type = "smd",
    effectsize_name = "yi",
    varcov_type = "univariate",
    jackknife_target = "logistic_selection"
  )

  expect_length(out, nrow(dat))
  expect_true(all(vapply(out, function(x) identical(x$method, "logistic_selection"), logical(1))))
})

test_that("publication-bias omissions match manual full-workflow refits", {
  skip_unless_extended()
  args<-list(data=teacher_expectancy,studyID="study",effectID=NULL,sample_size=NULL,
    formula=yi~1,variance="vi",varcov_type="univariate",structure="univariate",tau2=0)
  manual_args<-args;manual_args$data<-teacher_expectancy[-2,]
  base<-do.call(mars,manual_args)
  for(method in c("beta_selection","beta_binomial","logistic_selection")) {
    manual<-suppressWarnings(publication_bias(base,method=method,maxit=100))
    omitted<-suppressWarnings(do.call(sample_jackknife,
      c(list(leave_out=2,jackknife_target=method,publication_bias_args=list(maxit=100)),args)))
    expect_equal(omitted$coefficients,manual$coefficients)
    expect_equal(omitted$objective,manual$objective)
    expect_equal(omitted$selection,manual$selection)
  }
})

test_that("publication-bias jackknife refits match a small independent workflow", {
  data <- data.frame(study = 1:6, yi = c(-.5, .1, .4, -.2, .7, .3), vi = .1)
  args <- list(data = data, studyID = "study", effectID = NULL, sample_size = NULL,
               formula = yi ~ 1,
               variance = "vi", varcov_type = "univariate",
               structure = "univariate", tau2 = .05)
  manual_args <- args
  manual_args$data <- data[-2, ]
  controls <- list(method = "beta_binomial", n_bins = 3, starts = 1, maxit = 20)
  manual <- do.call(publication_bias, c(list(do.call(mars, manual_args)), controls))
  omitted <- do.call(sample_jackknife, c(args, list(
    leave_out = 2, jackknife_target = "beta_binomial",
    publication_bias_args = controls[names(controls) != "method"]
  )))

  expect_equal(omitted$coefficients, manual$coefficients)
  expect_equal(omitted$objective, manual$objective)
  expect_equal(omitted$selection, manual$selection)
})
