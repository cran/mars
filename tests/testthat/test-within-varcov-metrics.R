make_shared_control_data <- function() {
  data.frame(
    study = c("s1", "s1", "s2"),
    control_id = c("c1", "c1", "c2"),
    yi = c(0.20, 0.35, 0.10),
    nt = c(50, 55, 48),
    nc = c(60, 60, 52),
    tpos = c(20, 18, 16),
    tneg = c(30, 37, 32),
    cpos = c(15, 15, 14),
    cneg = c(45, 45, 38),
    stringsAsFactors = FALSE
  )
}

test_that("smd_shared_control varcov returns positive within-study covariance", {
  dat <- make_shared_control_data()

  S <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "smd_shared_control"
  )

  expect_equal(length(S), 2)
  expect_equal(dim(S[[1]]), c(2, 2))
  expect_true(all(diag(S[[1]]) > 0))
  expect_true(S[[1]][1, 2] > 0)
})

test_that("log_rr and log_or shared-control varcov types build covariance matrices", {
  dat <- make_shared_control_data()

  S_rr <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "log_rr"
  )

  S_or <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "log_or"
  )

  expect_equal(length(S_rr), 2)
  expect_equal(length(S_or), 2)
  expect_true(S_rr[[1]][1, 2] > 0)
  expect_true(S_or[[1]][1, 2] > 0)
  expect_true(all(diag(S_rr[[1]]) > 0))
  expect_true(all(diag(S_or[[1]]) > 0))
})

test_that("proportion and proportion_diff varcov types are available", {
  dat_prop <- data.frame(
    study = c("s1", "s1", "s2"),
    events = c(14, 18, 10),
    n = c(60, 62, 55),
    stringsAsFactors = FALSE
  )

  S_prop <- mars:::within_varcov(
    data = dat_prop,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "proportion"
  )

  expect_equal(length(S_prop), 2)
  expect_equal(dim(S_prop[[1]]), c(2, 2))
  expect_true(all(diag(S_prop[[1]]) > 0))
  expect_equal(S_prop[[1]][1, 2], 0)

  dat_diff <- make_shared_control_data()
  S_diff <- mars:::within_varcov(
    data = dat_diff,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "proportion_diff"
  )

  expect_equal(length(S_diff), 2)
  expect_equal(dim(S_diff[[1]]), c(2, 2))
  expect_true(all(diag(S_diff[[1]]) > 0))
  expect_true(S_diff[[1]][1, 2] > 0)
})

test_that("continuous shared-control metrics build covariance matrices", {
  dat <- data.frame(
    study = c("s1", "s1", "s2"),
    control_id = c("c1", "c1", "c2"),
    yi = c(1.2, 1.8, 0.8),
    mt = c(5.8, 6.1, 5.2),
    mc = c(4.6, 4.6, 4.4),
    sdt = c(1.4, 1.5, 1.3),
    sdc = c(1.2, 1.2, 1.1),
    nt = c(45, 48, 42),
    nc = c(50, 50, 44),
    stringsAsFactors = FALSE
  )

  S_md <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "mean_diff"
  )

  dat$yi <- log(dat$mt / dat$mc)
  S_rom <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "log_response_ratio"
  )

  expect_equal(length(S_md), 2)
  expect_equal(dim(S_md[[1]]), c(2, 2))
  expect_true(all(diag(S_md[[1]]) > 0))
  expect_true(S_md[[1]][1, 2] > 0)
  expect_true(all(diag(S_rom[[1]]) > 0))
  expect_true(S_rom[[1]][1, 2] > 0)
})

test_that("standardized mean change uses pre-post and outcome correlations", {
  dat <- data.frame(
    study = c("s1", "s1", "s2"),
    sample_id = c("a", "a", "b"),
    yi = c(0.35, 0.42, 0.22),
    n = c(40, 40, 35),
    r_pre_post = c(0.60, 0.60, 0.55),
    r2do = c(0.50, 0.50, 0.40),
    stringsAsFactors = FALSE
  )

  S <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "standardized_mean_change"
  )

  expect_equal(length(S), 2)
  expect_equal(dim(S[[1]]), c(2, 2))
  expect_true(all(diag(S[[1]]) > 0))
  expect_true(S[[1]][1, 2] > 0)
})

test_that("rate ratio and rate difference shared-control metrics are available", {
  dat <- data.frame(
    study = c("s1", "s1", "s2"),
    control_id = c("c1", "c1", "c2"),
    event_t = c(18, 21, 12),
    event_c = c(15, 15, 10),
    person_time_t = c(120, 130, 100),
    person_time_c = c(140, 140, 95),
    stringsAsFactors = FALSE
  )
  dat$yi <- log((dat$event_t / dat$person_time_t) /
                  (dat$event_c / dat$person_time_c))

  S_rr <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "log_rate_ratio"
  )

  dat$yi <- (dat$event_t / dat$person_time_t) -
    (dat$event_c / dat$person_time_c)
  S_rd <- mars:::within_varcov(
    data = dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "rate_difference"
  )

  expect_true(all(diag(S_rr[[1]]) > 0))
  expect_true(S_rr[[1]][1, 2] > 0)
  expect_true(all(diag(S_rd[[1]]) > 0))
  expect_true(S_rd[[1]][1, 2] > 0)
})

test_that("transformed proportions, hazard ratios, partial correlations, and reliability are diagonal metrics", {
  prop_dat <- data.frame(
    study = c("s1", "s1", "s2"),
    events = c(14, 18, 10),
    n = c(60, 62, 55),
    stringsAsFactors = FALSE
  )

  S_logit <- mars:::within_varcov(
    data = prop_dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "logit_proportion"
  )
  S_arc <- mars:::within_varcov(
    data = prop_dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "arcsine_proportion"
  )
  S_ft <- mars:::within_varcov(
    data = prop_dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "freeman_tukey_proportion"
  )

  expect_true(all(diag(S_logit[[1]]) > 0))
  expect_true(all(diag(S_arc[[1]]) > 0))
  expect_true(all(diag(S_ft[[1]]) > 0))
  expect_equal(S_logit[[1]][1, 2], 0)

  hr_dat <- data.frame(study = c("s1", "s1"), yi = c(0.2, -0.1), sei = c(0.12, 0.15))
  S_hr <- mars:::within_varcov(
    data = hr_dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "log_hr"
  )
  expect_equal(diag(S_hr[[1]]), hr_dat$sei^2)

  pc_dat <- data.frame(study = c("s1", "s1"), yi = c(0.2, 0.3), n = c(80, 82), p = c(3, 3))
  S_pc <- mars:::within_varcov(
    data = pc_dat,
    N = NULL,
    effect_name = "yi",
    study = "study",
    type = "partial_cor"
  )
  expect_true(all(diag(S_pc[[1]]) > 0))

  rel_dat <- data.frame(study = c("s1", "s1"), alpha = c(0.82, 0.78), n = c(100, 95), items = c(8, 7))
  S_rel <- mars:::within_varcov(
    data = rel_dat,
    N = NULL,
    effect_name = "alpha",
    study = "study",
    type = "reliability"
  )
  expect_true(all(diag(S_rel[[1]]) > 0))
})

test_that("Fisher z correlation types apply delta-method covariance scaling", {
  cor_dat <- data.frame(
    study = c("s1", "s1", "s1"),
    zi = atanh(c(0.20, 0.12, 0.08)),
    N = c(100, 100, 100)
  )

  S_z <- mars:::within_varcov(
    data = cor_dat,
    N = "N",
    effect_name = "zi",
    study = "study",
    type = "fisher_z_simple"
  )

  expect_equal(length(S_z), 1)
  expect_equal(dim(S_z[[1]]), c(3, 3))
  expect_true(all(diag(S_z[[1]]) > 0))
})
