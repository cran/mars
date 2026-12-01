summary_display_fit <- function(reference="B",inference="model") {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3)+rep(c(-.1,0,.1),each=3),v=.04)
  network_meta_coherent(d,"s","a","b","g","v",reference=reference,
    inference=inference,adjust="holm",diagnostics=FALSE)
}

test_that("default contrast displays avoid duplicate basic coefficients", {
  f <- summary_display_fit()
  stored <- serialize(f,NULL)
  for(comparisons in c("reference","all")) {
    compact <- capture.output(print(f,comparisons=comparisons,digits=3))
    full <- capture.output(print(f,comparisons=comparisons,digits=3,detailed=TRUE))
    expect_false(any(grepl("Coefficient tests:",compact,fixed=TRUE)))
    expect_false(any(grepl("^\\s*d_[AC]\\s",compact)))
    expect_true(any(grepl("Coefficient tests:",full,fixed=TRUE)))
    expect_equal(sum(grepl("^\\s*d_[AC]\\s",full)),2L)
    expect_true(any(grepl("statistic",compact,fixed=TRUE)))
    expect_true(any(grepl("Normal (z)",compact,fixed=TRUE)))
    s <- summary(f,detailed=TRUE,comparisons=comparisons,digits=3)
    expect_identical(attr(s,"display_detailed"),TRUE)
    expect_identical(capture.output(print(s)),full)
    expect_identical(capture.output(print(s,detailed=FALSE)),compact)
    expect_identical(s$effects,f$effects)
    expect_identical(s$fit_coefficients,f$fit_coefficients)
  }
  expect_identical(serialize(f,NULL),stored)
  for(value in list(NA,1,"yes",NULL,c(TRUE,FALSE))) {
    expect_error(summary(f,detailed=value),"detailed")
    expect_error(print(f,detailed=value),"detailed")
  }
  robust <- summary_display_fit(inference="CR1")
  expect_true(any(grepl("t (df = 8)",capture.output(print(robust)),fixed=TRUE)))
})

test_that("moderator coefficients stay visible across outcome strata", {
  d <- expand.grid(s=1:8,b=c("B","C"),occasion=c(.1,.2),stringsAsFactors=FALSE)
  d$a <- "A"; d$x <- d$s-4.5
  d$g <- ifelse(d$b=="B",.2,.5)+.03*d$x;d$v <- .04
  for(stratified in c(FALSE,TRUE)) {
    dat <- if(stratified) d else d[d$occasion==.1,]
    f <- network_meta_coherent(dat,"s","a","b","g","v",moderators="x",
      time=if(stratified) "occasion" else NULL,
      treatment_effects=if(stratified) "by_time" else "common",
      assume_independent=TRUE,heterogeneity="none",diagnostics=FALSE)
    for(comparisons in c("reference","all")) {
      out <- capture.output(print(f,comparisons=comparisons))
      expect_true(any(grepl("Moderator coefficient tests:",out,fixed=TRUE)))
      expect_equal(sum(grepl("^\\s*d_.*:x\\s",out)),if(stratified) 4L else 2L)
      expect_false(any(grepl("^\\s*d_[BC](::stratum[12])?\\s",out)))
      expect_identical(f$fit_coefficients$estimate,as.numeric(f$fit$beta))
    }
  }
})

test_that("contrast statistics do not overwrite an outcome/time identifier", {
  d <- expand.grid(s=1:5,b=c("B","C"),statistic=c(.12345,.12346),stringsAsFactors=FALSE)
  d$a <- "A"; d$g <- ifelse(d$b=="B",.2,.5); d$v <- .04
  f <- network_meta_coherent(d,"s","a","b","g","v",time="statistic",
    treatment_effects="by_time",assume_independent=TRUE,diagnostics=FALSE)
  out <- capture.output(print(f,digits=1))
  expect_true(any(grepl("0.12345",out,fixed=TRUE)))
  expect_true(any(grepl("0.12346",out,fixed=TRUE)))
  expect_true(any(grepl(".statistic",out,fixed=TRUE)))
  expect_identical(nma_display_contrasts(f,"reference")$statistic,rep(c(.12345,.12346),each=2))
})

test_that("reference displays match independently predicted contrast directions and intervals", {
  for(reference in c("A","B","C")) for(inference in c("model","CR1")) {
    f <- summary_display_fit(reference,inference)
    original <- f$effects
    shown <- nma_display_contrasts(f,"reference")
    expect_equal(nrow(shown),2L)
    expect_true(all(shown$treatment_1==reference))
    expect_setequal(shown$treatment_2,setdiff(c("A","B","C"),reference))
    prediction <- predict(f,shown[c("treatment_1","treatment_2")],
      se.fit=TRUE,interval="confidence",level=f$ci_level)
    expect_equal(shown$total,prediction$estimate,tolerance=1e-10)
    expect_equal(shown$total_se,prediction$se,tolerance=1e-10)
    expect_equal(shown$total_ci_lower,prediction$lower,tolerance=1e-10)
    expect_equal(shown$total_ci_upper,prediction$upper,tolerance=1e-10)
    expect_true(all(shown$total_ci_lower<=shown$total_ci_upper))
    keep <- original$treatment_1==reference | original$treatment_2==reference
    expect_equal(shown$total_p_value,original$total_p_value[keep])
    expect_equal(shown$total_p_adjusted,original$total_p_adjusted[keep])
    expect_identical(f$effects,original)
  }
})

test_that("print and summary default to reference and allow all-pair display", {
  f <- summary_display_fit()
  stored <- f$effects
  reference <- capture.output(print(f))
  expect_true(any(grepl("treatment minus B; reference comparisons",reference,fixed=TRUE)))
  expect_equal(sum(grepl("^\\s*[AC] - B\\s",reference)),2L)
  expect_false(any(grepl("^\\s*C - A\\s",reference)))
  all <- capture.output(print(f,comparisons="all"))
  expect_true(any(grepl("all pairs; treatment_2 minus treatment_1",all,fixed=TRUE)))
  expect_true(any(grepl("^\\s*C - A\\s",all)))
  s <- summary(f,comparisons="all")
  expect_identical(attr(s,"display_comparisons"),"all")
  expect_identical(capture.output(print(s)),all)
  expect_identical(capture.output(print(s,comparisons="reference")),reference)
  expect_identical(capture.output(print(summary(f))),reference)
  expect_null(attr(f,"display_comparisons",exact=TRUE))
  expect_identical(f$effects,stored)
  expect_identical(s$effects,stored)
  capture.output(returned <- withVisible(print(f)))
  expect_false(returned$visible)
  expect_error(print(f,comparisons="bad"),"arg")
  expect_error(summary(f,comparisons="bad"),"arg")
})

test_that("reference display preserves all mean strata", {
  d <- expand.grid(s=1:6,b=c("B","C"),o=c("pain","function"),stringsAsFactors=FALSE)
  d$a <- "A"; d$g <- ifelse(d$b=="B",.2,.6)+ifelse(d$o=="pain",.1,0);d$v <- .04
  f <- network_meta_coherent(d,"s","a","b","g","v",reference="B",outcome="o",
    treatment_effects="by_outcome",assume_independent=TRUE,diagnostics=FALSE)
  shown <- nma_display_contrasts(f,"reference")
  expect_equal(nrow(shown),4L)
  expect_equal(nrow(f$effects),6L)
  expect_true(all(shown$treatment_1=="B"))
  for(stratum in f$spec$stratum_cols)
    expect_setequal(shown[[stratum]],f$effects[[stratum]])
  prediction <- predict(f,shown[c("treatment_1","treatment_2",f$spec$stratum_cols)],interval="confidence")
  expect_equal(shown$total,prediction$estimate,tolerance=1e-10)
})

test_that("Senn displays nine Placebo comparisons while retaining the full family", {
  f <- senn2013_models()$random
  before <- f$effects
  shown <- nma_display_contrasts(f,"reference")
  expect_equal(nrow(shown),9L)
  expect_true(all(shown$treatment_1=="Placebo"))
  expect_equal(nrow(nma_display_contrasts(f,"all")),45L)
  expect_equal(nrow(f$effects),45L)
  expect_identical(f$adjustment$size,45L)
  expect_identical(f$effects,before)
  # Diagnostic hypotheses and league tables continue to include the full network.
  expect_equal(nrow(network_incoherence(f)),45L)
  expect_equal(dim(network_league_table(f)),c(10L,10L))
})

test_that("network overview counts multi-arm design pairs rather than basis rows", {
  f <- senn2013_models()$random
  expect_equal(nma_network_overview(f),list(studies=26L,pairwise_comparisons=28L,
    unique_pairs=15L,treatments=10L,designs=15L,contrast_rows=27L))
  text <- capture.output(print(f))
  expect_true(any(grepl("Pairwise comparisons:\\s+28",text)))
  expect_true(any(grepl("Treatments:\\s+10",text)))
  expect_true(any(grepl("Designs:\\s+15",text)))
  expect_true(any(grepl("Residual variation (sampling covariance only)",text,fixed=TRUE)))
  # Selection and the model reference cannot change network counts.
  expect_identical(nma_network_overview(summary(f,comparisons="all")),nma_network_overview(f))
  d <- f$fit$data
  old <- d$treatment_1;d$treatment_1 <- d$treatment_2;d$treatment_2 <- old
  d$effect <- -d$effect
  reversed <- network_meta_coherent(d,"study_id","treatment_1","treatment_2","effect","variance",
    reference="Metformin",sampling_covariance=f$fit$sampling_covariance,
    observation_id=".observation_id",diagnostics=FALSE)
  expect_identical(nma_network_overview(reversed),nma_network_overview(f))
})

test_that("repeated outcomes do not duplicate study-design pair counts", {
  d <- expand.grid(s=1:6,b=c("B","C"),o=c("pain","function"),stringsAsFactors=FALSE)
  d$a <- "A";d$g <- ifelse(d$b=="B",.2,.6);d$v <- .04
  f <- network_meta_coherent(d,"s","a","b","g","v",outcome="o",
    treatment_effects="by_outcome",assume_independent=TRUE,diagnostics=FALSE)
  expect_equal(nma_network_overview(f),list(studies=6L,pairwise_comparisons=18L,
    unique_pairs=3L,treatments=3L,designs=1L,contrast_rows=24L))
})

test_that("residual Q and I2 retain numerical benchmarks and defined boundaries", {
  x <- senn2013_models()
  r <- nma_residual_variation(x$random)
  expect_equal(r$Q,c(96.9840650655013,74.4498408279668,22.5342242375345),tolerance=1e-7)
  expect_equal(r$df,c(18L,11L,7L))
  expect_equal(r$I2_percent[1:2],c(81.44025,85.22495),tolerance=1e-6)
  expect_true(is.na(r$I2_percent[3]))
  expect_equal(r,nma_residual_variation(x$common),tolerance=1e-10)
  expect_equal(r$Q[1],sum(r$Q[2:3]),tolerance=1e-10)
  # Analytic coherent means with within-design residuals -1, 0, 1 and variance .04.
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.4,.2),3)+rep(c(-1,0,1),each=3),v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
  v <- nma_residual_variation(f)
  expect_equal(v$Q,c(150,150,0),tolerance=1e-8)
  expect_equal(v$df,c(7L,6L,1L))
  expect_equal(v$I2_percent[1:2],c(95.3333333333,96),tolerance=1e-8)
  d$g <- rep(c(.2,.4,.2),3)
  zero <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
  expect_equal(nma_residual_variation(zero)$I2_percent[1:2],c(0,0))
  one <- network_meta_coherent(d[1,,drop=FALSE],"s","a","b","g","v",diagnostics=FALSE)
  expect_true(all(is.na(nma_residual_variation(one)$I2_percent)))
})
