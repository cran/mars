assessment_fit <- function(means=c(.2,.6,.2),spread=c(-.1,0,.1)) {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),
    b=rep(c("B","C","C"),3),g=rep(means,3)+rep(spread,each=3),v=.04)
  network_meta(d,"s","a","b","g","v",heterogeneity="none")
}

test_that("incoherence exposes independent direct/indirect differences and migration guidance", {
  f <- assessment_fit(spread=c(0,0,0))
  for(method in c("conditional","ML")) {
    n <- network_incoherence(f,method,adjust="holm",level=.90)
    old <- network_nodesplit(f,method,adjust="holm",level=.90)
    expect_s3_class(n,"nma_incoherence")
    expect_equal(n$difference,c(-.2,.2,-.2),tolerance=1e-8)
    expect_equal(n$se,rep(.2,3),tolerance=1e-8)
    expect_equal(n$p_value,rep(2*pnorm(-1),3),tolerance=1e-8)
    expect_equal(n$p_adjusted,p.adjust(n$p_value,"holm"))
    expect_equal(n$lower,old$lower)
    expect_equal(n$direct,old$direct)
    expect_identical(attr(n,"allocation"),attr(old,"allocation"))
    expect_equal(n[1,,drop=FALSE]$difference,-.2,tolerance=1e-8)
    expect_error(n$global,"network_design_incoherence")
    expect_error(n$local,"network_design_incoherence")
  }
  pair <- data.frame(treatment_1="A",treatment_2="B")
  n <- network_incoherence(f,comparisons=pair)
  expect_equal(nrow(n),1L)
  expect_identical(attr(n,"adjustment")$size,1L)
  expect_warning(design_tests <- network_incoherence(f,"wald"),"returns design tests")
  expect_identical(design_tests,network_design_incoherence(f))
  expect_error(network_incoherence(f,"wald",comparisons=pair),"comparisons and level")
  expect_error(network_incoherence(f,level=1),"level")
})

test_that("heterogeneity is distinct from incoherence and Q components are additive", {
  f <- assessment_fit(means=c(.2,.4,.2),spread=c(-1,0,1))
  h <- network_heterogeneity(f)
  expect_equal(h$overall$statistic,150,tolerance=1e-8)
  expect_equal(h$overall$df,6L)
  expect_lt(h$overall$p_value,1e-10)
  expect_equal(h$by_design$statistic,rep(50,3),tolerance=1e-8)
  expect_equal(h$by_design$df,rep(2L,3))
  expect_equal(sum(h$by_design$statistic),h$overall$statistic,tolerance=1e-8)
  expect_equal(sum(h$by_design$df),h$overall$df)
  expect_equal(h$decomposition$statistic[3],0,tolerance=1e-8)
  expect_equal(network_incoherence(f)$difference,rep(0,3),tolerance=1e-8)
  expect_equal(network_design_incoherence(f)$global$statistic,0,tolerance=1e-8)
  expect_identical(h$fitted_heterogeneity,f$heterogeneity_summary)
  # Conflicting design means can occur with no within-design variability.
  conflict <- assessment_fit(means=c(.2,1.4,.2),spread=c(0,0,0))
  expect_equal(network_heterogeneity(conflict)$overall$statistic,0,tolerance=1e-8)
  expect_lt(network_design_incoherence(conflict)$global$p_value,.001)
})

test_that("heterogeneity design contributions preserve multi-arm sampling covariance", {
  arms <- read.csv(test_path("fixtures","senn2013-arms.csv"))
  z <- network_arm_data(arms,"study","treatment",mean="mean",sd="sd",n="n")
  fit <- function(h) network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,
    reference="Placebo",heterogeneity=h,diagnostics=FALSE)
  h <- network_heterogeneity(fit("none"))
  expect_equal(h$overall$statistic,74.4498408279668,tolerance=1e-6)
  expect_equal(h$overall$df,11L)
  expect_equal(sum(h$by_design$statistic),h$overall$statistic,tolerance=1e-8)
  expect_equal(sum(h$by_design$df),11L)
  expect_identical(h$by_design,network_heterogeneity(fit("common"))$by_design)
  expect_equal(sum(h$by_design$studies),26L)
  expect_equal(sum(h$by_design$contrasts),27L)
  expect_true(all(is.na(h$by_design$p_value[h$by_design$df==0])))
})

test_that("shared moderator parameters do not manufacture independent design tests", {
  d <- data.frame(s=1:18,a=rep(c("A","A","B"),6),b=rep(c("B","C","C"),6),
    age=rep(seq(-1,1,length.out=6),each=3),
    g=rep(c(.2,.6,.2),6)+rep(c(-.2,.1,.3,-.1,0,.2),each=3),v=.04)
  f <- network_meta(d,"s","a","b","g","v",moderators=~age,heterogeneity="none")
  h <- network_heterogeneity(f)
  expect_true(all(is.na(h$by_design$df)))
  expect_true(all(is.na(h$by_design$p_value)))
  expect_true(all(grepl("shared across designs",h$by_design$reason)))
  expect_equal(sum(h$by_design$statistic),h$overall$statistic,tolerance=1e-8)
  expect_equal(h$overall$df,13L)
})

test_that("no independent indirect route remains nonestimable under the new interface", {
  arms <- data.frame(s=rep(1:4,each=3),t=rep(c("A","B","C"),4),
    m=rep(c(0,.2,.5),4),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd",n="n")
  f <- network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,heterogeneity="none")
  n <- network_incoherence(f)
  expect_false(any(n$estimable))
  expect_true(all(grepl("No independent indirect",n$reason)))
  expect_false(network_design_incoherence(f)$global$estimable)
  h <- network_heterogeneity(f)
  expect_equal(h$overall$df,6L)
  expect_equal(h$by_design$df,6L)
  # One contrast supplies neither a residual heterogeneity test nor an indirect route.
  one <- network_meta(data.frame(s=1,a="A",b="B",g=.2,v=.04),"s","a","b","g","v")
  expect_equal(network_heterogeneity(one)$overall$df,0L)
  expect_true(is.na(network_heterogeneity(one)$overall$p_value))
  expect_error(network_heterogeneity(list()),"coherent network model")
})

test_that("the redundant inconsistency alias is not part of the package API", {
  expect_false("network_inconsistency" %in% getNamespaceExports("mars"))
  expect_false(exists("network_inconsistency",envir=asNamespace("mars"),inherits=FALSE))
})

test_that("incoherence prints only estimable Senn comparisons without changing its family", {
  f <- senn2013_models()$random
  result <- network_incoherence(f,adjust="holm")
  original <- result
  shown <- capture.output(print(result))
  all <- capture.output(print(result,estimable_only=FALSE))
  expect_equal(sum(result$estimable),11L)
  expect_equal(nrow(result),45L)
  expect_identical(attr(result,"adjustment")$size,45L)
  expect_false(any(grepl("No estimable direct|No independent indirect",shown)))
  expect_true(any(grepl("No estimable direct|No independent indirect",all)))
  # Only the first printed panel begins with treatment labels, one line per pair.
  row_pattern <- paste0("^\\s*(",paste(f$treatments,collapse="|"),")\\s+")
  expect_equal(sum(grepl(row_pattern,shown)),11L)
  expect_equal(sum(grepl(row_pattern,all)),45L)
  expect_identical(result,original)
  expect_equal(result$p_adjusted,p.adjust(result$p_value,"holm",n=45L))
  capture.output(returned <- withVisible(print(result)))
  expect_false(returned$visible)
  expect_identical(returned$value,result)
  expect_error(print(result,estimable_only=NA),"TRUE or FALSE")
  expect_error(print(result,estimable_only=c(TRUE,FALSE)),"TRUE or FALSE")
  expect_error(print(result,estimable_only=1),"TRUE or FALSE")
})

test_that("incoherence printing explains an empty estimable subset", {
  d <- data.frame(s=1,a="A",b="B",g=.2,v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
  result <- network_incoherence(f)
  shown <- capture.output(print(result))
  expect_identical(tail(shown,1),"No estimable direct/indirect comparisons are available.")
  expect_true(any(grepl("Question: Do direct and independent indirect estimates disagree",shown,fixed=TRUE)))
  expect_equal(nrow(result),1L)
  expect_false(result$estimable)
  expect_true(any(grepl("No independent indirect",capture.output(print(result,estimable_only=FALSE)))))
})
