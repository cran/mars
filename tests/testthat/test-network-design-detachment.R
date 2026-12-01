detachment_triangle_fit <- function(reference="A") {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04)
  network_meta_coherent(d,"s","a","b","g","v",reference=reference,diagnostics=FALSE)
}

test_that("detachment preserves degrees of freedom and stored models", {
  models <- senn2013_models()
  x <- network_design_detachment(models$random)
  expect_equal(sum(x$detached$detachable),11L)
  expect_equal(nrow(x$detached),15L)
  expect_equal(x$global$statistic,22.5342242375345,tolerance=1e-6)
  expect_true(all(x$detached$statistic<=x$global$statistic+1e-9))
  expect_equal(x$detached$df+x$detached$added_df,rep(x$global$df,15))
  # A multi-arm design releases two independent parameters, not three pairs.
  triangle <- x$detached$design=="Acarbose | Metformin | Placebo"
  expect_equal(x$detached$added_df[triangle],2L)
  expect_equal(x$detached$df[triangle],5L)
  expect_identical(x$detached,network_design_detachment(models$common)$detached)
  stored <- serialize(models$random,NULL)
  capture.output(print(x,digits=3))
  expect_identical(serialize(models$random,NULL),stored)
})

test_that("rank-zero and zero-remaining-df results are explicit", {
  f <- detachment_triangle_fit()
  x <- network_design_detachment(f)
  # Each edge closes the only loop. Detaching any one consumes the full test df.
  expect_equal(x$global$statistic,1,tolerance=1e-9)
  expect_equal(x$global$df,1L)
  expect_true(all(x$detached$added_df==1))
  expect_true(all(x$detached$df==0))
  expect_true(all(is.na(x$detached$p_value)))
  expect_false(any(x$detached$estimable))
  expect_true(any(grepl("No detachable designs",capture.output(print(x)),fixed=TRUE)))
  full <- capture.output(print(x,detailed=TRUE,estimable_only=FALSE))
  expect_true(any(grepl("No remaining between-design",full,fixed=TRUE)))
  expect_equal(x$detached,network_design_detachment(detachment_triangle_fit("C"))$detached,tolerance=1e-9)
  tree <- network_meta_coherent(data.frame(s=1:4,a="A",b=rep(c("B","C"),2),g=.2,v=.04),
    "s","a","b","g","v",diagnostics=FALSE)
  t <- network_design_detachment(tree)
  expect_equal(t$global$df,0L)
  expect_false(any(t$detached$detachable))
  expect_true(all(is.na(t$detached$p_value)))
  expect_error(network_design_detachment(list()),"coherent network model")
})

test_that("detachment printing and summaries preserve full numerical results", {
  x <- network_design_detachment(senn2013_models()$random)
  stored <- serialize(x,NULL)
  out <- capture.output(returned <- withVisible(print(x,digits=3)))
  expect_false(returned$visible)
  expect_identical(returned$value,x)
  expect_true(any(grepl("Question:",out,fixed=TRUE)))
  expect_false(any(grepl("added_df|detachable estimable|No independent design",out)))
  s <- summary(x,digits=3,detailed=TRUE,estimable_only=FALSE)
  expect_identical(capture.output(print(s)),capture.output(print(x,digits=3,detailed=TRUE,estimable_only=FALSE)))
  expect_identical(capture.output(print(s,detailed=FALSE,estimable_only=TRUE)),out)
  expect_identical(serialize(x,NULL),stored)
  expect_error(print(x,digits=0),"digits")
  expect_error(summary(x,detailed=NA),"detailed")
  expect_error(summary(x,estimable_only=1),"estimable_only")
})

test_that("within-design printing shows testable Q without hiding stored rows", {
  x <- network_heterogeneity(senn2013_models()$random)
  stored <- serialize(x,NULL)
  out <- capture.output(print(x,digits=4))
  expect_s3_class(x,"nma_heterogeneity")
  expect_equal(sum(x$by_design$df>0),5L)
  expect_equal(nrow(x$by_design),15L)
  expect_false(any(grepl("studies|contrasts|reason|No residual degrees of freedom",out)))
  expect_true(any(grepl("Question:",out,fixed=TRUE)))
  s <- summary(x,digits=4,detailed=TRUE,estimable_only=FALSE)
  expect_identical(capture.output(print(s)),capture.output(print(x,digits=4,detailed=TRUE,estimable_only=FALSE)))
  expect_true(any(grepl("No residual degrees of freedom",capture.output(print(s)),fixed=TRUE)))
  expect_identical(capture.output(print(s,detailed=FALSE,estimable_only=TRUE)),out)
  expect_identical(serialize(x,NULL),stored)
  expect_error(print(x,digits=0),"digits")
  expect_error(summary(x,estimable_only=NA),"estimable_only")
  # Shared slopes invalidate independent per-design df, not the overall residual Q.
  d <- data.frame(s=1:18,a=rep(c("A","A","B"),6),b=rep(c("B","C","C"),6),
    age=rep(seq(-1,1,length.out=6),each=3),g=rep(c(.2,.6,.2),6),v=.04)
  f <- network_meta(d,"s","a","b","g","v",moderators=~age,heterogeneity="none",diagnostics=FALSE)
  h <- network_heterogeneity(f)
  expect_true(any(grepl("No independently testable",capture.output(print(h)),fixed=TRUE)))
  expect_true(all(is.na(h$by_design$df)))
  det <- network_design_detachment(f)
  expect_true(all(det$detached$df+det$detached$added_df==det$global$df))
})

test_that("partially identifiable multi-arm detachments are not presented as independent tests", {
  arms <- data.frame(s=c(rep("abc",3),rep("ab",2),rep("bd",2),rep("be",2),rep("de",2)),
    t=c("A","B","C","A","B","B","D","B","E","D","E"),
    m=c(0,.2,.5,0,.4,0,.1,0,.4,0,.1),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd",n="n")
  f <- network_meta_coherent(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,diagnostics=FALSE)
  x <- network_design_detachment(f)
  row <- x$detached[x$detached$design=="A | B | C",]
  expect_equal(row$design_df,2L)
  expect_equal(row$added_df,1L)
  expect_false(row$detachable)
  expect_false(row$estimable)
  expect_true(is.na(row$p_value))
  expect_match(row$reason,"cannot be separated")
  expect_false(any(grepl("A | B | C",capture.output(print(x)),fixed=TRUE)))
})
