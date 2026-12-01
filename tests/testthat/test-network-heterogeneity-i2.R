test_that("within-design I2 has a hand-calculated benchmark and defined boundaries", {
  fit <- function(effects) network_meta_coherent(data.frame(s=seq_along(effects),
    a="A",b="B",g=effects,v=1),"s","a","b","g","v",heterogeneity="none",diagnostics=FALSE)
  # Two effects (0,2) have mean 1 and squared standardized residuals 1+1.
  h <- network_heterogeneity(fit(c(0,2)))
  expect_equal(h$overall$statistic,2)
  expect_equal(h$overall$df,1L)
  expect_equal(h$overall$I2_percent,50)
  expect_equal(h$by_design$I2_percent,50)
  expect_equal(network_heterogeneity(fit(c(0,1)))$by_design$I2_percent,0)
  expect_equal(network_heterogeneity(fit(c(0,0)))$by_design$I2_percent,0)
  one <- network_heterogeneity(fit(0))
  expect_true(is.na(one$overall$I2_percent))
  expect_true(is.na(one$by_design$I2_percent))
  full <- capture.output(print(one,detailed=TRUE,estimable_only=FALSE))
  expect_true(any(grepl("I2 (%)",full,fixed=TRUE)))
})

test_that("I2 displays percent without changing stored precision or Q results", {
  f <- senn2013_models()$random
  x <- network_heterogeneity(f)
  expect_equal(x$overall$I2_percent,85.22495,tolerance=1e-6)
  expect_equal(x$overall$I2_percent,nma_residual_variation(f)$I2_percent[2])
  expect_true(all(is.na(x$by_design$I2_percent[x$by_design$df==0])))
  expect_equal(x$by_design$I2_percent[x$by_design$design=="Metformin | Rosiglitazone"],0)
  stored <- serialize(x,NULL)
  out <- capture.output(print(summary(x,digits=3)))
  expect_true(any(out=="Within-design Q"))
  expect_false(any(grepl("Design-specific decomposition",out,fixed=TRUE)))
  expect_true(any(grepl("I2 (%)",out,fixed=TRUE)))
  expect_true(any(grepl("85.2",out,fixed=TRUE)))
  expect_identical(serialize(x,NULL),stored)
  # Shared moderator slopes do not supply independent per-design residual df.
  d <- data.frame(s=1:18,a=rep(c("A","A","B"),6),b=rep(c("B","C","C"),6),
    age=rep(seq(-1,1,length.out=6),each=3),g=rep(c(.2,.6,.2),6),v=.04)
  f <- network_meta(d,"s","a","b","g","v",moderators=~age,heterogeneity="none",diagnostics=FALSE)
  h <- network_heterogeneity(f)
  expect_true(all(is.na(h$by_design$I2_percent)))
  expect_true(is.finite(h$overall$I2_percent))
})
