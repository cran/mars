compact_incoherence_fit <- function() {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04)
  network_meta_coherent(d,"s","a","b","g","v",heterogeneity="none",diagnostics=FALSE)
}

test_that("compact incoherence shows interpretable measures and preserves detail", {
  x <- network_incoherence(compact_incoherence_fit(),adjust="holm")
  stored <- serialize(x,NULL)
  expect_equal(x$prop,rep(2/3,3),tolerance=1e-10)
  expect_equal(x$z,x$difference/x$se)
  expect_equal(x$p_value,2*pnorm(abs(x$z),lower.tail=FALSE))
  out <- capture.output(print(x,digits=3))
  expect_true(any(grepl("contrast k",out,fixed=TRUE)))
  expect_true(any(grepl("prop",out,fixed=TRUE)))
  expect_true(any(grepl("p_adj",out,fixed=TRUE)))
  expect_false(any(grepl("direct_se|network_se|indirect_studies|direct_indirect_covariance",out)))
  detail <- capture.output(print(x,detailed=TRUE))
  expect_true(any(grepl("direct_se",detail,fixed=TRUE)))
  expect_true(any(grepl("direct_indirect_covariance",detail,fixed=TRUE)))
  expect_identical(serialize(x,NULL),stored)
  s <- summary(x,detailed=TRUE,digits=3)
  expect_identical(capture.output(print(s)),capture.output(print(x,detailed=TRUE,digits=3)))
  expect_identical(capture.output(print(s,detailed=FALSE)),out)
  expect_error(print(x,detailed=NA),"detailed")
  expect_error(summary(x,detailed=1),"detailed")
  # The proportion stays on the primary scale when the split refits by ML.
  ml <- network_incoherence(compact_incoherence_fit(),method="ML")
  expect_equal(ml$prop,x$prop,tolerance=1e-10)
})
