test_that("node-split plots return the same intervals and requested test family", {
  f <- senn2013_models()$random
  file <- tempfile(fileext="pdf");grDevices::pdf(file,width=11,height=12)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  tab <- network_nodesplit(f,level=.90,adjust="holm")
  plotted <- network_nodesplit_plot(f,level=.90,adjust="holm")
  expect_equal(plotted,tab)
  expect_equal(sum(tab$estimable),11L)
  for(side in c("direct","indirect")) {
    expect_equal(tab[[paste0(side,"_lower")]],
      tab[[side]]-qnorm(.95)*tab[[paste0(side,"_se")]])
    expect_equal(tab[[paste0(side,"_upper")]],
      tab[[side]]+qnorm(.95)*tab[[paste0(side,"_se")]])
  }
  pairs <- tab[tab$estimable,c("treatment_1","treatment_2")]
  expect_equal(network_nodesplit_plot(f,comparisons=pairs,adjust="holm"),
    network_nodesplit(f,comparisons=pairs,adjust="holm"))
  expect_error(network_nodesplit_plot(f,level=1),"Invalid level")
  expect_error(network_nodesplit_plot(f,strata=list(unknown="x")),"strata")
})

test_that("node-split plots retain direct-only and completely unavailable evidence", {
  d <- data.frame(s=1:3,a=c("A","B","C"),b=c("B","C","D"),g=.2,v=.04)
  f <- network_meta(d,"s","a","b","g","v")
  file <- tempfile(fileext="pdf");grDevices::pdf(file)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  tab <- network_nodesplit_plot(f)
  expect_false(any(tab$estimable))
  expect_equal(sum(is.finite(tab$direct_lower)),3L)
  expect_true(all(is.na(tab$indirect_lower)))
})

test_that("stratum display selection preserves the full node-split adjustment family", {
  d <- network_comparison_triangle()
  d <- rbind(transform(d,domain="x"),transform(d,domain="y",g=g+.1))
  d$id <- as.character(seq_len(nrow(d)))
  f <- network_meta_coherent(d,"s","a","b","g","v",outcome="domain",
    observation_id="id",treatment_effects="by_outcome",heterogeneity="none",
    assume_independent=TRUE)
  full <- network_nodesplit(f,adjust="bonferroni")
  file <- tempfile(fileext="pdf");grDevices::pdf(file)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  shown <- network_nodesplit_plot(f,strata=list(domain="x"),adjust="bonferroni")
  expect_true(all(shown$domain=="x"))
  expect_equal(shown$p_adjusted,full$p_adjusted[full$domain=="x"])
  expect_equal(attr(shown,"adjustment")$size,6L)
})

test_that("estimable-only plots preserve computed rows and adjusted family", {
  f <- senn2013_models()$random
  file <- tempfile(fileext="pdf");grDevices::pdf(file,width=12,height=9)
  on.exit({grDevices::dev.off();unlink(file)},add=TRUE)
  full <- network_nodesplit(f,adjust="holm")
  shown <- network_nodesplit_plot(f,adjust="holm",estimable_only=TRUE)
  expect_equal(shown,full)
  difference <- network_incoherence_plot(f,display="nodesplit",adjust="holm",estimable_only=TRUE)
  expect_equal(difference,full)
  expect_equal(attr(shown,"adjustment")$size,45L)
  expect_equal(sum(shown$estimable),11L)
  expect_error(network_nodesplit_plot(f,estimable_only=NA),"estimable_only")
  expect_error(network_incoherence_plot(f,estimable_only=TRUE),"display='nodesplit'")
  # No estimable routes still returns all rows, with an informative empty figure.
  tree <- network_meta_coherent(data.frame(s=1:3,a=c("A","B","C"),b=c("B","C","D"),g=.2,v=.04),
    "s","a","b","g","v",diagnostics=FALSE)
  t <- network_nodesplit_plot(tree,estimable_only=TRUE)
  expect_false(any(t$estimable))
  expect_equal(nrow(t),6L)
})
