test_that("incoherence printing collapses redundant metadata without changing data", {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",diagnostics=FALSE)
  x <- network_incoherence(f)
  stored <- serialize(x,NULL)
  out <- capture.output(print(x))
  expect_true(any(grepl("Question: Do direct and independent indirect estimates disagree for a treatment contrast?",out,fixed=TRUE)))
  expect_equal(sum(grepl("^Method: ",out)),1L)
  expect_equal(sum(grepl(x$method[1],out,fixed=TRUE)),1L)
  expect_false(any(grepl("estimable|reason",out)))
  expect_identical(serialize(x,NULL),stored)
  expect_true(all(c("estimable","reason","method") %in% names(x)))
  # Status and reason remain useful for unavailable tests.
  x$estimable[2] <- FALSE
  x$reason[2] <- "Unavailable example"
  full <- capture.output(print(x,estimable_only=FALSE))
  expect_true(any(grepl("estimable",full,fixed=TRUE)))
  expect_true(any(grepl("Unavailable example",full,fixed=TRUE)))
  expect_false(any(grepl("Unavailable example",capture.output(print(x)),fixed=TRUE)))
  # Different methods must remain attached to the correct rows.
  x$method[1] <- "different method"
  full <- capture.output(print(x,estimable_only=FALSE))
  expect_false(any(grepl("^Method: ",full)))
  expect_true(any(grepl("different method",full,fixed=TRUE)))
  expect_true(any(grepl("method",full,fixed=TRUE)))
})


test_that("printed contrast labels describe the numerical direction", {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3),v=.04)
  f <- network_meta_coherent(d,"s","a","b","g","v",reference="B",diagnostics=FALSE)
  x <- network_incoherence(f)
  before <- serialize(x,NULL)
  shown <- nma_label_display_contrasts(as.data.frame(x))
  expect_identical(shown$contrast,paste(x$treatment_2,x$treatment_1,sep=" - "))
  expect_false(any(c("treatment_1","treatment_2") %in% names(shown)))
  expect_identical(shown$direct,x$direct)
  expect_identical(shown$indirect,x$indirect)
  expect_identical(shown$difference,x$difference)
  ab <- shown$contrast=="B - A"
  expect_equal(shown$direct[ab],.2,tolerance=1e-10)
  expect_equal(shown$indirect[ab],.4,tolerance=1e-10)
  expect_equal(shown$difference[ab],-.2,tolerance=1e-10)
  out <- capture.output(print(x,digits=3))
  expect_true(any(grepl("difference = direct - indirect",out,fixed=TRUE)))
  expect_true(any(grepl("B - A",out,fixed=TRUE)))
  expect_true(any(grepl("contrast",out,fixed=TRUE)))
  expect_identical(serialize(x,NULL),before)
  # Reference printing reorients estimates before assigning their labels.
  reference <- nma_label_display_contrasts(nma_display_contrasts(f,"reference"))
  expect_setequal(reference$contrast,c("A - B","C - B"))
  expect_equal(reference$total[reference$contrast=="A - B"],-4/15,tolerance=1e-10)
  model <- capture.output(print(f))
  expect_true(any(grepl("A - B",model,fixed=TRUE)))
  expect_true(any(grepl("C - B",model,fixed=TRUE)))
  # A stratum called contrast must retain its identifier and precision.
  input <- data.frame(treatment_1="A",treatment_2="B",contrast=.12345,direct=.2)
  labeled <- nma_label_display_contrasts(input)
  expect_identical(labeled$.contrast,"B - A")
  expect_identical(labeled$contrast,.12345)
  expect_identical(input$treatment_1,"A")
})
