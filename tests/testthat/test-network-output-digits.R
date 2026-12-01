digits_network_fit <- function() {
  d <- data.frame(s=1:9,a=rep(c("A","A","B"),3),b=rep(c("B","C","C"),3),
    g=rep(c(.2,.6,.2),3)+rep(c(-.1,0,.1),each=3),v=.04)
  network_meta_coherent(d,"s","a","b","g","v",reference="B",diagnostics=FALSE)
}

with_network_digits <- function(digits,expr) {
  previous <- options(digits=digits)
  on.exit(options(previous))
  force(expr)
}

test_that("model summaries remember precision and print can override it", {
  f <- digits_network_fit()
  stored <- serialize(f,NULL)
  global <- getOption("digits")
  s <- summary(f,digits=3,comparisons="all")
  expect_identical(attr(s,"display_digits"),3L)
  expect_identical(attr(s,"display_comparisons"),"all")
  three <- capture.output(print(s))
  five <- capture.output(print(s,digits=5))
  expect_true(any(grepl("0.267",three,fixed=TRUE)))
  expect_false(any(grepl("0.26667",three,fixed=TRUE)))
  expect_true(any(grepl("0.26667",five,fixed=TRUE)))
  expect_identical(three,capture.output(print(f,digits=3,comparisons="all")))
  expect_identical(five,capture.output(print(f,digits=5,comparisons="all")))
  expect_identical(three,with_network_digits(4,capture.output(print(s))))
  expect_identical(with_network_digits(4,capture.output(print(f))),
    capture.output(print(f,digits=4)))
  expect_identical(attr(with_network_digits(4,summary(f)),"display_digits"),4L)
  expect_identical(getOption("digits"),global)
  expect_identical(serialize(f,NULL),stored)
  expect_identical(s$effects,f$effects)
  expect_identical(s$fit$vcov,f$fit$vcov)
})

test_that("network model decimals retain zeros and bound small p-values without changing data", {
  raw <- data.frame(estimate=c(-.9498845190818942,-.57,-.7,.099234,.038444),
    std_error=c(.225,.341,.341,.04,.03),
    p_value=c(4.26e-14,0,0.0001,.000417,.04),
    p_adjusted=c(2.48e-5,9.85e-8,.00794,.095,NA_real_),
    df=c(25,25,25,25,Inf),studies=1:5,occasion=seq(.12345,.12349,by=.00001))
  stored <- serialize(raw,NULL)
  shown <- nma_format_output_table(raw,3,preserve="occasion",decimal=TRUE)
  expect_identical(shown$estimate,c("-0.950","-0.570","-0.700","0.099","0.038"))
  expect_identical(shown$p_value,c("<0.0001","<0.0001","0.0001","0.0004","0.0400"))
  expect_identical(shown$p_adjusted,c("<0.0001","<0.0001","0.0079","0.0950","NA"))
  expect_identical(shown$df,c(rep("25",4),"Inf"))
  expect_identical(shown$studies,as.character(1:5))
  expect_identical(shown$occasion,as.character(raw$occasion))
  expect_identical(serialize(raw,NULL),stored)
  expect_identical(nma_format_output_table(raw,5,decimal=TRUE)$p_value,
                   c("<0.0001","<0.0001","0.00010","0.00042","0.04000"))
  # Diagnostic printers use the same decimal-place policy.
  expect_identical(nma_format_output_table(raw,3)$estimate,
                   c("-0.950","-0.570","-0.700","0.099","0.038"))
  f <- senn2013_models()$random
  original <- serialize(f,NULL)
  text <- capture.output(print(summary(f,digits=3)))
  for(label in c("-0.950","-0.570","-0.700","<0.0001","0.0004"))
    expect_true(any(grepl(label,text,fixed=TRUE)))
  expect_false(any(grepl("e-14|e-05|<2e-16",text)))
  expect_identical(serialize(f,NULL),original)
})

test_that("display formatting preserves counts, df, tiny p-values and covariance precision", {
  raw <- data.frame(estimate=c(.123456789,12345),df=c(10000,Inf),
    studies=c(12345L,2L),p_value=c(1e-30,0),p_adjusted=c(1e-8,NA_real_))
  stored <- raw
  shown <- nma_format_output_table(raw,3)
  expect_identical(shown$estimate,c("0.123","12345.000"))
  expect_identical(shown$df,c("10000","Inf"))
  expect_identical(shown$studies,c("12345","2"))
  expect_true(all(grepl("^<",shown$p_value)))
  expect_identical(shown$p_adjusted[1],"<0.0001")
  expect_false(any(shown$p_value=="0"))
  expect_identical(raw,stored)
  # An unstructured variance matrix is formatted without modifying its entries.
  d <- data.frame(s=rep(1:4,each=2),a="A",b=rep(c("B","C"),4),
    g=rep(c(.2,.5),4),v=.04)
  covariance <- matrix(c(.08123456,.01234567,.01234567,.05345678),2,
    dimnames=list(c("d_B","d_C"),c("d_B","d_C")))
  f <- network_meta_coherent(d,"s","a","b","g","v",heterogeneity="unstructured",
    tau2=covariance,assume_independent=TRUE,diagnostics=FALSE)
  text <- capture.output(print(f,digits=3))
  expect_true(any(grepl("0.081",text,fixed=TRUE)))
  expect_false(any(grepl("0.08123456",text,fixed=TRUE)))
  expect_equal(f$fit$Omega,covariance)
})

test_that("incoherence summary and print combine precision and estimability controls", {
  arms <- data.frame(s=c(rep("multi",3),rep("ab",2),rep("ac",2)),
    t=c("A","B","C","A","B","A","C"),m=c(0,.2,.5,0,.3,0,.6),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd",n="n")
  f <- network_meta_coherent(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,diagnostics=FALSE)
  result <- network_incoherence(f,adjust="holm")
  original <- serialize(result,NULL)
  s <- summary(result,digits=3,estimable_only=FALSE)
  expect_s3_class(s,"nma_incoherence")
  expect_equal(nrow(s),3L)
  expect_equal(sum(s$estimable),1L)
  expect_identical(attr(s,"display_digits"),3L)
  expect_identical(attr(s,"display_estimable_only"),FALSE)
  expect_identical(capture.output(print(s)),capture.output(print(result,digits=3,estimable_only=FALSE)))
  expect_identical(capture.output(print(s,digits=5,estimable_only=TRUE)),
    capture.output(print(result,digits=5)))
  expect_false(any(grepl("No independent indirect",capture.output(print(result,digits=3)))))
  expect_true(any(grepl("No independent indirect",capture.output(print(s)))))
  expect_identical(serialize(result,NULL),original)
  expect_identical(result$p_adjusted,s$p_adjusted)
  expect_identical(attr(result,"adjustment"),attr(s,"adjustment"))
})

test_that("precision rejects invalid requests before printing model output", {
  f <- digits_network_fit()
  r <- network_incoherence(f)
  for(value in list(NULL,NA_real_,NaN,Inf,-1,0,23,1.5,TRUE,"3",c(2,3))) {
    expect_error(summary(f,digits=value),"integer from 1 to 22")
    expect_error(print(f,digits=value),"integer from 1 to 22")
    expect_error(summary(r,digits=value),"integer from 1 to 22")
    expect_error(print(r,digits=value),"integer from 1 to 22")
  }
  expect_error(summary(r,estimable_only=NA),"TRUE or FALSE")
  expect_silent(capture.output(print(f,digits=1)))
  expect_silent(capture.output(print(f,digits=22)))
})

test_that("digits never rounds numeric stratum identifiers into the same label", {
  d <- expand.grid(s=1:4,b=c("B","C"),occasion=c(.12345,.12346),stringsAsFactors=FALSE)
  d$a <- "A";d$g <- ifelse(d$b=="B",.2,.5);d$v <- .04
  f <- network_meta_coherent(d,"s","a","b","g","v",time="occasion",
    treatment_effects="by_time",assume_independent=TRUE,diagnostics=FALSE)
  text <- capture.output(print(f,digits=1))
  expect_true(any(grepl("0.12345",text,fixed=TRUE)))
  expect_true(any(grepl("0.12346",text,fixed=TRUE)))
  result <- network_incoherence(f)
  text <- capture.output(print(result,digits=1,estimable_only=FALSE))
  expect_true(any(grepl("0.12345",text,fixed=TRUE)))
  expect_true(any(grepl("0.12346",text,fixed=TRUE)))
  expect_type(result$occasion,"double")
})

test_that("every network diagnostic summary remembers fixed decimal precision", {
  f <- digits_network_fit()
  objects <- list(network_incoherence(f,adjust="holm"),network_nodesplit(f),
    network_design_incoherence(f,method="conditional",adjust="holm"),
    network_heterogeneity(f),network_q_decomposition(f),network_design_detachment(f),
    network_prediction_intervals(f),network_rankings(f,"lower",nsim=200)$rankings,
    structure(data.frame(omitted="study",estimable=TRUE,reason="",max_effect_change=.2),
      class=c("nma_influence_summary","data.frame")),
    nma_output_table(data.frame(estimate=.2,p_value=1e-12)),
    structure(list(robust_type="bootstrap",number_success=3L,number_failed=0L,
      effects_summary=data.frame(estimate=.2,p_value=1e-12),moderator_summary=data.frame()),class="nma_boot"))
  for(x in objects) {
    before <- serialize(x,NULL)
    s <- summary(x,digits=3)
    expect_identical(attr(s,"display_digits"),3L)
    expect_identical(capture.output(print(s)),capture.output(print(x,digits=3)))
    expect_identical(capture.output(print(s,digits=5)),capture.output(print(x,digits=5)))
    expect_identical(serialize(x,NULL),before)
    expect_error(summary(x,digits=1.5),"integer from 1 to 22")
    expect_error(print(x,digits=0),"integer from 1 to 22")
  }
  split <- network_incoherence(f,adjust="holm")
  split$direct[] <- -.7; split$p_value[] <- 1e-8; split$p_adjusted[] <- 0
  output <- capture.output(print(split,digits=3))
  expect_true(any(grepl("-0.700",output,fixed=TRUE)))
  expect_true(any(grepl("<0.0001",output,fixed=TRUE)))
  expect_false(any(grepl("e-08|<2e-16",output)))
  detail <- network_design_incoherence(f,method="conditional")
  detail$global$p_value <- 1e-12
  expect_true(any(grepl("<0.0001",capture.output(print(detail,digits=3)),fixed=TRUE)))
})

test_that("rank printing hides only the duplicate output name and preserves simulations", {
  ranking <- network_rankings(digits_network_fit(),"lower",nsim=200,seed=12)
  before <- serialize(ranking,NULL)
  expect_s3_class(ranking$rankings,"nma_ranking_table")
  expect_identical(ranking$rankings$sucra,ranking$rankings$sucr_a)
  text <- capture.output(print(ranking$rankings,digits=4))
  expect_false(any(grepl("sucr_a",text,fixed=TRUE)))
  expect_true(any(grepl("sucra",text,fixed=TRUE)))
  expect_true(any(grepl("sucr_a",capture.output(print(ranking$rankings,digits=4,detailed=TRUE)),fixed=TRUE)))
  expect_identical(serialize(ranking,NULL),before)
})
