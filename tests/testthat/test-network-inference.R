triangle_fit <- function(...) {
  d <- data.frame(s=1:18,a=rep(c("A","A","B"),6),b=rep(c("B","C","C"),6),
    g=rep(c(.2,1.4,.2),6)+rep(c(-.2,0,.2,-.1,.1,0),each=3),v=.04)
  network_meta(d,"s","a","b","g","v",heterogeneity="common",...)
}

test_that("network intervals expose fitted covariance and preserve family before selection", {
  f <- triangle_fit(adjust="holm")
  expect_equal(unname(coef(f)),as.numeric(f$fit$beta))
  expect_equal(unname(vcov(f)),unname(f$fit$vcov))
  ci <- confint(f,level=.90)
  expect_equal(as.numeric(ci[,1]),as.numeric(coef(f)-qnorm(.95)*sqrt(diag(vcov(f)))))
  contrasts <- confint(f,type="contrasts")
  expect_equal(contrasts$lower,f$effects$total_ci_lower)
  expect_equal(contrasts$upper,f$effects$total_ci_upper)
  simultaneous <- confint(f,type="contrasts",adjust="bonferroni")
  expect_equal(simultaneous$lower,f$effects$total-qnorm(1-.05/(2*3))*f$effects$total_se)
  expect_equal(confint(f,type="contrasts",adjust="bonferroni",parm=1)$lower,simultaneous$lower[1])
  expect_identical(attr(confint(f,parm=1),"family_size"),2L)
  expect_error(confint(f,level=1),"level")
  expect_error(confint(f,parm="missing"),"Unknown coefficient")
  expect_error(confint(f,parm=0),"existing rows")
  expect_error(confint(f,adjust="holm"),"arg")
  robust <- triangle_fit(inference="CR1")
  ci <- confint(robust)
  expect_equal(as.numeric(ci[,1]),as.numeric(coef(robust)-qt(.975,17)*sqrt(diag(vcov(robust)))))
  printed <- capture.output(print(summary(f)))
  expect_true(any(grepl("total_p_adjusted",printed)))
  expect_true(any(grepl("raw p-values",printed,ignore.case=TRUE)))
})

test_that("Higgins Wald uses REML heterogeneity under the augmented model", {
  f <- triangle_fit(); result <- network_design_incoherence(f,adjust="holm")
  d <- f$fit$data; X <- f$fit$design_matrix
  # Three two-arm designs have three unconstrained means.
  A <- cbind(X,as.numeric(d$treatment_1=="B" & d$treatment_2=="C"))
  alternative <- nma_coherent_estimate(d$effect,A,f$fit$sampling_covariance,
    f$fit$blocks,f$fit$Z,f$fit$kernels,f$heterogeneity,f$fixed_tau2,"REML",f$control)
  expected <- alternative$beta[3]^2/alternative$vcov[3,3]
  expect_equal(result$global$statistic,as.numeric(expected),tolerance=1e-7)
  expect_equal(result$global$df,1L)
  expect_match(result$method,"REML")
  expect_gt(abs(result$global$statistic-network_design_incoherence(f,"conditional")$global$statistic),.01)
  expect_equal(result$local$p_adjusted,p.adjust(result$local$p_value,"holm"))
  expect_equal(f$design_incoherence$global,result$global)
  ref <- triangle_fit(reference="B")
  expect_equal(network_design_incoherence(ref)$global$statistic,result$global$statistic,tolerance=1e-7)
})

test_that("design rank and sampling Q decomposition respect multi-arm designs", {
  arms <- data.frame(s=c(rep("abc",3),rep("ab",2),rep("ac",2),rep("bc",2)),
    t=c("A","B","C","A","B","A","C","B","C"),m=c(0,.2,.5,0,.3,0,.6,0,.2),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd",n="n")
  f <- network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,heterogeneity="none")
  expect_equal(network_design_incoherence(f)$global$df,3L)
  q <- network_q_decomposition(f)
  expect_equal(q$statistic[1],sum(q$statistic[2:3]),tolerance=1e-10)
  expect_equal(q$df[1],sum(q$df[2:3]))
  expect_equal(q$statistic[3],network_design_incoherence(f,"conditional")$global$statistic,tolerance=1e-8)
  # Saturated means cannot estimate a new heterogeneity variance.
  f <- network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance,heterogeneity="common")
  r <- network_design_incoherence(f)$global
  expect_false(r$estimable)
  expect_match(r$reason,"residual information")
})

test_that("multiplicity survives direct, repeated and sensitivity interfaces", {
  d <- consistent_fixture()
  f <- network_meta_coherent(d,"s","a","b","g","v",observation_id="id",
    assume_independent=TRUE,adjust="bonferroni",diagnostics=FALSE)
  expect_equal(f$effects$total_p_adjusted,p.adjust(f$effects$total_p_value,"bonferroni"))
  sensitive <- network_covariance_sensitivity(f,list(original=f$fit$sampling_covariance))[[1]]
  expect_identical(sensitive$adjustment,f$adjustment)
  expect_equal(sensitive$effects$total_p_adjusted,f$effects$total_p_adjusted)
  omitted <- network_influence(f)$fits[[1]]
  expect_identical(omitted$adjustment$method,"bonferroni")
  expect_equal(omitted$effects$total_p_adjusted,p.adjust(omitted$effects$total_p_value,"bonferroni"))
  arms <- data.frame(s=rep(1:6,each=3),t=rep(c("A","B","C"),6),
    m=rep(c(0,.2,.5),6),sd=1,n=50)
  repeated <- network_meta_repeated(arms,"s","t","m","sd","n",adjust="holm")
  expect_equal(repeated$effects$total_p_adjusted,p.adjust(repeated$effects$total_p_value,"holm"))
  expect_equal(confint(repeated,type="contrasts")$lower,repeated$effects$total_ci_lower)
  n <- network_nodesplit(triangle_fit(),adjust="bonferroni")
  expect_equal(n$p_adjusted,p.adjust(n$p_value,"bonferroni"))
  expect_identical(attr(n,"adjustment")$size,nrow(n))
})

test_that("diagnostic adjustment retains missing hypotheses and plot output", {
  arms <- data.frame(s=c(rep("multi",3),rep("ab",2),rep("ac",2)),
    t=c("A","B","C","A","B","A","C"),m=c(0,.2,.5,0,.3,0,.6),sd=1,n=50)
  z <- network_arm_data(arms,"s","t",mean="m",sd="sd",n="n")
  f <- network_meta(z$data,"study_id","treatment_1","treatment_2","effect","variance",
    observation_id="observation_id",sampling_covariance=z$sampling_covariance)
  n <- network_nodesplit(f,comparisons=data.frame(treatment_1=c("A","B"),treatment_2=c("B","C")),adjust="bonferroni")
  expect_equal(n$p_adjusted,p.adjust(n$p_value,"bonferroni",n=2))
  expect_identical(attr(n,"adjustment")$size,2L)
  output <- tempfile(fileext="pdf")
  grDevices::pdf(output)
  on.exit({grDevices::dev.off();unlink(output)},add=TRUE)
  p <- network_incoherence_plot(f,display="tests",method="wald",adjust="holm")
  tests <- network_design_incoherence(f,"wald",adjust="holm")
  expect_equal(p$p_adjusted,c(tests$global$p_value,tests$local$p_adjusted))
  expect_error(network_incoherence_plot(f,method="wald"),"requires display")
  expect_error(network_incoherence_plot(f,adjust="holm"),"requires tests")
})
