test_that('Senn2013 Q and alternative-REML Wald retain checked benchmark results', {
  x <- senn2013_models(); f <- x$random
  expect_length(f$fit$blocks,26L)
  expect_length(f$treatments,10L)
  expect_equal(nrow(f$effects),45L)
  expect_equal(unname(f$fit$variances['study']),0.0999145420461698,tolerance=1e-6)
  q <- network_q_decomposition(f)
  expect_equal(q$df,c(18L,11L,7L))
  expect_equal(q$statistic,c(96.9840650655013,74.4498408279668,22.5342242375345),tolerance=1e-6)
  expect_equal(q$statistic[1],sum(q$statistic[2:3]),tolerance=1e-10)
  expect_equal(q$p_value[3],0.00205377130493598,tolerance=1e-7)
  w <- network_design_incoherence(f,adjust='holm')
  expect_equal(w$global$df,7L)
  expect_equal(w$global$statistic,2.27444333437171,tolerance=1e-6)
  expect_equal(w$global$p_value,0.943103687080296,tolerance=1e-7)
  expect_true(w$global$estimable)
  expect_equal(w$global$alternative_convergence,0L)
  # Freeze the full alternative's REML tau2, rather than parse rounded labels.
  at_reml <- x$fit(tau2=0.138645507672215)
  expect_equal(network_design_incoherence(at_reml)$global$statistic,w$global$statistic,tolerance=1e-6)
  expect_equal(network_design_incoherence(f,'conditional')$global$statistic,3.05487890069212,tolerance=1e-6)
})

test_that('Senn2013 reference intervals and full-family p-values retain checked results', {
  f <- senn2013_models()$random
  expected <- read.csv(test_path('fixtures','senn2013-reference-results.csv'))
  ci <- confint(f,type='contrasts'); simultaneous <- confint(f,type='contrasts',adjust='bonferroni')
  # Match both treatment labels: alphabetical row order is not reference order.
  rows <- vapply(expected$treatment,function(t)
    which(ci$treatment_1=='Placebo' & ci$treatment_2==t |
          ci$treatment_1==t & ci$treatment_2=='Placebo'),integer(1))
  sign <- ifelse(ci$treatment_1[rows]=='Placebo',1,-1)
  expect_equal(ci$estimate[rows]*sign,expected$estimate,tolerance=1e-6)
  lo <- ifelse(sign==1,ci$lower[rows],-ci$upper[rows])
  hi <- ifelse(sign==1,ci$upper[rows],-ci$lower[rows])
  expect_equal(lo,expected$lower,tolerance=1e-6)
  expect_equal(hi,expected$upper,tolerance=1e-6)
  expect_equal(log(f$effects$total_p_value[rows]),log(expected$p),tolerance=1e-6)
  expect_equal(log(f$effects$total_p_adjusted[rows]),log(expected$p_holm),tolerance=1e-6)
  expect_equal(ifelse(sign==1,simultaneous$lower[rows],-simultaneous$upper[rows]),
    expected$simultaneous_lower,tolerance=1e-6)
  expect_equal(ifelse(sign==1,simultaneous$upper[rows],-simultaneous$lower[rows]),
    expected$simultaneous_upper,tolerance=1e-6)
  expect_identical(f$adjustment$size,45L)
  vild <- rows[expected$treatment=='Vildagliptin']
  expect_lt(ci$upper[vild],0)
  expect_equal(f$effects$total_p_adjusted[vild],1)
  expect_gt(simultaneous$upper[vild],0)
  expect_identical(attr(confint(f,type='contrasts',parm=vild,adjust='bonferroni'),'family_size'),45L)
})
