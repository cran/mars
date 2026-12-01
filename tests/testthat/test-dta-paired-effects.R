paired_dta_fixture <- function() {
  data.frame(study_id = "s01", stratum = c("diseased", "non_diseased"),
             pp = c(30, 5), pn = c(10, 10), np = c(5, 15), nn = c(5, 70))
}

test_that("paired logits and covariance match a hand calculation", {
  out <- dta_paired_effects(paired_dta_fixture(), tests = c("A", "B"))
  ids <- c("A:sensitivity", "A:specificity", "B:sensitivity", "B:specificity")
  events <- c(40, 85, 35, 80)
  failures <- c(10, 15, 15, 20)
  V <- out$sampling_covariance[["s01"]]
  expect_equal(out$effects$effect_id, ids)
  expect_equal(out$effects$events, events)
  expect_equal(out$effects$failures, failures)
  expect_equal(out$effects$total, c(50, 100, 50, 100))
  expect_equal(out$effects$yi, log(events / failures))
  expect_equal(out$effects$vi, 1 / events + 1 / failures)
  expect_identical(dimnames(V), list(ids, ids))

  # Covariance of two success proportions, divided by both logit's p(1-p).
  expected <- diag(1 / events + 1 / failures)
  expected[1, 3] <- expected[3, 1] <- (.60 - .80 * .70) / (50 * .80 * .20 * .70 * .30)
  expected[2, 4] <- expected[4, 2] <- (.70 - .85 * .80) / (100 * .85 * .15 * .80 * .20)
  expect_equal(unname(V), expected)
  expect_equal(unname(diag(V)), out$effects$vi)
  expect_equal(out$joint_counts$added, c(0, 0))
})

test_that("study blocks align with effects and swapping test labels permutes them", {
  a <- paired_dta_fixture()
  b <- transform(a, study_id = "s02", pp = pp + 1, pn = pn + 2)
  d <- rbind(b[2, ], a[1, ], b[1, ], a[2, ])
  original <- dta_paired_effects(d, tests = c("A", "B"))
  swapped <- dta_paired_effects(d, pn = "np", np = "pn", tests = c("B", "A"))
  expect_identical(names(original$sampling_covariance), c("s02", "s01"))
  expect_identical(original$effects$study_id, rep(c("s02", "s01"), each = 4L))
  for(id in c("s02", "s01")) {
    idx <- c(3L, 4L, 1L, 2L)
    V <- original$sampling_covariance[[id]]
    expect_equal(swapped$sampling_covariance[[id]], V[idx, idx])
    es <- original$effects[original$effects$study_id == id, ]
    rev_es <- swapped$effects[swapped$effects$study_id == id, ]
    expect_equal(rev_es$yi, es$yi[idx])
    expect_equal(rev_es$effect_id, rownames(V)[idx])
  }
  renamed <- d
  names(renamed) <- c("id", "ref", "both_pos", "first_pos", "second_pos", "both_neg")
  expect_equal(dta_paired_effects(renamed, "id", "ref", "both_pos", "first_pos",
                                  "second_pos", "both_neg", tests = c("A", "B")),
               original)
})

test_that("joint zeros preserve dependence and zero marginals correct the whole stratum", {
  d <- paired_dta_fixture()
  d[1, c("pp", "pn", "np", "nn")] <- c(30, 0, 0, 20)
  concordant <- dta_paired_effects(d, zero_cell = "add_half")
  V <- concordant$sampling_covariance[[1L]]
  expect_false(any(concordant$effects$corrected))
  expect_equal(V[1, 3], V[1, 1])
  expect_equal(unname(V[1, ]), unname(V[3, ]))
  expect_equal(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values), 0)

  d[1, c("pp", "pn", "np", "nn")] <- c(0, 25, 25, 0)
  discordant <- dta_paired_effects(d)
  V <- discordant$sampling_covariance[[1L]]
  expect_equal(V[1, 3], -V[1, 1])

  d[1, c("pp", "pn", "np", "nn")] <- c(0, 0, 10, 20)
  expect_error(dta_paired_effects(d), "s01.*diseased.*add_half")
  corrected <- dta_paired_effects(d, zero_cell = "add_half")
  expect_equal(corrected$joint_counts$added, c(.5, 0))
  expect_equal(corrected$joint_counts$pp, d$pp)
  expect_equal(corrected$effects$corrected, c(TRUE, FALSE, TRUE, FALSE))
  expect_equal(corrected$effects$events, c(0, 85, 10, 80))
  expect_equal(corrected$effects$yi[c(1, 3)], log(c(1 / 31, 11 / 21)))
  expect_equal(corrected$effects$vi[c(1, 3)], c(1 / 1 + 1 / 31, 1 / 11 + 1 / 21))
  expected <- (.5 / 32 - (1 / 32) * (11 / 32)) /
    (32 * (1 / 32) * (31 / 32) * (11 / 32) * (21 / 32))
  expect_equal(corrected$sampling_covariance[[1L]][1, 3], expected)
})

test_that("paired input validation requires two complete joint tables per study", {
  d <- paired_dta_fixture()
  expect_error(dta_paired_effects(d[1, ]), "exactly one")
  expect_error(dta_paired_effects(rbind(d, d[1, ])), "exactly one")
  expect_error(dta_paired_effects(transform(d, study_id = NA_character_)), "nonmissing")
  expect_error(dta_paired_effects(transform(d, stratum = "unknown")), "Strata")
  expect_error(dta_paired_effects(d, pn = "np"), "six distinct column names")
  expect_error(dta_paired_effects(d, tests = c("A", "A")), "distinct")
  for(bad in list(NA_real_, Inf, -1, .5, "3", 2 + 1i))
    expect_error(dta_paired_effects(transform(d, pp = bad)), "finite nonnegative integers")
  d[1, c("pp", "pn", "np", "nn")] <- 0
  expect_error(dta_paired_effects(d, zero_cell = "add_half"), "positive finite totals")
})
